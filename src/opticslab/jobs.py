"""Portable requests. The same models drive validation, JSON Schema and execution."""

from typing import Annotated, Literal

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    StrictFloat,
    TypeAdapter,
    model_validator,
)

from . import eye, medium, photometry, transport
from .interface import boundary, reflect
from .scene import Solid, unit

Positive = Annotated[StrictFloat, Field(gt=0)]
Nonnegative = Annotated[StrictFloat, Field(ge=0)]
Fraction = Annotated[StrictFloat, Field(ge=0, le=1)]
Vector = Annotated[list[StrictFloat], Field(min_length=3, max_length=3)]
RGB = Annotated[list[Nonnegative], Field(min_length=3, max_length=3)]
Batch = Annotated[list[Vector], Field(min_length=1)]
Angles = Annotated[
    list[Annotated[StrictFloat, Field(ge=-90, le=90)]], Field(min_length=1)
]


class Model(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)


class Interface(Model):
    """Refraction and Fresnel power at one smooth, lossless boundary."""

    operation: Literal["interface"]
    n_in: Positive
    n_out: Positive
    angles_deg: Angles = Field(description="Signed incidence angles from the normal")

    def solve(self):
        rows = []
        for angle in self.angles_deg:
            hit = boundary(self.n_in, self.n_out, np.sin(np.deg2rad(angle)))
            theta = (
                None
                if hit.sine is None
                else float(np.rad2deg(np.arctan2(hit.sine, hit.cosine)))
            )
            t = (hit.ts + hit.tp) / 2
            rows.append(
                dict(
                    angle_deg=angle,
                    branch=hit.branch,
                    transmitted_deg=theta,
                    T_s=hit.ts,
                    T_p=hit.tp,
                    T=t,
                    R=1 - t,
                )
            )
        return {"rays": rows}


class Mirror(Model):
    """Reflect incident directions about one surface normal."""

    operation: Literal["mirror"]
    normal: Vector
    directions: Batch

    @model_validator(mode="after")
    def check(self):
        unit(self.normal)
        unit(self.directions)
        return self

    def solve(self):
        return {
            "directions": reflect(unit(self.directions), unit(self.normal)).tolist()
        }


class Aperture(Model):
    """Extend sight lines past points to a centered rectangular window at z=0."""

    operation: Literal["aperture"]
    observer_mm: Vector
    points_mm: Batch
    size_mm: Annotated[list[Positive], Field(min_length=2, max_length=2)]

    def solve(self):
        hits = transport.aperture(self.observer_mm, self.points_mm, self.size_mm)
        return {"passes": hits.tolist(), "count": int(hits.sum())}


class Mask(Model):
    """Minimum neutral attenuation to reach one linear RGB target with added light."""

    operation: Literal["mask"]
    background: RGB
    target: RGB

    def solve(self):
        t, absorbed, emission = transport.ideal_mask(self.background, self.target)
        return {
            "transmission": float(t[0]),
            "absorbed": absorbed.tolist(),
            "emission": emission.tolist(),
            "additive_excess": np.maximum(
                0, np.subtract(self.background, self.target)
            ).tolist(),
        }


class Focus(Model):
    """Point spread radius and horizontal MTF of a paraxial eye at sampled focus settings."""

    operation: Literal["focus"]
    distance_mm: Positive
    pupil_mm: Positive
    focus_dpt: Annotated[list[Nonnegative], Field(min_length=1, max_length=512)]
    cycles_per_mrad: Annotated[list[Nonnegative], Field(min_length=1, max_length=128)]
    rings: Annotated[int, Field(strict=True, ge=1, le=64)] = 8
    sectors: Annotated[int, Field(strict=True, ge=4, le=256, multiple_of=4)] = 32

    def solve(self):
        xy, w = eye.pupil(self.pupil_mm, self.rings, self.sectors)
        rows = []
        for f in self.focus_dpt:
            _, rms, mtf = eye.point(xy, w, self.distance_mm, f, self.cycles_per_mrad)
            rows.append(dict(focus_dpt=f, rms_mrad=rms, mtf=mtf.tolist()))
        return {
            "samples": rows,
            "best_sample_dpt": min(rows, key=lambda a: a["rms_mrad"])["focus_dpt"],
            "cycles_per_mrad": self.cycles_per_mrad,
        }


class Surface(Model):
    """Opaque box, optionally intersected with an ellipsoid."""

    name: Annotated[str, Field(min_length=1)]
    low_mm: Vector
    high_mm: Vector
    color: Annotated[list[Fraction], Field(min_length=3, max_length=3)]
    gloss: Fraction = 0.0
    center_mm: Vector | None = None
    radii_mm: Vector | None = None

    def solid(self):
        return Solid(
            self.name,
            self.low_mm,
            self.high_mm,
            self.color,
            self.gloss,
            self.center_mm,
            self.radii_mm,
        )

    @model_validator(mode="after")
    def check(self):
        self.solid()
        return self


class Scene(Model):
    """Trace first hits, linear colors and hard shadows for a directional light."""

    operation: Literal["scene"]
    surfaces: Annotated[list[Surface], Field(min_length=1)]
    origin_mm: Vector
    directions: Batch
    toward_light: Vector
    background: RGB = Field(default_factory=lambda: [0.0, 0.0, 0.0])
    fill: Nonnegative = 0.15

    @model_validator(mode="after")
    def check(self):
        unit(self.directions)
        unit(self.toward_light)
        if len({s.name for s in self.surfaces}) != len(self.surfaces):
            raise ValueError("Surface names must be unique")
        return self

    def solve(self):
        surfaces = [s.solid() for s in self.surfaces]
        image = transport.trace(
            surfaces,
            self.origin_mm,
            self.directions,
            self.toward_light,
            self.background,
            self.fill,
        )
        return {
            "rays": [
                {
                    "surface": surfaces[i].name if i >= 0 else None,
                    "distance_mm": float(d) if i >= 0 else None,
                    "shadow": bool(shade),
                    "linear_rgb": rgb.tolist(),
                }
                for i, d, shade, rgb in zip(
                    image.surface, image.depth, image.shadow, image.rgb, strict=True
                )
            ]
        }


class Spectrum(Model):
    """Integrate spectral radiance using supplied color matching functions."""

    operation: Literal["spectrum"]
    wavelength_nm: Annotated[list[Positive], Field(min_length=2)]
    radiance_w_m2_sr_nm: list[Nonnegative]
    cmf_xyz: list[RGB] = Field(
        description="One x-bar, y-bar, z-bar triple per wavelength"
    )

    @model_validator(mode="after")
    def check(self):
        if (
            not len(self.wavelength_nm)
            == len(self.radiance_w_m2_sr_nm)
            == len(self.cmf_xyz)
        ):
            raise ValueError("Spectral columns must have equal length")
        if np.any(np.diff(self.wavelength_nm) <= 0):
            raise ValueError("Wavelengths must strictly increase")
        return self

    def solve(self):
        values = photometry.xyz(
            self.wavelength_nm, self.cmf_xyz, self.radiance_w_m2_sr_nm
        )
        return {
            "XYZ": values.tolist(),
            "Y_cd_m2": float(values[1]),
            "xy": (values[:2] / values.sum()).tolist() if values.sum() > 0 else None,
        }


class Extinction(Model):
    """Fraction scattered out of or absorbed from a direct beam."""

    operation: Literal["extinction"]
    coefficient_per_m: Nonnegative
    lengths_mm: Annotated[list[Nonnegative], Field(min_length=1)]

    def solve(self):
        lost = medium.extinction(self.coefficient_per_m, self.lengths_mm)
        return {"removed_fraction": lost.tolist()}


class Exposure(Model):
    """Integrate passive probe transmission and bound the unsampled time."""

    operation: Literal["exposure"]
    time_s: Annotated[list[Nonnegative], Field(min_length=2)]
    transmission: list[Fraction]
    exposure_s: Positive

    @model_validator(mode="after")
    def check(self):
        medium.exposure(self.time_s, self.transmission, self.exposure_s)
        return self

    def solve(self):
        return medium.exposure(self.time_s, self.transmission, self.exposure_s)


Request = Annotated[
    Interface
    | Mirror
    | Aperture
    | Mask
    | Focus
    | Scene
    | Spectrum
    | Extinction
    | Exposure,
    Field(discriminator="operation"),
]
ADAPTER = TypeAdapter(Request)
OPERATIONS = {
    cls.model_fields["operation"].annotation.__args__[0]: cls
    for cls in (
        Interface,
        Mirror,
        Aperture,
        Mask,
        Focus,
        Scene,
        Spectrum,
        Extinction,
        Exposure,
    )
}


def simulate(request):
    """Solve a JSON-compatible dictionary with the same contract as the CLI."""
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        return ADAPTER.validate_python(request).solve()
