"""Measured point images and bar contrast versus circular-pupil benchmarks."""

from .. import response
from . import compare


def clear(na, wavelength_nm, refine):
    return response.spread(
        [0.0, na * na],
        [1.0, 1.0],
        [0.0, 0.0],
        wavelength_nm * 1e-6,
        1024 if refine else 512,
    )


def point_spread(data, refine):
    fwhm = []
    mtf = []
    cutoff = 2 * data["design_na"] / (data["design_nm"] * 1e-6)
    for wavelength, width, values in zip(
        data["wavelength_nm"], data["fwhm_um"], data["mtf"], strict=True
    ):
        na = data["design_na"] * wavelength / data["design_nm"]
        s = clear(na, wavelength, refine)
        result = response.profile([s], [1.0])
        fwhm.append(
            dict(
                wavelength_nm=wavelength,
                assumed_na=na,
                observed=width,
                predicted=result["fwhm_um"],
                split="held_out",
            )
        )
        samples = data["normalized_frequency"]
        predicted = abs(s.transfer([v * cutoff for v in samples]))
        for f, truth, ideal in zip(samples, values, predicted, strict=True):
            mtf.append(
                dict(
                    wavelength_nm=wavelength,
                    normalized_frequency=f,
                    observed=truth,
                    predicted=float(ideal),
                    split="held_out",
                )
            )
    return dict(
        cutoff_per_mm=cutoff,
        fwhm_um=compare(fwhm),
        mtf=compare(mtf),
        limitation="Uniform clear-pupil reference at constant cutoff. Different UV specimen. MTF is digitized from the same PSFs. No fabrication model or independent MTF experiment.",
    )


def star(data, refine):
    na = data["cutoff_per_mm"] * data["wavelength_nm"] * 0.5e-6
    s = clear(na, data["wavelength_nm"], refine)
    width = data["pixel_um"] / data["approx_magnification"]
    freq = data["cycles_per_mm"]
    if max(freq) >= data["target_limit_per_mm"]:
        raise ValueError("Star target limit exceeded")
    rows = []
    for r, raw, truth in zip(
        response.contrasts([s], [1.0], freq, width * 0.001),
        response.contrasts([s], [1.0], freq, 0.0),
        data["contrast"],
        strict=True,
    ):
        rows.append(
            dict(
                cycles_per_mm=r["cycles_per_mm"],
                observed=truth,
                predicted=r["square_ctf"],
                optical_square=raw["square_ctf"],
                optical_mtf=r["optical_mtf"],
                split="held_out",
            )
        )
    return dict(
        assumed_na=na,
        object_pixel_um=width,
        contrast=compare(rows),
        limitation="Ideal circular optics and a 1D integrating pixel. Local straight bars approximate star sectors. Target contrast, pixel fill, polar resampling, illumination and the liquid lens aberrations remain unknown.",
    )
