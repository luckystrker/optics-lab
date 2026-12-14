"""External colorimetric check with original, caller-supplied CIE tables."""

import argparse
import json

import numpy as np

from opticslab import __version__, films, photometry, spectral
from opticslab.validation import compare

SOURCE = dict(
    citation="Kim et al., NASA/TM-20240007129, SCIFLI HORIS Windowpane Optical Analysis (2024), Figures 17–22",
    url="https://ntrs.nasa.gov/api/citations/20240007129/downloads/NASA-TM-20240007129FINAL.pdf",
    sha256="5b5a4137570142bf7e29aaa74e6e6704d44a6cfb905d4e2a3a0ed73803edd200",
    rights="Selected numerical facts. No figures or report text included.",
    # Serial suffix, luminous transmittance as a fraction, x, y.
    observations=[
        [9010, 0.934, 0.3129, 0.3293],
        [9011, 0.933, 0.3129, 0.3293],
        [9012, 0.933, 0.3130, 0.3292],
        [9013, 0.934, 0.3130, 0.3294],
        [9014, 0.934, 0.3130, 0.3294],
        [9015, 0.934, 0.3129, 0.3292],
    ],
)


def predict(observer, illuminant, step):
    wave = np.arange(380.0, 801.0, step)
    cmf = spectral.cie1931(observer, wave)
    source = np.array(spectral.d65(illuminant, wave))
    indices = [films.silica(w) for w in wave]
    primary, _, _ = photometry.plate(indices, 0)
    trans, reflected = photometry.incoherent_plate(indices, 0)
    assert np.allclose(trans + reflected, 1.0, rtol=0, atol=1e-14)
    assert np.all(trans > primary)
    white = photometry.xyz(wave, cmf, source)
    image = photometry.xyz(wave, cmf, source * trans)
    direct = photometry.xyz(wave, cmf, source * primary)
    return dict(
        pitch_nm=step,
        unfiltered_xy=(white[:2] / white.sum()).tolist(),
        single_pass=float(direct[1] / white[1]),
        luminous_transmittance=float(image[1] / white[1]),
        x=float(image[0] / image.sum()),
        y=float(image[1] / image.sum()),
    )


def main(observer, illuminant):
    base = predict(observer, illuminant, 5)
    fine = predict(observer, illuminant, 1)
    residuals = {}
    for i, observable in enumerate(["luminous_transmittance", "x", "y"], 1):
        assert abs(base[observable] - fine[observable]) < 2e-5
        residuals[observable] = compare(
            [
                dict(
                    serial=row[0],
                    observed=row[i],
                    predicted=base[observable],
                    split="held_out",
                )
                for row in SOURCE["observations"]
            ]
        )
    print(
        json.dumps(
            dict(
                version=__version__,
                numpy=np.__version__,
                source=SOURCE,
                cie1931_sha256=spectral.CIE_SHA256,
                d65_sha256=spectral.D65_SHA256,
                protocol=base,
                refined=fine,
                **residuals,
                limitation="Normal incidence. Generic silica dispersion at 20 C. No absorption or wedge. Six specimens share one setup. Derived reflectance and index are excluded. Results are rounded in the source.",
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observer", help="CIE_xyz_1931_2deg.csv")
    parser.add_argument("illuminant", help="CIE_std_illum_D65.csv")
    args = parser.parse_args()
    main(args.observer, args.illuminant)
