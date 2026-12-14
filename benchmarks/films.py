"""Cross-check coherent stacks with the optional, independently installed tmm."""

import json
from importlib.metadata import version

import numpy as np
from tmm import absorp_in_each_layer, coh_tmm

from opticslab.films import Layer, stack


def compare():
    rng = np.random.default_rng(5150)
    errors = dict(R=0.0, T=0.0, r=0.0, t=0.0)
    layer_error = 0.0
    count = 0
    for i in range(160):
        n1, n2 = rng.uniform(1, 1.8, 2)
        angle = rng.uniform(0, 77)
        wavelength = rng.uniform(410, 800)
        layers = [
            Layer(
                complex(rng.uniform(1, 2.4), rng.uniform(0, 0.15) if i % 2 else 0),
                float(rng.uniform(5, 350)),
            )
            for _ in range(i % 7)
        ]
        ours = stack(layers, wavelength, angle, n_in=n1, n_out=n2)
        for pol, result in zip("sp", ours, strict=True):
            reference = coh_tmm(
                pol,
                [n1, *[layer.index for layer in layers], n2],
                [np.inf, *[layer.thickness_nm for layer in layers], np.inf],
                np.deg2rad(angle),
                wavelength,
            )
            if layers:
                losses = absorp_in_each_layer(reference)[1:-1]
                layer_error = max(
                    layer_error, float(np.max(abs(losses - result.absorption_by_layer)))
                )
            # Convert E amplitude to flux-normalized transmission.
            t = reference["t"]
            reference["t"] = t / abs(t) * np.sqrt(max(0.0, reference["T"])) if t else 0j
            for key, err in errors.items():
                if key == "t" and reference["T"] < 1e-14:
                    # No propagating exit beam. Its phase is undefined.
                    continue
                errors[key] = max(
                    err, float(abs(getattr(result, key) - reference[key]))
                )
            count += 1
    errors["absorption_by_layer"] = layer_error
    return {
        "reference": f"tmm {version('tmm')}",
        "cases": count,
        "max_absolute_errors": errors,
    }


if __name__ == "__main__":
    report = compare()
    print(json.dumps(report, indent=2, allow_nan=False))
    if max(report["max_absolute_errors"].values()) > 1e-10:
        raise SystemExit(1)
