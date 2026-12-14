import numpy as np
import pytest
from pydantic import ValidationError

from opticslab.jobs import simulate
from opticslab.medium import exposure, extinction


def test_extinction_units_and_thin_limit():
    np.testing.assert_allclose(extinction(2, [0, 500]), [0, 1 - np.exp(-1)])
    assert extinction(1e-18, 1000) == 1e-18
    assert extinction(1000, 1000) == 1
    for bad in [-1, np.nan, np.inf]:
        with pytest.raises(ValueError):
            extinction(1, bad)
        with pytest.raises(ValueError):
            extinction(bad, 1)


def test_partial_window_nonuniform_triangle():
    result = exposure([1, 2, 5], [1, 0, 1], 8)
    assert result["equivalent_blackout_s"] == 2
    assert result["peak_removal"] == 1
    assert result["mean_sampled_removal"] == 0.5
    assert result["min_exposure_removal"] == 0.25
    assert result["max_exposure_removal"] == 0.75


@pytest.mark.parametrize("t", [0.0, 0.75, 1.0])
def test_constant_full_exposure(t):
    r = exposure([0, 0.1, 1], [t] * 3, 1)
    assert r["min_exposure_removal"] == r["max_exposure_removal"] == 1 - t


@pytest.mark.parametrize(
    "times,values",
    [
        ([0, 0], [1, 1]),
        ([0, 2], [0, 1]),
        ([0, 1], [0]),
        ([0, 1], [0, 1.1]),
        ([-1, 0], [0, 0]),
    ],
)
def test_bad_request(times, values):
    with pytest.raises(ValidationError):
        simulate(
            dict(operation="exposure", time_s=times, transmission=values, exposure_s=1)
        )
