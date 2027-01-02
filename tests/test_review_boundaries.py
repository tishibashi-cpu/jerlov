"""Regression cases for response support and value-based result keys."""
import warnings

import numpy as np
import pytest

import jerlov as j
from jerlov.backscattering import Backscattering


@pytest.mark.parametrize("grid, expected", [
    ([401, 402], 1.), ([403, 404], 0.), ([405, 406], 0.),
    ([400.25, 401.75], 1.5), ([400, 403], 3.),
])
def test_overlap(grid, expected):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", j.CoverageWarning)
        result = j.integrate_response([1]*4, [400, 401, 402, 403], [1, 1], grid)
    np.testing.assert_allclose(result, [expected])


def test_partial_coverage():
    with pytest.warns(j.CoverageWarning, match=r"50\.0%"):
        j.integrate_response([1, 1], [400, 401], [1, 1], [400, 402])


def test_interpolated_endpoints():
    grid = [400.25, 401.75]
    result = j.integrate_response([0, 2], [400, 402], [[1, 3], [1, 3]], grid)
    np.testing.assert_allclose(result, [1.5, 4.5])
    assert np.isnan(j.integrate_response([np.nan, 1, 2], [400, 401, 402],
                                         [1, 1], [401, 402])).all()


@pytest.mark.parametrize("grid, response", [
    (401, [1, 1]), ([[400], [401]], [1, 1]),
    ([400, 401], np.empty((2, 0))), ([400, 401], np.ones((2, 1, 1))),
])
def test_invalid_response(grid, response):
    with pytest.raises(ValueError, match="response"):
        j.integrate_response([1, 1], [400, 401], response, grid)


@pytest.mark.parametrize("left, right", [
    (np.array([0.]), np.array([-0.])),
    (np.array([np.nan]), np.array([-np.nan])),
    (np.array(1.), 1.),
])
def test_equal_keys(left, right):
    a, b = [Backscattering(x, 0., 0., 120., 1., 2.) for x in (left, right)]
    assert a == b
    assert len({a, b}) == 1


def test_key_stability():
    a = j.bb_from_vsf([.001], 120, 500, salinity_psu=35)
    lookup = {a: 42}
    for x in (a.bb, a.particulate, a.water):
        with pytest.raises(ValueError):
            x[0] = 0.
        with pytest.raises(ValueError):
            x.setflags(write=True)
    assert lookup[a] == 42
