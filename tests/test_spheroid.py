"""Spheroids in the package: spheroid_junge, spheroid_lognormal and
SpheroidScattering, DECISIONS.md sections 188 and 189. Check 6 (the
inputs) and small live runs here; checks 1 to 5 are recomputed from the
stored runs and found in section 189."""

from __future__ import annotations

import pytest

import jerlov
from jerlov import MissingQuantityError

#: Small: equal-volume radii to 0.4 um at 550 nm (x_v about 6).
KW = dict(slope=4.0, r_min_um=0.05, r_max_um=0.4, aspect_ratio=2.0,
          refractive_index=1.05 + 0.001j, medium_refractive_index=1.34)


@pytest.fixture(scope="module")
def small():
    return jerlov.spheroid_junge(550.0, **KW)


def test_the_result_is_a_scattering_result(small):
    assert isinstance(small, jerlov.SpheroidScattering)
    assert isinstance(small, jerlov.MieScattering)
    assert small.cumulative(180.0) == pytest.approx(1.0, abs=1e-12)
    assert small.mean_cosine() == pytest.approx(small.asymmetry_factor,
                                                abs=1e-3)
    assert 0 < small.backscatter_ratio < 0.5
    assert small.single_scattering_albedo < 1
    # a spheroid's F22 is not F11, nor F44 F33 (by some 1e-4 for these
    # small, weakly refracting particles)
    assert max(abs(small.matrix.f22 - 1)) > 5e-4
    assert max(abs(small.matrix.f44 - small.matrix.f33)) > 2e-4
    assert small.inputs["aspect_ratio"] == 2.0


def test_the_monte_carlo_functions_take_it(small):
    import math
    run = dict(salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
               sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
               depths_m=[1.0], slab_m=0.2, zenith_step_deg=10.0,
               azimuth_step_deg=45.0, photons=200, batches=2, seed=3,
               wind="flat", surface_facets=None)
    r = jerlov.monte_carlo_light_field(
        0.1, 0.5, 550.0, pure_water_b=0.002, phase_function=small,
        station_salinity_psu=None, polarisation=small.matrix, **run)
    assert r.inputs["phase_function"].startswith("spheroids a/b 2, Junge")


@pytest.mark.parametrize("change,error", [
    (dict(slope=None), MissingQuantityError),
    (dict(r_min_um=None), MissingQuantityError),
    (dict(r_max_um=None), MissingQuantityError),
    (dict(aspect_ratio=None), MissingQuantityError),
    (dict(refractive_index=None), MissingQuantityError),
    (dict(medium_refractive_index=None), MissingQuantityError),
    (dict(slope=0.0), ValueError),
    (dict(r_min_um=0.5), ValueError),
    (dict(aspect_ratio=0.4), ValueError),
    (dict(aspect_ratio=3.5), ValueError),
    (dict(aspect_ratio=float("nan")), ValueError),
    (dict(aspect_ratio="2"), ValueError),
    (dict(refractive_index=1.005), ValueError),
    (dict(refractive_index=1.6), ValueError),
    (dict(refractive_index=1.05 + 0.02j), ValueError),
    (dict(refractive_index=1.05 - 0.001j), ValueError),
    (dict(medium_refractive_index=0.9), ValueError),
])
def test_check_6_junge_refuses(change, error):
    with pytest.raises(error):
        jerlov.spheroid_junge(550.0, **dict(KW, **change))


def test_check_6_beyond_the_size_range_names_the_radius():
    with pytest.raises(ValueError, match=r"radius of 1\.96\d* um"):
        jerlov.spheroid_junge(550.0, **dict(KW, r_max_um=2.5))
    with pytest.raises(ValueError, match="checked to 30"):
        jerlov.spheroid_lognormal(
            550.0, r_mode_um=0.5, sigma=0.3, aspect_ratio=2.0,
            refractive_index=1.05, medium_refractive_index=1.34)


@pytest.mark.parametrize("change,error", [
    (dict(r_mode_um=None), MissingQuantityError),
    (dict(sigma=None), MissingQuantityError),
    (dict(aspect_ratio=None), MissingQuantityError),
    (dict(sigma=0.0), ValueError),
])
def test_check_6_lognormal_refuses(change, error):
    kw = dict(r_mode_um=0.1, sigma=0.2, aspect_ratio=2.0,
              refractive_index=1.05, medium_refractive_index=1.34)
    with pytest.raises(error):
        jerlov.spheroid_lognormal(550.0, **dict(kw, **change))
