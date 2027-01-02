"""Multicore scheduling and numerical equivalence."""
from dataclasses import fields, is_dataclass

import numpy as np
import pytest

import jerlov as j
from jerlov import _backend, _parallel


@pytest.mark.parametrize("value", ["0", "-2", "1.5", "33", "", "all"])
def test_invalid_worker_count(monkeypatch, value):
    monkeypatch.setenv("JERLOV_WORKERS", value)
    with pytest.raises(ValueError, match="JERLOV_WORKERS"):
        _parallel._workers()


def test_python_path_stays_serial(monkeypatch):
    import threading
    monkeypatch.setattr(_backend, "native", None)
    monkeypatch.setattr(_parallel, "workers", 4)
    ids = _parallel.ordered(lambda _: threading.get_ident(), range(8))
    assert set(ids) == {threading.get_ident()}


def test_order_and_failure(monkeypatch):
    monkeypatch.setattr(_backend, "native", object())
    monkeypatch.setattr(_parallel, "workers", 2)
    assert list(_parallel.ordered(abs, range(-17, 0))) == list(range(17, 0, -1))
    with pytest.raises(ZeroDivisionError):
        list(_parallel.ordered(lambda n: 1/n, range(-3, 5)))


def _matches(a, b):
    for f in fields(a):
        x, y = getattr(a, f.name), getattr(b, f.name)
        if is_dataclass(x):
            _matches(x, y)
        elif isinstance(x, (np.ndarray, float, int, np.number)):
            np.testing.assert_array_equal(x, y, err_msg=f.name)


@pytest.fixture
def compare(monkeypatch):
    if _backend.native is None:
        pytest.skip("parallel kernels need the optional extension")

    def check(run):
        monkeypatch.setattr(_parallel, "workers", 1)
        reference = run()
        monkeypatch.setattr(_parallel, "workers", 2)
        _matches(reference, run())
    return check


def test_mie_partial_block(compare):
    # A narrow band of large particles reaches the threaded path cheaply.
    compare(lambda: j.mie_junge(440., slope=4., r_min_um=30., r_max_um=30.8,
                                refractive_index=1.05+.001j,
                                medium_refractive_index=1.34))


def test_spheroid_spawn(compare):
    compare(lambda: j.spheroid_junge(
        550., slope=4., r_min_um=.05, r_max_um=.06, aspect_ratio=2.,
        refractive_index=1.05+.001j, medium_refractive_index=1.34))


@pytest.mark.parametrize("layered", [False, True])
@pytest.mark.parametrize("raman", [False, True])
def test_seeded_batches(compare, layered, raman):
    phase = j.fournier_forand(refractive_index=1.10, junge_slope=3.8)
    options = dict(salinity_psu=35., cut_deg=1., refractive_index=1.34,
                   sun_zenith_deg=30., depth_m=float("inf"), bottom_albedo=None,
                   depths_m=[1., 3.], slab_m=.2, zenith_step_deg=10.,
                   azimuth_step_deg=45., photons=1200, batches=3,
                   seed=21, wind="flat", surface_facets=None)
    layers = [j.WaterLayer(z, .25, .4, .0019, phase, None, None)
              for z in [0., 2.]]
    direct = dict(pure_water_b=.0019, phase_function=phase,
                  station_salinity_psu=None, polarisation=None)
    if raman:
        options.update(excitation_nm=500., excitation_ratio=1.2,
                       raman_b=2.6e-4, raman_depolarisation=.17,
                       raman_units="quanta", raman_in_absorption=False)
        if layered:
            exc = [j.WaterLayer(z, .03, .45, .0035, phase, None, None)
                   for z in [0., 2.]]
            compare(lambda: j.monte_carlo_layered_raman_light_field(
                layers, exc, 600., **options))
        else:
            compare(lambda: j.monte_carlo_raman_light_field(
                .25, .4, 600., excitation_a=.03, excitation_b=.45,
                excitation_pure_water_b=.0035, **direct, **options))
    elif layered:
        compare(lambda: j.monte_carlo_layered_light_field(layers, 600., **options))
    else:
        compare(lambda: j.monte_carlo_light_field(.25, .4, 600., **direct, **options))
