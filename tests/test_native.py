"""Compare optional native kernels with the independent Python path."""
import os
import subprocess
import sys

import numpy as np
import pytest

import jerlov as j
from jerlov import _backend, _mie, _tmatrix, monte_carlo


def test_force_python():
    env = dict(os.environ, JERLOV_BACKEND="python")
    subprocess.run([sys.executable, "-c",
                    "from jerlov import _backend; assert _backend.native is None"],
                   env=env, check=True)


def test_missing_or_invalid_backend(monkeypatch):
    import runpy
    import importlib

    def unavailable(name):
        raise ModuleNotFoundError(name, name=name)

    monkeypatch.setattr(importlib, "import_module", unavailable)
    monkeypatch.setenv("JERLOV_BACKEND", "auto")
    assert runpy.run_path(_backend.__file__)["active"] == "python"
    monkeypatch.setenv("JERLOV_BACKEND", "cpp")
    with pytest.raises(ImportError, match="jerlov-native"):
        runpy.run_path(_backend.__file__)
    monkeypatch.setenv("JERLOV_BACKEND", "invalid")
    with pytest.raises(ValueError, match="JERLOV_BACKEND"):
        runpy.run_path(_backend.__file__)


@pytest.fixture
def native():
    if _backend.native is None:
        pytest.skip("optional native kernels are not enabled")
    return _backend.native


@pytest.mark.parametrize("x", [.001, .499999, .5, 8., 8.001, 1000., 4200., 20000.])
def test_coefficient_recurrence(native, monkeypatch, x):
    for m in [1.05+0j, 1.2-.01j, 1.5-1j, .75+0j]:
        fast = _mie.coefficients(x, m)
        with monkeypatch.context() as ctx:
            ctx.setattr(_backend, "native", None)
            ref = _mie.coefficients(x, m)
        np.testing.assert_allclose(fast, ref, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("kind", ["junge", "lognormal"])
def test_distribution(native, monkeypatch, kind):
    def calc():
        common = dict(refractive_index=1.05+.001j, medium_refractive_index=1.34)
        if kind == "junge":
            return j.mie_junge(550., slope=4., r_min_um=.05, r_max_um=2., **common)
        return j.mie_lognormal(550., r_mode_um=.3, sigma=.2, **common)
    fast = calc()
    monkeypatch.setattr(_backend, "native", None)
    ref = calc()
    assert fast.inputs == ref.inputs
    for attr in ("phase_values", "asymmetry_factor", "backscatter_ratio",
                 "single_scattering_albedo", "extinction_cross_section_um2",
                 "absorption_cross_section_um2", "scattering_cross_section_um2"):
        np.testing.assert_allclose(getattr(fast, attr), getattr(ref, attr),
                                   rtol=1e-10, atol=1e-12)
    for attr in ("f12", "f22", "f33", "f34", "f44"):
        np.testing.assert_allclose(getattr(fast.matrix, attr), getattr(ref.matrix, attr),
                                   rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("length", [3, 24, 60])
def test_cg_broadcast(native, monkeypatch, length):
    rng = np.random.default_rng(19)
    args = (rng.integers(0, 25, (45, 1)), rng.integers(-15, 16, (45, 1)),
            rng.integers(0, 25, 22), rng.integers(-10, 11, 22), length)
    fast = _tmatrix.cg_vec(*args)
    monkeypatch.setattr(_backend, "native", None)
    np.testing.assert_allclose(fast, _tmatrix.cg_vec(*args), rtol=1e-12, atol=1e-14)


def test_lookup(native):
    grid = np.r_[0., 0., np.geomspace(1e-8, 1., 3000), 1.]
    values = np.sin(np.arange(grid.size))
    q = np.r_[grid, np.linspace(-.1, 1.1, 9001), np.nan, np.inf, -np.inf]
    np.testing.assert_allclose(monte_carlo._lookup(q, grid, values),
                               np.interp(q, grid, values), rtol=1e-14, atol=1e-14)


def test_seeded_photons(native, monkeypatch):
    def calc():
        return j.monte_carlo_light_field(
            .1, .3, 500., pure_water_b=.003, salinity_psu=35.,
            phase_function=j.petzold_scattering("NUC 2240"),
            station_salinity_psu=35., cut_deg=1., refractive_index=1.34,
            sun_zenith_deg=30., depth_m=5., bottom_albedo=.2, depths_m=[1., 3.],
            slab_m=1., zenith_step_deg=10., azimuth_step_deg=45.,
            photons=4000, batches=2, seed=71, wind="flat", polarisation=None)
    fast = calc()
    monkeypatch.setattr(_backend, "native", None)
    ref = calc()
    for attr in ("ed", "eu", "lu", "radiance", "batch_ed", "batch_eu"):
        np.testing.assert_allclose(getattr(fast, attr), getattr(ref, attr),
                                   rtol=1e-10, atol=1e-12)
