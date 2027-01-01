"""Opt-in hardware checks for the mixed precision path."""
import numpy as np
import pytest

import jerlov
from jerlov import _backend

pytestmark = pytest.mark.skipif(_backend.metal is None, reason="requires Metal mode")


def test_angular_product():
    rng = np.random.default_rng(123)
    p, t = rng.normal(size=(2, 39, 641))
    a = rng.normal(size=(17, 33))
    table = _backend.metal.Angular(p, t)
    expected = a @ np.hstack((p, t))[:33]
    np.testing.assert_allclose(table.product(a), expected, rtol=1e-5, atol=3e-5)
    with pytest.raises(ValueError):
        table.product(np.ones((2, 40)))
    with pytest.raises(ValueError):
        _backend.metal.Angular(p, t[:-1])


def test_metal_distribution(monkeypatch):
    def run():
        return jerlov.mie_junge(550., r_min_um=.05, r_max_um=8., slope=4.,
                                medium_refractive_index=1.34, refractive_index=1.05+.0005j)
    gpu = run()
    assert gpu.inputs["angular_backend"] == "metal-fp32"
    monkeypatch.setattr(_backend, "metal", None)
    cpu = run()
    for field in ("extinction_cross_section_um2", "scattering_cross_section_um2",
                  "absorption_cross_section_um2", "single_scattering_albedo", "asymmetry_factor"):
        assert getattr(cpu, field) == getattr(gpu, field)
    np.testing.assert_allclose(gpu.phase_values, cpu.phase_values, rtol=2e-6)
    assert abs(cpu.backscatter_ratio - gpu.backscatter_ratio) < 1e-8
    for field in ("f12", "f22", "f33", "f34", "f44"):
        np.testing.assert_allclose(getattr(gpu.matrix, field), getattr(cpu.matrix, field),
                                   atol=2e-6, rtol=0.)
