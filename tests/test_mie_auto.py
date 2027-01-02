"""Automatic Mie device selection without requiring a physical GPU."""
import numpy as np
import pytest

from jerlov import _backend, mie


def test_boundary(monkeypatch):
    monkeypatch.setattr(_backend, "mie_device", "auto")
    monkeypatch.setattr(_backend, "native", object())
    marker = object()
    monkeypatch.setattr(_backend.importlib, "import_module", lambda name: marker)
    assert _backend.angular_device(319, 5000) is None
    assert _backend.angular_device(320, 375) is marker
    assert _backend.angular_device(320, 374) is None
    assert _backend.angular_device(1500, 199) is None
    assert _backend.angular_device(600, 200) is marker
    assert _backend.angular_device(599, 200) is None
    assert _backend.angular_device(999, 4575) is marker
    assert _backend.angular_device(1000, 2000) is marker
    monkeypatch.setattr(_backend, "native", None)
    assert _backend.angular_device(1000, 2000) is None


def test_missing_extension(monkeypatch):
    def missing(name):
        raise ModuleNotFoundError(name)
    monkeypatch.setattr(_backend, "mie_device", "auto")
    monkeypatch.setattr(_backend, "native", object())
    monkeypatch.setattr(_backend.importlib, "import_module", missing)
    assert _backend.angular_device(1500, 5000) is None


@pytest.mark.skipif(_backend.native is None, reason="requires C++")
def test_retry_discards_partial_sums(monkeypatch):
    def run():
        return mie.mie_junge(550., r_min_um=.05, r_max_um=.1, slope=4.,
                             medium_refractive_index=1.34, refractive_index=1.05+.0005j)
    original = mie._accumulate16

    def fail(r, dn, k, m, mu, sums, device):
        if device is not None:
            sums["f11"][:] = 123
            sums["sca"] = 123
            raise RuntimeError("device lost")
        original(r, dn, k, m, mu, sums, device)

    monkeypatch.setattr(_backend, "mie_device", "auto")
    baseline = run()
    monkeypatch.setattr(_backend, "angular_device", lambda x, n: object())
    monkeypatch.setattr(mie, "_accumulate16", fail)
    with pytest.warns(RuntimeWarning, match="device lost"):
        result = run()
    assert result.inputs["angular_backend"] == "cpu-fp64"
    assert result.scattering_cross_section_um2 == baseline.scattering_cross_section_um2
    np.testing.assert_array_equal(result.phase_values, baseline.phase_values)
    monkeypatch.setattr(_backend, "mie_device", "metal")
    with pytest.raises(RuntimeError, match="device lost"):
        run()
