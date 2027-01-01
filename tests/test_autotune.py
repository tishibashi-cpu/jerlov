"""Simulated devices and local calibration storage, no GPU required."""
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import pytest

from jerlov import _autotune as tune
from jerlov import _backend


@pytest.fixture
def device(monkeypatch, tmp_path):
    monkeypatch.setenv("JERLOV_TUNE_DIR", str(tmp_path))
    monkeypatch.setattr(tune, "_profile", None)
    return SimpleNamespace(device=lambda: "test GPU")


def test_fast_and_slow_hardware():
    assert not tune._prefer([.4] * (2 * len(tune._GRID)), 3000, 2000)
    assert tune._prefer([2.] * (2 * len(tune._GRID)), 200, 200)
    ratios = [1.2] * (2 * len(tune._GRID))
    ratios[0] = .9
    assert not tune._prefer(ratios, tune._GRID[0], 511)
    if tune._MODE != "sprint":
        assert not tune._prefer(ratios, tune._GRID[1] - 1, 511)
    assert tune._prefer(ratios, tune._GRID[1], 511)
    assert tune._prefer(ratios, 200, 512)


def test_single_calibration_and_reload(device, monkeypatch):
    calls = []

    def measure(gpu):
        calls.append(gpu)
        return [1.5] * (2 * len(tune._GRID))

    monkeypatch.setattr(tune, "_measure", measure)
    with ThreadPoolExecutor(4) as pool:
        assert all(pool.map(lambda n: tune.use_metal(device, 500, n), range(500, 520)))
    tune._profile = None
    assert tune.use_metal(device, 500, 600)
    assert calls == [device]
    path = tune._path(device)
    path.write_text("[NaN]")
    tune._profile = None
    assert tune.use_metal(device, 500, 600)
    assert calls == [device, device]
    monkeypatch.setattr(tune._parallel, "workers", tune._parallel.workers + 1)
    assert tune._path(device) != path


def test_unavailable(device, monkeypatch):
    def fail(gpu):
        raise RuntimeError("unavailable")
    monkeypatch.setattr(tune, "_measure", fail)
    with pytest.warns(RuntimeWarning, match="using CPU"):
        assert not tune.use_metal(device, 500, 900)
    assert not tune.use_metal(device, 500, 900)
    assert not tune._path(device).exists()


def test_nonwritable_cache(device, monkeypatch):
    def fail(*args):
        raise PermissionError
    monkeypatch.setattr(tune, "_measure", lambda gpu: [2.] * (2 * len(tune._GRID)))
    monkeypatch.setattr(tune, "_save", fail)
    with pytest.warns(RuntimeWarning, match="memory-only"):
        assert tune.use_metal(device, 500, 900)


def test_adaptive_guardrails(device, monkeypatch):
    monkeypatch.setattr(_backend, "native", object())
    monkeypatch.setattr(_backend, "mie_device", "adaptive")
    monkeypatch.setattr(_backend.importlib, "import_module", lambda name: device)
    monkeypatch.setattr(tune, "_measure", lambda gpu: [1.8] * (2 * len(tune._GRID)))
    assert _backend.angular_device(1800, 199) is None
    assert _backend.angular_device(199, 2000) is None
    assert tune._profile is None
    assert _backend.angular_device(200, 200) is device


@pytest.mark.parametrize("cpu,gpu,expected", [
    ([2., 1.3], [1., 1.], True),
    ([.9, .8], [1., 1.], True),
    ([1.15, 1.2], [1., 1.], False),
    ([.9, 2.], [1., 1.], False),
])
def test_early_exit_ignores_warmup(cpu, gpu, expected):
    assert tune._decisive([[100., *cpu], [.001, *gpu]]) is expected


@pytest.mark.parametrize("mode,ratio,pairs", [
    ("sprint", 1.1, 3), ("sprint", 2., 3),
    ("quick", 2., 3), ("quick", 1.1, 4), ("full", 2., 4),
])
def test_measure_repeats(monkeypatch, device, mode, ratio, pairs):
    from jerlov import mie

    calls = []
    elapsed = [0.]

    def run(r, weights, k, m, mu, sums, backend):
        calls.append(backend)
        elapsed[0] += 1. if backend is device else ratio

    monkeypatch.setattr(tune, "_MODE", mode)
    monkeypatch.setattr(tune, "_COUNTS", (256,))
    monkeypatch.setattr(tune, "_GRID", (300,))
    monkeypatch.setattr(tune, "perf_counter", lambda: elapsed[0])
    monkeypatch.setattr(mie, "_accumulate16", run)
    assert tune._measure(device) == pytest.approx([ratio])
    assert calls.count(device) == calls.count(None) == pairs


def test_reject_numerical_mismatch(monkeypatch, device):
    from jerlov import mie

    def run(r, weights, k, m, mu, sums, backend):
        sums["ext"] = float(backend is device)

    monkeypatch.setattr(mie, "_accumulate16", run)
    with pytest.raises(ArithmeticError, match="mismatch"):
        tune._measure(device)


def test_grid_invalidates_cache(device, monkeypatch):
    first = tune._path(device)
    monkeypatch.setattr(tune, "_GRID", (300,))
    assert tune._path(device) != first


def test_default_and_presets(monkeypatch):
    import runpy

    monkeypatch.delenv("JERLOV_TUNE_MODE", raising=False)
    settings = runpy.run_path(tune.__file__, run_name="jerlov._tune_test")
    assert settings["_MODE"] == "sprint"
    assert settings["_GRID"] == (200, 500)
    assert settings["_COUNTS"] == (128, 256)
    monkeypatch.setenv("JERLOV_TUNE_MODE", "invalid")
    with pytest.raises(ValueError, match="JERLOV_TUNE_MODE"):
        runpy.run_path(tune.__file__, run_name="jerlov._tune_test")


def test_profile_separation_and_legacy_keys(device, monkeypatch):
    expected = {
        "quick": ((200, 300, 550, 1100), (256, 512)),
        "full": ((200, 300, 450, 700, 1100, 1600), (256, 1024)),
    }
    paths = set()
    for mode, (grid, counts) in tune._PRESETS.items():
        if mode in expected:
            assert (grid, counts) == expected[mode]
        monkeypatch.setattr(tune, "_GRID", grid)
        monkeypatch.setattr(tune, "_COUNTS", counts)
        paths.add(tune._path(device))
    assert len(paths) == 3


@pytest.mark.parametrize("x, nodes, expected", [
    (199, 240, False), (200, 240, False), (349, 240, False),
    (351, 240, True), (500, 240, True), (1200, 240, True),
    (430, 511, True), (430, 512, False), (900, 512, False),
])
def test_sprint_interpolation(monkeypatch, x, nodes, expected):
    monkeypatch.setattr(tune, "_MODE", "sprint")
    monkeypatch.setattr(tune, "_GRID", (200, 500))
    # First row crosses 1.10 at 350. The upper probe loses in row two.
    assert tune._prefer([.9, 1.3, 1.5, .8], x, nodes) is expected


def test_phase14_small_distribution(monkeypatch):
    monkeypatch.setattr(tune, "_MODE", "sprint")
    monkeypatch.setattr(tune, "_GRID", (200, 500))
    values = [1.089, 1.881, 1.347, 1.973]
    assert not tune._prefer(values, 200, 240)
    assert tune._prefer(values, 430, 240)
    assert tune._prefer([1.1] * 4, 200, 240)
