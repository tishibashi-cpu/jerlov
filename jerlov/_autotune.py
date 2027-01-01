"""Lazy, local calibration of the spherical Mie angular backend."""
import hashlib
import json
import math
import os
from pathlib import Path
import platform
from statistics import median
import sys
import tempfile
from threading import Lock
from time import perf_counter
import warnings

import numpy as np

from . import _parallel

# Grid and count tuples are part of the cache key. Keep the original
# quick and full settings to reuse Phase 13 and Phase 12 profiles.
_PRESETS = {
    "sprint": ((200, 500), (128, 256)),
    "quick": ((200, 300, 550, 1100), (256, 512)),
    "full": ((200, 300, 450, 700, 1100, 1600), (256, 1024)),
}
_MODE = os.getenv("JERLOV_TUNE_MODE", "sprint").lower()
if _MODE not in _PRESETS:
    raise ValueError("JERLOV_TUNE_MODE must be sprint, quick or full")
_GRID, _COUNTS = _PRESETS[_MODE]
_lock = Lock()
_profile = None


def _path(device):
    keys = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS")
    identity = (1, platform.system(), platform.release(), platform.machine(),
                platform.processor(), os.cpu_count(), device.device(),
                sys.version, np.__version__, _parallel.workers,
                [os.getenv(k) for k in keys], _GRID, _COUNTS)
    name = hashlib.sha256(json.dumps(identity).encode()).hexdigest()
    base = os.getenv("JERLOV_TUNE_DIR")
    root = Path(base) if base else Path.home() / "Library/Caches/jerlov"
    return root / (name + ".json")


def _decisive(times):
    # Exclude warmup. Both orderings must agree outside the guard band.
    a, b = (times[0][i] / times[1][i] for i in (1, 2))
    return min(a, b) >= 1.25 or max(a, b) <= .95


def _measure(device):
    from .mie import _accumulate16, _ANGLES_DEG

    mu = np.cos(np.radians(_ANGLES_DEG))
    ratios = []
    for count in _COUNTS:
        weights = np.full(count, 1 / count)
        for x in _GRID:
            r = np.linspace(max(1., x - count / 4), x, count)
            times = [[], []]
            for i in range(4):
                results = {}
                for j in ((1, 0) if i % 2 else (0, 1)):
                    sums = dict(number=0., ext=0., sca=0., g=0.,
                                f11=np.zeros(mu.size), f12=np.zeros(mu.size),
                                f33=np.zeros(mu.size), f34=np.zeros(mu.size))
                    start = perf_counter()
                    _accumulate16(r, weights, 1., 1.05-.0005j, mu, sums,
                                  device if j else None)
                    times[j].append(perf_counter() - start)
                    results[j] = sums
                for key, ref in results[0].items():
                    if not np.allclose(results[1][key], ref, rtol=0,
                                       atol=1e-5 * np.abs(results[0]["f11"])
                                       if key.startswith("f") else 0):
                        raise ArithmeticError("Metal calibration mismatch")
                if i == 2 and (_MODE == "sprint" or
                               (_MODE == "quick" and _decisive(times))):
                    break
            ratios.append(median(times[0][1:]) / median(times[1][1:]))
    return ratios


def _load(path):
    try:
        values = json.loads(path.read_text())
        if (isinstance(values, list)
                and len(values) == len(_GRID) * len(_COUNTS)
                and all(type(v) in (int, float) and 0 < v < 1e6
                        and math.isfinite(v) for v in values)):
            return values
    except (ValueError, OSError, RecursionError):
        pass
    return None


def _save(path, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
    try:
        tmp.write_text(json.dumps(values, allow_nan=False))
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def _prefer(values, x, nodes):
    # Require a 10% advantage, including at all larger probes.
    offset = len(_GRID) if nodes >= 512 else 0
    row = values[offset:offset + len(_GRID)]
    if _MODE == "sprint":
        # Interpolate the measured speed ratio only inside the coarse grid.
        # Never extrapolate a GPU win past a losing upper probe.
        lo, hi = _GRID
        if x < lo or row[1] < 1.1:
            return False
        if x >= hi or row[0] >= 1.1:
            return True
        fraction = (x - lo) / (hi - lo)
        return row[0] + fraction * (row[1] - row[0]) >= 1.1
    return any(x >= size and min(row[i:]) >= 1.1
               for i, size in enumerate(_GRID))


def use_metal(device, x, nodes):
    global _profile
    with _lock:
        if _profile is None:
            try:
                path = _path(device)
                values = _load(path)
                if values is None:
                    values = _measure(device)
                    try:
                        _save(path, values)
                    except OSError:
                        warnings.warn("Mie tuning is memory-only",
                                      RuntimeWarning)
                _profile = values
            except (RuntimeError, ArithmeticError, OSError,
                    MemoryError) as exc:
                _profile = []
                warnings.warn(f"Mie calibration failed, using CPU: {exc}",
                              RuntimeWarning)
        return bool(_profile) and _prefer(_profile, x, nodes)
