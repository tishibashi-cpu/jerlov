"""Ordered scattering spectra with a caller-owned result cache."""
from __future__ import annotations

from collections import OrderedDict
from copy import deepcopy
from threading import RLock

import numpy as np

from . import _backend, _data, _mie, _parallel, mie, spheroid


def _bands(value, size):
    if np.isscalar(value):
        return (value,) * size
    seq = tuple(value)
    if len(seq) != size:
        raise ValueError("provide one index per wavelength")
    return seq


def _copy(result):
    copy = deepcopy(result)
    for obj in (copy, copy.matrix):
        for value in vars(obj).values():
            if isinstance(value, np.ndarray):
                value.setflags(write=False)
    return copy


class ScatteringSweep:
    """Compute spectra with a private LRU cache of up to max_entries bands.

    Pass zero to disable retention. Pass parallel_bands=True to
    let small native Junge sphere problems
    parallelize across wavelengths. Larger problems use the scalar solver's
    internal parallelism. Set JERLOV_WORKERS before importing jerlov.
    """

    def __init__(self, max_entries=32, *, parallel_bands=False):
        if type(parallel_bands) is not bool:
            raise ValueError("parallel_bands must be boolean")
        self._parallel = parallel_bands
        if type(max_entries) is not int or max_entries < 0:
            raise ValueError("max_entries must be a non-negative integer")
        self._limit = max_entries
        self._cache: OrderedDict = OrderedDict()
        self._lock = RLock()
        self.clear()

    def clear(self):
        """Discard cached bands and reset counters."""
        with self._lock:
            self._cache.clear()
            self._hits = self._misses = 0

    def cache_info(self):
        """Return the entry count, limit and lookup counters."""
        with self._lock:
            return dict(size=len(self._cache), max_entries=self._limit,
                        hits=self._hits, misses=self._misses)

    def run(self, wavelengths_nm, *, model: str = "mie_junge", **kwargs):
        """Collect iter_results in a tuple in the original order."""
        return tuple(self.iter_results(wavelengths_nm, model=model, **kwargs))

    def iter_results(self, wavelengths_nm, *, refractive_index,
                     medium_refractive_index, model: str = "mie_junge",
                     **kwargs):
        """Yield one result per wavelength, including repeated bands.

        Choose mie_junge, mie_lognormal, spheroid_junge or spheroid_lognormal.
        Both refractive indices may be scalars or per-band sequences. Supply
        the remaining scalar solver parameters by keyword, shared by all
        bands. Aspect ratios and weights may also be sequences.
        """
        models = dict(mie_junge=mie.mie_junge,
                      mie_lognormal=mie.mie_lognormal,
                      spheroid_junge=spheroid.spheroid_junge,
                      spheroid_lognormal=spheroid.spheroid_lognormal)
        if model not in models:
            raise ValueError("unknown scattering model")
        waves = tuple(wavelengths_nm)
        if not waves:
            raise ValueError("empty wavelengths_nm")
        size = len(waves)
        bands = [mie._common(*args) for args in zip(
            waves, _bands(refractive_index, size),
            _bands(medium_refractive_index, size))]
        params: dict = {}
        for name, value in kwargs.items():
            if name in ("aspect_ratio", "aspect_weights") and (
                    value is not None and not np.isscalar(value)):
                params[name] = tuple(_data.finite_number(v, name)
                                     for v in value)
            elif value is not None:
                params[name] = _data.finite_number(value, name)
            else:
                params[name] = None
        prefix = (_backend.active, model, tuple(sorted(params.items())))
        width = 1
        radius = params.get("r_max_um")
        if (self._parallel and model == "mie_junge" and radius
                and _backend.native is not None):
            x = max(2*np.pi*n*1000*radius/w for w, _, n in bands)
            if 0 < x < 400 and _mie.n_terms(x) < 450:
                width = min(4, _parallel.workers)

        def solve(band):
            wl, m, n = band
            return models[model](wl, refractive_index=m,
                                 medium_refractive_index=n, **params)

        for start in range(0, size, width):
            group = bands[start:start + width]
            found = {}
            missing = []
            with self._lock:
                for band in dict.fromkeys(group):
                    key = prefix, band
                    if key in self._cache:
                        self._hits += 1
                        found[band] = self._cache[key]
                        self._cache.move_to_end(key)
                    else:
                        self._misses += 1
                        missing.append(band)
            values = _parallel.ordered(solve, missing)
            found.update(zip(missing, values, strict=True))
            for band in group:
                result = found[band]
                if self._limit:
                    with self._lock:
                        self._cache[prefix, band] = result
                        self._cache.move_to_end((prefix, band))
                        if len(self._cache) > self._limit:
                            self._cache.popitem(last=False)
                yield _copy(result)
