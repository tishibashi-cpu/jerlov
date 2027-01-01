"""Sweep timings. Run each case/backend in a fresh process for peak RSS."""
import argparse
import dataclasses
import json
import os
from pathlib import Path
import platform
import sys
import time

import numpy as np
import jerlov


def inputs(case):
    if case == "spheroid":
        return [500., 550., 600.], "spheroid_junge", dict(
            r_min_um=.05, r_max_um=.1, slope=4., aspect_ratio=2.,
            medium_refractive_index=1.34, refractive_index=1.05+.001j)
    if case == "log":
        return [450., 500., 550., 600.], "mie_lognormal", dict(
            r_mode_um=.5, sigma=.3, refractive_index=1.05+.01j,
            medium_refractive_index=1.34)
    bands = [550., 500., 450.] if case == "large" else list(range(420, 700, 35))
    return bands, "mie_junge", dict(
        r_min_um=.05, r_max_um=100. if case == "large" else 8., slope=4.,
        refractive_index=1.05+.0005j, medium_refractive_index=1.34)


def arrays(result, prefix):
    for f in dataclasses.fields(result):
        v = getattr(result, f.name)
        key = prefix + f.name
        if dataclasses.is_dataclass(v):
            yield from arrays(v, key + ".")
        elif isinstance(v, (int, float, np.ndarray, np.number)):
            yield key, v


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["junge", "log", "large", "spheroid"])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sweep", action="store_true")
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--parallel-bands", action="store_true")
    args = parser.parse_args()
    bands, model, kw = inputs(args.case)
    dest = args.out
    dest.mkdir(exist_ok=True, parents=True)
    sweep = jerlov.ScatteringSweep(parallel_bands=args.parallel_bands) if args.sweep else None

    def call():
        if sweep is not None:
            return sweep.run(bands, model=model, **kw)
        return tuple(getattr(jerlov, model)(wl, **kw) for wl in bands)

    start = time.perf_counter()
    result = call()
    cold = time.perf_counter() - start
    rss = None
    if sys.platform != "win32":
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        rss /= 2**20 if sys.platform == "darwin" else 1024
    data = dict(pair for i, r in enumerate(result) for pair in arrays(r, f"{i}."))
    np.savez(dest / (args.case + ".npz"), **data)
    stats = dict(case=args.case, bands=bands, model=model, cold_s=cold,
                 peak_MiB=rss, workers=os.getenv("JERLOV_WORKERS", "1"),
                 backend=jerlov._backend.active, version=jerlov.__version__,
                 python=platform.python_version(), numpy=np.__version__)
    if args.reference:
        with np.load(args.reference / (args.case + ".npz")) as ref:
            assert set(ref.files) == set(data)
            err = {}
            for name, a in data.items():
                np.testing.assert_allclose(a, ref[name], rtol=1e-10, atol=1e-12,
                                           equal_nan=False, err_msg=name)
                err[name] = float(np.max(abs(a - ref[name])))
            stats["max_abs"] = max(err.values())
            stats["bitwise"] = all(np.asarray(v).tobytes() == ref[k].tobytes()
                                   for k, v in data.items())
    if sweep is not None:
        times = []
        for _ in range(7):
            start = time.perf_counter()
            again = call()
            times.append(time.perf_counter() - start)
            for i, r in enumerate(again):
                for key, arr in arrays(r, f"{i}."):
                    np.testing.assert_array_equal(arr, data[key])
        stats.update(warm_s=times, cache=sweep.cache_info())
    (dest / (args.case + ".json")).write_text(json.dumps(stats, indent=2))
    print(stats, flush=True)


if __name__ == "__main__":
    main()
