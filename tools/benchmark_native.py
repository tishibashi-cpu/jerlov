"""Run from a source tree with the matching Python and optional native wheels.

python tools/benchmark_native.py --out /tmp/jerlov-run [--large]
"""
import argparse
import dataclasses
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time


def worker(folder, name, repetitions, parallel_run=False):
    import numpy as np
    import jerlov as j
    from jerlov import _backend

    assert _backend.active == os.environ["JERLOV_BACKEND"]

    def calculate():
        if name in ("photons", "photons4"):
            return j.monte_carlo_light_field(
                0.1, 0.3, 500., pure_water_b=0.003, salinity_psu=35.,
                phase_function=j.petzold_scattering("NUC 2240"),
                station_salinity_psu=35., cut_deg=1., refractive_index=1.34,
                sun_zenith_deg=30., depth_m=float("inf"), bottom_albedo=None,
                depths_m=[1., 3.], slab_m=1., zenith_step_deg=10.,
                azimuth_step_deg=45., photons=100000, batches=4 if name == "photons4" else 2, seed=0,
                wind="flat", polarisation=None)
        if name == "spheroid":
            return j.spheroid_junge(
                550., slope=4., r_min_um=.05, r_max_um=.4,
                aspect_ratio=2., refractive_index=1.05+.001j,
                medium_refractive_index=1.34)
        big = name == "large"
        return j.mie_junge(
            440. if big else 450., slope=4., r_min_um=.01 if big else .05,
            r_max_um=200. if big else 20.,
            refractive_index=1.05 if big else 1.05+.0005j,
            medium_refractive_index=1.34)

    def numbers(obj, prefix=""):
        for field in dataclasses.fields(obj):
            value = getattr(obj, field.name)
            key = prefix + field.name
            if dataclasses.is_dataclass(value):
                yield from numbers(value, key + ".")
            elif isinstance(value, (np.ndarray, float, int, np.number)):
                yield key, value

    elapsed = []
    for rep in range(repetitions):
        start = time.perf_counter()
        result = calculate()
        elapsed.append(time.perf_counter() - start)
        key = name + _backend.active
        if parallel_run:
            key += str(rep)
        np.savez(folder / (key + ".npz"), **dict(numbers(result)))
    print(json.dumps(elapsed))


def main():
    import numpy as np

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--large", action="store_true")
    parser.add_argument("--worker")
    parser.add_argument("--parallel", action="store_true",
                        help="Compare 1, 2 and 4 native workers, three runs each")
    parser.add_argument("--cases", nargs="+", choices=["spheroid", "photons4", "large"],
                        default=["spheroid", "photons4", "large"])
    args = parser.parse_args()
    if args.worker:
        worker(args.out, args.worker, 1 if args.worker == "large" and not args.parallel else 3, args.parallel)
        return
    args.out.mkdir(parents=True, exist_ok=True)
    if args.parallel:
        parallel(args.out, args.cases)
        return
    names = ["mie", "spheroid", "photons"]
    if args.large:
        names.append("large")
    for name in names:
        runs = {}
        for backend in ("python", "cpp"):
            env = dict(os.environ, JERLOV_BACKEND=backend, JERLOV_WORKERS="1",
                       OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                       VECLIB_MAXIMUM_THREADS="1")
            runs[backend] = json.loads(subprocess.check_output(
                [sys.executable, __file__, "--out", str(args.out),
                 "--worker", name], env=env))
        with (np.load(args.out / (name + "python.npz")) as a,
              np.load(args.out / (name + "cpp.npz")) as b):
            assert a.files and a.files == b.files
            errors = {}
            for k in a.files:
                np.testing.assert_allclose(a[k], b[k], rtol=1e-10, atol=1e-12,
                                           equal_nan=False, err_msg=k)
                errors[k] = float(np.max(abs(a[k] - b[k])))
        runs["speedup"] = (statistics.median(runs["python"]) /
                           statistics.median(runs["cpp"]))
        runs["max_abs_by_field"] = errors
        (args.out / (name + ".json")).write_text(json.dumps(runs, indent=2))
        print(name, runs, flush=True)


def parallel(folder, names):
    import numpy as np
    for name in names:
        runs = {}
        for count in (1, 2, 4):
            dest = folder / str(count)
            dest.mkdir(exist_ok=True)
            env = dict(os.environ, JERLOV_BACKEND="cpp", JERLOV_WORKERS=str(count),
                       OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                       VECLIB_MAXIMUM_THREADS="1")
            times = json.loads(subprocess.check_output(
                [sys.executable, __file__, "--out", str(dest),
                 "--worker", name, "--parallel"], env=env))
            errors = {}
            exact = True
            with np.load(folder / "1" / (name + "cpp0.npz")) as ref:
                for i in range(len(times)):
                    with np.load(dest / f"{name}cpp{i}.npz") as data:
                        assert data.files == ref.files and data.files
                        for key in ref.files:
                            a, b = ref[key], data[key]
                            np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-12,
                                                       equal_nan=False, err_msg=key)
                            exact &= a.dtype == b.dtype and a.tobytes() == b.tobytes()
                            errors[key] = max(errors.get(key, 0.), float(np.max(abs(a-b))))
            mid = statistics.median(times)
            runs[count] = dict(seconds=times, median=mid, bitwise=exact,
                               max_abs=errors, speedup=runs[1]["median"]/mid if count>1 else 1.)
            (folder / (name + ".json")).write_text(json.dumps(runs, indent=2))
            print(name, count, times, runs[count]["speedup"], exact, flush=True)


if __name__ == "__main__":
    main()
