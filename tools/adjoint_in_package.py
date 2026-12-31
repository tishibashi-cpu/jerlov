"""Should the package take the solver with an adjoint? What DECISIONS.md section
234 asks, measured; section 235 has the answer.

    OPENBLAS_NUM_THREADS=1 python tools/adjoint_in_package.py OUT_DIR [CHECK]

The solver is that of tools/adjoint.py and tools/adjoint_waves.py. The cases are
drawn over what jerlov.monte_carlo_light_field accepts.

This is a tool for the decision, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import functools
import math
import pathlib
import sys
import time
import warnings

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import adjoint_waves as waves_tool  # noqa: E402

import jerlov  # noqa: E402
from jerlov import monte_carlo as engine  # noqa: E402

CASES, SEED = 600, 2340
N_WATER, WATER_B, WAVELENGTH_NM = 1.34, 0.002, 500.0
SALINITY, STATION_SALINITY = 35.0, 37.0
STATIONS = ("NUC 2240", "AUTEC 8", "HAOCE 11")
WINDS = (1.0, 2.0, 5.0, 10.0, 15.0)
OPTICAL_DEPTH = 10.0
SHARES = (0.1, 0.4, 1.0)            # of the depth that is reached
QUANTITIES = ("ed", "eu", "eo", "lu")
ORDER = 257                         # moments, for 128 directions a range
FF_CUT, STATION_CUT = 0.1, 1.0      # degrees, as the runs have them


def cases():
    """The inputs, drawn once and for all."""
    rng = np.random.default_rng(SEED)
    out = []
    for i in range(CASES):
        u = rng.random(9)
        a = 0.005 * (5 / 0.005) ** u[0]
        b = 0.00201 * (20 / 0.00201) ** u[1]
        shape = (STATIONS[int(u[2] * 15)] if u[2] < 0.2
                 else 0.002 * 100 ** ((u[2] - 0.2) / 0.8))
        sun = None if u[3] < 0.2 else 85 * (u[3] - 0.2) / 0.8
        deep = u[4] < 0.5
        depth = math.inf if deep else 0.5 * 100 ** u[5]
        out.append({
            "case": i, "a": a, "b": b, "shape": shape, "sun_deg": sun,
            "depth_m": depth, "albedo": None if deep else u[6],
            "wind_m_s": None if u[7] < 0.5 else WINDS[int(u[8] * 5)],
            "reach_m": min(OPTICAL_DEPTH / (a + b), depth)})
    return out


@functools.lru_cache(maxsize=None)
def _water():
    w = engine._water_phase(WAVELENGTH_NM, SALINITY)
    return adjoint.Vsf(w["angles"], w["per_sr"], ORDER)


def _package_shape(shape):
    if isinstance(shape, str):
        return jerlov.petzold_scattering(shape), STATION_CUT, STATION_SALINITY
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", jerlov.ProvenanceWarning)
        return jerlov.mobley2002_fournier_forand(shape), FF_CUT, None


@functools.lru_cache(maxsize=4)
def _particles(shape):
    """The function the package's Monte Carlo draws from, light scattered by
    less than the cut going straight on."""
    p = engine._particle_phase(*_package_shape(shape))
    edge = p["angles"][0]
    return adjoint.Vsf(np.r_[0.0, edge * (1 - 1e-9), p["angles"]],
                       np.r_[0.0, 0.0, p["per_sr"]], ORDER)


@functools.lru_cache(maxsize=None)
def _surface(wind):
    return None if wind is None else waves_tool.Waves(
        waves_tool.slope_variance(wind))


def solve(case, streams=None):
    water = WATER_B * _water() + (case["b"] - WATER_B) \
        * _particles(case["shape"])
    return adjoint.Solution(
        [(case["depth_m"], case["a"], water)], case["sun_deg"], N_WATER,
        [0.0, *(s * case["reach_m"] for s in SHARES)], case["albedo"],
        streams=streams, waves=_surface(case["wind_m_s"]))


def _values(solution):
    r = solution.results()
    return np.array([r[q][1:] for q in QUANTITIES])


def _task(case):
    row = {k: ("" if v is None else f"{v:.6g}" if isinstance(v, float) else v)
           for k, v in case.items()}
    row["sun_deg"] = row["sun_deg"] or "sky"
    row["wind_m_s"] = row["wind_m_s"] or "flat"
    own = (adjoint.SKY_STREAMS if case["sun_deg"] is None
           else adjoint.STREAMS)
    try:
        s = solve(case)
        one = _values(s)
        two, four = (_values(solve(case, k * own)) for k in (2, 4))
    except Exception as error:
        return {**row, "failed": f"{type(error).__name__}: {error}"[:80]}
    r = s.results()
    net = r["ed"] - r["eu"]
    inside = s.cuts[:-1] < s.depths[-1] * (1 - 1e-12)
    lost = float(s.absorbed()[inside].sum())
    off, change = np.abs(one / four - 1), np.abs(one / two - 1)
    return {
        **row, "failed": "" if np.all(np.isfinite(one) & (one > 0)) else
        "not finite and positive",
        "gershun": f"{(net[0] - net[-1]) / lost - 1:.1e}",
        **{f"off_{q}": f"{off[i].max():.3e}"
           for i, q in enumerate(QUANTITIES)},
        **{f"off_{q}_64": f"{np.abs(one[i] / two[i] - 1).max():.3e}"
           if own == 32 else f"{off[i].max():.3e}"
           for i, q in enumerate(QUANTITIES)},
        "covered": int(np.sum(off <= 2 * change + 5e-4)), "values": off.size}


def drawn(pool):
    """Conditions 1 to 3. The distance is from four times the directions: 64
    with the sun, and 128 with a sky, where doubling already gives 64."""
    return [{"failed": "", "gershun": "", **{f"off_{q}": ""
                                             for q in QUANTITIES},
             **{f"off_{q}_64": "" for q in QUANTITIES}, "covered": "",
             "values": "", **r} for r in pool.map(_task, cases(),
                                                  chunksize=1)]


RUNS, PHOTONS, BATCHES = 40, 200_000, 10


def _run(task):
    case, batch = task
    shape, cut, salinity = _package_shape(case["shape"])
    z = [s * case["reach_m"] for s in SHARES]
    slab = 0.02 * z[0]
    if case["depth_m"] < math.inf:
        z[-1] -= slab                           # the slab within the water
    wind = case["wind_m_s"]
    t0 = time.perf_counter()
    r = jerlov.monte_carlo_light_field(
        case["a"], case["b"], WAVELENGTH_NM, pure_water_b=WATER_B,
        salinity_psu=SALINITY, phase_function=shape,
        **({} if salinity is None else {"station_salinity_psu": salinity}),
        cut_deg=cut, refractive_index=N_WATER, sun_zenith_deg=case["sun_deg"],
        depth_m=case["depth_m"], bottom_albedo=case["albedo"], depths_m=z,
        slab_m=slab, zenith_step_deg=30.0, azimuth_step_deg=90.0,
        photons=PHOTONS // 2, batches=2, seed=SEED + 2 * batch,
        wind="flat" if wind is None else wind,
        surface_facets=None if wind is None else "all", polarisation=None)
    return np.array([r.ed, r.eu, r.e0, r.lu]), time.perf_counter() - t0


def runs(pool):
    """Condition 4: the first cases by the package's Monte Carlo."""
    some = cases()[:RUNS]
    made = list(pool.map(_run, [(c, k) for c in some
                                for k in range(BATCHES)]))
    rows = []
    for i, case in enumerate(some):
        part = made[i * BATCHES:(i + 1) * BATCHES]
        v = np.array([p[0] for p in part])
        seconds = sum(p[1] for p in part)
        mean = v.mean(axis=0)
        se = v.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        z = [s * case["reach_m"] for s in SHARES]
        if case["depth_m"] < math.inf:
            z[-1] -= 0.02 * z[0]
        water = WATER_B * _water() + (case["b"] - WATER_B) \
            * _particles(case["shape"])
        t0 = time.perf_counter()
        r = adjoint.Solution(
            [(case["depth_m"], case["a"], water)], case["sun_deg"], N_WATER, z,
            case["albedo"], waves=_surface(case["wind_m_s"])).results()
        took = time.perf_counter() - t0
        for j, q in enumerate(QUANTITIES):
            for k in range(len(z)):
                bad = not (mean[j, k] > 0 and se[j, k] > 0)
                rows.append({
                    "case": i, "quantity": q, "depth_m": f"{z[k]:.6g}",
                    "adjoint_tool": f"{r[q][k]:.6e}",
                    "monte_carlo": f"{mean[j, k]:.6e}",
                    "standard_error": f"{se[j, k]:.2e}",
                    "z": "" if bad else
                    f"{(r[q][k] - mean[j, k]) / se[j, k]:.2f}",
                    "monte_carlo_s": f"{seconds:.1f}",
                    "solver_s": f"{took:.4f}"})
    return rows


def timing():
    """Condition 5: a solution, its error by doubling, and the gradient of rrs;
    the best of three, after the surface's matrices are made."""
    water = WATER_B * _water() + 0.3 * _particles("NUC 2240")
    rows = []
    for name, sun, wind in (("sun, flat", 30.0, None), ("sun, waves", 30.0,
                                                        5.0),
                            ("sky, flat", None, None), ("sky, waves", None,
                                                        5.0)):
        case = dict(depth_m=math.inf, albedo=None)
        own = adjoint.SKY_STREAMS if sun is None else adjoint.STREAMS
        took = []
        for _ in range(4):
            t0 = time.perf_counter()
            s, _ = (adjoint.Solution(
                [(case["depth_m"], 0.1, water)], sun, N_WATER, [0.0, 5.0],
                streams=n, waves=_surface(wind)) for n in (own, 2 * own))
            r = s.results()
            s.gradient({"lu": [1 / r["ed"][0], 0],
                        "ed": [-r["lu"][0] / r["ed"][0] ** 2, 0]})
            took.append(time.perf_counter() - t0)
        rows.append({"case": name, "first_s": f"{took[0]:.3f}",
                     "after_s": f"{min(took[1:]):.3f}"})
    return rows


def same_everywhere():
    """Condition 6: values to compare between versions of NumPy."""
    rows = [{"numpy": np.__version__, "case": -1, **dict.fromkeys(
        QUANTITIES, "")}]
    for case in cases()[:30]:
        v = _values(solve(case))
        rows.append({"numpy": np.__version__, "case": case["case"],
                     **{q: " ".join(f"{x:.12e}" for x in v[i])
                        for i, q in enumerate(QUANTITIES)}})
    return rows


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"timing": lambda pool: timing(),
            "numpy": lambda pool: same_everywhere(), "drawn": drawn,
            "runs": runs}
    for name in argv[1:] or made:
        with cf.ProcessPoolExecutor(4) as pool:
            adjoint._write(out / f"package_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
