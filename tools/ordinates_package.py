"""jerlov.discrete_ordinates_light_field against the tools it was made from,
the package's Monte Carlo and itself: the checks of DECISIONS.md section 236;
section 237 has the results.

    OPENBLAS_NUM_THREADS=1 python tools/ordinates_package.py OUT_DIR [CHECK]

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import itertools
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import adjoint_error as error_tool  # noqa: E402
import adjoint_in_package as decision  # noqa: E402
import adjoint_sky as sky_tool  # noqa: E402
import adjoint_waves as waves_tool  # noqa: E402

import jerlov  # noqa: E402
from jerlov import _ordinates as engine  # noqa: E402
from jerlov import ordinates as package  # noqa: E402

DATA = HERE.parent / "examples" / "data" / "adjoint"
QUANTITIES = ("ed", "eu", "e0", "lu")
N_WATER = decision.N_WATER


def own_directions(case):
    return 64 if case["sun_deg"] is None else 32


def field(case, directions, depths=None):
    """One of section 234's cases by the public function."""
    shape, cut, salinity = decision._package_shape(case["shape"])
    wind, sun = case["wind_m_s"], case["sun_deg"]
    return jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(0.0, case["a"], case["b"], decision.WATER_B, shape,
                           salinity, None)],
        decision.WAVELENGTH_NM, salinity_psu=decision.SALINITY, cut_deg=cut,
        refractive_index=N_WATER, sun_zenith_deg=sun,
        sky_share=1.0 if sun is None else 0.0, depth_m=case["depth_m"],
        bottom_albedo=case["albedo"],
        depths_m=depths if depths is not None else
        [s * case["reach_m"] for s in decision.SHARES],
        directions=directions, wind="flat" if wind is None else wind,
        surface_facets=None if wind is None else "all")


def _values(f):
    return np.array([getattr(f, q) for q in QUANTITIES])


def _errors(f):
    return np.array([getattr(f, f"{q}_error") for q in QUANTITIES])


def _tool_task(case):
    own = own_directions(case) // 2
    got, want = _values(field(case, own)), decision._values(
        decision.solve(case, own))
    off = np.abs(got / want - 1).max(axis=1)
    return {"case": case["case"], "wind_m_s": case["wind_m_s"] or "flat",
            "directions": own,
            **{q: f"{v:.2e}" for q, v in zip(QUANTITIES, off)}}


def against_tools(pool):
    """Check 1."""
    return list(pool.map(_tool_task, decision.cases()[:60]))


def _drawn_task(case):
    own = own_directions(case)
    f = field(case, own)
    got = _values(f)
    wide = package._solve(f.layers, f.depths_m, f.inputs, 2 * own,
                          package._SLOPES, *package._shapes(
                              f.layers, f.inputs, 2 * own)).results()
    want = np.array([wide[q][1:] for q in QUANTITIES])
    far = np.abs(got - want)
    engine.waves.cache_clear()
    return {"case": case["case"], "wind_m_s": case["wind_m_s"] or "flat",
            "directions": own,
            **{f"off_{q}": f"{v:.3e}" for q, v in zip(
                QUANTITIES, (far / want).max(axis=1))},
            **{f"error_{q}": f"{v:.3e}" for q, v in zip(
                QUANTITIES, (_errors(f) / got).max(axis=1))},
            "positive": int(np.all(np.isfinite(got) & (got > 0))),
            "covered": int(np.sum(far <= 2 * _errors(f) + 1e-4 * want)),
            "values": far.size}


def drawn(pool):
    """Check 2."""
    return list(pool.map(_drawn_task, decision.cases()))


def low_sun():
    """Check 3."""
    case = next(c for c in decision.cases() if c["wind_m_s"] == 1.0
                and c["sun_deg"] is not None
                and abs(c["sun_deg"] - 83.6161) < 1e-3)
    return [{"directions": n, **{q: f"{v:.8e}" for q, v in zip(
        QUANTITIES, _values(field(case, n))[:, 0])}} for n in (16, 32, 64)]


def _run_rows(name):
    with open(DATA / name, newline="") as fh:
        return list(csv.DictReader(fh))


def stored_runs():
    """Check 4."""
    rows = []
    names = dict(ed="ed", eu="eu", eo="e0", lu="lu")

    def add(what, r, f, index):
        got = getattr(f, names[r["quantity"]])[index]
        off = got - float(r["monte_carlo"])
        rows.append({"runs": what, "quantity": names[r["quantity"]],
                     "depth_m": r["depth_m"], "package": f"{got:.6e}",
                     "monte_carlo": r["monte_carlo"],
                     "standard_error": r["standard_error"],
                     "z": f"{off / float(r['standard_error']):.2f}"})
    stored = _run_rows("package_runs.csv")
    cases = decision.cases()
    for number, some in itertools.groupby(stored, lambda r: int(r["case"])):
        some = list(some)
        depths = sorted({float(r["depth_m"]) for r in some})
        f = field(cases[number], own_directions(cases[number]), depths)
        for r in some:
            add(f"case {number}", r, f, depths.index(float(r["depth_m"])))
    stored = [r for r in _run_rows("waves_runs.csv")
              if r["quantity"] != "radiance"]
    for a, b, sun, wind in waves_tool.CASES:
        f = jerlov.discrete_ordinates_light_field(
            [jerlov.WaterLayer(0.0, a, b, 0.002,
                               jerlov.mobley2002_fournier_forand(
                                   sky_tool.SHARE), None, None)],
            sky_tool.WAVELENGTH_NM, salinity_psu=35.0,
            cut_deg=sky_tool.CUT_DEG, refractive_index=N_WATER,
            sun_zenith_deg=sun, sky_share=1.0 if sun is None else 0.0,
            depth_m=math.inf, bottom_albedo=None, depths_m=waves_tool.DEPTHS,
            directions=64 if sun is None else 32, wind=wind,
            surface_facets="all")
        key = (str(a), str(b), "sky" if sun is None else str(sun), str(wind))
        for r in stored:
            if (r["a"], r["b"], r["sun_deg"], r["wind_m_s"]) == key:
                add("waves", r, f, waves_tool.DEPTHS.index(
                    float(r["depth_m"])))
    return rows


EVERY = ("rrs", ("kd", 0), ("ed", 1), ("eu", 0), ("e0", 1), ("lu", 1),
         ("mean_cosine", 0), ("eu_over_ed", 1), ("e0_over_ed", 0))


def three(wind, **change):
    """Three waters over a bottom, one input moved: ``a``, ``b`` or ``bw``
    with a layer, ``albedo`` or ``share``."""
    ff = jerlov.mobley2002_fournier_forand(0.0183)
    nuc = jerlov.petzold_scattering("NUC 2240")
    layers = []
    for k, (top, a, bw, bp, p, s) in enumerate((
            (0.0, 0.1, 0.01, 0.2, ff, None), (1.0, 0.2, 0.02, 0.5, nuc, 37.0),
            (3.0, 0.05, 0.005, 0.1, ff, None))):
        a += change.get(("a"), {}).get(k, 0.0)
        bp += change.get("b", {}).get(k, 0.0)
        bw += change.get("bw", {}).get(k, 0.0)
        layers.append(jerlov.WaterLayer(top, a, bw + bp, bw, p, s, None))
    return jerlov.discrete_ordinates_light_field(
        layers, 500.0, salinity_psu=35.0, cut_deg=1.0,
        refractive_index=N_WATER, sun_zenith_deg=40.0,
        sky_share=0.3 + change.get("share", 0.0), depth_m=6.0,
        bottom_albedo=0.3 + change.get("albedo", 0.0), depths_m=[0.5, 2.0],
        directions=16, wind="flat" if wind is None else wind,
        surface_facets=None if wind is None else "all")


def value(f, quantity):
    if quantity == "rrs":
        return f.rrs
    return getattr(f, quantity[0])[quantity[1]]


def sensitivities():
    """Check 5, the derivatives."""
    rows, h = [], 1e-3
    moves = [(what, k) for what in ("a", "b", "bw") for k in range(3)] \
        + [("albedo", None), ("share", None)]
    for wind in (None, 5.0):
        base = three(wind)
        slopes = {q: base.sensitivity(q) for q in EVERY}
        for what, k in moves:
            step = h * (0.02 if what == "bw" else 1)
            at = {m: three(wind, **{what: m * step if k is None
                                    else {k: m * step}})
                  for m in (-2, -1, 1, 2)}
            for q in EVERY:
                v = {m: value(f, q) for m, f in at.items()}
                diff = (8 * (v[1] - v[-1]) - (v[2] - v[-2])) / (12 * step)
                s = slopes[q]
                got = {"a": s.by_a, "b": s.by_particle_b,
                       "bw": s.by_pure_water_b}.get(what)
                got = (float(got[k]) if got is not None else
                       s.by_bottom_albedo if what == "albedo"
                       else s.by_sky_share)
                rows.append({"wind_m_s": wind or "flat", "quantity":
                             q if q == "rrs" else f"{q[0]} {q[1]}",
                             "input": what if k is None else f"{what} {k}",
                             "package": f"{got:.10e}", "difference":
                             f"{diff:.10e}", "off": f"{got / diff - 1:.1e}"})
    return rows


def uncertainties():
    """Check 5, against tools/adjoint_error.py: type III's mean water."""
    a, b = error_tool._mean_water()
    wl, r = error_tool.SAMPLED[1], 0.4
    rows = []
    # the same water by both: the tool's functions in the package's engine
    f = jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(0.0, a, b, error_tool.water_b(wl),
                           jerlov.petzold_scattering("NUC 2240"), 37.0,
                           None)],
        wl, salinity_psu=35.0, cut_deg=0.1, refractive_index=N_WATER,
        sun_zenith_deg=30.0, sky_share=0.0, depth_m=math.inf,
        bottom_albedo=None, depths_m=[0.0, 10.0], directions=16, wind="flat",
        surface_facets=None)
    got = f.uncertainty([("kd", 0), "rrs"], deviations={
        ("a", 0): 0.1 * a, ("particle_b", 0): 0.2 * b},
        correlation=[[1, r], [r, 1]], logarithms=False)
    water, (particles,) = package._shapes(f.layers, f.inputs, 16)
    pure = adjoint.Vsf(water.angles, water.per_sr)
    edge = particles.angles[0]
    vsf = adjoint.Vsf(np.r_[0.0, edge * (1 - 1e-9), particles.angles],
                      np.r_[0.0, 0.0, particles.per_sr])
    bw = error_tool.water_b(wl)
    s = adjoint.Solution([(math.inf, a, bw * pure + (b - bw) * vsf)], 30.0,
                         N_WATER, [0.0, 10.0], streams=16)
    want = error_tool.spread(s, error_tool.kd_and_rrs(s), {
        ("a", 0): 0.1 * a, ("b", 0): 0.2 * b}, [[1, r], [r, 1]], [vsf])
    for i, q in enumerate(("kd", "rrs")):
        rows.append({"quantity": q, "package": f"{got.deviation[i]:.10e}",
                     "tool": f"{want.deviation[i]:.10e}", "off":
                     f"{got.deviation[i] / want.deviation[i] - 1:.1e}"})
    rows.append({"quantity": "correlation", "package":
                 f"{got.correlation[0, 1]:.10e}",
                 "tool": f"{want.correlation[0, 1]:.10e}", "off":
                 f"{got.correlation[0, 1] / want.correlation[0, 1] - 1:.1e}"})
    return rows


def timing():
    """Check 7."""
    rows = []
    case = dict(a=0.1, b=0.3, shape="NUC 2240", depth_m=math.inf, albedo=None,
                reach_m=10.0)
    for name, sun, wind in (("sun, flat", 30.0, None), ("sun, waves", 30.0,
                                                        5.0),
                            ("sky, flat", None, None), ("sky, waves", None,
                                                        5.0)):
        c = {**case, "sun_deg": sun, "wind_m_s": wind}
        for n in (32, 64):
            engine.waves.cache_clear()
            took = []
            for _ in range(4):
                t0 = time.perf_counter()
                field(c, n)
                took.append(time.perf_counter() - t0)
            rows.append({"case": name, "directions": n, "first_s":
                         f"{took[0]:.3f}", "after_s": f"{min(took[1:]):.3f}"})
    return rows


def same_everywhere():
    """Check 8."""
    return [{"numpy": np.__version__, "case": c["case"], **{
        q: " ".join(f"{x:.12e}" for x in v) for q, v in zip(
            QUANTITIES, _values(field(c, own_directions(c))))}}
        for c in decision.cases()[:20]]


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"timing": lambda pool: timing(), "tools": against_tools,
            "low_sun": lambda pool: low_sun(),
            "runs": lambda pool: stored_runs(),
            "sensitivity": lambda pool: sensitivities(),
            "uncertainty": lambda pool: uncertainties(),
            "numpy": lambda pool: same_everywhere(), "drawn": drawn}
    for name in argv[1:] or made:
        with cf.ProcessPoolExecutor(4) as pool:
            adjoint._write(out / f"ordinates_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
