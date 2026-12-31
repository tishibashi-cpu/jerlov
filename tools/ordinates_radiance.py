"""DiscreteOrdinatesLightField.radiance against the tool it was made from, the
package's Monte Carlo and itself: the checks of DECISIONS.md section 240;
section 241 has the results.

    OPENBLAS_NUM_THREADS=1 python tools/ordinates_radiance.py OUT_DIR [CHECK]

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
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
import adjoint_in_package as decision  # noqa: E402
import adjoint_sky as sky_tool  # noqa: E402
import adjoint_views as views  # noqa: E402
import adjoint_waves as waves_tool  # noqa: E402
import ordinates_package as core  # noqa: E402

import jerlov  # noqa: E402
from jerlov import _ordinates as engine  # noqa: E402
from jerlov import ordinates as package  # noqa: E402

N_WATER = decision.N_WATER
#: Six directions over the sphere, zenith and azimuth.
SPHERE = ((15.0, 100.0), (50.0, 160.0), (80.0, 70.0), (100.0, 0.0),
          (140.0, 135.0), (170.0, 45.0))
TIMES, SIDES = (1.0, 1.5, 3.0), (0.0, 90.0, 180.0)
DRAWN = 160


def _limit(f):
    sun = math.cos(math.radians(f.inputs["sun_zenith_deg"]))
    flat = engine.into_water(sun, f.inputs["refractive_index"])
    return package._limit(f.inputs, sun, flat), math.acos(flat)


def _directions(f):
    """The sphere's six and nine about the beam, those that are refused left
    out: names, zeniths and azimuths."""
    out = [("sphere", *d) for d in SPHERE]
    if f.inputs["sun_zenith_deg"] is not None:
        limit, beam = _limit(f)
        along = np.array([math.sin(beam), 0, math.cos(beam)])
        up = np.array([math.cos(beam), 0, -math.sin(beam)])
        for k, side in itertools.product(TIMES, SIDES):
            g, t = math.radians(k * limit + 1e-6), math.radians(side)
            d = along * math.cos(g) + math.sin(g) * (
                up * math.cos(t) + np.array([0, 1, 0]) * math.sin(t))
            zenith = math.degrees(math.acos(d[2]))
            if abs(zenith - 90) < 0.2:
                zenith = 90.2
            out.append((f"{k:g}", zenith,
                        math.degrees(math.atan2(d[1], d[0])) % 360))
    kept = []
    for name, zenith, azimuth in out:
        try:
            package._towards(f.inputs, zenith, azimuth)
        except ValueError:
            continue
        kept.append((name, zenith, azimuth))
    return [np.array(x) for x in zip(*kept)]


def _named(case):
    return {"case": case["case"], "wind_m_s": case["wind_m_s"] or "flat",
            "sun_deg": "sky" if case["sun_deg"] is None
            else f"{case['sun_deg']:.4f}"}


def _tool_task(case):
    own = core.own_directions(case) // 2
    f = core.field(case, own)
    _, zenith, azimuth = _directions(f)
    got = f.radiance(zenith, azimuth).radiance
    water = decision.WATER_B * decision._water() \
        + (case["b"] - decision.WATER_B) * decision._particles(case["shape"])
    down = zenith < 90
    row = {**_named(case), "directions": own, "down": "", "up": "",
           "down_finer": "", "up_finer": ""}
    wind = case["wind_m_s"]
    for name, facets, air in (("", 160, 16), ("_finer", 320, 32)):
        if name and wind is None:
            continue
        # in this process alone: the tool's slopes and directions in the air
        waves_tool.FACETS, waves_tool.AIR = facets, air
        want = views.Views(
            [(case["depth_m"], case["a"], water)], case["sun_deg"], N_WATER,
            f.depths_m, zenith, azimuth, case["albedo"], streams=own,
            keep=False, waves=None if wind is None else waves_tool.Waves(
                waves_tool.slope_variance(wind))).results()["radiance"]
        off = np.abs(got / want - 1).max(axis=0)
        row[f"down{name}"] = f"{off[down].max():.2e}"
        row[f"up{name}"] = f"{off[~down].max():.2e}"
    waves_tool.FACETS, waves_tool.AIR = 160, 16
    return row


def against_tools(pool):
    """Check 1; ``finer`` against the tool with twice the slopes a side and
    twice the directions in the air."""
    return list(pool.map(_tool_task, decision.cases()[:40]))


def _drawn_task(case):
    own = core.own_directions(case)
    try:
        f = core.field(case, own)
        names, zenith, azimuth = _directions(f)
        r = f.radiance(zenith, azimuth)
        wide = package._solve(
            f.layers, f.depths_m, f.inputs, 2 * own, package._SLOPES,
            *package._shapes(f.layers, f.inputs, 2 * own), engine.Radiance,
            cosine=np.cos(np.radians(zenith)),
            azimuth=np.radians(azimuth)).value[1:]
    except Exception as error:
        return [{**_named(case), "directions": own, "where": "",
                 "off": "", "error": "", "positive": "", "covered": "",
                 "values": "", "failed": f"{type(error).__name__}: "
                                         f"{error}"[:80]}]
    far = np.abs(r.radiance - wide)
    covered = far <= 2 * r.radiance_error + 1e-3 * np.abs(wide)
    rows = []
    for name in dict.fromkeys(names):
        here = names == name
        rows.append({
            **_named(case), "directions": own, "where": name,
            "off": " ".join(f"{x:.1e}" for x in
                            (far / np.abs(wide))[:, here].ravel()),
            "error": f"{(r.radiance_error / wide)[:, here].max():.1e}",
            "positive": int(np.all(r.radiance[:, here] > 0)),
            "covered": int(covered[:, here].sum()),
            "values": int(covered[:, here].size), "failed": ""})
    return rows


def drawn(pool):
    """Check 2. The cases by wind, whose matrices are kept."""
    cases = sorted(decision.cases()[:DRAWN],
                   key=lambda c: (c["wind_m_s"] or 0.0, c["sun_deg"] is None))
    rows = [r for some in pool.map(_drawn_task, cases) for r in some]
    return sorted(rows, key=lambda r: r["case"])


def within():
    """Check 3."""
    rows = []

    def add(check, case, got, want):
        rows.append({"check": check, "case": case, "got": f"{got:.10e}",
                     "want": f"{want:.10e}", "off": f"{got / want - 1:.1e}"})
    t, w = np.polynomial.legendre.leggauss(12)
    edge = math.sqrt(1 - 1 / N_WATER ** 2)
    x = np.r_[(t + 1) / 2 * edge, edge + (t + 1) / 2 * (1 - edge)]
    w = np.r_[w / 2 * edge, w / 2 * (1 - edge)]
    around = (np.arange(36) + 0.5) * 5
    for wind in (None, 5.0):
        name = "flat" if wind is None else f"wind {wind:g}"
        f = core.three(wind)
        up = f.radiance(180.0, 0.0).radiance
        r = f.radiance(180 - np.degrees(np.arccos(x))[:, None],
                       around).radiance
        for i, z in enumerate(f.depths_m):
            add("straight up", f"{name} {z:g} m", up[i], f.lu[i])
            add("over the upward half", f"{name} {z:g} m",
                2 * math.pi * float((w * x) @ r[i].mean(axis=1)), f.eu[i])
        case = dict(a=0.2, b=0.6, shape="NUC 2240", depth_m=math.inf,
                    albedo=None, reach_m=10.0, sun_deg=0.0, wind_m_s=wind)
        r = core.field(case, 16).radiance([[140.0], [60.0]],
                                          [0.0, 70.0, 180.0]).radiance
        for i, j, k in itertools.product(range(3), range(2), (1, 2)):
            add("sun overhead", f"{name} {i} {j} {k}", r[i, j, k], r[i, j, 0])
    # isotropic scattering, no surface, by Chandrasekhar's H functions
    angles = np.linspace(0.0, math.pi, 201)
    even = engine.Shape(angles, np.full(201, 1 / (4 * math.pi)), 64)
    for albedo, sun, out in itertools.product((0.5, 0.9), (30.0, 60.0),
                                              (0.0, 40.0, 70.0)):
        mu0, mu = (math.cos(math.radians(v)) for v in (sun, out))
        got = engine.Radiance(
            [(math.inf, 1 - albedo, engine.Scattering((albedo, even)))], mu0,
            0.0, 1.0, [0.0], None, 32, None, [-mu], [1.0]).value[0, 0]
        h = views.h_function(lambda y: np.full_like(y, albedo / 2), (mu, mu0))
        add("isotropic", f"albedo {albedo:g} sun {sun:g} out {out:g}", got,
            albedo / (4 * math.pi) / (mu + mu0) * h[0] * h[1])
    return rows


def _cells_task(task):
    """The mean over the Monte Carlo's cells that lie wholly beyond the
    limit."""
    (a, b, sun, wind), depths = task
    f = jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(0.0, a, b, 0.002,
                           jerlov.mobley2002_fournier_forand(sky_tool.SHARE),
                           None, None)],
        sky_tool.WAVELENGTH_NM, salinity_psu=35.0, cut_deg=sky_tool.CUT_DEG,
        refractive_index=N_WATER, sun_zenith_deg=sun, sky_share=0.0,
        depth_m=math.inf, bottom_albedo=None, depths_m=depths, directions=32,
        wind="flat" if wind is None else wind,
        surface_facets=None if wind is None else "all")
    zenith, phi, weight, least = views._cells(sun=sun)
    far = least > _limit(f)[0]
    count = weight.size
    some = np.repeat(far.ravel(), count)
    got = np.full((len(depths), *far.shape), np.nan)
    got[:, far] = f.radiance(zenith[some], phi[some]).radiance.reshape(
        len(depths), -1, count) @ weight
    return got


def cells(pool):
    """Check 4."""
    flat = [((a, b, views.SUN, None), views.DEPTHS)
            for a, b in sky_tool.WATERS]
    waves = [(c, waves_tool.DEPTHS) for c in waves_tool.CASES
             if c[2] is not None]
    made = {t[0]: v for t, v in zip(flat + waves, pool.map(
        _cells_task, flat + waves))}
    rows = []

    def add(what, r, got):
        if not math.isnan(got):
            rows.append({
                "runs": what, **{k: r[k] for k in (
                    "a", "b", "depth_m", "zenith_from", "azimuth_from",
                    "from_beam_deg")}, "package": f"{got:.6e}",
                "monte_carlo": r["monte_carlo"],
                "standard_error": r["standard_error"],
                "z": "{:.2f}".format((got - float(r["monte_carlo"]))
                                     / float(r["standard_error"]))})
    for name, stored in (("flat", core._run_rows("views_cells.csv")),
                         ("waves", core._run_rows("waves_runs.csv"))):
        for r in stored:
            if name == "waves" and (r["quantity"] != "radiance"):
                continue
            key = (float(r["a"]), float(r["b"]),
                   float(r.get("sun_deg", views.SUN)),
                   float(r["wind_m_s"]) if name == "waves" else None)
            depths = views.DEPTHS if name == "flat" else waves_tool.DEPTHS
            add(name, r, made[key][
                depths.index(float(r["depth_m"])),
                round(float(r["zenith_from"]) / views.D_ZENITH),
                round(float(r["azimuth_from"]) / views.D_AZIMUTH)])
    return rows


LOW_SUN, LOW_WINDS, LOW_SEED = 75.0, (1.0, 10.0), 2400
LOW = dict(a=5.0, b=2.0, depth=0.02)


def _low_run(task):
    """Water that absorbs strongly, just below the surface: much of the light
    going down is what a second facet let in."""
    wind, batch = task
    return jerlov.monte_carlo_light_field(
        LOW["a"], LOW["b"], 500.0, pure_water_b=0.002, salinity_psu=35.0,
        phase_function=jerlov.petzold_scattering("NUC 2240"),
        station_salinity_psu=37.0, cut_deg=1.0, refractive_index=N_WATER,
        sun_zenith_deg=LOW_SUN, depth_m=math.inf, bottom_albedo=None,
        depths_m=[LOW["depth"]], slab_m=LOW["depth"], zenith_step_deg=10.0,
        azimuth_step_deg=30.0, photons=1_000_000, batches=2,
        seed=LOW_SEED + 2 * batch, wind=wind, surface_facets="all",
        polarisation=None).radiance[0]


def _low_solved(wind):
    zenith, phi, weight, least = views._cells(sun=LOW_SUN)
    # the mean over the Monte Carlo's slab
    t, share = np.polynomial.legendre.leggauss(3)
    depths, share = LOW["depth"] * (1 + t / 2), share / 2
    case = dict(a=LOW["a"], b=LOW["b"], shape="NUC 2240", sun_deg=LOW_SUN,
                depth_m=math.inf, albedo=None, wind_m_s=wind)
    f = core.field(case, 32, depths)
    far = least > _limit(f)[0]
    far[9:] = False                         # those going down
    some = np.repeat(far.ravel(), weight.size)
    got = f.radiance(zenith[some], phi[some]).radiance
    water = decision.WATER_B * decision._water() \
        + (LOW["b"] - decision.WATER_B) * decision._particles("NUC 2240")
    tool = views.Views([(math.inf, LOW["a"], water)], LOW_SUN, N_WATER,
                       depths, zenith[some], phi[some], keep=False,
                       waves=waves_tool.Waves(
                           waves_tool.slope_variance(wind))
                       ).results()["radiance"]
    return far, least, *((share @ v).reshape(-1, weight.size) @ weight
                         for v in (got, tool))


def low_sun(pool, batches=12):
    """Waves and a low sun, where the tool and the package differ: which of
    them the Monte Carlo is with."""
    solved = list(pool.map(_low_solved, LOW_WINDS))
    runs = np.array(list(pool.map(_low_run, itertools.product(
        LOW_WINDS, range(batches))))).reshape(2, batches, 18, 6)
    rows = []
    for wind, (far, least, got, tool), run in zip(LOW_WINDS, solved, runs):
        mean = run.mean(axis=0)
        se = run.std(axis=0, ddof=1) / math.sqrt(batches)
        for (j, m), one, two in zip(np.argwhere(far), got, tool):
            rows.append({
                "wind_m_s": wind, "zenith_from": 10 * j,
                "azimuth_from": 30 * m, "from_beam_deg":
                f"{least[j, m]:.1f}", "monte_carlo": f"{mean[j, m]:.6e}",
                "standard_error": f"{se[j, m]:.2e}",
                "package": f"{one:.6e}", "tool": f"{two:.6e}",
                "z": f"{(one - mean[j, m]) / se[j, m]:.2f}",
                "z_tool": f"{(two - mean[j, m]) / se[j, m]:.2f}"})
    return rows


TOWARDS = (("radiance", 0, 140.0, 135.0), ("radiance", 1, 60.0, 100.0),
           ("radiance_over_ed", 1, 140.0, 135.0),
           ("radiance_over_ed", 0, 60.0, 100.0))


def _seen(task):
    """The four quantities, one input moved."""
    wind, what, k, step = task
    f = core.three(wind, **({} if what is None else {
        what: step if k is None else {k: step}}))
    r = f.radiance([140.0, 60.0], [135.0, 100.0]).radiance
    return [float(r[q[1], int(q[2] < 90)]) / (f.ed[q[1]] if q[0].endswith(
        "ed") else 1.0) for q in TOWARDS]


def _slopes_task(task):
    wind, q = task
    return core.three(wind).sensitivity(q)


def sensitivities(pool):
    """Check 5."""
    moves = [(what, k) for what in ("a", "b", "bw") for k in range(3)] \
        + [("albedo", None), ("share", None)]
    rows, winds = [], (None, 5.0)
    slopes = dict(zip(itertools.product(winds, TOWARDS), pool.map(
        _slopes_task, itertools.product(winds, TOWARDS))))
    steps = (-2, -1, 1, 2)
    tasks = [(wind, what, k, m * 1e-3 * (0.02 if what == "bw" else 1))
             for wind in winds for what, k in moves for m in steps]
    made = dict(zip(tasks, pool.map(_seen, tasks)))
    for wind, (what, k), (i, q) in itertools.product(
            winds, moves, enumerate(TOWARDS)):
        step = 1e-3 * (0.02 if what == "bw" else 1)
        v = {m: made[wind, what, k, m * step][i] for m in steps}
        diff = (8 * (v[1] - v[-1]) - (v[2] - v[-2])) / (12 * step)
        s = slopes[wind, q]
        got = {"a": s.by_a, "b": s.by_particle_b,
               "bw": s.by_pure_water_b}.get(what)
        got = (float(got[k]) if got is not None else
               s.by_bottom_albedo if what == "albedo" else s.by_sky_share)
        rows.append({"wind_m_s": wind or "flat",
                     "quantity": " ".join(map(str, q)),
                     "input": what if k is None else f"{what} {k}",
                     "package": f"{got:.10e}", "difference": f"{diff:.10e}",
                     "off": f"{got / diff - 1:.1e}"})
    return rows


def timing():
    """Check 7: of ``radiance`` alone, the light field made before."""
    rows = []
    case = dict(a=0.1, b=0.3, shape="NUC 2240", depth_m=math.inf, albedo=None,
                reach_m=10.0, sun_deg=30.0)
    for wind, n, zenith in itertools.product((None, 5.0), (16, 32, 64),
                                             (140.0, 60.0)):
        engine.waves.cache_clear()
        f = core.field({**case, "wind_m_s": wind}, n)
        took = []
        for _ in range(3):
            t0 = time.perf_counter()
            f.radiance(zenith, 135.0)
            took.append(time.perf_counter() - t0)
        rows.append({"wind_m_s": wind or "flat", "directions": n,
                     "zenith_deg": zenith, "first_s": f"{took[0]:.2f}",
                     "after_s": f"{min(took[1:]):.2f}"})
    return rows


def same_everywhere():
    """Check 8."""
    rows = []
    for c in decision.cases()[:16]:
        f = core.field(c, core.own_directions(c) // 2)
        _, zenith, azimuth = _directions(f)
        rows.append({"numpy": np.__version__, "case": c["case"], "radiance":
                     " ".join(f"{x:.12e}" for x in f.radiance(
                         zenith, azimuth).radiance.ravel())})
    return rows


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"timing": lambda pool: timing(), "tools": against_tools,
            "within": lambda pool: within(), "sensitivity": sensitivities,
            "cells": cells, "numpy": lambda pool: same_everywhere(),
            "low_sun": low_sun, "drawn": drawn}
    for name in argv[1:] or made:
        with cf.ProcessPoolExecutor(4) as pool:
            adjoint._write(out / f"radiance_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
