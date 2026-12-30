"""Sky light in the solver with an adjoint, tools/adjoint.py: the checks and
the reports of DECISIONS.md sections 226 and 227.

    python tools/adjoint_sky.py OUT_DIR

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import itertools
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import adjoint_phase as phase  # noqa: E402
import shallow_rrs_mc as mc  # noqa: E402

import jerlov  # noqa: E402

N_WATER = 1.34
QUANTITIES = ("ed", "eu", "eo", "lu")


def cardioid(cosine):
    """L ~ 1 + 2 cos(zenith), an overcast brighter overhead."""
    return 1 + 2 * np.asarray(cosine, dtype=float)


SKIES = {"uniform": adjoint.uniform_sky, "1 + 2 cos": cardioid}


def _rel(got, want):
    return f"{got / want - 1:.2e}"


def unscattered():
    """Check 1."""
    t, w = np.polynomial.legendre.leggauss(2000)
    x, w = (t + 1) / 2, w / 2
    rows = []
    for name, sky in SKIES.items():
        s = adjoint.Solution([(math.inf, 0.2, 1e-14 * adjoint.isotropic())],
                             None, N_WATER, [0.0, 5.0], sky=sky)
        ed = s.results()["ed"]
        for z, got in zip((0.0, 5.0), ed):
            path = z / np.sqrt(1 - (1 - x ** 2) / N_WATER ** 2)
            want = 2 * math.pi * np.sum(
                w * x * adjoint.sky_radiance(sky, x)
                * (1 - adjoint.fresnel(x, 1.0, N_WATER)) * np.exp(-0.2 * path))
            rows.append({"check": "unscattered", "sky": name, "depth_m": z,
                         "quantity": "ed", "got": f"{got:.8e}",
                         "want": f"{want:.8e}", "rel": _rel(got, want)})
    return rows


def many_suns(points=60):
    """Check 2."""
    layers, albedo = adjoint.three_layers()
    depths = [0.0, 0.5, 2.0, 5.0]
    t, w = np.polynomial.legendre.leggauss(points)
    x, w = (t + 1) / 2, w / 2
    suns = [adjoint.Solution(layers, math.degrees(math.acos(c)), N_WATER,
                             depths, albedo,
                             streams=adjoint.SKY_STREAMS).results() for c in x]
    rows = []
    for name, sky in SKIES.items():
        share = 2 * math.pi * w * x * adjoint.sky_radiance(sky, x)
        got = adjoint.Solution(layers, None, N_WATER, depths, albedo,
                               sky=sky).results()
        for q in QUANTITIES:
            want = sum(p * r[q] for p, r in zip(share, suns))
            for z, g, v in zip(depths, got[q], want):
                rows.append({"check": "many suns", "sky": name, "depth_m": z,
                             "quantity": q, "got": f"{g:.8e}",
                             "want": f"{v:.8e}", "rel": _rel(g, v)})
    return rows


def directions():
    """Check 5."""
    f = adjoint.problem_functions()
    rows = []
    for streams in (8, 16, 24, 32):
        for name, sky in SKIES.items():
            worst = dict.fromkeys(QUANTITIES, 0.0)
            for kind, w in itertools.product(("rayleigh", "table2"),
                                             (0.9, 0.2)):
                one, two = (adjoint.Solution(
                    [(math.inf, 1 - w, w * f[kind])], None, N_WATER,
                    [1.0, 5.0, 10.0], streams=n, sky=sky).results()
                    for n in (streams, 2 * streams))
                for q in QUANTITIES:
                    worst[q] = max(worst[q], float(np.max(np.abs(
                        one[q] / two[q] - 1))))
            rows.append({"streams": streams, "sky": name,
                         **{q: f"{v:.2e}" for q, v in worst.items()}})
    return rows


def share_above(below, sun):
    """The sky's share of the irradiance above the surface that is ``below``
    of what enters the water."""
    grid = adjoint._Grid(adjoint.SKY_STREAMS, N_WATER, sun)
    through_sun = 2 * math.pi * grid.entry * grid.mu[grid.sun]
    through_sky = float(grid.rows["ed"][:grid.n] @ (
        grid.sky_entry * adjoint.sky_radiance(adjoint.uniform_sky,
                                              grid.sky_mu)))
    return below / through_sky / (below / through_sky
                                  + (1 - below) / through_sun)


def _rrs(a, bp, depth, sun, share, function):
    deep = math.isinf(depth)
    r = adjoint.Solution(
        [(depth, a, mc.BW * phase.water() + bp * function)], sun, N_WATER,
        [0.0], None if deep else 0.0, streams=adjoint.SKY_STREAMS,
        sky_share=share).results()
    return float(r["lu"][0] / r["ed"][0])


def stored_runs():
    """Check 3, and what the sky does to the rrs over a black bottom."""
    rows = []
    for r in phase._rows("black_bottom.csv"):
        if r["change"] != "sky":
            continue
        cell = (float(r["a"]), float(r["bp"]), float(r["depth_m"]),
                float(r["sun_deg"]))
        got = _rrs(*cell, share_above(mc.SKY_SHARE, cell[3]),
                   phase.particles(mc.STATION))
        whole = phase.particles(mc.STATION, cut=False)
        by_share = [_rrs(*cell, d, whole) for d in (0.0, 0.3, 1.0)]
        rows.append({
            "a": r["a"], "bp_over_a": r["bp_over_a"], "depth_m": r["depth_m"],
            "sun_deg": r["sun_deg"], "rrs": f"{got:.6e}",
            "monte_carlo": r["monte_carlo"],
            "standard_error": r["standard_error"],
            "z": f"{(got - float(r['monte_carlo'])) / float(r['standard_error']):.2f}",
            **{f"rrs_share_{d}": f"{v:.6e}"
               for d, v in zip(("0", "0.3", "1"), by_share)}})
    return rows


#: Check 4: a, b.
WATERS = ((0.1, 0.2), (0.2, 1.0), (0.5, 0.5))
SHARE, PHOTONS, BATCHES, SEED = 0.018, 1_000_000, 10, 2260
CUT_DEG, WAVELENGTH_NM = 0.1, 500.0


def _overcast(task):
    (a, b), batch = task
    ff = jerlov.mobley2002_fournier_forand(SHARE)
    bw = 0.002
    r = jerlov.monte_carlo_light_field(
        a, b, WAVELENGTH_NM, pure_water_b=bw, salinity_psu=35.0,
        phase_function=ff, cut_deg=CUT_DEG, refractive_index=N_WATER,
        sun_zenith_deg=None, depth_m=math.inf, bottom_albedo=None,
        depths_m=[1.0, 4.0, 8.0], slab_m=0.1, zenith_step_deg=10.0,
        azimuth_step_deg=45.0, photons=PHOTONS // 2, batches=2,
        seed=SEED + 2 * batch, wind="flat", polarisation=None)
    return np.array([r.ed, r.eu, r.e0, r.lu])


def functions():
    """Pure water's function and the particles', of b = 1, as the runs have
    them."""
    ff = jerlov.mobley2002_fournier_forand(SHARE)
    psi = np.r_[np.geomspace(1e-5, 1.0, 4000), np.linspace(1.0, 180.0, 4001)[1:]]
    p = np.asarray(ff.phase_function(psi), dtype=float)
    p[psi < CUT_DEG] = 0.0                      # as the runs have it
    own = adjoint.Vsf(np.radians(psi), p, phase.ORDER)
    psi = np.linspace(0.0, 180.0, 1801)
    v = np.asarray(jerlov.pure_water_vsf(psi, WAVELENGTH_NM,
                                         salinity_psu=35.0), dtype=float)
    pure = adjoint.Vsf(np.radians(psi), v, phase.ORDER)
    pure = (1 / pure.moments[0]) * pure
    return pure, own


def overcast_runs(workers=4):
    """Check 4: each batch is two of the function's, half as large."""
    tasks = [(w, k) for w in WATERS for k in range(BATCHES)]
    with cf.ProcessPoolExecutor(workers) as pool:
        runs = list(pool.map(_overcast, tasks))
    pure, own = functions()
    rows = []
    for i, (a, b) in enumerate(WATERS):
        some = np.array(runs[i * BATCHES:(i + 1) * BATCHES])
        mean = some.mean(axis=0)
        se = some.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        got = adjoint.Solution([(math.inf, a, 0.002 * pure
                                 + (b - 0.002) * own)], None, N_WATER,
                               [1.0, 4.0, 8.0]).results()
        for j, q in enumerate(QUANTITIES):
            for k, z in enumerate((1.0, 4.0, 8.0)):
                rows.append({
                    "a": a, "b": b, "depth_m": z, "quantity": q,
                    "adjoint_tool": f"{got[q][k]:.6e}",
                    "monte_carlo": f"{mean[j, k]:.6e}",
                    "standard_error": f"{se[j, k]:.2e}",
                    "z": f"{(got[q][k] - mean[j, k]) / se[j, k]:.2f}"})
    return rows


def slopes():
    """Check 6: by the share, and by the radiance of a patch of the sky, for
    the three results of section 222 under a sun with a sky of 0.3."""
    layers, albedo = adjoint.three_layers()
    nodes = adjoint._Grid(adjoint.SKY_STREAMS, N_WATER, 40.0).sky_mu
    pick = int(np.argmin(np.abs(nodes - 0.7)))

    def solve(share=0.3, more=0.0):
        s = adjoint.Solution(layers, 40.0, N_WATER, [0.0, 0.5, 2.0, 5.0],
                             albedo, streams=adjoint.SKY_STREAMS,
                             sky_share=share)
        if more:
            s.rhs[0] = s.rhs[0].copy()
            s.rhs[0][pick] += share * more * s.grid.sky_entry[pick]
            s.x = adjoint._block_solve(s.diag, s.below, s.above, s.rhs)
        return s, adjoint._three_results(s.results())
    base, made = solve()
    rows = []
    for j, (name, _, slope) in enumerate(made):
        grad = base.gradient(slope)
        for what, got, h in (("share", grad["sky_share"], 1e-3),
                             ("radiance", grad["sky"][pick], 1e-3)):
            at = {}
            for m in (-2, -1, 1, 2):
                change = ({"share": 0.3 + m * h} if what == "share"
                          else {"more": m * h})
                at[m] = solve(**change)[1][j][1]
            diff = (8 * (at[1] - at[-1]) - (at[2] - at[-2])) / (12 * h)
            rows.append({"result": name, "input": what,
                         "adjoint": f"{got:.10e}", "difference":
                         f"{diff:.10e}", "rel": _rel(got, diff)})
    return rows


def deep_water():
    """What the sky does to Kd over the first 10 percent of light and to rrs
    in deep water, by the share of the sky."""
    rows = []
    function = phase.particles(mc.STATION, cut=False)
    for a, ratio, sun, share in itertools.product(
            (0.05, 0.2), (3.0, 30.0), (30.0, 60.0), (0.0, 0.3, 1.0)):
        layer = [(math.inf, a, mc.BW * phase.water() + ratio * a * function)]
        s = adjoint.Solution(layer, sun, N_WATER, [0.0, 1.0 / a],
                             streams=adjoint.SKY_STREAMS,
                             sky_share=share).results()
        rows.append({"a": a, "bp_over_a": ratio, "sun_deg": sun,
                     "sky_share": share,
                     "kd_over_a": f"{math.log(s['ed'][0] / s['ed'][1]):.6f}",
                     "rrs": f"{s['lu'][0] / s['ed'][0]:.6e}"})
    return rows


def main(argv):
    if len(argv) != 1:
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    adjoint._write(out / "sky_closed.csv", unscattered() + many_suns())
    adjoint._write(out / "sky_streams.csv", directions())
    adjoint._write(out / "sky_runs.csv", stored_runs())
    adjoint._write(out / "sky_slopes.csv", slopes())
    adjoint._write(out / "sky_deep.csv", deep_water())
    adjoint._write(out / "sky_overcast.csv", overcast_runs())


if __name__ == "__main__":
    main(sys.argv[1:])
