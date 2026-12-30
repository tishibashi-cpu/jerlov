"""Which angles of the phase function set the reflectance of shallow water
over a black bottom, without noise: DECISIONS.md section 224.

The waters, stations and stored Monte Carlo runs are those of
tools/shallow_rrs_mc.py; the solver is tools/adjoint.py.

    python tools/adjoint_phase.py OUT_DIR

This is a tool for the question, not part of the package.
"""

from __future__ import annotations

import csv
import functools
import itertools
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import shallow_rrs_mc as mc  # noqa: E402

import jerlov  # noqa: E402

RUNS = HERE.parent / "examples" / "data" / "shallow_rrs_mc"
STATIONS = (mc.STATION, *mc.OTHER_STATIONS)
#: The parts of the angle, degrees.
PARTS = ((0.0, 10.0), (10.0, 90.0), (90.0, 180.0))
ORDER = 2 * adjoint.SKY_STREAMS


@functools.lru_cache(maxsize=None)
def table(station, forward="station", backward="station"):
    """Angles, the function normalised to 1, the share beyond 90 degrees and
    the share below 1 degree; each half from the station or its
    Fournier-Forand ("ff"), as mc.hybrid_phase."""
    radians, log_vsf, cumulative, total = mc.petzold_table(station)
    share = 1.0 - float(np.interp(math.pi / 2, radians, cumulative))
    ff = jerlov.mobley2002_fournier_forand(share)
    theta = np.degrees(radians)
    own = {"station": np.exp(log_vsf) / (2 * math.pi * total),
           "ff": np.asarray(ff.phase_function(theta), dtype=float)}
    below = {"station": float(np.interp(math.radians(mc.CUT_DEG), radians,
                                        cumulative)),
             "ff": float(ff.cumulative(mc.CUT_DEG))}
    p = np.where(radians <= math.pi / 2, own[forward], own[backward])
    return radians, p, share, below[forward]


@functools.lru_cache(maxsize=None)
def particles(station, forward="station", backward="station", cut=True):
    """The function as a Vsf of b = 1, or, with the runs' cut, without what is
    scattered by less than 1 degree."""
    radians, p, _, _ = table(station, forward, backward)
    if cut:
        edge = math.radians(mc.CUT_DEG)
        keep = radians > edge
        at = math.exp(np.interp(math.log(edge), np.log(radians), np.log(p)))
        radians = np.r_[0.0, edge * (1 - 1e-9), edge, radians[keep]]
        p = np.r_[0.0, 0.0, at, p[keep]]
    return adjoint.Vsf(radians, p, ORDER)


@functools.lru_cache(maxsize=None)
def water():
    psi = np.linspace(0.0, math.pi, 721)
    return adjoint.Vsf(psi, mc.water_pdf(psi), ORDER)


def solve(a, bp, depth, albedo, sun, phase):
    """The solution and its rrs just below the surface."""
    deep = math.isinf(depth)
    s = adjoint.Solution([(depth, a, mc.BW * water() + bp * phase)], sun,
                         mc.N_WATER, [0.0], None if deep else albedo)
    r = s.results()
    return s, float(r["lu"][0] / r["ed"][0])


def slope(solution):
    r = solution.results()
    ed, lu = r["ed"][0], r["lu"][0]
    return solution.gradient({"lu": [1 / ed], "ed": [-lu / ed ** 2]})


def _rows(name):
    with open(RUNS / name, newline="") as f:
        return list(csv.DictReader(f))


def against_runs():
    """Check 1."""
    out = []

    def add(source, r, station, forward, backward, bp, albedo):
        value = solve(float(r["a"]), bp, float(r["depth_m"]), albedo,
                      float(r["sun_deg"]),
                      particles(station, forward, backward))[1]
        mean, se = float(r["monte_carlo"]), float(r["standard_error"])
        out.append({"runs": source, "a": r["a"], "bp": f"{bp:g}",
                    "depth_m": r["depth_m"], "sun_deg": r["sun_deg"],
                    "albedo": albedo, "station": station, "forward": forward,
                    "backward": backward, "rrs": f"{value:.6e}",
                    "monte_carlo": r["monte_carlo"],
                    "standard_error": r["standard_error"],
                    "z": f"{(value - mean) / se:.2f}"})
    for r in _rows("monte_carlo.csv"):
        add("monte_carlo", r, mc.STATION, "station", "station",
            float(r["bp"]), float(r["albedo"]))
    for r in _rows("black_bottom.csv"):
        if r["change"] != "sky":
            add("black_bottom", r, r["change"], "station", "station",
                float(r["bp"]), 0.0)
    for r in _rows("fournier_forand.csv"):
        add("fournier_forand", r, r["station"], "ff", "ff", float(r["bp"]), 0.0)
    for r in _rows("halves.csv"):
        add("halves", r, r["station"], r["forward_from"], r["backward_from"],
            float(r["bp"]), 0.0)
    return out


#: Four of the runs furthest from the tool: a, bp, depth, sun, station, the
#: halves (section 225).
FAR = ((0.05, 0.197398, 1.0, 0.0, "HAOCE 11", "ff", "ff"),
       (0.2, 0.6, 1.0, 30.0, "NUC 2240", "ff", "ff"),
       (0.2, 0.789592, 1.0, 30.0, "HAOCE 11", "station", "ff"),
       (0.2, 0.06, 1.0, 0.0, "NUC 2240", "station", "station"))
SEEDS = tuple(1000 * k + 7 for k in range(1, 17))


def _far_run(task):
    (a, bp, depth, sun, station, forward, backward), seed = task
    ff = jerlov.mobley2002_fournier_forand(table(station)[2])
    if forward != backward:
        phase = mc.hybrid_phase(station, ff, forward)
    elif forward == "ff":
        phase = mc.fournier_forand_phase(ff)
    else:
        phase = mc.petzold_phase(station)
    return mc.rrs(a, bp, mc.BW, depth, 0.0, sun, phase, seed=seed)


def other_seeds():
    """Those four again with other random numbers, sixteen times each."""
    rows = []
    for case in FAR:
        runs = np.array([_far_run((case, seed)) for seed in SEEDS])
        a, bp, depth, sun, station, forward, backward = case
        value = solve(a, bp, depth, 0.0, sun,
                      particles(station, forward, backward))[1]
        rows.append({
            "a": a, "bp": bp, "depth_m": depth, "sun_deg": sun,
            "station": station, "forward": forward, "backward": backward,
            "rrs": f"{value:.6e}", "monte_carlo": f"{runs[:, 0].mean():.6e}",
            "standard_error":
            f"{runs[:, 0].std(ddof=1) / math.sqrt(len(SEEDS)):.2e}",
            "one_run_scatter": f"{runs[:, 0].std(ddof=1):.2e}"})
    return rows


def shares(solution, grad, bp, phase, points=40):
    """The change of rrs for a change of the logarithm of the
    particles' function in each part of the angle, and at the one angle of
    single scattering."""
    t, w = np.polynomial.legendre.leggauss(points)
    radians, p = phase.parts[0][1], phase.parts[0][2]
    out = []
    for lo, hi in PARTS:
        inside = radians[(radians > math.radians(lo))
                         & (radians < math.radians(hi))][::20]
        edges = np.r_[math.radians(lo), inside, math.radians(hi)]
        half = np.diff(edges) / 2
        x = (edges[:-1] + half)[:, None] + half[:, None] * t[None, :]
        k = adjoint.kernel(grad, 0, np.degrees(x))
        out.append(float(np.sum(k * bp * np.interp(x, radians, p) * 2 * math.pi
                                * np.sin(x) * half[:, None] * w)))
    single = bp * phase.at(solution.grid.single) * grad["single"][0]
    return out, float(single)


def pairs():
    """Checks 2 to 5: a row a cell and station."""
    base = table(mc.STATION)[2]
    rows = []
    for a, ratio, depth, sun in itertools.product(
            mc.DARK_A, mc.DARK_BP_OVER_A, mc.DARK_DEPTHS, mc.SUNS):
        for station in STATIONS:
            bp = base * ratio * a / table(station)[2]
            val = {}
            for f, b in itertools.product(("station", "ff"), repeat=2):
                val[f, b] = solve(a, bp, depth, 0.0, sun,
                                  particles(station, f, b, cut=False))
            own = particles(station, cut=False)
            other = particles(station, "ff", "ff", cut=False)
            s, f = val["station", "station"][1], val["ff", "ff"][1]
            h1, h2 = val["station", "ff"][1], val["ff", "station"][1]
            mid = solve(a, bp, depth, 0.0, sun, 0.5 * own + 0.5 * other)[0]
            g = slope(mid)
            step = bp * own + (-bp) * other
            m = g["moments"][0]
            told = float(m @ step.moments[:m.size]
                         + g["single"][0] * step.at(mid.grid.single))
            here = val["station", "station"][0]
            parts, single = shares(here, slope(here), bp, own)
            at = here.grid.single
            rows.append({
                "a": a, "bp_over_a": ratio, "depth_m": depth, "sun_deg": sun,
                "station": station, "rrs_station": f"{s:.8e}",
                "rrs_ff": f"{f:.8e}", "rrs_h1": f"{h1:.8e}",
                "rrs_h2": f"{h2:.8e}",
                "backward": f"{(math.log(s / h1) + math.log(h2 / f)) / 2:.6f}",
                "forward": f"{(math.log(s / h2) + math.log(h1 / f)) / 2:.6f}",
                "ln_p_ratio": f"{math.log(own.at(at) / other.at(at)):.6f}",
                "told_by_kernel": f"{told:.8e}",
                "to_10": f"{parts[0] / s:.6f}", "to_90": f"{parts[1] / s:.6f}",
                "to_180": f"{parts[2] / s:.6f}", "single": f"{single / s:.6f}",
                "rrs_cut": f"{solve(a, bp, depth, 0.0, sun, particles(station))[1]:.8e}"})
    return rows


def main(argv):
    if len(argv) != 1:
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    adjoint._write(out / "phase_runs.csv", against_runs())
    adjoint._write(out / "phase_pairs.csv", pairs())
    adjoint._write(out / "phase_seeds.csv", other_seeds())


if __name__ == "__main__":
    main(sys.argv[1:])
