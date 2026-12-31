"""What an uncertain a and b do to Kd and rrs, by the solver with an adjoint,
tools/adjoint.py: DECISIONS.md sections 232 and 233.

    OPENBLAS_NUM_THREADS=1 python tools/adjoint_error.py OUT_DIR [CHECK]

``spread`` takes a solution, the results wanted with their slopes, the standard
deviations of the inputs and their correlations, and gives the results'. It is of
first order: the covariance of the results is J C J^T, C that of the inputs and J
the derivatives. The correlations have no default, since only who measured a and
b knows them (section 26).

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import collections
import concurrent.futures as cf
import csv
import dataclasses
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


@dataclasses.dataclass(frozen=True)
class Spread:
    """What ``spread`` gives; rows are results, columns inputs."""

    results: tuple                  # their names
    inputs: tuple
    values: np.ndarray
    slopes: np.ndarray              # d result / d input
    covariance: np.ndarray          # of the results
    parts: np.ndarray               # the deviation each input alone would give

    @property
    def deviation(self):
        return np.sqrt(np.clip(np.diag(self.covariance), 0, None))

    @property
    def relative(self):
        """Of the results' logarithms, to first order."""
        return self.deviation / np.abs(self.values)

    @property
    def correlation(self):
        d = self.deviation
        return self.covariance / np.outer(d, d)


def spread(solution, results, deviations, correlation, particles=()):
    """The standard deviations of ``results`` = {name: (value, slopes)}, the
    slopes as ``Solution.gradient`` takes them, for ``deviations`` = {input:
    standard deviation}. An input is ("a", layer), ("b", layer), the
    scattering of ``particles[layer]``, a Vsf of b = 1, or "albedo".
    ``correlation`` is the matrix of the inputs' correlations, in the order of
    ``deviations``; it has to be given."""
    inputs = tuple(deviations)
    sigma = np.array([float(deviations[k]) for k in inputs])
    if not (np.all(np.isfinite(sigma)) and np.all(sigma >= 0)):
        raise ValueError("standard deviations are finite and not negative")
    if correlation is None:
        raise jerlov.MissingQuantityError(
            "the inputs' correlations are needed: only who measured them "
            "knows them (DECISIONS.md section 26)")
    r = np.asarray(correlation, dtype=float)
    if r.shape != (sigma.size, sigma.size):
        raise ValueError(f"the correlation is {sigma.size} by {sigma.size}, "
                         "in the order of the deviations")
    if not (np.allclose(r, r.T, atol=1e-12)
            and np.allclose(np.diag(r), 1, atol=1e-12)
            and np.linalg.eigvalsh(r).min() > -1e-10):
        raise ValueError("not a correlation matrix: symmetric, 1 on the "
                         "diagonal and without a negative eigenvalue")
    slopes = np.empty((len(results), sigma.size))
    for i, (_, slope) in enumerate(results.values()):
        grad = solution.gradient(slope)
        for j, key in enumerate(inputs):
            if key == "albedo":
                slopes[i, j] = grad["albedo"]
            elif key[0] == "a":
                slopes[i, j] = grad["a"][key[1]]
            elif key[0] == "b":
                slopes[i, j] = adjoint.by_vsf(grad, key[1], particles[key[1]])
            else:
                raise ValueError(f"no input {key!r}")
    each = slopes * sigma
    return Spread(tuple(results), inputs,
                  np.array([v for v, _ in results.values()]), slopes,
                  each @ r @ each.T, np.abs(each))


# -- the water of the checks -------------------------------------------------------

SUN, N_WATER, DEEP_M, SALINITY = 30.0, 1.34, 10.0, 35.0


def kd_and_rrs(solution):
    """``results`` for ``spread``: Kd over the depths 0 to the second, and rrs
    just below the surface."""
    r = solution.results()
    ed, lu, z = r["ed"], r["lu"], solution.depths
    unit = np.eye(z.size)
    return {"kd": (math.log(ed[0] / ed[1]) / z[1],
                   {"ed": (unit[0] / ed[0] - unit[1] / ed[1]) / z[1]}),
            "rrs": (lu[0] / ed[0], {"lu": unit[0] / ed[0],
                                    "ed": -unit[0] * lu[0] / ed[0] ** 2})}


def water_b(wavelength_nm):
    return float(jerlov.pure_water_scattering(wavelength_nm,
                                              salinity_psu=SALINITY))


def solve(a, b, wavelength_nm, station=mc.STATION):
    """Deep water with this a and total b."""
    bw = water_b(wavelength_nm)
    return adjoint.Solution(
        [(math.inf, a, bw * phase.water()
          + (b - bw) * phase.particles(station, cut=False))],
        SUN, N_WATER, [0.0, DEEP_M])


def values(task):
    return [v for v, _ in kd_and_rrs(solve(*task)).values()]


def first_order(a, b, wavelength_nm, da, db, r):
    s = solve(a, b, wavelength_nm)
    return spread(s, kd_and_rrs(s), {("a", 0): da, ("b", 0): db},
                  [[1, r], [r, 1]], [phase.particles(mc.STATION, cut=False)])


# -- the checks of section 232 -----------------------------------------------------

def algebra():
    """Check 1, in three layers."""
    layers, _ = adjoint.three_layers()
    unit = [(1 / vsf.moments[0]) * vsf for _, _, vsf in layers]
    s = adjoint._three()
    wanted = {name: (v, slope)
              for name, v, slope in adjoint._three_results(s.results())}
    a = np.array([x[1] for x in layers])
    b = np.array([x[2].moments[0] for x in layers])
    sigma = {**{("a", i): 0.1 * v for i, v in enumerate(a)},
             **{("b", i): 0.2 * v for i, v in enumerate(b)}, "albedo": 0.03}
    n = len(sigma)
    whole = spread(s, wanted, sigma, np.ones((n, n)), unit)
    none = spread(s, wanted, sigma, np.eye(n), unit)

    def along(t):
        moved = [(h, x * (1 + 0.1 * t), (1 + 0.2 * t) * vsf)
                 for h, x, vsf in layers]
        return [v for _, v, _ in adjoint._three_results(adjoint.Solution(
            moved, 40.0, N_WATER, [0.0, 0.5, 2.0, 5.0], 0.3 + 0.03 * t
        ).results())]
    h = 1e-3
    at = {m: np.array(along(m * h)) for m in (-2, -1, 1, 2)}
    diff = np.abs(8 * (at[1] - at[-1]) - (at[2] - at[-2])) / (12 * h)
    rows = []
    for i, name in enumerate(wanted):
        for case, got, want in (
                ("wholly correlated", whole.deviation[i], diff[i]),
                ("none", none.deviation[i],
                 math.sqrt(np.sum(none.parts[i] ** 2)))):
            rows.append({"result": name, "correlation": case,
                         "got": f"{got:.10e}", "want": f"{want:.10e}",
                         "rel": f"{got / want - 1:.2e}"})
    return rows


DRAWS, SEED = 10_000, 2320
SAMPLED = ("III", 488.0)


def _mean_water():
    with open(HERE.parent / "jerlov" / "data" / "williamson2022_measured.csv",
              newline="") as fh:
        v = {r["quantity"]: float(r["value_per_m"])
             for r in csv.DictReader(fh)
             if (r["water_type"], float(r["wavelength_nm"])) == SAMPLED}
    return v["a"], v["b"]


def sampling(pool):
    """Check 2."""
    a, b = _mean_water()
    rows = []
    for size, r in itertools.product((0.05, 0.1, 0.2, 0.3), (-0.5, 0.0, 0.8)):
        x = np.random.default_rng(SEED).standard_normal((DRAWS, 2))
        x[:, 1] = r * x[:, 0] + math.sqrt(1 - r * r) * x[:, 1]
        a_s, b_s = a * (1 + size * x[:, 0]), b * (1 + size * x[:, 1])
        ok = (a_s > 0.001) & (b_s > water_b(SAMPLED[1]))
        drawn = np.array(list(pool.map(
            values, [(p, q, SAMPLED[1]) for p, q in zip(a_s[ok], b_s[ok])],
            chunksize=200)))
        got = first_order(a, b, SAMPLED[1], size * a, size * b, r)
        for j, name in enumerate(got.results):
            v = drawn[:, j]
            rows.append({
                "relative_deviation": size, "correlation": r, "result": name,
                "left_out": int(np.sum(~ok)),
                "first_order": f"{got.deviation[j]:.6e}",
                "sampled": f"{v.std(ddof=1):.6e}",
                "ratio": f"{got.deviation[j] / v.std(ddof=1):.4f}",
                "mean_over_value": f"{v.mean() / got.values[j]:.4f}"})
    return rows


LEAST = 20


def _campaigns():
    """{(type, wavelength): (a, b) of each campaign that can be solved}, and
    how many cannot."""
    both = collections.defaultdict(dict)
    with open(HERE.parent / "examples" / "data" / "blue_end"
              / "iop_campaigns.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            both[r["water_type"], float(r["wavelength_nm"]), r["campaign"]][
                r["quantity"]] = float(r["value"])
    out, lost = collections.defaultdict(list), collections.Counter()
    for (kind, wl, _), v in both.items():
        if len(v) == 2:
            if v["a"] > 0 and v["b"] > water_b(wl):
                out[kind, wl].append((v["a"], v["b"]))
            else:
                lost[kind, wl] += 1
    return {k: np.array(v) for k, v in sorted(out.items())
            if len(v) >= LEAST}, lost


def campaigns(pool):
    """Check 3, and the reports that go with it."""
    cells, lost = _campaigns()
    rows = []
    for (kind, wl), ab in cells.items():
        a, b = ab.mean(axis=0)
        da, db = ab.std(axis=0, ddof=1)
        r = float(np.corrcoef(ab.T)[0, 1])
        own = np.log(np.array(list(pool.map(
            values, [(p, q, wl) for p, q in ab], chunksize=5))))
        got = first_order(a, b, wl, da, db, r)
        without = first_order(a, b, wl, da, db, 0.0)
        # added after the first run: the same in the logarithms of a and b,
        # about their geometric means
        logs = np.log(ab)
        ga, gb = np.exp(logs.mean(axis=0))
        ea, eb = logs.std(axis=0, ddof=1)
        rl = float(np.corrcoef(logs.T)[0, 1])
        by_log = first_order(ga, gb, wl, ga * ea, gb * eb, rl)
        log_without = first_order(ga, gb, wl, ga * ea, gb * eb, 0.0)
        other = {s: values((a, b, wl, s)) for s in mc.OTHER_STATIONS}
        for j, name in enumerate(got.results):
            true = own[:, j].std(ddof=1)
            rows.append({
                "water_type": kind, "wavelength_nm": f"{wl:g}",
                "campaigns": len(ab), "not_solved": lost[kind, wl],
                "a": f"{a:.6f}", "a_deviation": f"{da:.6f}", "b": f"{b:.6f}",
                "b_deviation": f"{db:.6f}", "correlation": f"{r:.4f}",
                "result": name, "value": f"{got.values[j]:.6e}",
                "first_order": f"{got.relative[j]:.5f}",
                "campaigns_deviation": f"{true:.5f}",
                "ratio": f"{got.relative[j] / true:.4f}",
                "by_a": f"{got.parts[j, 0] / got.values[j]:.5f}",
                "by_b": f"{got.parts[j, 1] / got.values[j]:.5f}",
                "without_correlation": f"{without.relative[j]:.5f}",
                "log_a_deviation": f"{ea:.5f}", "log_b_deviation": f"{eb:.5f}",
                "log_correlation": f"{rl:.4f}",
                "by_logarithms": f"{by_log.relative[j]:.5f}",
                "logarithms_ratio": f"{by_log.relative[j] / true:.4f}",
                "logarithms_by_a": f"{by_log.parts[j, 0] / by_log.values[j]:.5f}",
                "logarithms_by_b": f"{by_log.parts[j, 1] / by_log.values[j]:.5f}",
                "logarithms_without_correlation":
                f"{log_without.relative[j]:.5f}",
                **{f"station_{s.replace(' ', '_')}":
                   f"{math.log(v[j] / got.values[j]):.5f}"
                   for s, v in other.items()}})
    return rows


def matched(pool):
    """The campaigns that measured Kd too."""
    cells = collections.defaultdict(list)
    with open(HERE.parent / "examples" / "data" / "blue_end" / "matched.csv",
              newline="") as fh:
        for r in csv.DictReader(fh):
            wl = float(r["CENTWAVE"])
            a, b, kd = (float(r[k]) for k in ("Val_a", "Val_b", "Val_Kd"))
            if a > 0 and b > water_b(wl) and kd > 0:
                cells[r["Jerlov"].split("_", 1)[1], wl].append((a, b, kd))
    rows = []
    for (kind, wl), v in sorted(cells.items()):
        if len(v) < LEAST:
            continue
        x = np.array(v)
        own = np.array(list(pool.map(
            values, [(p, q, wl) for p, q in x[:, :2]], chunksize=5)))[:, 0]
        one, two = np.log(x[:, 2]), np.log(own)
        rows.append({
            "water_type": kind, "wavelength_nm": f"{wl:g}", "campaigns": len(v),
            "measured_deviation": f"{one.std(ddof=1):.4f}",
            "from_a_and_b_deviation": f"{two.std(ddof=1):.4f}",
            "correlation": f"{np.corrcoef(one, two)[0, 1]:.4f}",
            "median_solved_over_measured": f"{np.median(own / x[:, 2]):.4f}",
            "ratio_deviation": f"{(two - one).std(ddof=1):.4f}"})
    return rows


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"algebra": lambda pool: algebra(), "campaigns": campaigns,
            "matched": matched, "sampling": sampling}
    with cf.ProcessPoolExecutor(4) as pool:
        for name in argv[1:] or made:
            adjoint._write(out / f"error_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
