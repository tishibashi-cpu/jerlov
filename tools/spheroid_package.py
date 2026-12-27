"""The checks of DECISIONS.md section 188 for jerlov.spheroid: the
private T matrix against tools/tmatrix.py (check 1), spheres and weak
refraction (check 2), the size quadrature (check 3) and the table
(check 4). Check 5 (the Monte Carlo) is in tools/spheroid_mc.py; check 6
(the inputs) in tests/test_spheroid.py.

    python tools/spheroid_package.py OUT_DIR
"""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import tmatrix as tm  # noqa: E402

from jerlov import _tmatrix, mie, spheroid  # noqa: E402

#: Ten cases of section 170's grid (a/b, x_v, m), the hardest sizes.
GRID_CASES = (
    (0.5, 10.0, 1.05 + 0j), (0.5, 30.0, 1.1 + 0j), (0.67, 20.0, 1.2 + 0.01j),
    (1.5, 25.0, 1.53 + 0.008j), (2.0, 30.0, 1.05 + 0j),
    (2.0, 15.0, 1.53 + 0.008j), (3.0, 10.0, 1.2 + 0.01j),
    (3.0, 20.0, 1.1 + 0j), (3.0, 30.0, 1.05 + 0j), (0.5, 25.0, 1.53 + 0.008j),
)


def _write(path, rows):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def _cm(m):
    return f"{m.real:g}{m.imag:+g}i"


def check_private(path_out, log=print):
    """Check 1: the package's T matrix and particle against the tool's
    stable EBCM, at the orders the package's convergence chooses."""
    rows = []
    for eps, x, m in GRID_CASES:
        nmax, nt, ng = _tmatrix.converge(eps, x, m, ddelt=spheroid._DDELT,
                                         equal="volume")
        tool = tm.converge(eps, x, m, ddelt=spheroid._DDELT, equal="volume",
                           method="stable")
        a = _tmatrix.t_matrix_stable(eps, x, m, nmax, ng, "volume")
        b = tm.t_matrix(eps, x, m, nmax, ng, "volume", method="stable")
        scale = max(float(np.max(np.abs(blk[k]))) for blk in b
                    for k in ("T11", "T12", "T21", "T22"))
        dt = max(float(np.max(np.abs(p[k] - q[k]))) for p, q in zip(a, b)
                 for k in ("T11", "T12", "T21", "T22")) / scale
        ce, cs, d, _ = spheroid._particle(eps, x, m)
        p = tm.particle(eps, x, m, equal="volume", nmax=nmax, ng=ng,
                        ntilde=nmax, method="stable")
        c1 = _tmatrix.expansion(d, cs, nmax)
        c2 = tm.expansion(p["d"], p["csca"], nmax)
        dc = max(float(np.max(np.abs(c1[k] - c2[k]))) for k in c1)
        row = {"eps": eps, "x": x, "m": _cm(m), "nmax": nmax, "ng": ng,
               "same_orders_as_tool": (nmax, nt, ng) == tool,
               "t_rel": f"{dt:.3e}",
               "cext_rel": f"{ce / p['cext'] - 1:.3e}",
               "csca_rel": f"{cs / p['csca'] - 1:.3e}",
               "coef_abs": f"{dc:.3e}"}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


def _compare(a, b):
    """The largest differences of two MieScattering-like results: cross
    sections and g relative, the phase function relative above 0.1
    degree, the matrix ratios absolute (that is, of F11)."""
    sel = a.angles_deg > 0.1
    pa, pb = a.phase_values[sel], b.phase_values[sel]
    out = {
        "cext": a.extinction_cross_section_um2 / b.extinction_cross_section_um2 - 1,
        "csca": a.scattering_cross_section_um2 / b.scattering_cross_section_um2 - 1,
        "g": a.asymmetry_factor / b.asymmetry_factor - 1,
        "bb": a.backscatter_ratio / b.backscatter_ratio - 1,
        "phase": float(np.max(np.abs(pa / pb - 1))),
        "matrix": max(float(np.max(np.abs(getattr(a.matrix, k)[sel]
                                          - getattr(b.matrix, k)[sel])))
                      for k in ("f12", "f22", "f33", "f34", "f44")),
    }
    return out


def check_spheres(path_out, log=print):
    """Check 2a: a / b = 1 against mie_junge and mie_lognormal."""
    rows = []
    for law, kw in (("junge", dict(slope=4.0, r_min_um=0.05, r_max_um=1.0)),
                    ("lognormal", dict(r_mode_um=0.2, sigma=0.3))):
        for m in (1.05 + 0j, 1.2 + 0.005j):
            common = dict(refractive_index=m, medium_refractive_index=1.34, **kw)
            if law == "junge":
                s = spheroid.spheroid_junge(550.0, aspect_ratio=1.0, **common)
                r = mie.mie_junge(550.0, **common)
            else:
                s = spheroid.spheroid_lognormal(550.0, aspect_ratio=1.0, **common)
                r = mie.mie_lognormal(550.0, **common)
            d = _compare(s, r)
            row = {"law": law, "m": _cm(m), **{k: f"{v:.3e}" for k, v in d.items()}}
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


def check_weak(path_out, log=print):
    """Check 2b: m = 1.01 and 1.03 at a / b 0.5 and 3, x_v 5 and 30: the
    convergence settles, C_ext = C_sca, and stable against classic where
    classic converges (the D sums' expansion coefficients)."""
    rows = []
    for m in (1.01 + 0j, 1.03 + 0j):
        for eps in (0.5, 3.0):
            for x in (5.0, 30.0):
                ce, cs, d, nmax = spheroid._particle(eps, x, m)
                c1 = _tmatrix.expansion(d, cs, nmax)
                row = {"m": _cm(m), "eps": eps, "x": x, "nmax": nmax,
                       "cext_minus_csca_rel": f"{(ce - cs) / ce:.3e}"}
                try:
                    nm, _, ng = tm.converge(eps, x, m, ddelt=spheroid._DDELT,
                                            equal="volume")
                    p = tm.particle(eps, x, m, equal="volume", nmax=nm, ng=ng,
                                    ntilde=nm)
                    c2 = tm.expansion(p["d"], p["csca"], nm)
                    n = min(len(c1["alpha1"]), len(c2["alpha1"]))
                    dc = max(float(np.max(np.abs(c1[k][:n] - c2[k][:n])))
                             for k in c1)
                    row["classic_coef_abs"] = f"{dc:.3e}"
                except RuntimeError as e:
                    row["classic_coef_abs"] = f"not converged ({e})"
                rows.append(row)
                log(row)
                _write(path_out, rows)
    return rows


QUAD_LAWS = (("junge", dict(slope=4.0, r_min_um=0.05, r_max_um=1.5)),
             ("lognormal", dict(r_mode_um=0.2, sigma=0.3)))


def check_quadrature(path_out, log=print):
    """Check 3: the package's nodes against twice as many."""
    rows = []
    for law, kw in QUAD_LAWS:
        for eps in (0.5, 2.0):
            for m in (1.05 + 0j, 1.2 + 0.005j):
                common = dict(aspect_ratio=eps, refractive_index=m,
                              medium_refractive_index=1.34, **kw)
                f = (spheroid.spheroid_junge if law == "junge"
                     else spheroid.spheroid_lognormal)
                a = f(550.0, **common)
                lam, mm, n_med = 550.0, m, 1.34
                k = 2 * math.pi * n_med / (lam * 1e-3)
                if law == "junge":
                    lo, hi = math.log(kw["r_min_um"]), math.log(kw["r_max_um"])
                    dens = lambda r, nu=kw["slope"]: r ** -nu  # noqa: E731
                else:
                    w = spheroid._LOGNORMAL_WIDTH * kw["sigma"]
                    lo = math.log(kw["r_mode_um"]) - w
                    hi = math.log(kw["r_mode_um"]) + w

                    def dens(r, rm=kw["r_mode_um"], sg=kw["sigma"]):
                        b = np.log(r / rm) / sg
                        return np.exp(-b * b / 2) / (r * sg * math.sqrt(2 * math.pi))
                b = spheroid._sum(lo, hi, dens, lam, mm, n_med, ((eps, 1.0),),
                                  dict(a.inputs), nodes_per_e=2 * spheroid._NODES_PER_E)
                d = _compare(a, b)
                row = {"law": law, "eps": eps, "m": _cm(m),
                       "nodes": a.inputs["nodes"], "x_max": f"{k * math.exp(hi):.2f}",
                       **{key: f"{v:.3e}" for key, v in d.items()}}
                rows.append(row)
                log(row)
                _write(path_out, rows)
    return rows


def check_table(path_out, log=print):
    """Check 4: for check 3's Junge law, a / b 0.5 and 2, m 1.05 and 1.2 +
    0.005i: cumulative(180) = 1 and mean_cosine() within 1e-3 of the
    asymmetry factor (the matrix is accepted by being built)."""
    rows = []
    kw = dict(QUAD_LAWS[0][1])
    for eps in (0.5, 2.0):
        for m in (1.05 + 0j, 1.2 + 0.005j):
            s = spheroid.spheroid_junge(550.0, aspect_ratio=eps, refractive_index=m,
                                        medium_refractive_index=1.34, **kw)
            row = {"eps": eps, "m": _cm(m),
                   "cumulative_180_minus_1": f"{float(s.cumulative(180.0)) - 1:.3e}",
                   "mean_cosine_minus_g": f"{s.mean_cosine() - s.asymmetry_factor:.3e}",
                   "g": f"{s.asymmetry_factor:.6f}",
                   "backscatter_ratio": f"{s.backscatter_ratio:.6g}"}
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


if __name__ == "__main__":
    out = pathlib.Path(sys.argv[-1])
    check_private(out / "private.csv")
    check_spheres(out / "spheres.csv")
    check_weak(out / "weak.csv")
    check_quadrature(out / "quadrature.csv")
    check_table(out / "table.csv")


# -- section 191: beyond x_v 30 for soft particles ------------------------------

SOFT_CASES = tuple((1.05 + 0j, eps, x) for eps in (0.5, 2.0, 3.0)
                   for x in (40.0, 50.0, 60.0)) + tuple(
    (m, eps, 60.0) for m in (1.05 + 0.005j, 1.01 + 0j) for eps in (0.5, 2.0, 3.0))
# Added once the cases above settled the limit at x_v 40 (section 192).
SOFT_CASES_40 = tuple((m, eps, 40.0) for m in (1.05 + 0.005j, 1.01 + 0j)
                      for eps in (0.5, 2.0, 3.0))


def check_soft(path_out, cases=SOFT_CASES, log=print):
    """Check B of section 191: the package's particle (its own orders)
    against the tool's stable EBCM in double-double at those orders."""
    import time
    rows = []
    for m, eps, x in cases:
        t0 = time.perf_counter()
        try:
            nmax, _, ng = _tmatrix.converge(eps, x, m, ddelt=spheroid._DDELT,
                                            equal="volume")
        except RuntimeError:
            row = {"m": _cm(m), "eps": eps, "x": x, "nmax": "", "ng": "",
                   "rel_cext": "", "rel_csca": "", "coef_abs": "",
                   "seconds_package": f"{time.perf_counter() - t0:.0f}",
                   "seconds_double_double": "", "note": "did not converge"}
            rows.append(row)
            log(row)
            _write(path_out, rows)
            continue
        ce, cs, d, _ = spheroid._particle(eps, x, m)
        t1 = time.perf_counter()
        p = tm.particle(eps, x, m, equal="volume", nmax=nmax, ng=ng, ntilde=nmax,
                        method="stable", precision="double-double")
        t2 = time.perf_counter()
        c1 = _tmatrix.expansion(d, cs, nmax)
        c2 = tm.expansion(p["d"], p["csca"], nmax)
        dc = max(float(np.max(np.abs(c1[k] - c2[k]))) for k in c1)
        row = {"m": _cm(m), "eps": eps, "x": x, "nmax": nmax, "ng": ng,
               "rel_cext": f"{ce / p['cext'] - 1:.3e}",
               "rel_csca": f"{cs / p['csca'] - 1:.3e}",
               "coef_abs": f"{dc:.3e}",
               "seconds_package": f"{t1 - t0:.0f}",
               "seconds_double_double": f"{t2 - t1:.0f}", "note": ""}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


# -- section 219: where the package's particles converge ------------------------

REACH_EPS = (0.5, 0.67, 1.0, 1.5, 2.0, 3.0)
REACH_N = (1.05, 1.1, 1.15, 1.2, 1.3, 1.4, 1.53)
REACH_K = (0.0, 0.005, 0.01)
REACH_X = (10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0)


def _reach_row(case):
    """Whether the package's convergence procedure settles, and its order."""
    import time
    eps, m, x = case
    t0 = time.perf_counter()
    try:
        nmax, _, _ = _tmatrix.converge(eps, x, m, ddelt=spheroid._DDELT,
                                       equal="volume")
    except RuntimeError:
        nmax = ""
    return {"eps": f"{eps:g}", "n": f"{m.real:g}", "k": f"{m.imag:g}",
            "x": f"{x:g}", "nmax": nmax,
            "seconds": f"{time.perf_counter() - t0:.1f}"}


def check_reach(path_out, cases=None, workers=4):
    """Section 219, 1 and 3: one process a particle; set
    OPENBLAS_NUM_THREADS=1."""
    import multiprocessing
    if cases is None:
        cases = [(e, complex(n, k), x) for e in REACH_EPS for n in REACH_N
                 for k in REACH_K for x in REACH_X]
    with multiprocessing.Pool(workers) as pool:
        rows = pool.map(_reach_row, cases, chunksize=1)
    _write(path_out, rows)
    return rows


#: Section 221: the largest real index and the size every shape reached.
REACH = ((1.2, 30.0), (1.3, 27.5), (1.4, 22.5), (1.53, 20.0))


def edge_cases(rows):
    """Section 219, 2: for every shape and index with a failure the largest
    size below the first, and any size that converged beyond it (added after
    the map was seen); x_v 30 at n 1.2 besides."""
    by = {}
    for r in rows:
        by.setdefault((float(r["eps"]), complex(float(r["n"]), float(r["k"]))),
                      []).append((float(r["x"]), r["nmax"] != ""))
    cases = []
    for (eps, m), sizes in by.items():
        failed = [x for x, ok in sizes if not ok]
        if failed:
            good = [x for x, ok in sizes if ok]
            cases.append((m, eps, max(x for x in good if x < failed[0])))
            cases += [(m, eps, x) for x in good if x > failed[0]]
    return cases + [(1.2 + 0.01j, eps, 30.0) for eps in (0.5, 2.0, 3.0)]


def random_cases(n=200, seed=219):
    """Section 219, 3: shapes, indices and sizes off the grid, the sizes from
    half the one given for the index up to it."""
    rng = np.random.default_rng(seed)
    cases = []
    for _ in range(n):
        eps = math.exp(rng.uniform(math.log(0.5), math.log(3.0)))
        re, im = rng.uniform(1.06, 1.53), rng.uniform(0.0, 0.01)
        limit = next(x for top, x in REACH if re <= top)
        cases.append((round(eps, 3), complex(round(re, 3), round(im, 4)),
                      round(limit * rng.uniform(0.5, 1.0), 2)))
    return cases


def _edge_row(case):
    """The package's particle against double-double at the same orders. The
    last two, F11 at every half degree and the backscattered fraction, were
    added after the first coefficients were seen."""
    m, eps, x = case
    ce, cs, d, nmax = spheroid._particle(eps, x, m)
    ng = _tmatrix.converge(eps, x, m, ddelt=spheroid._DDELT,
                           equal="volume")[2]
    p = tm.particle(eps, x, m, equal="volume", nmax=nmax, ng=ng, ntilde=nmax,
                    method="stable", precision="double-double")
    got = _tmatrix.expansion(d, cs, nmax)
    want = tm.expansion(p["d"], p["csca"], nmax)
    coef = max(float(np.max(np.abs(got[k] - want[k]))) for k in got)
    th = np.linspace(0.0, 180.0, 361)
    f, g = (_tmatrix.scattering_matrix_elements(c, th)["f11"]
            for c in (got, want))
    back = tm.backscatter_ratio(got) / tm.backscatter_ratio(want) - 1
    return {"eps": f"{eps:g}", "n": f"{m.real:g}", "k": f"{m.imag:g}",
            "x": f"{x:g}", "nmax": nmax, "ng": ng,
            "rel_cext": f"{ce / p['cext'] - 1:.3e}",
            "rel_csca": f"{cs / p['csca'] - 1:.3e}", "coef_abs": f"{coef:.3e}",
            "rel_f11": f"{float(np.max(np.abs(f / g - 1))):.3e}",
            "rel_back": f"{back:.3e}"}


def check_edge(path_out, rows, workers=4):
    import multiprocessing
    with multiprocessing.Pool(workers) as pool:
        out = []
        for row in pool.imap(_edge_row, edge_cases(rows), chunksize=1):
            out.append(row)
            _write(path_out, out)
    return out
