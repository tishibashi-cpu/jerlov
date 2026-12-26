"""How fine a table of large soft spheroids has to be: step 1 of DECISIONS.md
section 210, with the settings of section 211.

    python tools/table_grid.py run-tmatrix|run-wave|run-mie STORE [WORKERS]
    python tools/table_grid.py compare STORE

The runs keep one file a particle in STORE and go on from what is there; run
them with OPENBLAS_NUM_THREADS=1. compare writes
examples/data/large/table_*.csv. This is a tool for the checks, not part of
the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import itertools
import math
import pathlib

import numpy as np

import forward_wave
import tmatrix

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "large"

SHAPES, SHAPE_TESTS = (0.5, 0.7, 1.0, 1.5, 2.0, 3.0), (0.6, 1.2, 2.5)
REAL, REAL_TESTS = (1.01, 1.03, 1.05), (1.02, 1.04)
IMAG, IMAG_TESTS = (0.0, 0.0015, 0.005), (0.0005, 0.002)
SOME_SHAPES = (0.5, 1.5, 3.0)
SIZE_SHAPES = (0.5, 2.0, 3.0)
SIZE_INDICES = ((1.01, 0.0), (1.05, 0.0), (1.05, 0.005))
TILTS = 24
SLOPES = (3.5, 4.0, 4.5)
ELEMENTS = ("f11", "f12", "f22", "f33", "f34", "f44")

# the top of the sizes and the steps of 1 / 64 in ln x down from it
RANGES = {"tmatrix": (40.0, 48), "wave": (100.0, 58), "mie": (100.0, 58)}

LIMITS = {"cext": 0.005, "one_minus_g": 0.025, "back": 0.05,
          "band_140_180": 0.05, "ratio": 0.02}


def size(kind, i):
    """The size parameter i steps of 1 / 64 in ln x below the top."""
    return RANGES[kind][0] * math.exp(-i / 64)


def angles(n=200):
    """Cosines and weights, Gauss-Legendre in the angle on 0-10, 10-90,
    90-140 and 140-180 degrees; the weights are those of d(cos)."""
    t, w = (np.asarray(v) for v in tmatrix.gauss_legendre(n))
    e = np.radians([0.0, 10.0, 90.0, 140.0, 180.0])
    th = np.concatenate([a + (t + 1) / 2 * (b - a)
                         for a, b in itertools.pairwise(e)])
    wt = np.concatenate([w * (b - a) / 2 for a, b in itertools.pairwise(e)])
    return np.cos(th), wt * np.sin(th)


MU, W = angles()


def _tmatrix_one(eps, n, k, i):
    from jerlov import _tmatrix, spheroid
    cext, csca, d, nt = spheroid._particle(eps, size("tmatrix", i),
                                           complex(n, k))
    f = _tmatrix.scattering_matrix_elements(
        _tmatrix.expansion(d, csca, nt), np.degrees(np.arccos(MU)))
    return np.concatenate([[cext], *(csca * f[e] for e in ELEMENTS)])


def _wave_one(eps, n, k, i):
    x = size("wave", i)
    if eps == 1.0:
        import mie
        return np.array([mie.sphere(x, complex(n, -k))["qext"]
                         * math.pi * x * x])
    return np.array([forward_wave.random_orientation(
        eps, x, complex(n, k), TILTS)["cext"]])


def _mie_one(eps, n, k, i):
    import mie
    x = size("mie", i)
    r = mie.sphere(x, complex(n, -k), MU)
    s1, s2 = r["s1"], r["s2"]
    p, q = abs(s1) ** 2, abs(s2) ** 2
    c = s2 * np.conj(s1)
    f11 = (p + q) / 2
    # normalised as the others, C_sca F with F11's mean over the sphere 1
    return np.concatenate([[r["qext"] * math.pi * x * x],
                           *(4 * math.pi * v for v in (
                               f11, (q - p) / 2, f11, c.real, c.imag,
                               c.real))])


def _name(eps, n, k, i):
    return f"{eps:g}_{n:g}_{k:g}_{i}.npy"


def _job(job):
    kind, store, key = job
    path = pathlib.Path(store) / kind / _name(*key)
    if not path.exists():
        value = globals()[f"_{kind}_one"](*key)
        part = path.with_suffix(".part.npy")
        np.save(part, value)
        part.replace(path)
    return key


def cases(kind):
    """The (a/b, n, k, i) of section 211."""
    top = RANGES[kind][1]
    every = range(0, top + 1, 2)
    eighth = range(0, top + 1, 8)
    out = {}

    def add(shapes, reals, imags, steps):
        for key in itertools.product(shapes, reals, imags, steps):
            out[key] = None

    if kind == "mie":
        add((1.0,), (1.01, 1.05), (0.0, 0.005), range(top + 1))
        add((1.0,), REAL + REAL_TESTS, IMAG + IMAG_TESTS, eighth)
        return list(out)
    for n, k in SIZE_INDICES:
        add(SIZE_SHAPES, (n,), (k,), every)
    if kind == "tmatrix":
        add(SIZE_SHAPES, (1.05,), (0.0,), range(top + 1))
        add(SHAPES, REAL, IMAG, eighth)
        add(SHAPE_TESTS, REAL_TESTS, IMAG_TESTS, eighth)
    ends_n, ends_k = (REAL[0], REAL[-1]), (IMAG[0], IMAG[-1])
    add(SOME_SHAPES, REAL + REAL_TESTS, ends_k, eighth)
    add(SOME_SHAPES, ends_n, IMAG + IMAG_TESTS, eighth)
    add(SHAPES + SHAPE_TESTS, ends_n, ends_k, eighth)
    return list(out)


def run(kind, store, workers=4, log=print):
    (pathlib.Path(store) / kind).mkdir(parents=True, exist_ok=True)
    todo = sorted(cases(kind), key=lambda key: key[3])     # the large first
    with cf.ProcessPoolExecutor(workers) as pool:
        for j, key in enumerate(pool.map(
                _job, [(kind, str(store), key) for key in todo]), 1):
            if j % 50 == 0 or j == len(todo):
                log(f"{kind} {j}/{len(todo)} {key}", flush=True)


# -- interpolation ------------------------------------------------------------

def weights(nodes, at, points):
    """Lagrange's weights at ``at`` through the ``points`` nearest nodes
    around it (all, if there are fewer), as {node's position: weight}."""
    nodes = np.asarray(nodes, dtype=float)
    points = min(points, len(nodes))
    after = int(np.searchsorted(nodes, at))
    first = min(max(after - points // 2, 0), len(nodes) - points)
    use = range(first, first + points)
    return {i: math.prod((at - nodes[j]) / (nodes[i] - nodes[j])
                         for j in use if j != i) for i in use}


def mix(values, w, form):
    """The interpolated values: "plain", or "log" for the logarithms of
    C_ext and C_sca F11 with the ratios to F11 as they are."""
    v = np.array(values)
    w = np.asarray(w)
    if form == "plain":
        return w @ v
    n = len(MU)
    out = np.empty(v.shape[1])
    out[0] = math.exp(w @ np.log(v[:, 0]))
    if len(out) > 1:
        f11 = v[:, 1:1 + n]
        out[1:1 + n] = np.exp(w @ np.log(f11))
        for e in range(1, len(ELEMENTS)):
            s = slice(1 + e * n, 1 + (e + 1) * n)
            out[s] = out[1:1 + n] * (w @ (v[:, s] / f11))
    return out


def integrals(v):
    """C_ext and, where there is a matrix, 1 - g, the backscattered
    fraction, the fraction in 140 to 180 degrees and the ratios."""
    out = {"cext": v[0]}
    if len(v) > 1:
        f = v[1:].reshape(len(ELEMENTS), -1)
        s = W * f[0]
        total = s.sum()
        out["one_minus_g"] = float(s @ (1 - MU)) / total
        out["back"] = s[MU < 0].sum() / total
        out["band_140_180"] = s[MU < math.cos(math.radians(140))].sum() / total
        out["ratio"] = f[1:] / f[0]
        near = int(np.argmin(abs(MU)))
        out["shown"] = f[0] > 1e-3 * f[0][near]
    return out


def errors(got, want):
    a, b = integrals(got), integrals(want)
    out = {}
    for key in LIMITS:
        if key == "ratio" and key in b:
            out[key] = float(abs(a[key] - b[key])[:, b["shown"]].max())
        elif key in b:
            out[key] = float(a[key] / b[key] - 1)
    return out


def law_errors(got, want, x):
    """The largest error in size, with its sign, over the three laws, and
    at one size."""
    x = np.asarray(x)
    got, want = np.array(got), np.array(want)
    end = np.ones(len(x))
    end[[0, -1]] = 0.5                             # trapezoid in ln x
    laws = [errors(w @ got, w @ want)
            for w in (end * x ** (1 - s) for s in SLOPES)]
    ones = [errors(g, w) for g, w in zip(got, want, strict=True)]
    return tuple({k: max((e[k] for e in found), key=abs) for k in found[0]}
                 for found in (laws, ones))


class Store:
    def __init__(self, store, kind):
        self.dir, self.kind, self.kept = pathlib.Path(store) / kind, kind, {}

    def __call__(self, eps, n, k, i):
        key = _name(eps, n, k, i)
        if key not in self.kept:
            self.kept[key] = np.load(self.dir / key)
        return self.kept[key]


def _row(kind, axis, how, form, case, got, want, x):
    law, one = law_errors(got, want, x)
    row = {"by": kind, "axis": axis, "nodes": how, "form": form, "case": case,
           "pass": "yes" if all(abs(law[k]) <= LIMITS[k] for k in law)
           else "no"}
    for key in LIMITS:
        row[key] = f"{law[key]:.2e}" if key in law else ""
    for key in LIMITS:
        row["one_" + key] = f"{one[key]:.2e}" if key in one else ""
    return row


def _index(n, k):
    return f"{n:g}+{k:g}i"


def size_rows(kind, store):
    get, top = Store(store, kind), RANGES[kind][1]
    if kind == "mie":
        pairs = [(1.0, n, k) for n in (1.01, 1.05) for k in (0.0, 0.005)]
    else:
        pairs = [(e, n, k) for e in SIZE_SHAPES for n, k in SIZE_INDICES]
    rows = []
    for eps, n, k in pairs:
        fine = kind == "mie" or (kind == "tmatrix" and (n, k) == (1.05, 0.0))
        for per_e in (32, 16, 8) if fine else (16, 8):
            gap = 64 // per_e
            last = top // gap * gap                # the range all nodes span
            at = list(range(0, last + 1, 1 if fine else 2))
            nodes = list(range(0, last + 1, gap))
            want = [get(eps, n, k, i) / size(kind, i) ** 2 for i in at]
            x = np.array([size(kind, i) for i in at])
            for form in ("plain", "log"):
                got = []
                for i in at:
                    w = weights(nodes, i, 4)
                    got.append(mix([get(eps, n, k, nodes[j])
                                    / size(kind, nodes[j]) ** 2 for j in w],
                                   list(w.values()), form))
                sq = x[:, None] ** 2
                rows.append(_row(kind, "size", per_e, form,
                                 f"a/b {eps:g} {_index(n, k)}",
                                 np.array(got) * sq, np.array(want) * sq, x))
    return rows


def _scale(n, k, scaled):
    return abs(complex(n, k) - 1) ** 2 if scaled else 1.0


def grid_rows(kind, store, axis, tests, shapes=None, reals=None, imags=None,
              scaled=(False,), points=(4,)):
    """Interpolation in shape, real and imaginary index at once at each of
    ``tests``; an axis with no nodes given is left at the test's value."""
    get = Store(store, kind)
    at = range(0, RANGES[kind][1] + 1, 8)
    x = np.array([size(kind, i) for i in at])
    rows = []
    for (eps, n, k), sc, pts, form in itertools.product(
            tests, scaled, points, ("plain", "log")):
        we = ({shapes[j]: v for j, v in weights(
            np.log(shapes), math.log(eps), pts).items()} if shapes
            else {eps: 1.0})
        wn = ({reals[j]: v for j, v in weights(reals, n, 3).items()} if reals
              else {n: 1.0})
        wk = ({imags[j]: v for j, v in weights(imags, k, 3).items()} if imags
              else {k: 1.0})
        combos = list(itertools.product(we, wn, wk))
        w = [we[a] * wn[b] * wk[c] for a, b, c in combos]
        got = [mix([get(a, b, c, i) / _scale(b, c, sc) for a, b, c in combos],
                   w, form) * _scale(n, k, sc) for i in at]
        want = [get(eps, n, k, i) for i in at]
        how = {"shape": f"{pts} nearest", "real": "3",
               "imag": str(len(imags or ())), "all": f"{len(imags or ())} in k"
               f", {pts} nearest in shape"}[axis]
        rows.append(_row(kind, axis, how + (", scaled" if sc else ""), form,
                         f"a/b {eps:g} {_index(n, k)}", got, want, x))
    return rows


def compare(store, out=DATA):
    import pgoh
    kinds = [k for k in RANGES if (pathlib.Path(store) / k).exists()]
    sizes = [r for k in kinds for r in size_rows(k, store)]
    pgoh._write(out / "table_sizes.csv", sizes)
    ends_n, ends_k = (REAL[0], REAL[-1]), (IMAG[0], IMAG[-1])
    rows = []
    for kind in kinds:
        some = (1.0,) if kind == "mie" else SOME_SHAPES
        rows += grid_rows(kind, store, "real", list(itertools.product(
            some, REAL_TESTS, ends_k)), reals=REAL, scaled=(False, True))
        for nodes in (ends_k, IMAG):
            rows += grid_rows(kind, store, "imag", list(itertools.product(
                some, ends_n, IMAG_TESTS)), imags=nodes)
        if kind != "mie":
            rows += grid_rows(kind, store, "shape", list(itertools.product(
                SHAPE_TESTS, ends_n, ends_k)), shapes=SHAPES, points=(2, 4))
    if "tmatrix" in kinds:
        for nodes in (ends_k, IMAG):
            rows += grid_rows("tmatrix", store, "all", list(itertools.product(
                SHAPE_TESTS, REAL_TESTS, IMAG_TESTS)), shapes=SHAPES,
                reals=REAL, imags=nodes, scaled=(False, True), points=(2, 4))
    pgoh._write(out / "table_grid.csv", rows)
    return sizes + rows


def summary(rows):
    """The worst of each way: the cases that pass and the largest errors."""
    found = {}
    for r in rows:
        found.setdefault((r["by"], r["axis"], str(r["nodes"]), r["form"]),
                         []).append(r)
    for key, group in found.items():
        yield (*key, f"{sum(r['pass'] == 'yes' for r in group)}/{len(group)}",
               *(f"{100 * max(abs(float(r[k])) for r in group):.2f}"
                 if group[0][k] else "-" for k in LIMITS))


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    what, where = sys.argv[1:3]
    if what == "compare":
        for line in summary(compare(where)):
            print(*line, sep="\t")
    elif what.startswith("run-") and what[4:] in RANGES:
        run(what[4:], where, int(sys.argv[3]) if len(sys.argv) > 3 else 4)
    else:
        raise SystemExit(__doc__)
