"""How fine a table of large soft spheroids has to be: step 1 of DECISIONS.md
section 210, with the settings of sections 211 to 215.

    python tools/table_grid.py run-tmatrix|run-wave|run-mie STORE [WORKERS]
    python tools/table_grid.py compare STORE
    python tools/table_grid.py matrix           # step 2
    python tools/table_grid.py tilts            # section 215
    python tools/table_grid.py time             # step 3, on an idle machine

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
REAL_5, REAL_5_TESTS = (1.01, 1.02, 1.03, 1.04, 1.05), (1.015, 1.035)  # section 213
IMAG, IMAG_TESTS = (0.0, 0.0015, 0.005), (0.0005, 0.002)
SOME_SHAPES = (0.5, 1.5, 3.0)
SIZE_SHAPES = (0.5, 2.0, 3.0)
SIZE_INDICES = ((1.01, 0.0), (1.05, 0.0), (1.05, 0.005))
FRESH = tuple((n, k) for reals, imags in (((1.015, 1.04), (0.0005, 0.003)),
                                          ((1.02, 1.045), (0.001, 0.002)))
              for n in reals for k in imags)      # section 212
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


def _tmatrix_many(keys):
    """The particles of one size at once: jerlov._tmatrix's T matrices, and
    its orientation_d and expansion with the Clebsch-Gordan coefficients,
    which are most of the time and the same for all, computed once."""
    from jerlov import _tmatrix as t
    from jerlov import spheroid
    found = []
    for eps, n, k, i in keys:
        x, m = size("tmatrix", i), complex(n, k)
        nmax, _, ng = t.converge(eps, x, m, ddelt=spheroid._DDELT,
                                 equal="volume")
        blocks = t.t_matrix_stable(eps, x, m, nmax, ng, "volume")
        found.append((nmax, *t.cross_sections(blocks), t._tj(blocks, nmax)))
    nt = max(f[0] for f in found)
    nn, ms = np.arange(nt + 1), np.arange(-nt, nt + 1)
    sums = np.zeros((len(keys), 2, 2 * nt + 1, nt + 1, nt + 1), complex)
    for j, f in enumerate(found):
        for q in range(2):
            sums[j, q] = t.pad_d({"x": f[3][q]}, f[0], nt)["x"]
    b = np.zeros((len(keys), 2, 2 * nt + 1, nt + 1, 2 * nt + 1), complex)
    phase = 1j ** (nn[None, :] - nn[:, None]) / np.sqrt(2 * nn + 1)
    for n1 in range(2 * nt + 1):
        ca = t.cg_vec(nn[:, None], ms[None, :], n1, ms[None, :], nt + 1)
        cb = t.cg_vec(nn[None, :], ms[:, None], n1, 1, nt + 1)
        a = phase * np.einsum("amb,jqmab->jqab", ca, sums)
        b[..., n1] = np.einsum("mab,jqab->jqma", cb, a)
    del sums
    w = 2 * np.arange(2 * nt + 1) + 1.0
    turned = np.zeros_like(b)                  # B at 2 - m
    turned[:, :, 2:] = b[:, :, :1:-1]

    def pair(u, v):                            # one particle, [m, n, n']
        return (u * w) @ np.conj(np.swapaxes(v, -1, -2))

    d = [(pair(p[0], p[0]), pair(p[1], p[1]), pair(p[0], q[0]),
          pair(p[1], q[1]), pair(p[1], q[0]))
         for p, q in zip(b, turned, strict=True)]
    del b, turned
    g = np.zeros((len(keys), 5, 2 * nt + 1), complex)
    for s in range(2 * nt + 1):
        h = (2 * s + 1) * math.pi * np.sqrt((2 * nn[:, None] + 1)
                                            / (2 * nn[None, :] + 1.0))
        h[0, :] = h[:, 0] = 0
        odd = np.where((nn[:, None] + nn[None, :] + s) % 2 == 0, 1.0, -1.0)
        c1, c1b = t.cg_vec(nn, 1, s, 1, nt + 1), t.cg_vec(nn, -1, s, 1, nt + 1)
        ca, cb = (np.swapaxes(t.cg_vec(nn[:, None], sign * ms[None, :], s, mp,
                                       nt + 1), 0, 1)
                  for sign, mp in ((1, ms[None, :]), (-1, 2 - ms[None, :])))
        left = (h * c1, h * odd * c1, h * c1b, h * odd * c1b, -h * c1)
        for j, dj in enumerate(d):
            for q, (hq, cg) in enumerate(zip(left, (ca, ca, cb, cb, cb),
                                             strict=True)):
                g[j, q, s] = np.sum(hq * np.einsum("mni,mni->ni", cg, dj[q]))
    for (_, cext, csca, _), v in zip(found, g, strict=True):
        g00, g0m0, g22, g2m2, g02 = v / csca
        f = t.scattering_matrix_elements(
            {"alpha1": (g00 + g0m0).real, "alpha2": (g22 + g2m2).real,
             "alpha3": (g22 - g2m2).real, "alpha4": (g00 - g0m0).real,
             "beta1": 2 * g02.real, "beta2": 2 * g02.imag},
            np.degrees(np.arccos(MU)))
        f["f34"] = -f["f34"]                # the package's sign, section 185
        yield np.concatenate([[cext], *(csca * f[e] for e in ELEMENTS)])


def _wave_one(eps, n, k, i):
    x = size("wave", i)
    if eps == 1.0:
        import mie
        r = mie.sphere(x, complex(n, -k))
        return np.array([r["qext"], r["qext"] - r["qsca"]]) * math.pi * x * x
    r = forward_wave.random_orientation(eps, x, complex(n, k), TILTS)
    return np.array([r["cext"], r["cabs"]])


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
    kind, store, keys = job
    where = pathlib.Path(store) / kind
    keys = [k for k in keys if not (where / _name(*k)).exists()]
    if kind == "tmatrix":
        values = _tmatrix_many(keys) if keys else ()
    else:
        values = (globals()[f"_{kind}_one"](*k) for k in keys)
    for key, value in zip(keys, values, strict=True):
        part = where / ("part_" + _name(*key))
        np.save(part, value)
        part.replace(where / _name(*key))
    return len(job[2])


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
        for n, k in FRESH:
            add(SOME_SHAPES, (n,), (k,), range(4, top, 8))
            add(SOME_SHAPES, (n,), (k,), range(6, top, 8))
        add(SOME_SHAPES, REAL, IMAG, range(4, top, 8))
        add(SOME_SHAPES, REAL_5, IMAG, range(0, top + 1, 4))
        add(SOME_SHAPES, REAL_5_TESTS, (0.0005, 0.003), range(6, top, 8))
    ends_n, ends_k = (REAL[0], REAL[-1]), (IMAG[0], IMAG[-1])
    add(SOME_SHAPES, REAL_5 + REAL_5_TESTS, ends_k, eighth)
    add(SOME_SHAPES, ends_n, IMAG + IMAG_TESTS, eighth)
    if kind == "tmatrix":
        add(SHAPES + SHAPE_TESTS, ends_n, ends_k, eighth)
    return list(out)


def run(kind, store, workers=4, log=print):
    (pathlib.Path(store) / kind).mkdir(parents=True, exist_ok=True)
    batch = {"tmatrix": 8, "wave": 1, "mie": 50}[kind]
    keys = sorted(cases(kind), key=lambda key: key[3])     # the large first
    todo = [[*b][k:k + batch] for _, group in itertools.groupby(
        keys, lambda key: key[3]) for b in [list(group)]
        for k in range(0, len(b), batch)]
    done = 0
    with cf.ProcessPoolExecutor(workers) as pool:
        for n in pool.map(_job, [(kind, str(store), b) for b in todo]):
            done += n
            log(f"{kind} {done}/{len(keys)}", flush=True)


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
        out[1:] = _mix_matrix(v[:, 1:], w, n)
    return out


def _mix_matrix(v, w, n):
    out = np.empty(v.shape[1])
    f11 = v[:, :n]
    out[:n] = np.exp(w @ np.log(f11))
    for e in range(1, len(ELEMENTS)):
        s = slice(e * n, (e + 1) * n)
        out[s] = out[:n] * (w @ (v[:, s] / f11))
    return out


def mix_apart(values, indices, at, w, form):
    """As mix, with the light absorbed apart from the light scattered
    (section 212): C_abs as it is, C_sca F over |m - 1|^2."""
    w = np.asarray(w)
    wave = len(values[0]) == 2                 # C_ext and C_abs only
    v = np.array(values)
    cabs = v[:, 1] if wave else v[:, 0] - v[:, 1:1 + len(MU)] @ W / 2
    light = v[:, :1] - v[:, 1:] if wave else v[:, 1:]
    light = light / np.array([[_scale(*i, True)] for i in indices])
    if form == "plain":
        f = w @ light
    elif wave:
        f = np.exp(w @ np.log(light))
    else:
        f = _mix_matrix(light, w, len(MU))
    f = f * _scale(*at, True)
    c = float(w @ cabs)
    csca = float(f[0]) if wave else float(W @ f[:len(MU)]) / 2
    return np.concatenate([[csca + c], [c] if wave else f])


def integrals(v):
    """C_ext and, where there is a matrix, 1 - g, the backscattered
    fraction, the fraction in 140 to 180 degrees and the ratios."""
    out = {"cext": v[0]}
    if len(v) > 2:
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
              ways=("apart",), points=(4,), between=0):
    """Interpolation in shape, real and imaginary index at once at each of
    ``tests``; an axis with no nodes given is left at the test's value. ways:
    "" for the values as they are, "scaled" for all over |m - 1|^2, "apart"
    for mix_apart. between: 8 or 16, nodes for each factor e, to test at
    sizes halfway between them, interpolated in size too."""
    get, top = Store(store, kind), RANGES[kind][1]
    nodes = list(range(0, top + 1, 64 // (between or 8)))
    at = range({0: 0, 8: 4, 16: 6}[between], top + (not between), 8)
    x = np.array([size(kind, i) for i in at])
    rows = []
    for (eps, n, k), way, pts, form in itertools.product(
            tests, ways, points, ("plain", "log")):
        we = ({shapes[j]: v for j, v in weights(
            np.log(shapes), math.log(eps), pts).items()} if shapes
            else {eps: 1.0})
        wn = ({reals[j]: v for j, v in weights(reals, n, len(reals)).items()} if reals
              else {n: 1.0})
        wk = ({imags[j]: v for j, v in weights(imags, k, 3).items()} if imags
              else {k: 1.0})
        combos = list(itertools.product(we, wn, wk))
        w = [we[a] * wn[b] * wk[c] for a, b, c in combos]
        got = []
        for i in at:
            ws = ({nodes[j]: v for j, v in weights(nodes, i, 4).items()}
                  if between else {i: 1.0})
            values, indices, all_w = [], [], []
            for j, v in ws.items():
                # sizes are interpolated in the values over x^2
                r = (size(kind, i) / size(kind, j)) ** 2
                values += [get(a, b, c, j) * r for a, b, c in combos]
                indices += [(b, c) for _, b, c in combos]
                all_w += [v * u for u in w]
            if way == "apart":
                got.append(mix_apart(values, indices, (n, k), all_w, form))
            else:
                sc = way == "scaled"
                got.append(mix([v / _scale(*q, sc) for v, q in zip(
                    values, indices, strict=True)], all_w, form)
                    * _scale(n, k, sc))
        want = [get(eps, n, k, i) for i in at]
        how = {"shape": f"{pts} nearest", "real": str(len(reals or ())),
               "imag": str(len(imags or ())), "all": f"{len(imags or ())} in k"
               f", {pts} nearest in shape", "indices and size":
               f"{len(reals or ())} in n, {len(imags or ())} in k, "
               f"{between} sizes"}[axis]
        rows.append(_row(kind, axis, how + (way and ", " + way), form,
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
        ways = ("apart",) if kind == "wave" else ("", "scaled", "apart")
        rows += grid_rows(kind, store, "real", list(itertools.product(
            some, REAL_TESTS, ends_k)), reals=REAL, ways=ways)
        if kind != "mie":
            rows += grid_rows(kind, store, "real", list(itertools.product(
                some, REAL_5_TESTS, ends_k)), reals=REAL_5)
        for nodes in (ends_k, IMAG):
            rows += grid_rows(kind, store, "imag", list(itertools.product(
                some, ends_n, IMAG_TESTS)), imags=nodes, ways=ways[::2])
    if "tmatrix" in kinds:
        rows += grid_rows("tmatrix", store, "shape", list(itertools.product(
            SHAPE_TESTS, ends_n, ends_k)), shapes=SHAPES, points=(2, 4))
        for nodes in (ends_k, IMAG):
            rows += grid_rows("tmatrix", store, "all", list(itertools.product(
                SHAPE_TESTS, REAL_TESTS, IMAG_TESTS)), shapes=SHAPES,
                reals=REAL, imags=nodes, points=(2, 4))
            for between in (8, 16):
                rows += grid_rows(
                    "tmatrix", store, "indices and size",
                    [(e, *p) for e in SOME_SHAPES for p in FRESH], reals=REAL,
                    imags=nodes, between=between)
        rows += grid_rows("tmatrix", store, "indices and size", list(
            itertools.product(SOME_SHAPES, REAL_5_TESTS, (0.0005, 0.003))),
            reals=REAL_5, imags=IMAG, between=16)
    pgoh._write(out / "table_grid.csv", rows)
    return sizes + rows


def matrix_row(eps, n, k, x_v=30.0, tilts=TILTS):
    """Step 2: the volume integral equation's matrix by angle against the
    package's T matrix, at one size; the whole limits, twice LIMITS but for
    the ratios."""
    import time

    import volume_wave
    want = next(_tmatrix_many([(eps, n, k, 64 * math.log(40 / x_v))]))
    t0 = time.time()
    r = volume_wave.random_matrix(eps, x_v, complex(n, k), MU, tilts)
    got = np.concatenate([[r["cext"]], r["matrix"].ravel()])
    err = errors(got, want)
    csca = float(W @ r["matrix"][0]) / 2
    row = {"x_v": f"{x_v:g}", "a_over_b": f"{eps:g}", "m": _index(n, k),
           "tilts": tilts, "pass": "yes" if all(
               abs(v) <= (1 if key == "ratio" else 2) * LIMITS[key]
               for key, v in err.items()) else "no",
           **{key: f"{v:.2e}" for key, v in err.items()}}
    a, b = integrals(got), integrals(want)
    off = abs(a["ratio"] - b["ratio"]) * b["shown"]
    for j, e in enumerate(ELEMENTS[1:]):
        row[e] = f"{off[j].max():.2e}"
    row["ratio_at_deg"] = f"{math.degrees(math.acos(MU[off.max(0).argmax()])):.1f}"
    row["csca_two_ways"] = f"{csca / (r['cext'] - r['cabs']) - 1:.2e}"
    row["products"], row["seconds"] = r["products"], f"{time.time() - t0:.0f}"
    return row


def matrix_rows(out=DATA, log=print):
    import pgoh
    rows = []
    for k in (0.0, 0.005):
        for eps in SIZE_SHAPES:
            rows.append(matrix_row(eps, 1.05, k))
            log(rows[-1], flush=True)
            pgoh._write(out / "table_matrix.csv", rows)
    return rows


def time_row(eps, n, k, x_v, tilt=math.pi / 3):
    """Step 3: one orientation, timed; ``share`` is the mean number of the
    grid's points over the 24 tilts over that of this one."""
    import time

    import pgoh
    import volume_wave
    t0 = time.time()
    semi, m = pgoh.spheroid_semi(eps, x_v), complex(n, k)
    r = volume_wave.matrix_one(semi, m, MU, tilt)
    took = time.time() - t0

    def points(angle):
        p = volume_wave.Particle(semi, m, angle)
        p.pool.shutdown()
        return math.prod(p.pad)
    x, w = np.polynomial.legendre.leggauss(TILTS)
    share = sum(v * points(math.acos((c + 1) / 2)) for c, v in zip(
        x, w / 2, strict=True)) / points(tilt) if k == 0 and n == REAL[0] \
        else math.nan
    return {"x_v": f"{x_v:g}", "a_over_b": f"{eps:g}", "n": f"{n:g}",
            "k": f"{k:g}", "products": r["products"],
            "seconds": f"{took:.1f}", "share": f"{share:.3f}"}


def time_rows(out=DATA, log=print):
    import pgoh
    path = out / "table_time.csv"
    rows = read(path) if path.exists() else []
    done = {tuple(r[c] for c in ("x_v", "a_over_b", "n", "k")) for r in rows}
    for x_v, k, n, eps in itertools.product(
            (60.0, 100.0), IMAG, REAL_5, SIZE_SHAPES):
        if (f"{x_v:g}", f"{eps:g}", f"{n:g}", f"{k:g}") not in done:
            rows.append(time_row(eps, n, k, x_v))
            log(rows[-1], flush=True)
            pgoh._write(path, rows)
    return rows


def hours(rows, tilts=TILTS):
    """The whole table: {(a/b, n, k): hours}, a power law through the two
    sizes summed over the 15 of section 214."""
    share = {(r["a_over_b"], r["x_v"]): float(r["share"]) for r in rows
             if r["share"] != "nan"}
    took = {(r["a_over_b"], r["n"], r["k"], r["x_v"]):
            float(r["seconds"]) * share[r["a_over_b"], r["x_v"]]
            for r in rows}
    x = 100 * np.exp(-np.arange(15) / 16)
    out = {}
    for (e, n, k, x_v), late in took.items():
        if x_v == "100":
            power = math.log(late / took[e, n, k, "60"]) / math.log(100 / 60)
            out[e, n, k] = tilts * late * float(
                np.sum((x / 100) ** power)) / 3600
    return out


def tilt_rows(eps=2.0, n=1.05, k=0.0, x_v=60.0, tilts=(24, 31, 48),
              out=DATA, log=print):
    """Section 215: fewer tilts against the most, at one size."""
    import pgoh
    import volume_wave
    found = {}
    for count in tilts:
        r = volume_wave.random_matrix(eps, x_v, complex(n, k), MU, count)
        found[count] = np.concatenate([[r["cext"]], r["matrix"].ravel()])
        log(count, flush=True)
    want, rows = found[tilts[-1]], []
    for count in tilts[:-1]:
        err = errors(found[count], want)
        a, b = integrals(found[count]), integrals(want)
        off = abs(a["ratio"] - b["ratio"]) * b["shown"]
        rows.append({
            "x_v": f"{x_v:g}", "a_over_b": f"{eps:g}", "m": _index(n, k),
            "tilts": count, "against": tilts[-1], "pass": "yes" if all(
                abs(v) <= (1 if key == "ratio" else 2) * LIMITS[key]
                for key, v in err.items()) else "no",
            **{key: f"{v:.2e}" for key, v in err.items()},
            **{e: f"{off[j].max():.2e}" for j, e in enumerate(ELEMENTS[1:])},
            "ratio_at_deg":
                f"{math.degrees(math.acos(MU[off.max(0).argmax()])):.1f}"})
        log(rows[-1], flush=True)
    pgoh._write(out / "table_tilts.csv", rows)
    return rows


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
    if sys.argv[1:] == ["matrix"]:
        matrix_rows()
        raise SystemExit
    if sys.argv[1:] == ["tilts"]:
        tilt_rows()
        raise SystemExit
    if sys.argv[1:] == ["time"]:
        found = hours(time_rows())
        print(f"{sum(found.values()):.0f} hours with {TILTS} tilts")
        raise SystemExit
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
