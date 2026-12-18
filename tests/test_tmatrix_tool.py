"""Randomly oriented spheroids in tools/tmatrix.py, DECISIONS.md section
170. Checks 1 to 4 are recomputed from the stored runs and found in the
section, the tool is run again on a few of them, and check 5's identities
run here."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "tmatrix"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "tmatrix.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tm():
    sys.path.insert(0, str(TOOLS))
    try:
        import tmatrix as module
        yield module
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 170. ")[1].split("\n## ")[0].split())


# -- the pieces ---------------------------------------------------------------

def test_clebsch_gordan_recursion_matches_the_algebraic_sum(tm):
    rng = np.random.default_rng(170)
    for _ in range(300):
        n, n1 = (int(v) for v in rng.integers(0, 20, 2))
        m = int(rng.integers(-n, n + 1))
        mp = int(rng.integers(-5, 6))
        v = tm.cg_vec(n, m, n1, mp, n + n1 + 2)
        for k in range(n + n1 + 2):
            assert v[k] == pytest.approx(tm.cg_exact(n, m, n1, mp - m, k, mp),
                                         abs=1e-12)


def test_clebsch_gordan_short_output_keeps_the_downward_half(tm):
    """The slip of the addendum: asked for fewer orders than n + n1."""
    full = tm.cg_vec(12, 3, 15, 1, 28)
    assert np.allclose(tm.cg_vec(12, 3, 15, 1, 10), full[:10], atol=1e-15)


def test_wigner_d_are_orthogonal(tm):
    x, w = np.polynomial.legendre.leggauss(80)
    for m, n in ((0, 0), (2, 2), (2, -2), (0, 2), (0, 5)):
        d = tm.wigner_d(x, m, n, 30)
        smin = max(abs(m), abs(n))
        gram = (d * w) @ d.T
        expect = np.diag([2 / (2 * s + 1) if s >= smin else 0.0
                          for s in range(31)])
        assert np.allclose(gram, expect, atol=1e-12)


def test_power_law_limits_as_printed(tm):
    assert tm.power_law_limits(1.0, 0.1) == pytest.approx((0.546765, 1.653235),
                                                          abs=5e-7)
    assert tm.power_law_limits(0.6, 0.2) == pytest.approx((0.245830, 1.194170),
                                                          abs=5e-7)


# -- check 1: the code's header -----------------------------------------------

def test_check_1_header():
    rows = _rows("header.csv")
    off = [float(r["units_off"]) for r in rows]
    assert len(rows) == 800
    assert sum(d <= 1 for d in off) >= 0.99 * len(rows) and max(off) <= 5
    assert all(float(r["code_units_off"]) <= 0.5 for r in rows)
    assert f"All {len(rows)} values" in _section()


def test_check_1_the_tool_gives_the_stored_values(tm):
    orders = [(int(r["nmax"]), int(r["ng"]), int(r["ntilde"]))
              for r in _rows("header_orders.csv") if r["case"] == "0.5"]
    r, w = tm._gauss_power_law(0.5, 0.1, len(orders))
    res = tm.ensemble(2.0, r, w, 0.5, 1.53 + 0.008j, orders=orders)
    stored = {(x["kind"], x["key"], x["element"]): float(x["tool"])
              for x in _rows("header.csv") if x["case"] == "reff=0.5"}
    assert res["cext"] == pytest.approx(stored[("cross", "", "cext")], rel=1e-9)
    assert res["g"] == pytest.approx(stored[("cross", "", "g")], rel=1e-9)
    for s in (2, 5, 10):
        assert res["coef"]["beta2"][s] == pytest.approx(
            stored[("coef", str(s), "beta2")], abs=1e-9)


# -- check 2: the book's tables -----------------------------------------------

def test_check_2_book():
    rows = _rows("book.csv")
    for case in ("spheroids", "spheres, tools/mie.py"):
        off = [float(r["units_off"]) for r in rows if r["case"] == case]
        assert sum(d <= 1 for d in off) >= 0.99 * len(off) and max(off) <= 5
    spheroids = [r for r in rows if r["case"] == "spheroids"]
    assert len(spheroids) == 330
    assert all(float(r["code_units_off"]) <= 1 for r in spheroids)


# -- check 3: the built code, one spheroid ------------------------------------

def _grid_dev(r):
    cross = max(abs(float(r[q + "_tool"]) - float(r[q + "_code"]))
                / abs(float(r[q + "_code"])) for q in ("cext", "csca", "g"))
    return max(cross, float(r["coef_dev_over_f11_0"]),
               float(r["f_dev_over_f11_0"]))


def test_check_3_grid_as_recorded():
    """Not met as set (99 percent within 1e-6, all within 1e-4); with the
    points of section 171, the misses are where the stability probe is
    large and the codes differ by at most half of it."""
    all_rows = _rows("grid.csv")
    rows = [r for r in all_rows if r["status"] == "ok"]
    assert len(all_rows) == 180 and len(rows) == 171
    agree = [r for r in rows if _grid_dev(r) <= 1e-6]
    off = [r for r in rows if _grid_dev(r) > 1e-6]
    assert len(agree) == 164
    assert sum(_grid_dev(r) <= 1e-4 for r in rows) == 170
    assert max(float(r["stability"]) for r in agree) <= 1.6e-4
    small = [r for r in off if float(r["x"]) == 0.5]
    assert len(small) == 1 and _grid_dev(small[0]) <= 1.3e-6
    for r in off:
        if r not in small:
            assert float(r["stability"]) >= 1e-5
            assert _grid_dev(r) <= 0.5 * float(r["stability"])
    s = _section171()
    assert "now 164 of 171 within 1e-6 and 170 within 1e-4" in s


def test_check_3_the_tool_gives_the_code_values(tm):
    rows = [r for r in _rows("grid.csv") if r["status"] == "ok"
            and float(r["x"]) == 2.0 and r["m"] == "1.2+0.01i"]
    coef = _rows("grid_coef.csv")
    for r in rows[:2]:
        eps = float(r["eps"])
        p = tm.particle(eps, 2.0, 1.2 + 0.01j, nmax=int(r["nmax"]),
                        ng=int(r["ng"]), ntilde=int(r["ntilde"]))
        c = tm.expansion(p["d"], p["csca"], p["nt"])
        assert p["csca"] == pytest.approx(float(r["csca_code"]), rel=1e-6)
        mine = [x for x in coef if x["m"] == r["m"] and x["eps"] == r["eps"]
                and x["x"] == r["x"]]
        for x in mine:
            s = int(x["s"])
            if s < len(c["alpha1"]):
                assert c["alpha1"][s] == pytest.approx(float(x["code_alpha1"]),
                                                       abs=1e-6)


# -- check 4: spheres ---------------------------------------------------------

def test_check_4_spheres():
    rows = _rows("spheres.csv")
    assert len(rows) == 27
    for r in rows:
        for q in ("cext_rel", "csca_rel", "g_rel"):
            assert abs(float(r[q])) <= 1e-6
        assert float(r["f_dev_over_f11_max"]) <= 1e-6


def test_check_4_one_sphere_again(tm):
    sys.path.insert(0, str(TOOLS))
    import mie
    nm, nt, ng = tm.converge(1.000001, 5.0, 1.2 + 0.01j, ddelt=1e-7)
    p = tm.particle(1.000001, 5.0, 1.2 + 0.01j, nmax=nm, ng=ng, ntilde=nt)
    s = mie.sphere(5.0, complex(1.2, -0.01))
    assert p["cext"] == pytest.approx(s["qext"] * math.pi * 25, rel=1e-6)
    assert p["csca"] == pytest.approx(s["qsca"] * math.pi * 25, rel=1e-6)


# -- check 5: identities ------------------------------------------------------

def test_check_5_identities_stored():
    rows = [r for r in _rows("identities.csv") if r["status"] == "ok"]
    assert rows
    for r in rows:
        if r["m"].endswith("+0i"):
            assert abs(float(r["cext_minus_csca_rel_all_orders"])) <= 1e-6
        assert abs(float(r["alpha1_0"]) - 1) <= 1e-12
        assert abs(float(r["normalisation_minus_1"])) <= 1e-6
        assert abs(float(r["mean_cosine_minus_alpha1_1_over_3"])) <= 1e-6
        assert float(r["at_0"]) <= 1e-8 and float(r["at_180"]) <= 1e-8
        assert float(r["ineq_4_89_margin"]) <= 1e-12   # alpha_1^0 = 1 to rounding
        assert float(r["ineq_4_90_margin"]) < 0


@pytest.mark.parametrize("eps,mr", [(2.0, 1.05 + 0j), (0.5, 1.2 + 0.01j)])
def test_check_5_identities_live(tm, eps, mr):
    nm, nt, ng = tm.converge(eps, 4.0, mr)
    blocks = tm.t_matrix(eps, 4.0, mr, nm, ng)
    cext, csca = tm.cross_sections(blocks)
    if mr.imag == 0:
        assert cext == pytest.approx(csca, rel=1e-6)
    else:
        assert csca < cext
    p = tm.particle(eps, 4.0, mr, nmax=nm, ng=ng, ntilde=nt)
    c = tm.expansion(p["d"], p["csca"], p["nt"])
    assert c["alpha1"][0] == pytest.approx(1.0, abs=1e-12)
    f = tm.scattering_matrix_elements(c, [0.0, 180.0])
    assert abs(f["f12"][0]) <= 1e-8 * f["f11"][0]
    assert f["f22"][0] == pytest.approx(f["f33"][0], rel=1e-8)
    assert f["f33"][1] == pytest.approx(-f["f22"][1], rel=1e-8)


def test_check_5_the_package_takes_the_matrix(tm):
    import jerlov
    nm, nt, ng = tm.converge(2.0, 3.0, 1.05 + 0j)
    p = tm.particle(2.0, 3.0, 1.05 + 0j, nmax=nm, ng=ng, ntilde=nt)
    c = tm.expansion(p["d"], p["csca"], p["nt"])
    m = tm.scattering_matrix(c, np.linspace(0, 180, 181), "test spheroid")
    assert isinstance(m, jerlov.ScatteringMatrix)


def test_f34_sign_is_the_package_mie_for_a_sphere(tm):
    """The tool's ScatteringMatrix gives a sphere's F34 as the package's
    Mie functions do (the addendum on the sign)."""
    sys.path.insert(0, str(TOOLS))
    import mie
    nm, nt, ng = tm.converge(1.000001, 4.0, 1.2 + 0.01j, ddelt=1e-7)
    p = tm.particle(1.000001, 4.0, 1.2 + 0.01j, nmax=nm, ng=ng, ntilde=nt)
    c = tm.expansion(p["d"], p["csca"], p["nt"])
    angles = np.array([0.0, 30.0, 60.0, 90.0, 120.0, 180.0])
    m = tm.scattering_matrix(c, angles, "sphere")
    s = mie.sphere(4.0, complex(1.2, -0.01), np.cos(np.radians(angles)))
    ref = mie.mueller(s["s1"], s["s2"])
    assert np.allclose(m.f34, ref["f34"] / ref["f11"], atol=1e-6)


# -- section 171: the quadrature and the extended-precision code ---------------

@pytest.mark.parametrize("n", [24, 150, 400])
def test_gauss_legendre_is_exact_for_polynomials(tm, n):
    """The points and weights integrate x^k exactly up to k = 2n - 1, and
    hold the weights to rounding where NumPy's leggauss does not."""
    x, w = tm.gauss_legendre(n)
    assert np.all(np.diff(x) > 0) and np.allclose(x, -x[::-1], atol=1e-15)
    for k in (0, 2, 10, 2 * n - 2):
        exact = 2 / (k + 1)
        assert abs(np.sum(w * x ** k) - exact) <= 1e-14 * (n / 24) * exact + 1e-15
    if n == 150:
        # the weights as the inverse of (1 - x^2) P_n'(x)^2 / 2 at the
        # points, recomputed in a long recurrence of Python floats
        i = 70
        xi = float(x[i])
        p0, p1 = 1.0, xi
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * xi * p1 - (j - 1) * p0) / j
        dp = n * (xi * p1 - p0) / (xi * xi - 1)
        assert w[i] == pytest.approx(2 / ((1 - xi * xi) * dp * dp), rel=1e-13)


def test_section_171_quad():
    """The ten cases against the extended-precision code, as recorded."""
    rows = _rows("quad.csv")
    assert len(rows) == 10
    rel = {(r["m"], r["eps"], r["x"]): max(abs(float(r[f"tool_rel_{k}"]))
                                           for k in ("cext", "csca", "g"))
           for r in rows}
    within = sum(v <= 1e-4 for v in rel.values())
    s = _section171()
    assert f"{within} of the ten" in s
    for r in rows:
        assert abs(float(r["tool_rel_csca"])) <= 4e-3


def _section171():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 171. ")[1].split("\n## ")[0].split())


# -- section 172: the cancellation-free EBCM -----------------------------------

def _section173():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 173. ")[1].split("\n## ")[0].split())


def test_stable_gives_the_classic_blocks_where_both_are_right(tm):
    """T_SAL = P Q^-1 is minus the book's T, block for block."""
    for eps, x, mr in ((0.5, 3.0, 1.5 + 0.02j), (2.0, 5.0, 1.33 + 0j)):
        a = tm.t_matrix(eps, x, mr, 16, 64)
        b = tm.t_matrix(eps, x, mr, 16, 64, method="stable")
        for ba, bb in zip(a, b):
            for k in ("T11", "T12", "T21", "T22"):
                scale = np.max(np.abs(ba[k])) if ba[k].size else 0.0
                if scale:
                    assert np.max(np.abs(ba[k] - bb[k])) <= 1e-8 * scale


def test_stable_reproduces_table_2_of_the_paper(tm):
    sca, ext = tm._q_random(0.25, 10.079368, 1.55 + 0.01j, 31, 124)
    assert sca == pytest.approx(3.21290554203156, rel=1e-12)
    assert ext == pytest.approx(3.36721292620922, rel=1e-12)


def test_u_recursion_is_twice_the_printed_b16(tm):
    """(B.10) and (B.11) carry 2^b; the printed (B.16) lacks the 2."""
    n = 9
    def u_def(r, b):
        out = 0.0
        for i in range(r + 1):
            num = math.prod(range(2 * n - 2 * i - 1, 0, -2))
            den = math.prod(range(2 * n - 2 * i - 2 * b - 1, 0, -2))
            out += (-1) ** i * math.comb(r, i) * num / den
        return out
    bmax = 5
    printed = np.zeros((bmax + 3, bmax + 3))
    printed[0, 0] = 1.0
    for b in range(bmax):
        for r in range(b + 2):
            up = printed[r + 1, b]
            um = printed[r - 1, b] if r else 0.0
            printed[r, b + 1] = ((n - 0.5 - 2 * r) * printed[r, b]
                                 - (n - 0.5 - r) * up + r * um)
    for b in range(1, bmax + 1):
        for r in range(min(b, n - b - 1) + 1):     # (B.11): b <= n - r - 1
            assert u_def(r, b) == pytest.approx(2 ** b * printed[r, b])


def test_eq_65_as_derived_not_as_printed(tm):
    """psi_n'(x) psi_n(sx) - s psi_n(x) psi_n'(sx) equals s psi_n(x)
    psi_{n+1}(sx) - psi_{n+1}(x) psi_n(sx); the printed psi_n(s) does
    not."""
    n, x, s = 5, 2.3, 1.4 + 0.1j
    z = np.array([x, s * x, s])
    p = tm._riccati(z.astype(complex), n + 1)
    dp = p[n - 1] - n * p[n] / z               # psi_n'(z)
    lhs = dp[0] * p[n, 1] - s * p[n, 0] * dp[1]
    derived = s * p[n, 0] * p[n + 1, 1] - p[n + 1, 0] * p[n, 1]
    printed = s * p[n, 2] * p[n + 1, 1] - p[n + 1, 0] * p[n, 1]
    assert abs(lhs - derived) <= 1e-13 * abs(lhs)
    assert abs(lhs - printed) > 0.1 * abs(lhs)


def test_fplus_last_row_against_the_exact_series(tm):
    mp = pytest.importorskip("mpmath")
    assert mp
    s, x, n = 1.5 + 0.02j, np.array([0.1, 1.0, 10.0]), 31
    row = tm.fplus_last_row(n, s, x)
    for k in (1, 11, 27):
        for i, xi in enumerate(x):
            e = tm._fplus_mp(n, k, s, float(xi), dps=200)
            assert abs(row[k][i] - e) <= 1e-10 * abs(e)


def test_section_172_checks_as_recorded():
    s = _section173()
    paper = _rows("stable_paper.csv")
    assert len(paper) == 2
    assert all(abs(float(r[k])) <= 1e-9 for k in ("rel_qsca", "rel_qext",
                                                   "rel_albedo")
               for r in paper if r["table"].startswith("Table 2"))
    assert all(abs(float(r[k])) <= 1e-4 for k in ("rel_qsca", "rel_qext",
                                                   "rel_albedo")
               for r in paper)
    quad = _rows("stable_quad.csv")
    assert len(quad) == 10
    worst = max(abs(float(r[f"stable_rel_{k}"])) for r in quad
                for k in ("cext", "csca", "g"))
    assert worst <= 1e-4
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    grid = _rows("stable_grid.csv")
    assert len(grid) == 164
    off = [r for r in grid
           if max(float(r["vs_tool"]), float(r["vs_code"])) > 1e-6]
    assert len(off) == 7 and f"{164 - len(off)} of 164" in s
    for r in off:              # the code's own Gauss points decide these
        assert r["eps"] == "3.0" and float(r["x"]) <= 1.0
        assert max(float(r["vs_tool"]), float(r["vs_code"])) <= 1.1e-5
        assert float(r["classic_vs_stable_at_4ng"]) <= 1e-11
    beyond = {float(r["x_v"]): r for r in _rows("stable_beyond.csv")}
    assert sorted(beyond) == [30.0, 60.0, 100.0]
    for xv, r in beyond.items():
        assert abs(float(r["ref_identity"])) <= 1e-9
        rel = max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
        if xv < 100:
            assert rel <= 1e-6
        else:                  # beyond double precision, as recorded
            assert rel > 1e-6
    fplus = _rows("stable_fplus.csv")
    total = sum(int(r["entries"]) for r in fplus)
    good = sum(int(r["within_1e-10"]) for r in fplus)
    assert f"{good} of {total}" in s
    assert all(int(r["within_1e-8"]) == int(r["entries"]) for r in fplus)
    misses = [r for r in fplus if int(r["within_1e-10"]) < int(r["entries"])]
    assert all(float(r["x"]) == 35.0 for r in misses)


# -- section 174: double-double -------------------------------------------------

def _section175():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 175. ")[1].split("\n## ")[0].split())


@pytest.fixture(scope="module")
def ddm():
    sys.path.insert(0, str(TOOLS))
    try:
        import ddfloat as module
        yield module
    finally:
        sys.path.remove(str(TOOLS))


def test_dd_arithmetic_live(ddm):
    """Dekker's operations against exact rational arithmetic."""
    from fractions import Fraction as F
    rng = np.random.default_rng(175)
    x = rng.uniform(-1e3, 1e3, 200)
    y = rng.uniform(0.5, 2e3, 200)
    a, b = ddm.DD(x, x * 1e-17), ddm.DD(y, -y * 3e-17)
    for i in range(200):
        u = F(float(a.hi[i])) + F(float(a.lo[i]))
        v = F(float(b.hi[i])) + F(float(b.lo[i]))
        for got, exact in ((a * b, u * v), (a / b, u / v)):
            g = F(float(got.hi[i])) + F(float(got.lo[i]))
            assert abs(g - exact) <= F(1, 10 ** 30) * abs(exact)
        s = a + b
        g = F(float(s.hi[i])) + F(float(s.lo[i]))
        assert abs(g - (u + v)) <= F(1, 10 ** 30) * (abs(u) + abs(v))


def test_dd_gives_the_double_blocks_where_double_suffices(tm):
    a = tm.t_matrix(0.5, 3.0, 1.5 + 0.02j, 16, 64, method="stable")
    b = tm.t_matrix(0.5, 3.0, 1.5 + 0.02j, 16, 64, method="stable",
                    precision="double-double")
    for ba, bb in zip(a, b):
        for k in ("T11", "T12", "T21", "T22"):
            scale = np.max(np.abs(ba[k])) if ba[k].size else 0.0
            if scale:
                assert np.max(np.abs(ba[k] - bb[k])) <= 1e-12 * scale


def test_section_174_checks_as_recorded():
    s = _section175()
    arith = _rows("dd_arithmetic.csv")
    assert len(arith) == 4
    assert all(float(r["max_rel"]) <= 1e-30 for r in arith)
    paper = {r["table"]: r for r in _rows("dd_paper.csv")}
    t2, t1 = paper["Table 2, AP"], paper["Table 1 B, AP"]
    assert max(abs(float(t2[k])) for k in ("rel_qsca", "rel_qext")) <= 1e-12
    assert max(abs(float(t1[k])) for k in ("rel_qsca", "rel_qext")) <= 1e-8
    quad = _rows("dd_quad.csv")
    assert len(quad) == 10
    assert max(abs(float(r[f"dd_rel_{k}"])) for r in quad
               for k in ("cext", "csca", "g")) <= 1e-7
    beyond = _rows("dd_beyond.csv")
    assert {float(r["x_v"]) for r in beyond} == {30.0, 60.0, 100.0}
    for r in beyond:
        assert max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"]))) <= 1e-8
        if r.get("vs_double"):
            assert float(r["vs_double"]) <= 1e-12
    worst = max(max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
                for r in beyond)
    assert f"{worst:.1e}".replace("e-0", "e-") in s


# -- section 177: the invariant imbedding T-matrix method ------------------------

def _section178():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 178. ")[1].split("\n## ")[0].split())


def test_iitm_sphere_live(tm, tmp_path):
    """Check 1 at x = 1: the Riccati equation from the sphere of half the
    radius gives the Lorenz-Mie cross sections."""
    (row,) = tm.check_iitm_sphere(tmp_path / "s.csv", log=lambda r: None,
                                  cases=[(1.0, 1.5 + 0.01j)])
    assert row["converged"]
    assert max(abs(float(row["rel_cext"])), abs(float(row["rel_csca"]))) <= 1e-10


def test_iitm_matches_transitionmatrices_jl_live(tm):
    """Check 2 at n_max = 16 with few steps: within 1e-7 of the
    boundary-conformal IITM of TransitionMatrices.jl."""
    eps, x, mr, nmax, ext0, sca0 = tm.IITM_REFERENCE[0]
    ext, sca = tm.cross_sections(tm.t_matrix_iitm(eps, x, mr, nmax, 160))
    assert abs(ext / ext0 - 1) <= 1e-7
    assert abs(sca / sca0 - 1) <= 1e-7


def test_section_177_checks_as_recorded():
    s = _section178()
    sphere = _rows("iitm_sphere.csv")
    assert len(sphere) == 6
    assert all(r["converged"] == "True" for r in sphere)
    worst = max(max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
                for r in sphere)
    assert worst <= 1e-10
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    ref = _rows("iitm_reference.csv")
    assert len(ref) == 4
    worst = max(max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
                for r in ref)
    assert worst <= 1e-6
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    ebcm = _rows("iitm_ebcm.csv")
    assert len(ebcm) == 10
    worst = max(max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
                for r in ebcm)
    assert f"{worst:.1e}".replace("e-0", "e-") in s


# -- section 179: the IITM without an axis of symmetry --------------------------

def _section181():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 181. ")[1].split("\n## ")[0].split())


def test_iitm_general_tilted_spheroid_live(tm):
    """Check 1 at n_max = 6: the general code on a tilted spheroid gives
    the axisymmetric T matrix rotated by Eq. (5.29)."""
    nmax, steps, eps, x, mr = 6, 40, 0.5, 1.5, 1.5 + 0.02j
    Ta = tm.full_from_blocks(tm.t_matrix_iitm(eps, x, mr, nmax, steps), nmax)
    ang = tuple(math.radians(v) for v in (40.0, 30.0, 20.0))
    Tr = tm.rotate_full(Ta, nmax, *ang)
    Tg = tm.t_matrix_iitm_general(tm._spheroid_semi_axes(eps, x), mr, nmax, steps,
                                  euler=ang)
    scale = float(np.max(np.abs(Ta)))
    assert float(np.max(np.abs(Tg - Tr))) <= 1e-10 * scale
    assert tm._reciprocity_error(Tg, nmax) <= 1e-13 * scale


def test_iitm_general_ellipsoid_reciprocity_live(tm):
    """Check 2 on a small triaxial ellipsoid, and the rotation invariance
    of C_ext and C_sca in random orientation."""
    nmax = 6
    semi = tm.ellipsoid_semi_axes((1.0, 0.75, 0.5), 1.0)
    T = tm.t_matrix_iitm_general(semi, 1.5 + 0.02j, nmax, 20)
    scale = float(np.max(np.abs(T)))
    assert tm._reciprocity_error(T, nmax) <= 1e-13 * scale
    ext, sca = tm.full_cross_sections(T)
    ext2, sca2 = tm.full_cross_sections(tm.rotate_full(T, nmax, 0.3, 1.1, -0.7))
    assert abs(ext2 / ext - 1) <= 1e-12
    assert abs(sca2 / sca - 1) <= 1e-12


def test_section_179_checks_as_recorded():
    s = _section181()
    tilted = _rows("iitm_tilted.csv")
    assert len(tilted) == 4
    worst = max(float(r["max_rel_element"]) for r in tilted)
    assert worst <= 1e-8
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    worst = max(max(abs(float(r["rel_cext"])), abs(float(r["rel_csca"])))
                for r in tilted)
    assert worst <= 1e-10
    ell = _rows("iitm_ellipsoids.csv")
    assert len(ell) == 4
    worst = max([float(r["reciprocity"]) for r in ell]
                + [float(r["reciprocity"]) for r in tilted])
    assert worst <= 1e-10
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    for r in ell:
        assert float(r["csca"]) <= float(r["cext"]) * (1 + 1e-10)
        assert r["cext"][:8] in s
    adda = _rows("iitm_adda.csv")
    assert len(adda) == 10
    for r in adda:
        assert f"{float(r['rel_cext']):.1e}".replace("e-0", "e-") in s
    ref = float(ell[0]["cext"])
    for _, ext in tm_jl():
        assert f"{ext / ref - 1:.2e}".replace("e-0", "e-") in s


def tm_jl():
    sys.path.insert(0, str(TOOLS))
    try:
        import tmatrix
        return tmatrix.IITM_GENERAL_JL
    finally:
        sys.path.remove(str(TOOLS))


# -- section 182: the orientation-averaged scattering matrix of any T matrix ----

def _section183():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 183. ")[1].split("\n## ")[0].split())


def test_chat_against_the_recurrence(tm):
    """C-hat by the Clebsch-Gordan relation of MM96's Appendix A equals
    their recurrence (A9) to (A14), with c_w's sign corrected."""
    for n in range(1, 4):
        for ll in range(1, 4):
            for m in range(-n, n + 1):
                for k in range(-ll, ll + 1):
                    c = tm.chat(m, n, k, ll, n + ll + 1)
                    for w in range(n + ll + 1):
                        r = tm.chat_recurrence(m, n, k, ll, w)
                        assert abs(c[w] - r) <= 1e-12 * max(1.0, abs(r))


def test_mm96_spheroid_against_the_book_live(tm):
    """Check 1 at n_max = 5: a tilted spheroid through MM96 gives the
    book's average of the same T matrix."""
    nmax = 5
    blk = tm.t_matrix_iitm(0.5, 1.2, 1.5 + 0.02j, nmax, 20)
    ext0, sca0 = tm.cross_sections(blk)
    ang = np.arange(0.0, 181.0, 15.0)
    ref = tm.scattering_matrix_elements(
        tm.expansion(tm.orientation_d(blk, nmax), sca0, nmax), ang)
    T = tm.rotate_full(tm.full_from_blocks(blk, nmax), nmax, 0.7, 0.5, 0.3)
    S, csca, cext = tm.full_scattering_matrix(T, nmax, ang)
    for k in ("11", "22", "33", "44", "12", "34"):
        assert np.max(np.abs(S[k] - ref["f" + k]) / ref["f11"]) <= 1e-12
    for k in ("13", "14", "23", "24", "31", "32", "41", "42"):
        assert np.max(np.abs(S[k]) / ref["f11"]) <= 1e-13
    assert abs(csca / sca0 - 1) <= 1e-12
    assert abs(cext / ext0 - 1) <= 1e-12


def test_mm96_random_t_against_the_numerical_average_live(tm):
    """Check 2 at n_max = 4: all sixteen elements of a reciprocal T matrix
    without symmetry against the quadrature over the Euler angles."""
    nmax = 4
    T = tm.reciprocal_random_t(nmax, seed=2)
    ang = np.array([20.0, 75.0, 130.0])
    S, _, _ = tm.full_scattering_matrix(T, nmax, ang)
    Z = tm.average_numerical(T, nmax, ang, 4 * nmax + 4, 2 * nmax + 4, 4 * nmax + 4)
    for k in Z:
        assert np.max(np.abs(S[k] - Z[k]) / S["11"]) <= 1e-12
    assert max(np.max(np.abs(S[k])) for k in ("13", "24", "41")) > 1e-3


def test_section_182_checks_as_recorded():
    s = _section183()
    sph = _rows("mm96_spheroids.csv")
    assert len(sph) == 4
    worst = max(float(r["six_elements"]) for r in sph)
    assert worst <= 1e-10
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    worst = max(float(r["other_elements"]) for r in sph)
    assert worst <= 1e-12
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    num = _rows("mm96_numerical.csv")
    assert len(num) == 2
    worst = max(float(r["max_rel_element"]) for r in num)
    assert worst <= 1e-8
    assert f"{worst:.1e}".replace("e-0", "e-") in s


# -- section 186: the default n~_max ---------------------------------------------

def _section187():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 187. ")[1].split("\n## ")[0].split())


def test_default_averages_every_order_and_equals_mie_for_a_sphere(tm):
    """Check 2: particle without nmax uses every order up to n_max, and a
    sphere then gives tools/mie.py's matrix; ntilde="book" takes
    converge's n~_max."""
    sys.path.insert(0, str(TOOLS))
    import mie
    nm, nt, _ = tm.converge(1.000001, 4.0, 1.05 + 0j)
    p = tm.particle(1.000001, 4.0, 1.05 + 0j)
    assert p["nt"] == p["nmax"] == nm
    assert tm.particle(1.000001, 4.0, 1.05 + 0j, ntilde="book")["nt"] == nt < nm
    with pytest.raises(ValueError):
        tm.particle(1.000001, 4.0, 1.05 + 0j, nmax=nm, ng=2 * nm, ntilde="book")
    ang = np.arange(0.0, 181.0, 10.0)
    f = tm.scattering_matrix_elements(tm.expansion(p["d"], p["csca"], p["nt"]), ang)
    s = mie.sphere(4.0, complex(1.05, 0.0), np.cos(np.radians(ang)))
    r = mie.mueller(s["s1"], s["s2"])
    shape = f["f11"] / f["f11"][0] - r["f11"] / r["f11"][0]
    assert np.max(np.abs(shape)) <= 1e-6
    for k, sign in (("f12", 1), ("f33", 1), ("f34", -1)):
        assert np.max(np.abs(f[k] / f["f11"] - sign * r[k] / r["f11"])) <= 1e-6


def test_section_186_checks_as_recorded():
    s = _section187()
    rows = _rows("ntilde.csv")
    assert len(rows) == 12
    worst = max(float(r["all_orders_vs_larger"]) for r in rows)
    assert worst <= 1e-4
    assert f"{worst:.1e}".replace("e-0", "e-") in s
    book = max(float(r["book_vs_larger"]) for r in rows)
    assert f"{book:.1e}".replace("e-0", "e-") in s
