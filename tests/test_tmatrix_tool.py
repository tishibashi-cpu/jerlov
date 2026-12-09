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
