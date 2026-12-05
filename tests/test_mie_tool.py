"""Mie scattering in tools/mie.py, DECISIONS.md section 167. Check 4 (limits
and identities) runs here; checks 1 to 3 are recomputed from the stored
runs and found in the section, and the tool is run again on a few of
them."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "mie"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "mie.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def mie():
    sys.path.insert(0, str(TOOLS))
    try:
        import mie as module
        yield module
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 167. ")[1].split("\n## ")[0].split())


def _unit(s):
    """One unit of the last printed digit."""
    s = s.strip()
    if "E" in s:
        mant, exp = s.split("E")
        return 10.0 ** (int(exp) - len(mant.split(".")[1]))
    return 10.0 ** -len(s.split(".")[1])


# -- check 1: Wiscombe (1979), Appendix III ---------------------------------

MISPRINTS = {("A22", "10", "s2_re")}


def _check1():
    out = []
    for r in _rows("wiscombe1979_check.csv"):
        names = (("qext", "qsca", "qabs", "g") if r["angle"] == "" else
                 ("s1_re", "s1_im", "s2_re", "s2_im", "intensity",
                  "polarisation"))
        for name in names:
            if r[name] == "":
                continue
            d = abs(float(r["t_" + name]) - float(r[name])) / _unit(r[name])
            out.append(((r["page"], r["angle"], name), d))
    return out


def test_check_1_the_transcription_holds_together():
    """Every row's printed intensity and polarisation follow from its
    printed S1 and S2, apart from the misprint."""
    failing = []
    for r in _rows("wiscombe1979.csv"):
        cells = [r[k] for k in ("s1_re", "s1_im", "s2_re", "s2_im")]
        if r["angle"] == "" or "" in cells:
            continue
        a, b, c, d = (float(v) for v in cells)
        i1, i2 = a * a + b * b, c * c + d * d
        di = sum(abs(float(v)) * _unit(v) / 2 for v in cells)
        dp = 4 * di / (i1 + i2)
        if (abs((i1 + i2) / 2 - float(r["intensity"]))
                > _unit(r["intensity"]) + di
                or abs((i2 - i1) / (i2 + i1) - float(r["polarisation"]))
                > _unit(r["polarisation"]) + dp):
            failing.append((r["page"], r["angle"]))
    assert failing == [("A22", "10")]


def test_check_1_against_wiscombe():
    values = _check1()
    kept = [d for key, d in values if key not in MISPRINTS]
    within = sum(d <= 1 for _, d in values)
    assert len(values) == 1796
    assert within >= 0.99 * len(values) and max(kept) <= 10
    assert [key for key, d in values if d > 10] == sorted(MISPRINTS)
    assert f"{within} of the {len(values)} values" in _section()


def test_check_1_the_tool_gives_the_stored_values(mie):
    rows = [r for r in _rows("wiscombe1979_check.csv")
            if r["page"] == "A26" and r["angle"] in ("", "0", "90", "180")]
    s = mie.sphere(10.0, complex(1.5, -0.1), np.cos(np.radians([0, 90, 180])))
    assert float(rows[-1]["t_qext"]) == pytest.approx(s["qext"], rel=1e-9)
    assert float(rows[-1]["t_g"]) == pytest.approx(s["g"], rel=1e-9)
    for k, r in enumerate(rows[:3]):
        assert float(r["t_s1_re"]) == pytest.approx(s["s1"][k].real,
                                                    rel=1e-8, abs=1e-12)


# -- check 1b: Wiscombe's MVTstNew ---------------------------------------------

def test_check_1b_mvtstnew():
    rows = _rows("mvtstnew.csv")
    assert len(rows) == 525
    ok = strict = 0
    for r in rows:
        t, x = float(r["wiscombe"]), float(r["tool"])
        floor = 1e-7 * float(r["s_forward_abs"] or 0)
        ok += abs(x - t) <= 1e-6 * abs(t) + floor
        strict += abs(x - t) <= 1e-4 * abs(t) + floor
    assert ok >= 0.99 * len(rows) and strict == len(rows)
    assert f"{ok} of the {len(rows)} values" in _section()


def test_check_1b_the_tool_gives_the_stored_values(mie):
    for r in _rows("mvtstnew.csv")[:3]:      # case 5: Q_ext, Q_sca, g Q_sca
        s = mie.sphere(float(r["x"]), complex(float(r["m_re"]),
                                              -float(r["m_im"])))
        mine = {"QE": s["qext"], "QS": s["qsca"],
                "GQ": s["g"] * s["qsca"]}[r["quantity"]]
        assert float(r["tool"]) == pytest.approx(mine, rel=1e-8)


# -- check 2: OSOAA, one sphere -----------------------------------------------

def test_check_2_osoaa_one_sphere():
    values = within = spheres = 0
    worst = 0.0
    for name in ("s40", "s40g150", "j40", "j40g150"):
        rows = _rows(f"osoaa_sphere_{name}.csv")
        spheres += len(rows)
        values += sum(int(r["values"]) for r in rows)
        within += sum(int(r["within"]) for r in rows)
        assert max(float(r["worst_1e3"]) for r in rows) <= 1
        for r in rows:
            for q in ("qext", "qsca", "g"):
                o, t = float(r[q + "_osoaa"]), float(r[q + "_tool"])
                worst = max(worst, abs(t - o) / abs(o))
    assert spheres == 26000 and worst <= 1e-5
    assert within >= 0.999 * values
    assert f"{within:,} of the {values:,} values".replace(",", " ") \
        in _section()


def test_check_2_osoaa_grid_is_reproduced(mie):
    grid = mie.osoaa_grid(1100.0)
    rows = _rows("osoaa_sphere_s40.csv")
    assert len(grid) == len(rows) == 4900
    assert all(np.float32(g) == np.float32(float(r["alpha"]))
               for g, r in zip(grid, rows))


# -- check 3: OSOAA, a size distribution --------------------------------------

def test_check_3_osoaa_size_distribution():
    for name in ("j35", "j40", "j45", "lnd"):
        rows = _rows(f"osoaa_granu_{name}.csv")
        assert [r["quantity"] for r in rows[:3]] == [
            "number", "ext_cross_section", "sca_cross_section"]
        for r in rows[:3]:
            assert float(r["tool"]) == pytest.approx(float(r["osoaa"]),
                                                     rel=1e-4)
        phase = rows[3:]
        assert len(phase) == 246
        for r in phase:
            o = float(r["osoaa"])
            unit = (10.0 ** (math.floor(math.log10(abs(o))) - 3) if o
                    else 1e-4)
            assert abs(float(r["tool"]) - o) <= unit


# -- check 4: limits and identities -------------------------------------------

def test_check_4_no_absorption_and_forward(mie):
    for x in (0.1, 1.0, 10.0, 100.0, 1000.0):
        for m in (1.05, 1.33, 1.5, 2.0):
            s = mie.sphere(x, complex(m, 0.0), np.array([1.0]))
            assert abs(s["qext"] - s["qsca"]) <= 1e-12 * s["qsca"]
            assert s["s1"][0] == s["s2"][0]


@pytest.mark.parametrize("x,m", [(10.0, 1.5), (100.0, 1.5 - 0.1j),
                                 (30.0, 1.05), (2.0, 1.33)])
def test_check_4_phase_function_and_g(mie, x, m):
    mu, w = np.polynomial.legendre.leggauss(int(4 * x) + 200)
    s = mie.sphere(x, complex(m), mu)
    # the phase function over 4 pi: 4 F11 / (x^2 Q_sca), F11 the mean of
    # |S1|^2 and |S2|^2, so that its mean over the sphere is one
    p = 2 * (abs(s["s1"]) ** 2 + abs(s["s2"]) ** 2) / (x * x * s["qsca"])
    norm = 0.5 * np.sum(w * p)
    assert norm == pytest.approx(1.0, abs=1e-6)
    assert 0.5 * np.sum(w * p * mu) / norm == pytest.approx(s["g"],
                                                           abs=1e-6)


@pytest.mark.parametrize("m", [1.33, 1.5 - 0.1j, 1.05])
def test_check_4_rayleigh_limit(mie, m):
    x, mu = 0.001, np.array([0.3, -0.7])
    s = mie.sphere(x, complex(m), mu)
    k = (m * m - 1) / (m * m + 2)
    assert s["qsca"] == pytest.approx(8 / 3 * x**4 * abs(k) ** 2, rel=1e-5)
    i1, i2 = abs(s["s1"]) ** 2, abs(s["s2"]) ** 2
    np.testing.assert_allclose((i2 - i1) / (i2 + i1),
                               -(1 - mu**2) / (1 + mu**2), atol=1e-5)


def test_check_4_large_sphere_and_mueller(mie):
    assert abs(mie.sphere(5000.0, 1.5 + 0j)["qext"] / 2 - 1) <= 0.005
    mu = np.linspace(-1, 1, 181)
    s = mie.sphere(10.0, 1.5 - 0.1j, mu)
    f = mie.mueller(s["s1"], s["s2"])
    np.testing.assert_allclose(f["f12"] ** 2 + f["f33"] ** 2 + f["f34"] ** 2,
                               f["f11"] ** 2, rtol=1e-10)


def test_check_4_a_matrix_the_package_accepts(mie):
    import jerlov
    angles = np.linspace(0.0, 180.0, 181)
    mu = np.cos(np.radians(angles))
    wa = 0.44 / 1.34
    r = np.geomspace(0.05, 5.0, 120)
    weights = mie.junge(r, 4.0, 0.01, 200.0) * np.gradient(r)
    alpha = 2 * np.pi * r / wa
    spheres = [mie.sphere(a, 1.05 + 0j, mu) for a in alpha]
    f = {k: np.array([mie.mueller(s["s1"], s["s2"])[k] for s in spheres])
         for k in ("f11", "f12", "f33", "f34")}
    total = mie.distribution(alpha, weights,
                             np.array([s["qext"] for s in spheres]),
                             np.array([s["qsca"] for s in spheres]), f)
    matrix = mie.scattering_matrix(angles, total["f"], "test: Junge 4.0")
    assert isinstance(matrix, jerlov.ScatteringMatrix)
