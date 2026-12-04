"""The Ocean Optics Web Book's HydroLight runs: DECISIONS.md section 159.

The checks read the CSVs tools/webbook_check.py wrote into
examples/data/webbook/; the eigenvalue itself is also run here at a coarse
grid, and the surface part in full (it is quick and has no noise)."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "webbook"
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "webbook_check.py").exists(),
    reason="not running from a source tree")


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 159. ")[1].split("\n## ")[0].split())


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import webbook_check
        yield webbook_check
    finally:
        sys.path.remove(str(ROOT / "tools"))


def _k(rows, water, theta, n, bb=None):
    for r in rows:
        if (r["water"] == water and float(r["theta_c_deg"]) == theta
                and int(r["n"]) == n
                and (bb is None or float(r["backscattering"]) == bb)):
            return float(r["k_inf"])
    raise KeyError((water, theta, n, bb))


@source_tree
def test_the_eigenvalue_converges():
    # check 1
    rows = _rows("kinf.csv")
    for water in ("scattering", "absorbing"):
        bb = float(next(r for r in rows if r["water"] == water)
                   ["backscattering"])
        best = _k(rows, water, 2.0, 400, bb)
        for theta, n in ((3.0, 400), (2.0, 200)):
            assert abs(_k(rows, water, theta, n, bb) / best - 1) < 0.003


@source_tree
def test_the_eigenvalue_is_reproduced(tool):
    # the tool's eigenvalue, rerun at its coarse grid
    rows = _rows("kinf.csv")
    bb = float(rows[0]["backscattering"])
    k = tool.k_inf(0.2, 0.8, 3.0, 200)
    assert k == pytest.approx(_k(rows, "scattering", 3.0, 200, bb),
                              abs=1e-5)


@source_tree
def test_the_monte_carlo_agrees_with_the_eigenvalue():
    # check 2
    rows = _rows("kinf.csv")
    bb = float(rows[0]["backscattering"])
    k = _k(rows, "scattering", 2.0, 400, bb)
    checked = [r for r in _rows("mc_kd.csv")
               if r["water"] == "scattering"
               and 20.0 <= float(r["z0"]) < 40.0]
    assert len(checked) == 4
    for r in checked:
        kd, se = float(r["kd"]), float(r["kd_se"])
        assert abs(kd - k) <= 3 * se + 0.005 * k, r


@source_tree
def test_the_ratios_to_the_page_are_recorded():
    # check 3: no pass mark, but the section must state what the CSV says
    section = _section()
    for r in _rows("kinf.csv"):
        if float(r["theta_c_deg"]) == 2.0 and int(r["n"]) == 400:
            assert r["k_inf"][:6] in section, r


@source_tree
def test_the_surface(tool):
    # check 4
    rows = {r["quantity"]: r for r in _rows("surface.csv")}
    fresh = {r["quantity"]: {k: str(v) for k, v in r.items()}
             for r in tool.surface_rows()}
    assert rows == fresh
    assert float(rows["ed_below"]["engine"]) == pytest.approx(0.938995,
                                                              abs=1e-6)
    assert float(rows["eu_air"]["engine"]) == pytest.approx(0.061005,
                                                            abs=1e-6)
    eu = rows["eu_air"]
    assert abs(float(eu["fresnel_55_65"]) / float(eu["page"]) - 1) < 1e-3
    ed = rows["ed_below"]
    assert abs(float(ed["fresnel_55_65"]) / float(ed["page"]) - 1) < 5e-4
    assert math.isclose(float(ed["engine"]),
                        1 - float(eu["engine"]), abs_tol=1e-8)
