"""K_inf against Loisel et al.'s (2023) HydroLight database: DECISIONS.md
section 162. The database is not shipped; the tests read the CSV the tool
wrote, which keeps each cell's IOPs, and recompute K_inf from them."""

from __future__ import annotations

import csv
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "loisel2023_check.py").exists(),
    reason="not running from a source tree")


def _rows():
    with open(ROOT / "examples" / "data" / "loisel2023" / "kinf.csv",
              newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import loisel2023_check
        yield loisel2023_check
    finally:
        sys.path.remove(str(ROOT / "tools"))


@source_tree
def test_the_duplicated_profile_files(tool):
    # check 1
    md5 = tool.PROFILE_MD5
    assert md5["130"] == md5["230"] and md5["160"] == md5["260"]
    assert len({md5["100"], md5["200"], md5["400"]}) == 3
    data = (ROOT / "DATA.md").read_text()
    assert md5["130"] in data and md5["160"] in data


@source_tree
def test_k_inf_against_hydrolight():
    # check 2
    rows = _rows()
    assert len(rows) == 200
    q = np.array([float(r["ratio_quads"]) for r in rows])
    assert 0.995 <= np.median(q) <= 1.010
    assert np.mean(np.abs(q - 1) <= 0.01) >= 0.8


@source_tree
def test_the_raman_rule_held(tool):
    for r in _rows():
        k, k_exc = float(r["k_inf_quads"]), float(r["k_inf_exc_quads"])
        assert (k_exc - k) * tool.RAMAN_DEPTH_M >= tool.RAMAN_DECAY
        assert abs(float(r["kd_40_45"]) / float(r["kd_45_50"]) - 1) < 0.002


@source_tree
def test_k_inf_is_reproduced_from_the_csv(tool):
    t = tool.transfers()["hydrolight"]
    for r in _rows()[:5]:
        k = tool.k_inf(t, float(r["a"]), float(r["b_water"]),
                       float(r["b_phytoplankton"]), float(r["b_nonalgal"]))
        assert k == pytest.approx(float(r["k_inf_quads"]), rel=1e-5)
