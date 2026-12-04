"""Raman light deep in Loisel et al.'s (2023) HydroLight runs: DECISIONS.md
section 163, a report with no pass mark. The database is not shipped; the
tests check the CSV against the selection rule and the section's text."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "loisel2023_raman.py").exists(),
    reason="not running from a source tree")


def _rows():
    with open(ROOT / "examples" / "data" / "loisel2023" / "raman.csv",
              newline="") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 163. ")[1].split("\n## ")[0].split())


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import loisel2023_raman
        yield loisel2023_raman
    finally:
        sys.path.remove(str(ROOT / "tools"))


@source_tree
def test_the_cells_meet_the_rule(tool):
    rows = _rows()
    assert len(rows) == tool.CELLS
    for r in rows:
        kd = float(r["kd_45_50"])
        assert abs(float(r["kd_40_45"]) / kd - 1) < tool.SETTLED
        assert kd < tool.RAMAN_ONLY * float(r["a"])
        assert float(r["k_inf_min"]) <= float(r["k_inf_3625"])
        assert math.isclose(float(r["ratio"]), kd / float(r["kd_model"]),
                            rel_tol=1e-4)


@source_tree
def test_walrafen_is_a_distribution(tool):
    kappa = np.arange(2000.0, 5000.0, 1.0)
    total = float(np.sum(tool.walrafen(kappa)) * 1.0)
    # each Gaussian integrates to w * sqrt(pi / (4 ln 2))
    assert total == pytest.approx(math.sqrt(math.pi / (4 * math.log(2))),
                                  rel=1e-6)
    assert tool.MEAN_SHIFT == pytest.approx(3383.75)


@source_tree
def test_the_section_states_the_csv():
    rows = _rows()
    ratio = np.median([float(r["ratio"]) for r in rows])
    shifts = [float(r["effective_shift"]) for r in rows]
    section = _section()
    assert f"median {ratio:.4f}" in section
    assert f"median {np.nanmedian(shifts):g} per cm" in section
    assert f"In {sum(math.isnan(s) for s in shifts)} cells" in section
