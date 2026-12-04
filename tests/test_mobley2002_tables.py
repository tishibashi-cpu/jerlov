"""Mobley et al.'s (2002) Tables 1 to 3: DECISIONS.md section 161.

The checks read examples/data/mobley2002/rms.csv, which
tools/mobley2002_check.py writes; the tool is quick, so it is rerun."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "mobley2002_check.py").exists(),
    reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import mobley2002_check
        yield mobley2002_check
    finally:
        sys.path.remove(str(ROOT / "tools"))


def _rows():
    with open(ROOT / "examples" / "data" / "mobley2002" / "rms.csv",
              newline="") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 161. ")[1].split("\n## ")[0].split())


@source_tree
def test_the_csv_is_the_tool(tool):
    fresh = [{k: str(v) for k, v in r.items()} for r in tool.rows()]
    assert fresh == _rows()


@source_tree
def test_backscatter_fractions(tool):
    # check 1
    g = tool.OTHG_G
    closed = (1 - g) / (2 * g) * ((1 + g) / math.sqrt(1 + g * g) - 1)
    for value in (tool.FF.backscatter_ratio, closed,
                  tool.backscatter(tool.othg), tool.backscatter(tool.haltrin)):
        assert round(value, 4) == 0.0183
    _, table = tool._table2()
    ratio = float(tool.haltrin(np.array([180.0]))[0] / table[-1])
    assert 6.5 < ratio < 7.5


@source_tree
def test_the_analytic_pairs():
    # check 2: as recorded in the section's result
    rows = [r for r in _rows() if not r["petzold"]]
    assert len(rows) == 18
    close = [abs(float(r["computed"]) - float(r["printed"])) <= 0.3
             for r in rows]
    section = _section()
    assert f"{sum(close)} of the 18 entries" in section
    for r, ok in zip(rows, close):
        if not ok:
            assert "Haltrin" in (r["first"], r["second"]) and r["sine"] == "0"
            assert abs(float(r["computed"]) - float(r["printed"])) <= 1.0
