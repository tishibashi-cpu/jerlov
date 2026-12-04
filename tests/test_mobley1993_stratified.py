"""Problem 3 of Mobley et al. (1993), stratified water, by a Monte Carlo in
tools: DECISIONS.md section 164. The tests recompute the measure from the
stored runs, check the tool's inputs against the paper's equations, run
the tool briefly, and find the section's figures in the runs."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

from jerlov._data import trapezoid

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "mobley1993"
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "mobley1993_stratified.py").exists(),
    reason="not running from a source tree")


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _posed():
    return [r for r in _rows("stratified.csv") if r["table5"]]


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 164. ")[1].split("\n## ")[0].split())


def _agrees(r):
    x, se = float(r["jerlov"]), float(r["jerlov_se"])
    mean, s = float(r["table5"]), float(r["table5_s_over_x"])
    return abs(x - mean) <= 2 * s * mean + 3 * se + 0.005 * mean


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import mobley1993_stratified
        yield mobley1993_stratified
    finally:
        sys.path.remove(str(ROOT / "tools"))


@source_tree
def test_the_inputs_are_the_papers(tool):
    # Eq. (7a) at the maximum: C0 + h / (s sqrt(2 pi))
    assert float(tool.chlorophyll(17.0)) == pytest.approx(
        0.2 + 144 / (9 * math.sqrt(2 * math.pi)))
    a, b = tool.iops(0.0, h=0.0)
    assert float(a) == pytest.approx(0.0257 + 0.04 * 0.2 ** 0.602)
    assert float(b) == pytest.approx(0.0029 + 0.33 * 0.2 ** 0.620)
    water = tool.Water()
    assert water.c_max == pytest.approx(sum(tool.iops(17.0)), rel=1e-6)
    assert round(water.c_max, 4) == 1.2145      # as section 164 states
    assert set(tool.TABLE5) == set(tool.DEPTHS)


@source_tree
@pytest.mark.parametrize("depth", [5.0, 25.0, 60.0, 400.0])
def test_the_optical_depth(tool, depth):
    water = tool.Water()
    z = np.linspace(0.0, depth, 200_001)
    a, b = tool.iops(z)
    assert float(water.optical_depth(depth)) == pytest.approx(
        trapezoid(a + b, z), rel=1e-6)


@source_tree
def test_a_short_run(tool):
    # the transport runs, and the light falls with depth
    import mobley1993_benchmark as bench
    out = tool.simulate(tool.Water(), 7, 2000, particles=bench.table2(),
                        ray=bench.rayleigh())
    assert np.all(np.diff(out["ed"]) < 0)
    assert np.all(out["e0u"] > 0) and np.all(out["lu"] > 0)


@source_tree
def test_check_1_is_met():
    rows = _rows("stratified_check.csv")
    assert len(rows) == 9
    z = [abs(float(r["tool"]) - float(r["engine"]))
         / math.hypot(float(r["tool_se"]), float(r["engine_se"]))
         for r in rows]
    assert max(z) < 3
    section = _section()
    assert f"the largest {max(z):.2f}" in section
    ratios = [float(r["tool"]) / float(r["engine"]) for r in rows]
    assert f"{min(ratios):.4f} to {max(ratios):.4f}" in section


@source_tree
def test_the_measure_and_the_ratios():
    rows = _posed()
    assert len(rows) == 9
    agree = sum(_agrees(r) for r in rows)
    assert agree >= 8                       # the measure set in the plan
    section = _section()
    assert f"all {agree} entries of problem 3 agree" in section
    ratio = {(r["depth_m"], r["quantity"]):
             float(r["jerlov"]) / float(r["table5"]) for r in rows}
    for q in ("Ed", "Eou", "Lu"):
        a, b, c = (ratio[(d, q)] for d in ("5", "25", "60"))
        assert f"{q} {a:.4f}, {b:.4f} and {c:.4f}" in section \
            or f"{q} is {a:.4f}, {b:.4f} and {c:.4f}" in section


@source_tree
def test_the_one_percent_level(tool):
    level = tool.one_percent(_rows("stratified.csv"))
    assert 19 < level < 23
    assert f"at {level:.2f} m" in _section()
