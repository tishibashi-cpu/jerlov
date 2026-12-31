"""Waves in the solver with an adjoint, tools/adjoint_waves.py: DECISIONS.md
sections 230 and 231."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "adjoint_waves.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import adjoint_waves
        yield adjoint_waves
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / f"waves_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 231. ")[1].split("\n## ")[0].split())


def test_the_surface_alone(tool):
    rows, old = tool.surface_alone(), _rows("surface")
    assert _column(rows, "got") == pytest.approx(_column(old, "got"),
                                                 rel=1e-6)
    over = []
    for r in rows:
        off = abs(float(r["off"]))
        if "let in" in r["case"]:
            assert off < 1e-3
        else:
            assert abs(float(r["finer"])) < 2e-3
            over += [r["case"]] if off > 5e-3 else []
            if "uniform" in r["case"]:
                assert off < 5.5e-5
    assert over == ["from cosine 0.730"]


def test_the_beams_carry_the_light(tool):
    waves = tool.Waves(tool.slope_variance(5.0))
    mu, phi, light, at, each, poly = waves._sun(math.cos(math.radians(40)),
                                                1.34)
    assert each.sum() == pytest.approx(light.sum(), rel=1e-12)
    # a Gauss quadrature: exact for polynomials to degree 15
    for k in (1, 7, 15):
        assert each @ at ** k == pytest.approx(light @ mu ** k, rel=1e-10)
    angles, share = waves.turns(math.cos(math.radians(40)), 1.34, 2.0, 1.0)
    assert share.sum(axis=0) == pytest.approx(np.ones(tool.BEAMS), rel=1e-9)
    assert angles.size == share.shape[0]


def test_a_nearly_flat_surface(tool):
    for r in tool.nearly_flat():
        assert abs(float(r["rel"])) < (2.2e-5 if "radiance" in r["quantity"]
                                       else 3.1e-6), r


def test_problem_5(tool):
    rows, old = tool.problem_5(), _rows("problem5")
    assert _column(rows, "adjoint_tool") == pytest.approx(
        _column(old, "adjoint_tool"), rel=2e-6)
    assert sum(r["agrees"] for r in rows) == 9
    assert np.max(np.abs(_column(rows, "z"))) < 1.8


def test_question_5s_runs(tool, section):
    rows, old = tool.question_5(), _rows("question5")
    assert _column(rows, "adjoint_tool") == pytest.approx(
        _column(old, "adjoint_tool"), rel=2e-6)
    z = np.abs(_column(rows, "z"))
    assert np.sum(z <= 3) == 12 and f"the other {z.max():.1f}" in section
    model = _column(rows, "model") / _column(rows, "adjoint_tool")
    near = int(np.sum(np.abs(model - 1) <= 0.1))
    assert f"within 10 percent of it in {near} of the 13" in section


def test_the_run_that_is_far(section):
    rows = _rows("seeds")
    v, own = _column(rows, "rrs"), _rows("question5")[0]
    assert abs(float(own["z"])) > 3 and v.size == 16
    error = v.std(ddof=1) / 4
    z = abs(float(own["adjoint_tool"]) - v.mean()) / error
    assert f"average within {z:.1f} of their standard error" in section
    assert f"scatter by {v.std(ddof=1):.1e} where" in section
    assert f"gave {float(own['standard_error']):.1e}" in section


def test_the_slopes(tool):
    stored = _rows("adjoint")
    assert len(stored) == 95
    off = sorted(abs(float(r["rel"])) for r in stored)
    assert off[-1] < 2.7e-6 and off[-2] < 2.7e-7
    s = tool.adjoint._three(waves=tool.SHAKEN)
    layers = tool.adjoint.three_layers()[0]
    _, _, slope = tool.adjoint._three_results(s.results())[0]
    grad = s.gradient(slope)
    for what, where, h in (("b", 0, 1e-3), (140.0, 1, 1e-4),
                           ("albedo", None, 1e-3)):
        up, down = (tool.adjoint._three_results(tool.adjoint._three(
            (what, where, m * h), waves=tool.SHAKEN).results())[0][1]
            for m in (1, -1))
        assert tool.adjoint.by_change(grad, layers, what, where) == \
            pytest.approx((up - down) / (2 * h), rel=2e-4)


def test_the_directions(tool, section):
    rows = _rows("streams")
    for r in rows:
        assert float(r["lu"]) < 5e-3
        assert max(float(r[q]) for q in ("ed", "eu", "eo")) < 1e-3
    own = [r for r in rows if (r["streams"], r["light"])
           in (("16", "sun"), ("32", "sky"))]
    flux = max(float(r[q]) for r in own for q in ("ed", "eu", "eo"))
    assert f"at most {100 * flux:.3f} percent" in section
    assert f"Lu by {100 * max(float(r['lu']) for r in own):.3f}" in section


def test_the_monte_carlo(tool, section):
    rows = _rows("runs")
    z = np.abs(_column(rows, "z"))
    cell = np.array([r["quantity"] == "radiance" for r in rows])
    far = np.array([bool(r["from_beam_deg"]) and float(r["from_beam_deg"])
                    >= tool.views.NEAR_BEAM_DEG for r in rows])
    assert np.sum(~cell) == 40
    lu = [float(r["standard_error"]) / float(r["monte_carlo"]) for r in rows
          if r["quantity"] == "lu"]
    assert 0.0085 < np.median(lu) < 0.0125
    for some, least in ((~cell, 38), (far, 0.95 * far.sum())):
        near = int(np.sum(z[some] <= 3))
        assert near >= least
        assert f"{near} of the {some.sum()}" in section
        assert f"the largest {z[some].max():.1f}" in section
    beam = np.array([float(r["from_beam_deg"] or -1) for r in rows])
    near = cell & (beam < 20)
    assert np.sum(near) == 58 and np.sum(near & (beam >= 5)) == 42
    assert np.sum(z[near & (beam >= 5)] <= 3) == 39
    assert np.all(z[cell & (beam < 5)] > 3)
    ratio = (_column(rows, "adjoint_tool")
             / _column(rows, "monte_carlo"))[cell & (beam < 5)]
    assert f"it is {ratio.min():.2f} to {ratio.max():.2f} of" in section


def test_a_run_again(tool):
    case = tool.CASES[-1]
    r, _, _ = tool._case(case)
    old = [x for x in _rows("runs") if x["sun_deg"] == "sky"]
    got = [r[q][k] for q in tool.sky_tool.QUANTITIES for k in range(2)]
    assert got == pytest.approx(_column(old, "adjoint_tool"), rel=2e-6)


def test_what_the_waves_do(section):
    rows = _rows("deep")
    by = {(r["a"], r["bp_over_a"], r["sun_deg"], r["wind_m_s"]): r
          for r in rows}
    for wind in ("2.0", "5.0", "10.0", "15.0"):
        text = []
        for sun in ("30.0", "60.0"):
            for q in ("kd_over_a", "rrs", "ratio_below"):
                v = [float(by[a, b, sun, wind][q])
                     / float(by[a, b, sun, "0.0"][q])
                     for a in ("0.05", "0.2") for b in ("3.0", "30.0")]
                ends = f"{min(v):.3f}", f"{max(v):.3f}"
                text.append(ends[0] if ends[0] == ends[1]
                            else " to ".join(ends))
        assert f"| {float(wind):g} | " + " | ".join(text) + " |" in section


def test_refusals(tool):
    for bad in ((0.0, "all"), (-1.0, "all"), (math.nan, "all"),
                (0.01, "two")):
        with pytest.raises(ValueError, match="facets"):
            tool.Waves(*bad)
