"""What an uncertain a and b do to Kd and rrs, tools/adjoint_error.py:
DECISIONS.md sections 232 and 233."""

from __future__ import annotations

import csv
import pathlib
import sys

import numpy as np
import pytest

import jerlov

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "adjoint_error.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import adjoint_error
        yield adjoint_error
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / f"error_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


def _of(rows, result):
    return [r for r in rows if r["result"] == result]


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 233. ")[1].split("\n## ")[0].split())


def test_the_algebra(tool):
    for r in tool.algebra():
        limit = 1e-5 if r["correlation"] == "wholly correlated" else 1e-12
        assert abs(float(r["rel"])) < limit, r


def test_the_sampling(tool, section):
    rows = _rows("sampling")
    assert len(rows) == 24
    kd, rrs = (_of(rows, k) for k in ("kd", "rrs"))
    worst = np.abs(_column(kd, "ratio") - 1).max()
    assert f"Kd is within {100 * worst:.1f} percent" in section
    for size, words in (("0.05", "at 5 percent"), ("0.1", "at 10"),
                        ("0.2", "at 20"), ("0.3", "at 30")):
        off = 1 - _column([r for r in rrs
                           if r["relative_deviation"] == size], "ratio")
        assert np.all(off > 0)
        assert f"{100 * off.max():.1f} percent {words}" in section
    # a few drawn again
    a, b = tool._mean_water()
    x = np.random.default_rng(1).standard_normal((300, 2))
    v = np.array([tool.values((a * (1 + 0.05 * p), b * (1 + 0.05 * q), 488.0))
                  for p, q in x])
    got = tool.first_order(a, b, 488.0, 0.05 * a, 0.05 * b, 0.0)
    assert got.deviation == pytest.approx(v.std(axis=0, ddof=1), rel=0.12)


def test_the_campaigns(tool, section):
    rows = _rows("campaigns")
    for result, name in (("kd", "Kd"), ("rrs", "rrs")):
        some = _of(rows, result)
        near = int(np.sum(np.abs(_column(some, "ratio") - 1) <= 0.2))
        log = _column(some, "logarithms_ratio")
        assert len(some) == 34 and near < 0.8 * 34
        assert f"{near} of 34 for {name}" in section
        assert np.all(np.abs(log - 1) <= 0.2)
        assert f"{log.min():.2f} to {log.max():.2f} for {name}" in section
    small = [float(r["ratio"]) for r in _of(rows, "kd")
             if float(r["a_deviation"]) <= 0.45 * float(r["a"])
             and float(r["b_deviation"]) <= 0.45 * float(r["b"])]
    assert (f"the {len(small)} cells where neither deviation passes 45 percent "
            f"of its mean it holds for Kd in all, {min(small):.2f} to "
            f"{max(small):.2f}") in section
    r = _column(_of(rows, "kd"), "correlation")
    assert f"positive in {np.sum(r > 0)} of the 34" in section
    assert f"the median {np.median(r):.2f}" in section
    assert f"from {r.min():.2f} to {r.max():.2f}" in section
    for result in ("kd", "rrs"):
        some = _of(rows, result)
        ratio = (_column(some, "logarithms_without_correlation")
                 / _column(some, "by_logarithms"))
        assert (f"{ratio.min():.2f} to {ratio.max():.2f}, the median "
                f"{np.median(ratio):.2f}") in section


def test_the_parts(section):
    rows = _rows("campaigns")
    for blue, words in ((True, "to 555 nm"), (False, "from 630 nm")):
        cells = []
        for result in ("kd", "rrs"):
            some = [r for r in _of(rows, result)
                    if (float(r["wavelength_nm"]) < 600) == blue]
            cells += [f"{np.median(_column(some, k)):.2f}"
                      for k in ("logarithms_by_a", "logarithms_by_b")]
        assert f"| {words} | " + " | ".join(cells) + " |" in section
    for result in ("kd", "rrs"):
        some = _of(rows, result)
        for key in ("station_HAOCE_11", "station_AUTEC_8"):
            v = _column(some, key)
            assert f"{v.min():.2f} to {v.max():.2f}" in section, key


def test_the_campaigns_that_measured_kd(tool, section):
    rows = _rows("matched")
    assert len(rows) == 12
    one, two = (_column(rows, k) for k in ("measured_deviation",
                                           "from_a_and_b_deviation"))
    assert np.all(two > one)
    ratio = two / one
    assert f"{ratio.min():.1f} to {ratio.max():.1f} times" in section
    r = _column(rows, "correlation")
    assert f"from {r.min():.2f} to {r.max():.2f}, the median {np.median(r):.2f}" \
        in section
    m = _column(rows, "median_solved_over_measured")
    assert f"{m.min():.2f} to {m.max():.2f} of the measured" in section


def test_one_cell_again(tool):
    cells, _ = tool._campaigns()
    ab = cells["II", 488.0]
    old = [r for r in _rows("campaigns")
           if (r["water_type"], r["wavelength_nm"]) == ("II", "488")]
    a, b = ab.mean(axis=0)
    da, db = ab.std(axis=0, ddof=1)
    got = tool.first_order(a, b, 488.0, da, db, np.corrcoef(ab.T)[0, 1])
    assert got.relative == pytest.approx(_column(old, "first_order"), rel=1e-3)
    own = np.log([tool.values((p, q, 488.0)) for p, q in ab])
    assert own.std(axis=0, ddof=1) == pytest.approx(
        _column(old, "campaigns_deviation"), rel=1e-3)


def test_the_correlation_is_the_callers(tool):
    s = tool.solve(0.1, 0.3, 488.0)
    wanted = tool.kd_and_rrs(s)
    sigma = {("a", 0): 0.01, ("b", 0): 0.03}
    unit = [tool.phase.particles(tool.mc.STATION, cut=False)]
    with pytest.raises(TypeError, match="correlation"):
        tool.spread(s, wanted, sigma)
    with pytest.raises(jerlov.MissingQuantityError, match="correlations"):
        tool.spread(s, wanted, sigma, None, unit)
    for bad in (np.eye(3), [[1, 0.5], [0.2, 1]], [[1, 2], [2, 1]],
                [[2, 0], [0, 1]], [[1, np.nan], [np.nan, 1]]):
        with pytest.raises(ValueError, match="correlation"):
            tool.spread(s, wanted, sigma, bad, unit)
    for wrong in (-0.01, np.inf, np.nan):
        with pytest.raises(ValueError, match="deviations"):
            tool.spread(s, wanted, {**sigma, ("a", 0): wrong}, np.eye(2),
                        unit)
    got = tool.spread(s, wanted, sigma, np.eye(2), unit)
    assert np.diag(got.correlation) == pytest.approx([1, 1])
