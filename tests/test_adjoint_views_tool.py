"""Radiance in any direction from the solver with an adjoint,
tools/adjoint_views.py: DECISIONS.md sections 228 and 229."""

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
pytestmark = pytest.mark.skipif(not (TOOLS / "adjoint_views.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def views():
    sys.path.insert(0, str(TOOLS))
    try:
        import adjoint_views
        yield adjoint_views
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / f"views_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 229. ")[1].split("\n## ")[0].split())


def test_the_associated_functions_add_up(views):
    # the addition theorem, and order 0 as before
    legendre = views.adjoint.legendre
    x, y, phi = 0.3, -0.8, 1.1
    angle = x * y + math.sqrt((1 - x * x) * (1 - y * y)) * math.cos(phi)
    total = sum((2 if m else 1) * math.cos(m * phi) * legendre(30, x, m)
                * legendre(30, y, m) for m in range(31))
    assert total == pytest.approx(legendre(30, angle), abs=1e-12)
    assert np.all(legendre(5, x, 6) == 0)


LIMITS = {"isotropic": 1e-5, "rayleigh cos(1 phi)": 1e-5,
          "rayleigh cos(2 phi)": 1e-5, "straight up": 1e-10,
          "over the upward half": 1e-3, "sun overhead": 1e-10,
          "reciprocity": 1e-6}


def test_the_closed_forms(views):
    rows = views.closed_forms()
    old = {(r["check"], r["case"]): r for r in _rows("closed")}
    assert {r["check"] for r in old.values()} == set(LIMITS)
    for r in old.values():
        assert abs(float(r["rel"])) < LIMITS[r["check"]], r
    for r in rows:
        assert abs(float(r["rel"])) < LIMITS[r["check"]], r
        assert float(r["got"]) == pytest.approx(
            float(old[r["check"], r["case"]]["got"]), rel=1e-7)


def test_within_the_tool(views):
    for r in views.within() + views.reciprocity():
        assert abs(float(r["rel"])) < LIMITS[r["check"]], r


def test_the_slopes(views):
    stored = _rows("adjoint")
    assert len(stored) == 38
    assert max(abs(float(r["rel"])) for r in stored) < 1e-5
    v, _, grads = views._over_ed(slopes=True)
    for what, where, h in (("a", 0, 1e-3), ("b", 1, 1e-3), (90.0, 1, 1e-4),
                           ("albedo", None, 1e-3)):
        up, down = (views._over_ed((what, where, m * h)) for m in (1, -1))
        for j, grad in enumerate(grads):
            assert views._by_change(v, grad, what, where) == pytest.approx(
                (up[j] - down[j]) / (2 * h), rel=2e-4)


def test_the_slope_by_the_sky(views):
    layers, albedo = views.adjoint.three_layers()

    def solve(share):
        v = views.Views(layers, 40.0, 1.34, [0.0, 2.0], [140.0, 50.0],
                        [135.0, 90.0], albedo, sky_share=share, streams=16)
        return v, v.results()["radiance"]
    v, r = solve(0.3)
    # it mixes the two linearly
    assert r == pytest.approx(0.7 * solve(0.0)[1] + 0.3 * solve(1.0)[1],
                              rel=1e-10)
    for i, j in np.ndindex(2, 2):
        by = np.zeros((2, 2))
        by[i, j] = 1.0
        assert v.gradient({"radiance": by})["sky_share"] == pytest.approx(
            (solve(1.0)[1] - solve(0.0)[1])[i, j], rel=1e-9)


def test_a_direction_that_is_one_of_the_solvers_own(views):
    layers, albedo = views.adjoint.three_layers()
    grid = views.adjoint._Grid(16, 1.34, 40.0)
    own = np.degrees(np.arccos(grid.mu[[3, grid.sun]]))
    for zenith in own:
        got = views.Views(layers, 40.0, 1.34, [2.0],
                          [zenith - 1e-3, zenith, zenith + 1e-3], [90.0] * 3,
                          albedo, streams=16).results()["radiance"][0]
        assert got[1] == pytest.approx((got[0] + got[2]) / 2, rel=1e-5)


def test_many_directions_as_one_by_one(views):
    layers, albedo = views.adjoint.three_layers()
    zenith = np.linspace(95.0, 175.0, views.TOGETHER + 3)
    phi = np.linspace(0.0, 180.0, zenith.size)

    def solve(z, p):
        return views.Views(layers, 40.0, 1.34, [0.0, 2.0], z, p, albedo,
                           streams=16).results()["radiance"]
    together = solve(zenith, phi)
    for i in (0, views.TOGETHER, zenith.size - 1):
        assert solve(zenith[[i]], phi[[i]])[:, 0] == pytest.approx(
            together[:, i], rel=1e-10)


def test_refusals(views):
    water = [(math.inf, 0.1, views.adjoint.isotropic())]
    for zenith, phi in (([90.0], [0.0]), ([181.0], [0.0]), ([math.nan], [0.0]),
                        ([140.0, 150.0], [0.0])):
        with pytest.raises(ValueError, match="direction"):
            views.Views(water, 30.0, 1.34, [0.0], zenith, phi)


def test_what_section_229_says_of_the_monte_carlo(views, section):
    rows = _rows("cells")
    z, beam = np.abs(_column(rows, "z")), _column(rows, "from_beam_deg")
    ratio = _column(rows, "adjoint_tool") / _column(rows, "monte_carlo")
    far = beam >= views.NEAR_BEAM_DEG
    near = int(np.sum(z[far] <= 3))
    assert near >= 0.95 * far.sum()
    assert f"met, {near} of the {far.sum()} cells" in section
    assert f"the largest {z[far].max():.1f};" in section
    error = _column(rows, "standard_error") / _column(rows, "monte_carlo")
    assert f"standard error is {100 * np.median(error[far]):.2f} percent" \
        in section
    assert np.sum(~far) == 48 and np.sum(~far & (beam >= 5)) == 36
    assert np.all(z[~far & (beam >= 5)] <= 3) and np.all(z[beam < 5] > 3)
    off = ratio[beam < 5]
    assert f"is {off.min():.2f} to {off.max():.2f} of the Monte Carlo" in section


def test_a_cell_again(views):
    # the eight cells of one water, depth and zenith, by the tool alone
    zenith, phi, weight, least = views._cells()
    a, b = views.sky_tool.WATERS[1]
    pure, own = views.sky_tool.functions()
    one = (zenith > 130) & (zenith < 140)
    got = views.Views([(math.inf, a, 0.002 * pure + (b - 0.002) * own)],
                      views.SUN, 1.34, [4.0], zenith[one], phi[one]
                      ).results()["radiance"].reshape(least.shape[1], -1)
    old = [float(r["adjoint_tool"]) for r in _rows("cells")
           if (float(r["a"]), r["depth_m"], r["zenith_from"])
           == (a, "4.0", "130.0")]
    assert got @ weight == pytest.approx(old, rel=2e-6)


def test_what_section_229_says_of_the_directions(views, section):
    rows = _rows("streams")

    def worst(n, *keys):
        return max(float(r[k]) for r in rows if r["streams"] == str(n)
                   for k in keys)
    assert min(n for n in views.CHECK_STREAMS
               if worst(n, "up", "down") < 5e-3) == views.adjoint.STREAMS
    assert f"at most {100 * worst(16, 'up', 'down'):.2f} percent" in section
    assert f"as much as {100 * worst(16, 'near_beam'):.0f} percent" in section
    assert f"{100 * worst(48, 'near_beam'):.0f} percent at 48" in section


def test_the_sky_as_many_suns():
    assert max(abs(float(r["rel"])) for r in _rows("suns")) < 7.8e-5


def test_what_the_direction_does(views, section):
    rows = _rows("sensor")
    ratio = _column(rows, "ratio_above")
    ln_p, sun = _column(rows, "bp_over_a"), _column(rows, "sun_deg")

    def span(v, digits):
        ends = [f"{x:.{digits}f}" for x in (v.min(), v.max())]
        return ends[0] if ends[0] == ends[1] else " to ".join(ends)
    for b in (3.0, 30.0):
        text = " | ".join(span(ratio[(ln_p == b) & (sun == s)], 3)
                          for s in (30.0, 60.0))
        assert f"| {b:g} | {text} |" in section
    part = {k: _column(rows, k) for k in views.PARTS}
    assert f"degrees, by {span(part['to_90'], 3)}, in each" in section
    assert f"90 to 180 give {span(part['to_180'], 3)}" in section
    assert f"together {span(part['single'], 3)}" in section
    assert f"degrees {span(part['to_10'], 3)}." in section
    most = np.max(np.abs(list(part.values())), axis=0)
    assert np.all(most == np.abs(part["to_90"]))
    # one row again
    again = views.sensor()[0]
    assert float(again["ratio_above"]) == pytest.approx(ratio[0], rel=2e-6)
