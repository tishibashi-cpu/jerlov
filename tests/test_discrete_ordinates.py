"""discrete_ordinates_light_field, its sensitivities and uncertainties:
DECISIONS.md sections 236 and 237. The checks against the tools and the stored
Monte Carlo are tools/ordinates_package.py's."""

from __future__ import annotations

import csv
import doctest
import inspect
import json
import math
import pathlib
import pickle
import sys

import numpy as np
import pytest

import jerlov
from jerlov import _ordinates, ordinates

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
source_tree = pytest.mark.skipif(not (ROOT / "DECISIONS.md").exists(),
                                 reason="not running from a source tree")
FF = jerlov.mobley2002_fournier_forand(0.0183)
QUANTITIES = ("ed", "eu", "e0", "lu")


def layer(top=0.0, a=0.1, b=0.3, bw=0.003, p=FF, salinity=None, matrix=None):
    return jerlov.WaterLayer(top, a, b, bw, p, salinity, matrix)


RUN = dict(salinity_psu=35.0, cut_deg=0.1, refractive_index=1.34,
           sun_zenith_deg=30.0, sky_share=0.3, depth_m=10.0,
           bottom_albedo=0.2, depths_m=[0.0, 2.0, 10.0], directions=16,
           wind="flat", surface_facets=None)


def solve(layers=None, **change):
    return jerlov.discrete_ordinates_light_field(
        layers or [layer()], 500.0, **{**RUN, **change})


@pytest.fixture(scope="module")
def field():
    return solve()


# -- closed forms, without the tools -------------------------------------------

def test_beers_law_and_the_bottom_without_scattering():
    f = solve([layer(b=1e-9, bw=1e-9)], sky_share=0.0, bottom_albedo=0.0)
    mu = math.sqrt(1 - math.sin(math.radians(30)) ** 2 / 1.34 ** 2)
    r = float(_ordinates.fresnel(math.cos(math.radians(30)), 1.0, 1.34))
    want = (1 - r) * np.exp(-0.1 * np.array([0.0, 2.0, 10.0]) / mu)
    assert f.ed == pytest.approx(want, rel=1e-7)
    assert f.kd == pytest.approx([0.1 / mu] * 2, rel=1e-7)
    # a white bottom sends up its irradiance over pi, thinned on the way
    f = solve([layer(b=1e-9, bw=1e-9)], bottom_albedo=1.0)
    assert f.lu[0] == pytest.approx(f.ed[-1] / math.pi * math.exp(-1),
                                    rel=1e-6)


@pytest.mark.parametrize("wind", ["flat", 7.0])
def test_gershuns_law(wind):
    """The net irradiance lost between two depths is a times the integral of
    Eo, here by Gauss-Legendre."""
    t, w = np.polynomial.legendre.leggauss(12)
    z = 3 + 2 * t
    f = solve(depths_m=np.r_[1.0, z, 5.0], wind=wind,
              surface_facets=None if wind == "flat" else "all")
    net = f.ed - f.eu
    assert net[0] - net[-1] == pytest.approx(0.1 * 2 * w @ f.e0[1:-1],
                                             rel=1e-9)


def test_layers_alike_are_one_water(field):
    split = solve([layer(), layer(1.5), layer(4.0)])
    for name in QUANTITIES + ("kd",):
        assert getattr(split, name) == pytest.approx(getattr(field, name),
                                                     rel=1e-10)
    assert split.rrs == pytest.approx(field.rrs, rel=1e-10)


def test_the_share_mixes_the_sun_and_the_sky(field):
    sun = solve(sky_share=0.0)
    sky = solve(sun_zenith_deg=None, sky_share=1.0)
    for name in QUANTITIES:
        assert getattr(field, name) == pytest.approx(
            0.7 * getattr(sun, name) + 0.3 * getattr(sky, name), rel=1e-11)


def test_waves_that_hardly_are_waves():
    """The surface of a very small slope against the flat one, by the
    engine: no wind is so weak."""
    flat = solve(sky_share=0.3)
    water, particles = ordinates._shapes(flat.layers, flat.inputs, 16)
    surface = _ordinates.Waves(1e-6, "all", 1.34, 16, 160)
    stack = [(10.0, 0.1, _ordinates.Scattering((0.003, water),
                                               (0.297, particles[0])))]
    got = _ordinates.Solution(
        stack, math.cos(math.radians(30.0)), 0.3, 1.34, [0.0, 2.0, 10.0], 0.2,
        16, surface).results()
    for name in QUANTITIES:
        assert got[name][1:] == pytest.approx(getattr(flat, name)[1:],
                                              rel=3e-5)


def test_against_the_monte_carlo():
    layers = [layer(p=jerlov.petzold_scattering("NUC 2240"), salinity=37.0),
              layer(3.0, a=0.3, b=1.0)]
    run = {**RUN, "sky_share": 0.0, "cut_deg": 1.0, "depths_m": [1.0, 6.0],
           "wind": 8.0, "surface_facets": "all", "directions": 32}
    f = jerlov.discrete_ordinates_light_field(layers, 500.0, **run)
    del run["sky_share"], run["directions"]
    m = jerlov.monte_carlo_layered_light_field(
        layers, 500.0, slab_m=0.05, zenith_step_deg=30.0,
        azimuth_step_deg=90.0, photons=20_000, batches=10, seed=3, **run)
    z = []
    for name in QUANTITIES:
        v = getattr(m, f"batch_{name}")
        z += list((getattr(f, name) - v.mean(axis=0))
                  / (v.std(axis=0, ddof=1) / math.sqrt(10)))
    z.append((f.rrs - m.rrs) / m.rrs_se)
    assert np.sum(np.abs(z) > 3) <= 1 and np.max(np.abs(z)) < 5


# -- the result ------------------------------------------------------------------

def test_the_derived_quantities_and_the_errors(field):
    assert field.kd == pytest.approx(
        -np.diff(np.log(field.ed)) / np.array([2.0, 8.0]))
    assert field.mean_cosine == pytest.approx(
        (field.ed - field.eu) / field.e0)
    assert field.eu_over_ed == pytest.approx(field.eu / field.ed)
    assert field.e0_over_ed == pytest.approx(field.e0 / field.ed)
    assert field.rrs == pytest.approx(field.lu[0] / field.ed[0])
    finer = solve(directions=32)
    # the error is the change from half the directions
    assert finer.ed_error == pytest.approx(np.abs(finer.ed - field.ed),
                                           abs=1e-12)
    assert finer.rrs_error == pytest.approx(abs(finer.rrs - field.rrs),
                                            abs=1e-12)
    for name in QUANTITIES + ("kd", "mean_cosine"):
        assert np.all(getattr(field, f"{name}_error") >= 0)


def test_the_result_is_a_value(field):
    assert solve() == field and solve(depth_m=11.0, depths_m=[0.0, 2.0, 10.0]
                                      ) != field
    assert pickle.loads(pickle.dumps(field)) == field
    with pytest.raises(ValueError, match="read-only"):
        field.ed[0] = 1.0
    d = json.loads(json.dumps(field.as_dict(), allow_nan=False))
    assert d["ed"] == field.ed.tolist() and d["inputs"]["directions"] == 16
    text = " ".join(field.left_out)
    for word in ("atmosphere", "waves", "polarisation", "Raman"):
        assert word in text
    s = field.sensitivity("rrs")
    assert field.sensitivity("rrs") == s
    assert json.loads(json.dumps(s.as_dict()))["by_a"] == s.by_a.tolist()
    u = field.uncertainty("rrs", deviations={("a", 0): 0.01},
                          correlation=[[1.0]], logarithms=False)
    assert json.loads(json.dumps(u.as_dict()))["values"] == [field.rrs]


def test_the_callers_depths_are_not_kept():
    z = np.array([0.0, 2.0])
    f = solve(depths_m=z)
    z[1] = 5.0
    assert f.depths_m.tolist() == [0.0, 2.0]


# -- what it answers to ------------------------------------------------------------

@pytest.mark.parametrize("quantity", [
    "rrs", ("kd", 1), ("ed", 1), ("eu", 0), ("e0", 2), ("lu", 1),
    ("mean_cosine", 1), ("eu_over_ed", 0), ("e0_over_ed", 1)])
def test_the_sensitivities_against_differences(quantity):
    def value(change=None, **run):
        a, bp, bw = np.array([0.1, 0.2]), np.array([0.3, 0.6]), 0.003
        if change:
            what, h = change
            a = a + [0, h] if what == "a" else a
            bp = bp + [0, h] if what == "b" else bp
            bw = bw + h if what == "bw" else bw
        f = solve([layer(a=a[0], b=bp[0] + 0.003), layer(
            2.5, a=a[1], b=bp[1] + bw, bw=bw)], **run)
        return f, (f.rrs if quantity == "rrs"
                   else getattr(f, quantity[0])[quantity[1]])
    f, v = value()
    s = f.sensitivity(quantity)
    assert s.value == pytest.approx(v, rel=1e-12) and s.quantity == quantity
    for what, got, h in (("a", s.by_a[1], 1e-4), ("b", s.by_particle_b[1],
                                                  1e-4),
                         ("bw", s.by_pure_water_b[1], 1e-5)):
        diff = (value((what, h))[1] - value((what, -h))[1]) / (2 * h)
        assert got == pytest.approx(diff, rel=1e-4, abs=1e-9)
    for name, got, at in (("bottom_albedo", s.by_bottom_albedo, 0.2),
                          ("sky_share", s.by_sky_share, 0.3)):
        diff = (value(**{name: at + 1e-3})[1]
                - value(**{name: at - 1e-3})[1]) / 2e-3
        assert got == pytest.approx(diff, rel=1e-4, abs=1e-9)


def test_what_has_no_sensitivity():
    s = solve(depth_m=math.inf, bottom_albedo=None, sun_zenith_deg=None,
              sky_share=1.0).sensitivity("rrs")
    assert s.by_bottom_albedo is None and s.by_sky_share is None
    # with the sun alone the derivative by the share is still there
    assert solve(sky_share=0.0).sensitivity("rrs").by_sky_share != 0


def test_the_uncertainty_is_the_algebra(field):
    s = [field.sensitivity(q) for q in ("rrs", ("kd", 0))]
    slopes = np.array([[x.by_a[0], x.by_particle_b[0], x.by_bottom_albedo]
                       for x in s])
    sigma, r = np.array([0.01, 0.05, 0.02]), np.array(
        [[1, 0.5, 0], [0.5, 1, 0.1], [0, 0.1, 1]])
    keys = (("a", 0), ("particle_b", 0), "bottom_albedo")
    u = field.uncertainty(["rrs", ("kd", 0)], deviations=dict(zip(keys,
                                                                  sigma)),
                          correlation=r, logarithms=False)
    c = (slopes * sigma) @ r @ (slopes * sigma).T
    assert u.deviation == pytest.approx(np.sqrt(np.diag(c)))
    assert u.correlation[0, 1] == pytest.approx(
        c[0, 1] / math.sqrt(c[0, 0] * c[1, 1]))
    assert u.parts == pytest.approx(np.abs(slopes * sigma))
    assert u.inputs == keys and u.quantities == ("rrs", ("kd", 0))
    # in the logarithms the same, each over its value
    at = np.array([0.1, 0.297, 0.2])
    v = field.uncertainty(["rrs", ("kd", 0)], deviations=dict(zip(
        keys, sigma / at)), correlation=r, logarithms=True)
    assert v.deviation == pytest.approx(u.deviation / u.values)


def test_one_input_alone_is_its_part(field):
    u = field.uncertainty(("ed", 1), deviations={"sky_share": 0.1},
                          correlation=np.eye(1), logarithms=False)
    assert u.deviation[0] == pytest.approx(
        0.1 * abs(field.sensitivity(("ed", 1)).by_sky_share))
    assert u.quantities == (("ed", 1),) and u.deviation == u.parts[:, 0]


# -- refusals ------------------------------------------------------------------------

@pytest.mark.parametrize("name", list(RUN))
def test_every_argument_is_required(name):
    with pytest.raises(jerlov.MissingQuantityError, match=name):
        jerlov.discrete_ordinates_light_field(
            [layer()], 500.0, **{k: v for k, v in RUN.items() if k != name})


@pytest.mark.parametrize("change, match", [
    (dict(salinity_psu=50.0), "salinity_psu"), (dict(cut_deg=0.0), "cut_deg"),
    (dict(refractive_index=0.9), "refractive_index"),
    (dict(sun_zenith_deg=90.0), "sun_zenith_deg"),
    (dict(sky_share=1.2), "sky_share"), (dict(sky_share=-0.1), "sky_share"),
    (dict(sky_share=math.nan), "sky_share"),
    (dict(sky_share=1.0), "sun_zenith_deg must be None"),
    (dict(sun_zenith_deg=None), "sky_share must be 1"),
    (dict(depth_m=-1.0), "depth_m"), (dict(depth_m=math.nan), "depth_m"),
    (dict(depth_m=math.inf), "bottom_albedo"),
    (dict(bottom_albedo=1.1), "bottom_albedo"),
    (dict(depths_m=[]), "depths_m"), (dict(depths_m=[2.0, 1.0]), "increase"),
    (dict(depths_m=[1.0, 11.0]), "within the water"),
    (dict(depths_m=[-1.0]), "within the water"),
    (dict(depths_m=[math.nan]), "depths_m"),
    (dict(directions=14), "directions"), (dict(directions=17), "directions"),
    (dict(directions=66), "directions"), (dict(wind="strong"), "wind"),
    (dict(wind=-1.0, surface_facets="all"), "wind"),
    (dict(wind=5.0), "surface_facets"),
    (dict(surface_facets="all"), "surface_facets")])
def test_out_of_range(change, match):
    with pytest.raises(ValueError, match=match):
        solve(**change)


def test_a_whole_number_of_directions():
    with pytest.raises(TypeError, match="directions"):
        solve(directions=32.0)


def test_the_layers_are_refused():
    with pytest.raises(jerlov.MissingQuantityError, match="layers"):
        jerlov.discrete_ordinates_light_field(None, 500.0, **RUN)
    with pytest.raises(TypeError, match="layers"):
        jerlov.discrete_ordinates_light_field(layer(), 500.0, **RUN)
    with pytest.raises(ValueError, match="a = 0"):
        solve([layer(a=0.0)])
    with pytest.raises(ValueError, match="polarisation"):
        solve([layer(matrix=jerlov.kokhanovsky2003_scattering_matrix())])
    with pytest.raises(ValueError, match="top_m must be 0"):
        solve([layer(1.0)])
    with pytest.raises(ValueError, match="above the bottom"):
        solve([layer(), layer(12.0)])
    with pytest.raises(ValueError, match="first angle measured"):
        solve([layer(p=jerlov.petzold_scattering("NUC 2240"),
                     salinity=37.0)], cut_deg=0.01)


def test_the_quantities_are_refused(field):
    for bad in ("kd", ("kd", 2), ("ed", 3), ("ed", -1), ("rrs", 0),
                ("ed", 0, 1), ("no", 0)):
        with pytest.raises(ValueError):
            field.sensitivity(bad)
    with pytest.raises(TypeError, match="whole number"):
        field.sensitivity(("ed", 1.0))
    with pytest.raises(ValueError, match="at least one"):
        field.uncertainty([], deviations={("a", 0): 0.1}, correlation=[[1]],
                          logarithms=False)


def test_the_uncertainty_is_refused(field):
    good = dict(deviations={("a", 0): 0.01, ("particle_b", 0): 0.02},
                correlation=np.eye(2), logarithms=False)
    for name in good:
        with pytest.raises(jerlov.MissingQuantityError, match=name):
            field.uncertainty("rrs", **{k: v for k, v in good.items()
                                        if k != name})
    for bad in (np.eye(3), [[1, 0.5], [0.4, 1]], [[1, 2], [2, 1]],
                [[1, math.nan], [math.nan, 1]], [[2, 0], [0, 1]]):
        with pytest.raises(ValueError, match="correlation"):
            field.uncertainty("rrs", **{**good, "correlation": bad})
    for key in (("a", 1), ("b", 0), "a", ("a", True), "sun_zenith_deg"):
        with pytest.raises(ValueError, match="not an input"):
            field.uncertainty("rrs", deviations={key: 0.1}, correlation=[[1]],
                              logarithms=False)
    for value in (-0.1, math.nan, math.inf, "0.1", True):
        with pytest.raises(ValueError):
            field.uncertainty("rrs", deviations={("a", 0): value},
                              correlation=[[1]], logarithms=False)
    with pytest.raises(TypeError, match="dict"):
        field.uncertainty("rrs", deviations=[0.1], correlation=[[1]],
                          logarithms=False)
    with pytest.raises(TypeError, match="logarithms"):
        field.uncertainty("rrs", **{**good, "logarithms": 1})
    dark = solve(bottom_albedo=0.0)
    with pytest.raises(ValueError, match="logarithm"):
        dark.uncertainty("rrs", deviations={"bottom_albedo": 0.1},
                         correlation=[[1]], logarithms=True)
    deep = solve(depth_m=math.inf, bottom_albedo=None)
    with pytest.raises(ValueError, match="not an input"):
        deep.uncertainty("rrs", deviations={"bottom_albedo": 0.1},
                         correlation=[[1]], logarithms=False)


# -- the phase function (sections 249 and 250) ---------------------------------

def two(**change):
    return solve([layer(), layer(4.0, b=0.6, bw=0.01, salinity=35.0,
                                 p=jerlov.petzold_scattering("NUC 2240"))],
                 **{**dict(cut_deg=1.0), **change})


@pytest.mark.parametrize("change", [
    {}, dict(wind=7.0, surface_facets="all"),
    dict(sun_zenith_deg=None, sky_share=1.0),
    dict(sun_zenith_deg=0.0, sky_share=0.0)])
@pytest.mark.parametrize("quantity", [
    "rrs", ("kd", 0), ("radiance_over_ed", 1, 140.0, 90.0)])
def test_the_ranges_add_up(change, quantity):
    f = two(**change)
    p = f.phase_sensitivity(quantity, np.arange(0.0, 181.0, 20.0))
    s = f.sensitivity(quantity)
    whole = s.by_particle_b * [x.b - x.pure_water_b for x in f.layers]
    assert p.value == s.value
    assert p.by_vsf.shape == p.by_shape.shape == p.share.shape == (2, 9)
    assert p.by_vsf.sum(axis=1) == pytest.approx(whole, rel=1e-9)
    assert p.share.sum(axis=1) == pytest.approx([1, 1], rel=1e-12)
    assert np.abs(p.by_shape.sum(axis=1)).max() < 1e-9 * np.abs(
        p.by_shape).max()
    # fewer ranges are the sums of more
    q = f.phase_sensitivity(quantity, [20.0, 60.0, 180.0])
    assert q.by_vsf == pytest.approx(np.c_[
        p.by_vsf[:, 1:3].sum(axis=1), p.by_vsf[:, 3:].sum(axis=1)], rel=1e-9)


def test_a_range_against_differences():
    f = two()
    n = f.inputs["directions"]
    water, particles = ordinates._shapes(f.layers, f.inputs, n)
    low, high = 130.0, 170.0
    told = f.phase_sensitivity("rrs", [low, high]).by_vsf[1, 0]
    part = _ordinates.between(particles[1], *np.radians([low, high]))
    found = []
    for step in (1e-3, -1e-3):
        changed = _ordinates.Shape(particles[1].angles, particles[1].per_sr,
                                   2 * n)
        changed.moments = changed.moments + step * part.moments
        changed.at = lambda x, s=step: (particles[1].at(x) + s * part.at(x))
        ((value, _),) = f._gradients(["rrs"], n, ordinates._SLOPES, water,
                                     [particles[0], changed])
        found.append(value)
    assert told == pytest.approx((found[0] - found[1]) / 2e-3, rel=1e-5)


def test_the_backscatter_ratio():
    f = two()
    p = f.phase_sensitivity("rrs", [0.0, 90.0, 180.0])
    s = f.sensitivity("rrs").by_particle_backscatter_ratio
    want = p.by_vsf[:, 1] / p.share[:, 1] - p.by_vsf[:, 0] / p.share[:, 0]
    assert s == pytest.approx(want, rel=1e-9)
    # with b held, d ln(ratio) scales the back half and lowers the other
    assert s * p.share[:, 1] == pytest.approx(
        p.by_shape[:, 1] / p.share[:, 0], rel=1e-9)
    assert p.share[0, 1] == pytest.approx(FF.backscatter_ratio, rel=1e-3)
    u = f.uncertainty("rrs", deviations={("particle_backscatter_ratio", 1):
                                         0.1}, correlation=[[1.0]],
                      logarithms=True)
    assert u.deviation[0] == pytest.approx(
        0.1 * abs(s[1]) * p.share[1, 1] / p.value, rel=1e-9)


def test_the_phase_sensitivity_is_a_value(field):
    p, q = (field.phase_sensitivity("rrs", [0.0, 90.0, 180.0])
            for _ in range(2))
    assert p == q and hash(p) == hash(q)
    assert pickle.loads(pickle.dumps(p)) == p
    json.dumps(p.as_dict())
    with pytest.raises(ValueError):
        p.by_vsf[0, 0] = 1.0


def test_the_edges_are_refused(field):
    for edges, match in (
            ([0.0], "two or more"), ([90.0, 90.0], "increase"),
            ([90.0, 0.0], "increase"), ([0.0, 181.0], "0 to 180"),
            ([-1.0, 90.0], "0 to 180"), ([[0.0, 90.0]], "two or more"),
            ([0.0, math.nan], "finite"), ([0.05, 90.0], "cut_deg")):
        with pytest.raises(ValueError, match=match):
            field.phase_sensitivity("rrs", edges)
    with pytest.raises(jerlov.MissingQuantityError, match="edges_deg"):
        field.phase_sensitivity("rrs", None)
    with pytest.raises(ValueError, match="edges_deg"):
        field.phase_sensitivity("rrs", "all")
    with pytest.raises(ValueError, match="quantity"):
        field.phase_sensitivity("kd", [0.0, 180.0])
    assert field.phase_sensitivity("rrs", [0.1, 180.0]).by_vsf.shape == (1, 1)


@source_tree
def test_the_stored_checks_of_the_phase_function():
    rows = _rows("angles_differences")
    off = np.abs(_column(rows, "told") - _column(rows, "solved")) / np.abs(
        _column(rows, "value"))
    assert len(rows) == 192 and off.max() < 2.4e-8
    rows = _rows("angles_tool")
    assert len(rows) == 72
    for part in (10, 90, 180):
        assert np.abs(_column(rows, f"package_{part}")
                      - _column(rows, f"tool_{part}")).max() < 1.5e-6
    rows = _rows("angles_converge")
    sums = [int(_column(rows, k).sum()) for k in (
        "ranges", "within_1_percent", "off_by_more_than_1e-4", "covered",
        "covered_by_twice")]
    assert sums == [3240, 3240, 62, 51, 53]
    assert {r["quantity"] for r in rows if r["most_over_error"]} == {"rrs"}
    assert _column(rows, "largest_off").max() == pytest.approx(0.00218,
                                                               abs=5e-6)
    assert max(float(r["most_over_error"] or 0) for r in rows) == 9.62


@source_tree
@pytest.mark.parametrize("kind, quantity, low, high, wrong, ranges", [
    ("Fournier-Forand", "rrs", 0.68, 0.98, 0, 0.002),
    ("Fournier-Forand", "('kd', 0)", 0.28, 0.54, 0, 0.001),
    ("Petzold", "rrs", -0.67, 2.22, 12, 0.067),
    ("Petzold", "('kd', 0)", -2.23, 4.59, 8, 0.027)])
def test_what_the_ratio_is_worth(kind, quantity, low, high, wrong, ranges):
    rows = [r for r in _rows("angles_worth")
            if (r["kind"], r["quantity"]) == (kind, quantity)]
    solved = _column(rows, "solved")
    told = _column(rows, "by_ratio") / solved
    assert len(rows) == 36 and np.sum(told < 0) == wrong
    assert [told.min(), told.max()] == pytest.approx([low, high], abs=0.006)
    assert np.abs(_column(rows, "by_ranges") - solved).max() == pytest.approx(
        ranges, abs=5e-4)


# -- the documents -------------------------------------------------------------------

def test_the_docstrings_example():
    function = inspect.unwrap(jerlov.discrete_ordinates_light_field)
    finder = doctest.DocTestFinder(recurse=False)
    runner = doctest.DocTestRunner(verbose=False)
    for test in finder.find(function, "example", globs={}):
        runner.run(test)
    assert runner.summarize(verbose=False) == (0, runner.tries)
    assert runner.tries > 2


@source_tree
def test_the_topic_pages_numbers():
    result = doctest.testfile(str(ROOT / "docs/topics/depth_and_light.rst"),
                              module_relative=False)
    assert result.attempted >= 6 and result.failed == 0


# -- the checks of section 236, stored -------------------------------------------------

def _rows(name):
    with open(DATA / f"ordinates_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 237. ")[1].split("\n## ")[0].split())


@source_tree
def test_against_the_tools(section):
    rows = _rows("tools")
    assert len(rows) == 60
    for flat in (True, False):
        some = [r for r in rows if (r["wind_m_s"] == "flat") == flat]
        worst = max(_column(some, q).max() for q in QUANTITIES)
        if flat:
            assert worst < 1e-8
        assert f"within {worst:.1e}" in section


@source_tree
def test_the_600_cases(section):
    rows = _rows("drawn")
    assert len(rows) == 600 and all(r["positive"] == "1" for r in rows)
    for q in QUANTITIES:
        off = _column(rows, f"off_{q}").max()
        assert off < (0.01 if q == "lu" else 0.005)
        assert f"{100 * off:.2f}" in section
    share = _column(rows, "covered").sum() / _column(rows, "values").sum()
    assert share >= 0.95 and f"{100 * share:.1f} percent" in section


@source_tree
def test_the_low_sun_and_the_oldest_numpy(section):
    ed = _column(_rows("low_sun"), "ed")
    spread = ed.max() / ed.min() - 1
    assert spread < 1e-3 and f"within {100 * spread:.3f} percent" in section
    rows = _rows("numpy")
    assert [r["numpy"] for r in rows[::20]][0] == "1.24.0"

    def flat(some):
        return np.array([[float(x) for q in QUANTITIES for x in r[q].split()]
                         for r in some])
    assert np.abs(flat(rows[:20]) / flat(rows[20:]) - 1).max() < 1e-8


@source_tree
def test_the_stored_monte_carlo(section):
    rows = _rows("runs")
    for some in ([r for r in rows if r["runs"] == "waves"],
                 [r for r in rows if r["runs"] != "waves"]):
        z = np.abs(_column(some, "z"))
        near = int(np.sum(z <= 3))
        assert near >= 0.95 * z.size
        assert f"{near} of the {z.size}" in section


@source_tree
def test_the_stored_sensitivities():
    rows = _rows("sensitivity")
    assert len(rows) == 198
    assert np.abs(_column(rows, "off")).max() < 1e-5
    assert np.abs(_column(_rows("uncertainty"), "off")).max() < 1e-6


@source_tree
def test_a_few_stored_values_again():
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import ordinates_package as tool
        f = [tool.field(c, tool.own_directions(c))
             for c in tool.decision.cases()[:4] if c["wind_m_s"] is None]
    finally:
        sys.path.remove(str(ROOT / "tools"))
    stored = [r for r in _rows("numpy")[20:24] if int(r["case"]) in (1, 2, 3)]
    for one, r in zip(f, stored):
        for q in QUANTITIES:
            assert getattr(one, q) == pytest.approx(
                [float(x) for x in r[q].split()], rel=1e-8)
