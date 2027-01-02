"""Spheroids in the package: spheroid_junge, spheroid_lognormal and
SpheroidScattering, DECISIONS.md sections 188 and 189. Check 6 (the
inputs) and small live runs here; checks 1 to 5 are recomputed from the
stored runs and found in section 189."""

from __future__ import annotations

import pytest

import jerlov
from jerlov import MissingQuantityError

#: Small: equal-volume radii to 0.4 um at 550 nm (x_v about 6).
KW = dict(slope=4.0, r_min_um=0.05, r_max_um=0.4, aspect_ratio=2.0,
          refractive_index=1.05 + 0.001j, medium_refractive_index=1.34)


@pytest.fixture(scope="module")
def small():
    return jerlov.spheroid_junge(550.0, **KW)


def test_the_result_is_a_scattering_result(small):
    assert isinstance(small, jerlov.SpheroidScattering)
    assert isinstance(small, jerlov.MieScattering)
    assert small.cumulative(180.0) == pytest.approx(1.0, abs=1e-12)
    assert small.mean_cosine() == pytest.approx(small.asymmetry_factor,
                                                abs=1e-3)
    assert 0 < small.backscatter_ratio < 0.5
    assert small.single_scattering_albedo < 1
    # a spheroid's F22 is not F11, nor F44 F33 (by some 1e-4 for these
    # small, weakly refracting particles)
    assert max(abs(small.matrix.f22 - 1)) > 5e-4
    assert max(abs(small.matrix.f44 - small.matrix.f33)) > 2e-4
    assert small.inputs["aspect_ratio"] == 2.0


def test_the_monte_carlo_functions_take_it(small):
    import math
    run = dict(salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
               sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
               depths_m=[1.0], slab_m=0.2, zenith_step_deg=10.0,
               azimuth_step_deg=45.0, photons=200, batches=2, seed=3,
               wind="flat", surface_facets=None)
    r = jerlov.monte_carlo_light_field(
        0.1, 0.5, 550.0, pure_water_b=0.002, phase_function=small,
        station_salinity_psu=None, polarisation=small.matrix, **run)
    assert r.inputs["phase_function"].startswith("spheroids a/b 2, Junge")


@pytest.mark.parametrize("change,error", [
    (dict(slope=None), MissingQuantityError),
    (dict(r_min_um=None), MissingQuantityError),
    (dict(r_max_um=None), MissingQuantityError),
    (dict(aspect_ratio=None), MissingQuantityError),
    (dict(refractive_index=None), MissingQuantityError),
    (dict(medium_refractive_index=None), MissingQuantityError),
    (dict(slope=0.0), ValueError),
    (dict(r_min_um=0.5), ValueError),
    (dict(aspect_ratio=0.4), ValueError),
    (dict(aspect_ratio=3.5), ValueError),
    (dict(aspect_ratio=float("nan")), ValueError),
    (dict(aspect_ratio="2"), ValueError),
    (dict(refractive_index=1.005), ValueError),
    (dict(refractive_index=1.6), ValueError),
    (dict(refractive_index=1.05 + 0.02j), ValueError),
    (dict(refractive_index=1.05 - 0.001j), ValueError),
    (dict(medium_refractive_index=0.9), ValueError),
])
def test_check_6_junge_refuses(change, error):
    with pytest.raises(error):
        jerlov.spheroid_junge(550.0, **dict(KW, **change))


def test_check_6_beyond_the_size_range_names_the_radius():
    hard = dict(KW, refractive_index=1.2 + 0.001j)
    with pytest.raises(ValueError, match=r"radius of 1\.96\d* um"):
        jerlov.spheroid_junge(550.0, **dict(hard, r_max_um=2.5))
    with pytest.raises(ValueError, match=r"radius of 2\.61\d* um"):
        jerlov.spheroid_junge(550.0, **dict(KW, r_max_um=3.0))
    with pytest.raises(ValueError, match="accepted up to 30"):
        jerlov.spheroid_lognormal(
            550.0, r_mode_um=0.5, sigma=0.3, aspect_ratio=2.0,
            refractive_index=1.2, medium_refractive_index=1.34)
    with pytest.raises(ValueError, match="soft particles.*accepted up to 40"):
        jerlov.spheroid_lognormal(
            550.0, r_mode_um=0.5, sigma=0.3, aspect_ratio=2.0,
            refractive_index=1.05, medium_refractive_index=1.34)


@pytest.mark.parametrize("change,error", [
    (dict(r_mode_um=None), MissingQuantityError),
    (dict(sigma=None), MissingQuantityError),
    (dict(aspect_ratio=None), MissingQuantityError),
    (dict(sigma=0.0), ValueError),
])
def test_check_6_lognormal_refuses(change, error):
    kw = dict(r_mode_um=0.1, sigma=0.2, aspect_ratio=2.0,
              refractive_index=1.05, medium_refractive_index=1.34)
    with pytest.raises(error):
        jerlov.spheroid_lognormal(550.0, **dict(kw, **change))


# -- section 190: a mixture of shapes -------------------------------------------

MIX = dict(slope=4.0, r_min_um=0.05, r_max_um=0.4,
           refractive_index=1.05 + 0.001j, medium_refractive_index=1.34)


@pytest.fixture(scope="module")
def shapes(small):
    a = jerlov.spheroid_junge(550.0, aspect_ratio=0.5, **MIX)
    mix = jerlov.spheroid_junge(550.0, aspect_ratio=[0.5, 2.0],
                                aspect_weights=[1.0, 3.0], **MIX)
    return a, small, mix


def test_a1_a_mixture_of_one_shape_is_that_shape(small):
    one = jerlov.spheroid_junge(550.0, aspect_ratio=[2.0],
                                aspect_weights=[3.0], **MIX)
    assert one.extinction_cross_section_um2 == \
        small.extinction_cross_section_um2
    assert (one.phase_values == small.phase_values).all()
    for k in ("f12", "f22", "f33", "f34", "f44"):
        assert (getattr(one.matrix, k) == getattr(small.matrix, k)).all()


def test_a2_a_mixture_is_the_weighted_sum(shapes):
    """Cross sections and g within 1e-12; the phase function and matrix
    within 1e-8, each table being normalised by its own trapezoid."""
    a, b, mix = shapes
    f = (0.25, 0.75)
    ce = f[0] * a.extinction_cross_section_um2 + \
        f[1] * b.extinction_cross_section_um2
    cs = f[0] * a.scattering_cross_section_um2 + \
        f[1] * b.scattering_cross_section_um2
    assert mix.extinction_cross_section_um2 == pytest.approx(ce, rel=1e-12)
    assert mix.scattering_cross_section_um2 == pytest.approx(cs, rel=1e-12)
    wa = f[0] * a.scattering_cross_section_um2 / cs
    wb = f[1] * b.scattering_cross_section_um2 / cs
    g = wa * a.asymmetry_factor + wb * b.asymmetry_factor
    assert mix.asymmetry_factor == pytest.approx(g, abs=1e-12)
    p = wa * a.phase_values + wb * b.phase_values
    assert max(abs(mix.phase_values / p - 1)) <= 1e-8
    for k in ("f12", "f22", "f33", "f34", "f44"):
        r = (wa * a.phase_values * getattr(a.matrix, k)
             + wb * b.phase_values * getattr(b.matrix, k)) / p
        assert max(abs(getattr(mix.matrix, k) - r)) <= 1e-8
    assert mix.inputs["shape"] == "a/b 0.5, 2 (fractions 0.25, 0.75)"
    assert mix.inputs["aspect_weights"] == (0.25, 0.75)


@pytest.mark.parametrize("change,error", [
    (dict(aspect_ratio=[0.5, 2.0]), MissingQuantityError),
    (dict(aspect_ratio=2.0, aspect_weights=[1.0]), ValueError),
    (dict(aspect_ratio=[0.5, 2.0], aspect_weights=[1.0]), ValueError),
    (dict(aspect_ratio=[0.5, 2.0], aspect_weights=[1.0, -1.0]), ValueError),
    (dict(aspect_ratio=[0.5, 2.0], aspect_weights=[0.0, 0.0]), ValueError),
    (dict(aspect_ratio=[0.5, 3.5], aspect_weights=[1.0, 1.0]), ValueError),
    (dict(aspect_ratio=[], aspect_weights=[]), ValueError),
    (dict(aspect_ratio=[0.5, 2.0], aspect_weights="1,1"), ValueError),
])
def test_a3_the_mixture_refuses(change, error):
    with pytest.raises(error):
        jerlov.spheroid_junge(550.0, **dict(MIX, **change))


# -- checks 1 to 5, as recorded ------------------------------------------------

import csv  # noqa: E402
import math  # noqa: E402
import pathlib  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "spheroid"
source_tree = pytest.mark.skipif(not (ROOT / "DECISIONS.md").exists(),
                                 reason="not running from a source tree")


def _rows(name):
    with open(DATA / name, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 189. ")[1].split("\n## ")[0].split())


def _e(v):
    return f"{v:.1e}".replace("e-0", "e-")


@source_tree
def test_checks_as_recorded():
    s = _section()
    rows = _rows("private.csv")
    assert len(rows) == 10
    assert all(r["same_orders_as_tool"] == "True" for r in rows)
    assert all(float(r[k]) == 0.0 for r in rows
               for k in ("t_rel", "cext_rel", "csca_rel", "coef_abs"))
    rows = _rows("spheres.csv")
    assert len(rows) == 4
    worst = max(float(r[k]) for r in rows for k in ("phase", "matrix"))
    assert worst <= 1e-5 and _e(worst) in s
    rows = _rows("weak.csv")
    assert len(rows) == 8
    worst = max(abs(float(r["cext_minus_csca_rel"])) for r in rows)
    assert worst <= 1e-6 and _e(worst) in s
    classic = [float(r["classic_coef_abs"]) for r in rows
               if not r["classic_coef_abs"].startswith("not")]
    assert max(classic) <= 1e-6 and _e(max(classic)) in s
    rows = _rows("quadrature.csv")
    assert len(rows) == 8
    cross = max(abs(float(r[k])) for r in rows for k in ("cext", "csca", "g"))
    assert cross <= 1e-4 and _e(cross) in s
    shape = max(float(r[k]) for r in rows for k in ("phase", "matrix"))
    assert shape <= 1e-3 and _e(shape) in s
    rows = _rows("table.csv")
    assert len(rows) == 4
    assert max(abs(float(r["cumulative_180_minus_1"])) for r in rows) <= 1e-12
    worst = max(abs(float(r["mean_cosine_minus_g"])) for r in rows)
    assert worst <= 1e-3 and _e(worst) in s
    rows = _rows("package_layers.csv")
    assert len(rows) == 16
    vector, scalar = [], []
    for r in rows:
        for q in "IQU":
            t, x = float(r[q]), float(r["pkg_" + q])
            se = math.hypot(float(r[q + "_se"]), float(r["pkg_" + q + "_se"]))
            vector.append(abs(x - t) <= 3 * se + 1e-4 * abs(t))
        t, x = float(r["scalar_I"]), float(r["pkg_scalar"])
        se = math.hypot(float(r["scalar_I_se"]), float(r["pkg_scalar_se"]))
        scalar.append(abs(x - t) <= 3 * se + 1e-4 * abs(t))
    assert sum(vector) >= 0.95 * 48 and sum(scalar) >= 0.95 * 16
    assert f"{sum(vector)} of the 48 values" in s
    assert f"{sum(scalar)} of the 16" in s


# -- section 192: the size limit by index ---------------------------------------

@pytest.mark.parametrize("m,limit", [
    (1.05, 40.0), (1.05 + 0.005j, 40.0), (1.01, 40.0), (1.0501, 30.0),
    (1.05 + 0.0051j, 30.0), (1.2, 30.0), (1.53 + 0.01j, 30.0),
])
def test_the_size_limit_by_index(m, limit):
    assert jerlov.size_parameter_max(m) == limit


def _section_192():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 192. ")[1].split("\n## ")[0].split())


@source_tree
def test_check_b_as_recorded():
    s = _section_192()
    rows = _rows("soft.csv")
    assert len(rows) == 21

    def passes(r):
        return r["note"] == "" and all(
            abs(float(r[k])) <= 1e-6
            for k in ("rel_cext", "rel_csca", "coef_abs"))

    at_40 = [r for r in rows if float(r["x"]) == 40.0]
    assert len(at_40) == 9 and all(passes(r) for r in at_40)
    worst = max(float(r["coef_abs"]) for r in at_40)
    assert _e(worst) in s
    for x in (50.0, 60.0):
        assert not all(passes(r) for r in rows if float(r["x"]) == x)
    assert jerlov.size_parameter_max(1.05) == max(
        x for x in (40.0, 50.0, 60.0)
        if all(passes(r) for r in rows if float(r["x"]) == x))


@pytest.mark.parametrize("m", [1.6, 1.005, 1.05 + 0.02j, 1.05 - 0.001j])
def test_the_size_limit_refuses_an_index_out_of_range(m):
    with pytest.raises(ValueError):
        jerlov.size_parameter_max(m)


# -- sections 219 and 221: hard particles that do not converge -----------------

#: The largest real index and the size every shape reached.
REACH = ((1.2, 30.0), (1.3, 27.5), (1.4, 22.5), (1.53, 20.0))


def test_a_particle_that_does_not_converge_is_named(monkeypatch):
    seen = []

    def particle(eps, x, m):
        seen.append(x)
        raise RuntimeError("n_max did not converge")
    monkeypatch.setattr(jerlov.spheroid, "_particle", particle)
    kw = dict(KW, refractive_index=1.53 + 0.008j, aspect_ratio=3.0,
              r_max_um=1.9)
    with pytest.raises(RuntimeError) as err:
        jerlov.spheroid_junge(550.0, **kw)
    text = str(err.value)
    # the largest first, and no other after it
    assert len(seen) == 1 and seen[0] == pytest.approx(
        2 * math.pi * 1.34 * 1.9 / 0.55, rel=1e-2)
    for part in ("a/b 3,", "1.53 + 0.008i", f"{seen[0]:.4g}",
                 "size_parameter_max"):
        assert part in text


def test_the_package_does_not_converge_there():
    with pytest.raises(RuntimeError, match="did not converge"):
        jerlov.spheroid._particle(3.0, 25.0, 1.53 + 0.008j)


@source_tree
def test_the_sizes_said_to_converge():
    rows = _rows("reach.csv")
    assert len(rows) == 6 * 7 * 3 * 9
    failed = [r for r in rows if r["nmax"] == ""]
    low = 0.0
    for top, x in REACH:
        band = [r for r in failed if low < float(r["n"]) <= top]
        # nothing fails up to the size said, and something at the next one
        assert all(float(r["x"]) > x for r in band)
        assert (x == 30.0) == (not band)
        assert x == 30.0 or min(float(r["x"]) for r in band) == x + 2.5
        low = top
    assert {r["eps"] for r in failed} == {"0.5", "2", "3"}
    drawn = _rows("reach_random.csv")
    assert len(drawn) == 200 and all(r["nmax"] for r in drawn)
    for r in drawn:
        assert float(r["x"]) <= next(x for top, x in REACH
                                     if float(r["n"]) <= top)
    page = (ROOT / "docs" / "topics" / "depth_and_light.rst").read_text(encoding="utf-8")
    doc = " ".join(jerlov.size_parameter_max.__doc__.split())
    for top, x in REACH:
        radius = x * 0.55 / (2 * math.pi * 1.34)
        assert (f"   * - up to {top:g}\n     - {x:g}\n"
                f"     - {radius:.2f} micrometres\n") in page
        assert f"{x:g}" in doc and f"{top:g}" in doc


@source_tree
def test_the_particles_near_the_edge():
    s = " ".join((ROOT / "DECISIONS.md").read_text(encoding="utf-8").split("## 221. ")[1]
                 .split("\n## ")[0].split())
    reach = _rows("reach.csv")
    assert (f"Of {len(reach)} particles "
            f"{sum(r['nmax'] == '' for r in reach)} do not") in s
    rows = _rows("reach_edge.csv")

    def worst(key):
        return max(abs(float(r[key])) for r in rows)
    keys = ("rel_cext", "rel_csca", "coef_abs")
    good = sum(all(abs(float(r[k])) <= 1e-6 for k in keys) for r in rows)
    assert f"Only {good} of the {len(rows)} particles" in s
    assert f"{_e(worst('rel_cext'))} in C_ext" in s
    assert f"{_e(worst('rel_csca'))} in C_sca" in s
    assert f"{_e(worst('coef_abs'))} in a coefficient" in s
    assert f"within {100 * worst('rel_f11'):.3f} percent" in s
    assert f"within {100 * worst('rel_back'):.4f}" in s
    # the figures of the documentation
    assert worst("rel_cext") < 4e-6 and worst("rel_f11") < 6e-4
    beyond = next(r for r in rows if (r["eps"], r["n"], r["k"], r["x"])
                  == ("2", "1.53", "0", "30"))
    assert f"({_e(float(beyond['coef_abs']))} in a coefficient)" in s
