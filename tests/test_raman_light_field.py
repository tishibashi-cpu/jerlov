"""monte_carlo_raman_light_field: DECISIONS.md section 156."""

from __future__ import annotations

import csv
import math
import pathlib

import numpy as np
import pytest

import jerlov
from jerlov import MissingQuantityError

ROOT = pathlib.Path(__file__).resolve().parent.parent
source_tree = pytest.mark.skipif(
    not (ROOT / "pyproject.toml").exists(),
    reason="needs the source tree")

FF = jerlov.mobley2002_fournier_forand(0.0183)
EXCITATION = 1.0 / (1.0 / 650.0 + 3.4e-4)
SHARED = dict(pure_water_b=0.003, salinity_psu=35.0, phase_function=FF,
              cut_deg=1.0, refractive_index=1.34, sun_zenith_deg=30.0,
              depth_m=math.inf, bottom_albedo=None,
              depths_m=[1.0, 5.0, 10.0], slab_m=0.2, zenith_step_deg=10.0,
              azimuth_step_deg=30.0, photons=4000, batches=3, seed=7,
              wind=5.0, surface_facets="all")
RAMAN = dict(excitation_nm=EXCITATION, excitation_a=0.06, excitation_b=0.12,
             excitation_pure_water_b=0.005, excitation_ratio=1.1,
             raman_b=2.6e-4, raman_depolarisation=0.17, raman_units="energy",
             raman_in_absorption=True, polarisation=None)


def _run(**change):
    kwargs = {**SHARED, **RAMAN, **change}
    return jerlov.monte_carlo_raman_light_field(0.3, 0.1, 650.0, **kwargs)


@pytest.fixture(scope="module")
def base():
    return _run()


def test_the_suns_light_is_monte_carlo_light_field_bit_for_bit(base):
    # check 1
    plain = jerlov.monte_carlo_light_field(0.3, 0.1, 650.0, polarisation=None,
                                           **SHARED)
    assert base.sun == plain
    assert np.array_equal(base.sun.batch_radiance, plain.batch_radiance)
    assert base.sun.inputs == plain.inputs


def test_quanta_is_energy_times_the_ratio_of_wavelengths(base):
    # check 4
    quanta = _run(raman_units="quanta")
    factor = 650.0 / EXCITATION
    for name in ("raman_batch_ed", "raman_batch_eu", "raman_batch_lu",
                 "raman_batch_ed_surface"):
        np.testing.assert_allclose(getattr(quanta, name),
                                   factor * getattr(base, name),
                                   rtol=1e-12, atol=0)
    assert quanta.sun == base.sun


def test_a_raman_loss_outside_the_absorption_lowers_the_raman_light():
    # check 4; with b_r as measured the change at 10 m is about 0.3 percent,
    # inside the noise, so a large b_r shows the direction (section 156)
    inside = _run(raman_b=0.05)
    outside = _run(raman_b=0.05, raman_in_absorption=False)
    assert outside.excitation.inputs["a"] == pytest.approx(
        0.06 + 0.05 * 650.0 / EXCITATION)
    assert outside.raman_ed[-1] < inside.raman_ed[-1] \
        - 3 * math.hypot(outside.raman_ed_se[-1], inside.raman_ed_se[-1])


def test_the_result_holds_together(base):
    assert base.raman_ed.shape == (3,) and base.raman_batch_ed.shape == (3, 3)
    total = base.sun.batch_ed + base.raman_batch_ed
    np.testing.assert_allclose(base.ed, total.mean(axis=0))
    assert np.all(base.raman_ed > 0) and base.raman_ed_surface > 0
    # the Raman light falls off more slowly than the sun's red light
    assert np.all(base.kd < base.sun.kd)
    assert base.inputs["raman_b_emitted"] == 2.6e-4
    assert any(x.startswith("inelastic scattering: Raman scattering from "
                            "one exciting wavelength")
               for x in base.left_out)
    assert any(x.startswith("strongly absorbed light") for x in base.left_out)
    d = base.as_dict()
    assert d["sun"]["ed"] == base.sun.as_dict()["ed"]
    assert d["inputs"]["raman_units"] == "energy"


@pytest.mark.parametrize("name", [
    "excitation_nm", "excitation_a", "excitation_b",
    "excitation_pure_water_b", "excitation_ratio", "raman_b",
    "raman_depolarisation", "raman_units"])
def test_each_raman_argument_is_required(name):
    # check 5
    with pytest.raises(MissingQuantityError):
        _run(**{name: None})


def test_the_choices_without_a_none_are_required():
    kwargs = {**SHARED, **RAMAN}
    for name in ("raman_in_absorption", "wind", "surface_facets",
                 "sun_zenith_deg", "bottom_albedo"):
        given = dict(kwargs)
        del given[name]
        with pytest.raises(MissingQuantityError):
            jerlov.monte_carlo_raman_light_field(0.3, 0.1, 650.0, **given)


@pytest.mark.parametrize("change, error", [
    (dict(excitation_nm=650.0), ValueError),
    (dict(excitation_nm=700.0), ValueError),
    (dict(excitation_nm=math.nan), ValueError),
    (dict(excitation_a=-0.1), ValueError),
    (dict(excitation_b=0.0), ValueError),
    (dict(excitation_pure_water_b=0.2), ValueError),
    (dict(excitation_ratio=0.0), ValueError),
    (dict(excitation_ratio=math.inf), ValueError),
    (dict(raman_b=0.0), ValueError),
    (dict(raman_b=math.nan), ValueError),
    (dict(raman_depolarisation=0.8), ValueError),
    (dict(raman_depolarisation=-0.1), ValueError),
    (dict(raman_units="photons"), ValueError),
    (dict(raman_in_absorption=1), TypeError),
    # bools and text where a number is meant: the package's own check
    # (DECISIONS.md section 126)
    (dict(raman_in_absorption="yes"), ValueError),
    (dict(raman_b=True), ValueError),
    (dict(raman_b="2.6e-4"), ValueError),
    (dict(wind="calm"), ValueError),
    (dict(wind="flat"), ValueError),          # surface_facets must be None
    (dict(surface_facets="some"), ValueError),
])
def test_refusals(change, error):
    with pytest.raises(error):
        _run(**change)


def _rows(name):
    path = ROOT / "examples" / "data" / "raman_package" / name
    with path.open() as handle:
        return list(csv.DictReader(handle))


@source_tree
def test_problem_7_through_the_package_engine():
    # check 2 (tools/raman_package_check.py)
    rows = _rows("problem7.csv")
    assert len(rows) == 6
    for r in rows:
        x, se = float(r["jerlov"]), float(r["jerlov_se"])
        m, s = float(r["table6_mean"]), float(r["table6_sd"])
        assert abs(x - m) <= 2 * s + 3 * se + 0.005 * m, r
    section = " ".join((ROOT / "DECISIONS.md").read_text().split(
        "## 156. ")[1].split())
    ratios = ", ".join(f"{float(r['jerlov']) / float(r['table6_mean']):.3f}"
                       for r in rows)
    assert f"over the four codes' mean: {ratios}" in section


@source_tree
def test_question_7_through_the_public_function():
    # check 3
    rows = _rows("question7.csv")
    assert [r["emitted_nm"] for r in rows] == ["600.0", "675.0", "700.0"]
    for r in rows:
        x, se = float(r["reduction"]), float(r["reduction_se"])
        y, yse = float(r["tools_reduction"]), float(r["tools_reduction_se"])
        assert abs(x - y) <= 3 * math.hypot(se, yse), r
    section = " ".join((ROOT / "DECISIONS.md").read_text().split(
        "## 156. ")[1].split())
    pairs = "; ".join(f"{100 * float(r['reduction']):.2f} against "
                      f"{100 * float(r['tools_reduction']):.2f}"
                      for r in rows)
    assert pairs in section


@source_tree
def test_the_raman_lu_counts_the_raman_scattering_itself():
    # DECISIONS.md section 157 (tools/raman_package_check.py, lu.csv)
    rows = _rows("lu.csv")
    assert len(rows) == 6
    for r in rows:
        x, se = float(r["raman_lu"]), float(r["raman_lu_se"])
        y, yse = float(r["cap_radiance"]), float(r["cap_se"])
        assert abs(x - y) <= 0.05 * y + 3 * math.hypot(se, yse), r
    ratios = ", ".join(f"{float(r['raman_lu']) / float(r['cap_radiance']):.3f}"
                       for r in rows)
    section = " ".join((ROOT / "DECISIONS.md").read_text().split(
        "## 157. ")[1].split())
    assert f"cell from 175 to 180 degrees: {ratios}" in section
    lo, hi = sorted(ratios.split(", "))[0], sorted(ratios.split(", "))[-1]
    log = " ".join((ROOT / "CHANGELOG.md").read_text().split())
    assert f"is {lo} to {hi} times the Raman radiance" in log


def test_the_raman_lu_is_of_the_order_of_the_radiance_near_straight_up():
    # without the Raman scattering's own term it was some 500 times smaller
    r = _run(depths_m=[2.0], slab_m=1.0, zenith_step_deg=10.0,
             azimuth_step_deg=180.0, photons=20000, batches=2)
    cap = float(r.raman_radiance[0, -1, 0])
    assert 0.5 * cap < float(r.raman_lu[0]) < 2.0 * cap



# -- polarisation (DECISIONS.md section 158) ---------------------------------

MATRIX = jerlov.kokhanovsky2003_scattering_matrix()


def test_leaving_polarisation_out_warns_and_is_the_scalar_equation(base):
    # check 1
    kwargs = {**SHARED, **RAMAN}
    del kwargs["polarisation"]
    with pytest.warns(FutureWarning, match="polarisation was left out"):
        left = jerlov.monte_carlo_raman_light_field(0.3, 0.1, 650.0,
                                                    **kwargs)
    assert left == base
    assert base.raman_lu_q is None and base.raman_radiance_q is None


@pytest.fixture(scope="module")
def vector():
    return _run(polarisation=MATRIX)


def test_with_a_matrix_the_suns_light_is_monte_carlo_light_field(vector):
    # check 2
    plain = jerlov.monte_carlo_light_field(0.3, 0.1, 650.0,
                                           polarisation=MATRIX, **SHARED)
    assert vector.sun == plain
    assert np.array_equal(vector.sun.batch_lu_q, plain.batch_lu_q)


def test_the_vector_result_holds_together(vector):
    assert vector.raman_lu_q.shape == vector.raman_lu.shape
    assert vector.raman_radiance_q.shape == vector.raman_radiance.shape
    assert np.all(np.abs(vector.raman_lu_q) < vector.raman_lu)
    assert vector.inputs["polarisation"] == MATRIX.source
    assert any(x.startswith("the particles' scattering matrix's change")
               for x in vector.left_out)
    d = vector.as_dict()
    assert d["raman_lu_q"] == vector.raman_lu_q.tolist()


def test_polarisation_must_be_none_or_a_matrix():
    with pytest.raises(TypeError):
        _run(polarisation=object())


def test_the_raman_matrix_is_kattawar_and_xus():
    """Kattawar & Xu's (1994) Eq. (1) is pure water's form with delta =
    2 rho / (1 + rho) (section 158)."""
    from jerlov.polarisation import water_ratios
    theta = np.radians(np.linspace(0.0, 180.0, 181))
    for rho in (0.0, 0.17, 0.5, 0.75):
        c = np.cos(theta)
        den = (1 + c * c) + (3 - c * c) * rho
        kx = ((1 - rho) * (c * c - 1) / den, (1 - rho) * (c * c + 1) / den,
              2 * (1 - rho) * c / den, np.zeros_like(c),
              2 * (1 - 3 * rho) * c / den)
        for a, b in zip(kx, water_ratios(theta, 2 * rho / (1 + rho))):
            np.testing.assert_allclose(a, b, atol=1e-12)


@source_tree
def test_single_raman_scattering_against_the_closed_form():
    # check 3 (tools/raman_package_check.py, single.csv)
    rows = _rows("single.csv")
    assert len(rows) == 4
    for r in rows:
        assert abs(float(r["q"]) - float(r["expected_q"])) <= 0.002, r
        assert abs(float(r["u"])) <= 0.002, r
    section = " ".join((ROOT / "DECISIONS.md").read_text().split(
        "## 158. ")[1].split())
    qs = sorted({r["expected_q"] for r in rows})
    assert all(q in section for q in qs)


@source_tree
def test_the_independent_implementation_agrees():
    # check 4 (tools/polarised_raman.py, polarised.csv)
    rows = _rows("polarised.csv")
    assert len(rows) == 16
    good = []
    for r in rows:
        scale = abs(float(r["I"]))
        for s in ("I", "Q", "U"):
            x, xse = float(r[s]), float(r[s + "_se"])
            y, yse = float(r["pkg_" + s]), float(r["pkg_" + s + "_se"])
            good.append(abs(x - y) <= 3 * math.hypot(xse, yse)
                        + 0.002 * scale)
    assert len(good) == 48 and sum(good) >= 44
    section = " ".join((ROOT / "DECISIONS.md").read_text().split(
        "## 158. ")[1].split())
    assert f"{sum(good)} of the 48 entries agree" in section
