"""Water in layers: monte_carlo_layered_light_field and WaterLayer,
DECISIONS.md section 165. Check 1 (one layer is monte_carlo_light_field
bit for bit) and check 5 (the inputs) run here; checks 2 to 4 are
recomputed from the stored runs and found in the section."""

from __future__ import annotations

import csv
import dataclasses
import math
import pathlib

import numpy as np
import pytest

import jerlov
from jerlov import MissingQuantityError

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "layers"
source_tree = pytest.mark.skipif(
    not (ROOT / "tools" / "layered_check.py").exists(),
    reason="not running from a source tree")

FF = jerlov.fournier_forand(refractive_index=1.10, junge_slope=3.8)
P = jerlov.petzold_scattering("NUC 2240")
M = jerlov.kokhanovsky2003_scattering_matrix()
BW = 0.004
RUN = dict(salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
           sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
           depths_m=[1.0, 3.0, 6.0], slab_m=0.2, zenith_step_deg=10.0,
           azimuth_step_deg=45.0, photons=1500, batches=2, seed=11,
           wind="flat", surface_facets=None)


def _layer(top=0.0, a=0.1, b=0.5, bw=BW, phase=FF, salinity=None,
           matrix=None):
    return jerlov.WaterLayer(top, a, b, bw, phase, salinity, matrix)


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 165. ")[1].split("\n## ")[0].split())


# -- check 1: one layer is monte_carlo_light_field ---------------------------

@pytest.mark.parametrize("a,b,phase,salinity,depth,albedo,wind,facets,"
                         "matrix,sun", [
    (0.05, 0.2, FF, None, math.inf, None, "flat", None, None, 30.0),
    (0.3, 2.0, P, 35.0, 8.0, 0.3, "flat", None, None, 60.0),
    (0.1, 0.5, FF, None, math.inf, None, 7.0, "all", None, 60.0),
    (0.1, 0.5, FF, None, 10.0, 0.5, "flat", None, M, None),
])
def test_one_layer_is_the_homogeneous_function_bit_for_bit(
        a, b, phase, salinity, depth, albedo, wind, facets, matrix, sun):
    run = dict(RUN, depth_m=depth, bottom_albedo=albedo, wind=wind,
               surface_facets=facets, sun_zenith_deg=sun)
    one = jerlov.monte_carlo_light_field(
        a, b, 450.0, pure_water_b=BW, phase_function=phase,
        station_salinity_psu=salinity, polarisation=matrix, **run)
    layered = jerlov.monte_carlo_layered_light_field(
        [_layer(0.0, a, b, BW, phase, salinity, matrix)], 450.0, **run)
    for field in dataclasses.fields(one):
        if field.name in ("inputs", "left_out"):
            continue
        x, y = getattr(one, field.name), getattr(layered, field.name)
        if x is None:
            assert y is None, field.name
        else:
            assert np.array_equal(np.asarray(x), np.asarray(y),
                                  equal_nan=True), field.name
    assert ("water that varies with depth: homogeneous within each layer"
            in layered.left_out)
    assert layered.inputs["layers"][0]["a"] == a


def test_two_layers_run_and_differ_from_either():
    clear, turbid = _layer(0.0, 0.05, 0.2), _layer(2.0, 0.3, 2.0)
    two = jerlov.monte_carlo_layered_light_field([clear, turbid], 450.0,
                                                 **RUN)
    assert np.all(np.diff(two.ed) < 0)
    assert len(two.inputs["layers"]) == 2
    deep = jerlov.monte_carlo_layered_light_field(
        [_layer(0.0, 0.3, 2.0)], 450.0, **RUN)
    # below the clear layer, more light than in the turbid water alone
    assert two.ed[-1] > 1.5 * deep.ed[-1]


def test_layers_with_matrices_give_stokes_vectors():
    two = jerlov.monte_carlo_layered_light_field(
        [_layer(matrix=M), _layer(2.0, 0.3, 2.0, matrix=M)], 450.0, **RUN)
    assert two.lu_q is not None and two.radiance_u is not None


# -- check 5: the inputs ------------------------------------------------------

@pytest.mark.parametrize("change,error", [
    (dict(a=-0.1), ValueError),
    (dict(b=0.0), ValueError),
    (dict(bw=0.6), ValueError),
    (dict(top=-1.0), ValueError),
    (dict(a=None), MissingQuantityError),
    (dict(phase=None), MissingQuantityError),
    (dict(phase="NUC 2240"), TypeError),
    (dict(phase=P), MissingQuantityError),          # no station salinity
    (dict(salinity=35.0), ValueError),              # with a Fournier-Forand
    (dict(matrix="none"), TypeError),
    (dict(a=True), ValueError),
    (dict(b="0.5"), ValueError),
])
def test_a_layer_refuses_what_cannot_be(change, error):
    with pytest.raises(error):
        _layer(**change)


@pytest.mark.parametrize("layers,message", [
    ([], "at least one"),
    ([_layer(1.0)], "top_m must be 0"),
    ([_layer(0.0), _layer(0.0)], "increase"),
    ([_layer(0.0), _layer(5.0), _layer(3.0)], "increase"),
    ([_layer(0.0, matrix=M), _layer(2.0)], "every layer"),
])
def test_the_stack_must_make_sense(layers, message):
    with pytest.raises(ValueError, match=message):
        jerlov.monte_carlo_layered_light_field(layers, 450.0, **RUN)


def test_the_last_top_must_lie_above_the_bottom():
    with pytest.raises(ValueError, match="above the bottom"):
        jerlov.monte_carlo_layered_light_field(
            [_layer(0.0), _layer(12.0)], 450.0,
            **dict(RUN, depth_m=10.0, bottom_albedo=0.2))


def test_layers_must_be_water_layers():
    with pytest.raises(TypeError):
        jerlov.monte_carlo_layered_light_field(_layer(), 450.0, **RUN)
    with pytest.raises(TypeError):
        jerlov.monte_carlo_layered_light_field([(0.0, 0.1, 0.5)], 450.0,
                                               **RUN)
    with pytest.raises(MissingQuantityError):
        jerlov.monte_carlo_layered_light_field(None, 450.0, **RUN)


@pytest.mark.parametrize("name", ["wind", "surface_facets", "sun_zenith_deg",
                                  "bottom_albedo"])
def test_every_argument_is_required(name):
    run = dict(RUN)
    del run[name]
    with pytest.raises(MissingQuantityError):
        jerlov.monte_carlo_layered_light_field([_layer()], 450.0, **run)


def test_cut_deg_is_checked_against_every_station():
    with pytest.raises(ValueError, match=r"layers\[1\]"):
        jerlov.monte_carlo_layered_light_field(
            [_layer(), _layer(2.0, 0.3, 2.0, BW, P, 35.0)], 450.0,
            **dict(RUN, cut_deg=0.05))


def test_surface_facets_follow_the_wind():
    with pytest.raises(ValueError, match="flat"):
        jerlov.monte_carlo_layered_light_field(
            [_layer()], 450.0, **dict(RUN, surface_facets="one"))
    with pytest.raises(ValueError, match="'one' or"):
        jerlov.monte_carlo_layered_light_field(
            [_layer()], 450.0, **dict(RUN, wind=7.0, surface_facets=None))


# -- checks 2 to 4, from the stored runs --------------------------------------

def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _z(x, sx, y, sy):
    return abs(float(x) - float(y)) / math.hypot(float(sx), float(sy))


@source_tree
def test_check_2_the_null_collisions():
    rows = _rows("nulls.csv")
    z = [_z(r["one_layer"], r["one_layer_se"], r["two_layers"],
            r["two_layers_se"]) for r in rows]
    assert len(z) == 42
    within = sum(v <= 3 for v in z)
    assert within >= 0.95 * len(z) and max(z) <= 4
    section = _section()
    assert f"{within} of the {len(z)} values" in section
    assert f"the largest {max(z):.2f}" in section


@source_tree
def test_check_3_problem_3_in_layers():
    rows = _rows("problem3.csv")
    assert len(rows) == 9
    agree = 0
    for r in rows:
        x, se = float(r["layers"]), float(r["layers_se"])
        mean, s = float(r["table5"]), float(r["table5_s_over_x"])
        agree += abs(x - mean) <= 2 * s * mean + 3 * se + 0.005 * mean
    z = [_z(r["layers"], r["layers_se"], r["continuous"],
            r["continuous_se"]) for r in rows]
    assert agree >= 8 and max(z) <= 4 and sum(v <= 3 for v in z) >= 8
    section = _section()
    assert f"{agree} of Table 5's 9 entries agree" in section
    assert f"largest {max(z):.2f} combined standard errors" in section


@source_tree
def test_check_4_against_the_independent_implementation():
    rows = _rows("polarised_layers.csv")
    assert len(rows) == 16
    vector, scalar = [], []
    for r in rows:
        for q in "IQU":
            t, x = float(r[q]), float(r["pkg_" + q])
            se = math.hypot(float(r[q + "_se"]), float(r["pkg_" + q + "_se"]))
            vector.append((abs(x - t) <= 3 * se + 1e-4 * abs(t),
                           abs(x - t) / se))
        t, x = float(r["scalar_I"]), float(r["pkg_scalar"])
        se = math.hypot(float(r["scalar_I_se"]), float(r["pkg_scalar_se"]))
        scalar.append((abs(x - t) <= 3 * se + 1e-4 * abs(t), abs(x - t) / se))
    agree_v, agree_s = sum(a for a, _ in vector), sum(a for a, _ in scalar)
    assert agree_v >= 0.95 * len(vector) and agree_s >= 0.95 * len(scalar)
    section = _section()
    assert f"{agree_v} of the {len(vector)} values" in section
    assert f"{agree_s} of the {len(scalar)}" in section
    assert f"the largest {max(z for _, z in vector):.2f} standard" in section
    assert f"the largest {max(z for _, z in scalar):.2f}" in section
