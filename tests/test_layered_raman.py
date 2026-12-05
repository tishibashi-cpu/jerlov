"""Raman scattering in layers: monte_carlo_layered_raman_light_field,
DECISIONS.md section 166. Check 1 (one layer is
monte_carlo_raman_light_field bit for bit) and check 4 (the inputs) run
here; checks 2 and 3 are recomputed from the stored runs and found in the
section."""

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
FF2 = jerlov.fournier_forand(refractive_index=1.05, junge_slope=3.5)
P = jerlov.petzold_scattering("NUC 2240")
M = jerlov.kokhanovsky2003_scattering_matrix()
EM, EX = 600.0, 500.0
BW, BX = 0.0019, 0.0035
RAMAN = dict(excitation_nm=EX, excitation_ratio=1.2, raman_b=2.6e-4,
             raman_depolarisation=0.17, raman_units="quanta",
             raman_in_absorption=False)
RUN = dict(salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
           sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
           depths_m=[1.0, 3.0, 6.0], slab_m=0.2, zenith_step_deg=10.0,
           azimuth_step_deg=45.0, photons=800, batches=2, seed=21,
           wind="flat", surface_facets=None)


def _em(top=0.0, a=0.25, b=0.4, phase=FF, salinity=None, matrix=None):
    return jerlov.WaterLayer(top, a, b, BW, phase, salinity, matrix)


def _ex(top=0.0, a=0.03, b=0.45, phase=FF, salinity=None, matrix=None):
    return jerlov.WaterLayer(top, a, b, BX, phase, salinity, matrix)


def _fields(result):
    out = {}
    for f in dataclasses.fields(result):
        if f.name in ("inputs", "left_out"):
            continue
        v = getattr(result, f.name)
        if f.name in ("sun", "excitation"):
            for g in dataclasses.fields(v):
                if g.name not in ("inputs", "left_out"):
                    out[f"{f.name}.{g.name}"] = getattr(v, g.name)
        else:
            out[f.name] = v
    return out


def _section():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 166. ")[1].split("\n## ")[0].split())


# -- check 1: one layer is monte_carlo_raman_light_field ---------------------

@pytest.mark.parametrize("phase,salinity,depth,albedo,wind,facets,matrix", [
    (FF, None, math.inf, None, "flat", None, None),
    (FF, None, math.inf, None, "flat", None, M),
    (P, 35.0, 8.0, 0.3, "flat", None, None),
    (FF, None, math.inf, None, 7.0, "all", M),
])
def test_one_layer_is_the_homogeneous_function_bit_for_bit(
        phase, salinity, depth, albedo, wind, facets, matrix):
    run = dict(RUN, depth_m=depth, bottom_albedo=albedo, wind=wind,
               surface_facets=facets)
    one = jerlov.monte_carlo_raman_light_field(
        0.25, 0.4, EM, pure_water_b=BW, phase_function=phase,
        station_salinity_psu=salinity, excitation_a=0.03, excitation_b=0.45,
        excitation_pure_water_b=BX, polarisation=matrix, **RAMAN, **run)
    layered = jerlov.monte_carlo_layered_raman_light_field(
        [_em(phase=phase, salinity=salinity, matrix=matrix)],
        [_ex(phase=phase, salinity=salinity, matrix=matrix)], EM,
        **RAMAN, **run)
    x, y = _fields(one), _fields(layered)
    assert x.keys() == y.keys()
    for key in x:
        if x[key] is None:
            assert y[key] is None, key
        else:
            assert np.array_equal(np.asarray(x[key]), np.asarray(y[key]),
                                  equal_nan=True), key
    assert ("water that varies with depth: homogeneous within each layer"
            in layered.left_out)
    assert layered.inputs["excitation_layers"][0]["a"] == 0.03


def test_two_layers_run_with_and_without_a_matrix():
    for matrix in (None, M):
        r = jerlov.monte_carlo_layered_raman_light_field(
            [_em(matrix=matrix), _em(2.0, 0.5, 2.0, FF2, matrix=matrix)],
            [_ex(matrix=matrix), _ex(2.0, 0.3, 2.2, FF2, matrix=matrix)],
            EM, **RAMAN, **RUN)
        assert np.all(r.raman_ed > 0) and np.all(r.sun.ed > 0)
        assert (r.raman_lu_q is None) == (matrix is None)
        assert len(r.inputs["layers"]) == 2
        used = r.inputs["excitation_layers"][1]["absorption_used"]
        assert used == pytest.approx(0.3 + 2.6e-4 * EM / EX)


# -- check 4: the inputs ------------------------------------------------------

@pytest.mark.parametrize("layers,excitation,message", [
    ([_em()], [_ex(), _ex(2.0)], "as many"),
    ([_em(), _em(2.0)], [_ex(), _ex(3.0)], "same top_m"),
    ([_em(), _em(2.0)], [_ex(), _ex(2.0, phase=FF2)], "same phase_function"),
    ([_em(phase=P, salinity=35.0)], [_ex(phase=P, salinity=30.0)],
     "same station_salinity_psu"),
    ([_em(matrix=M)], [_ex()], "same polarisation"),
    ([_em(matrix=M), _em(2.0)], [_ex(matrix=M), _ex(2.0)], "every layer"),
    ([_em(), _em(0.0)], [_ex(), _ex(0.0)], "increase"),
])
def test_the_two_lists_must_be_one_water(layers, excitation, message):
    with pytest.raises(ValueError, match=message):
        jerlov.monte_carlo_layered_raman_light_field(layers, excitation, EM,
                                                     **RAMAN, **RUN)


def test_a_petzold_station_is_the_same_station():
    a = jerlov.petzold_scattering("NUC 2240")
    b = jerlov.petzold_scattering("NUC 2240")
    jerlov.monte_carlo_layered_raman_light_field(
        [_em(phase=a, salinity=35.0)], [_ex(phase=b, salinity=35.0)], EM,
        **RAMAN, **dict(RUN, photons=100))
    with pytest.raises(ValueError, match="same phase_function"):
        jerlov.monte_carlo_layered_raman_light_field(
            [_em(phase=a, salinity=35.0)],
            [_ex(phase=jerlov.petzold_scattering("NUC 2040"),
                 salinity=35.0)], EM, **RAMAN, **RUN)


def test_the_lists_must_be_water_layers():
    with pytest.raises(TypeError, match="excitation_layers"):
        jerlov.monte_carlo_layered_raman_light_field(
            [_em()], [(0.0, 0.03, 0.45)], EM, **RAMAN, **RUN)
    with pytest.raises(MissingQuantityError):
        jerlov.monte_carlo_layered_raman_light_field(
            [_em()], None, EM, **RAMAN, **RUN)


@pytest.mark.parametrize("name", ["excitation_nm", "raman_b", "raman_units",
                                  "raman_in_absorption", "wind",
                                  "surface_facets", "excitation_ratio"])
@pytest.mark.parametrize("n", [1, 2])
def test_every_raman_argument_is_required(name, n):
    raman = dict(RAMAN)
    run = dict(RUN)
    (raman if name in raman else run).pop(name)
    layers = [_em(), _em(2.0)][:n]
    excitation = [_ex(), _ex(2.0)][:n]
    with pytest.raises(MissingQuantityError):
        jerlov.monte_carlo_layered_raman_light_field(
            layers, excitation, EM, **raman, **run)


@pytest.mark.parametrize("change,error", [
    (dict(excitation_nm=650.0), ValueError),
    (dict(raman_b=0.0), ValueError),
    (dict(raman_depolarisation=0.9), ValueError),
    (dict(raman_units="watts"), ValueError),
    (dict(raman_in_absorption=1), TypeError),
])
def test_raman_arguments_out_of_range(change, error):
    with pytest.raises(error):
        jerlov.monte_carlo_layered_raman_light_field(
            [_em(), _em(2.0)], [_ex(), _ex(2.0)], EM,
            **dict(RAMAN, **change), **RUN)


# -- checks 2 and 3, from the stored runs -------------------------------------

def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


@source_tree
def test_check_2_the_null_collisions():
    rows = _rows("raman_nulls.csv")
    z = [abs(float(r["one_layer"]) - float(r["two_layers"]))
         / math.hypot(float(r["one_layer_se"]), float(r["two_layers_se"]))
         for r in rows]
    assert len(z) == 42
    within = sum(v <= 3 for v in z)
    assert within >= 0.95 * len(z) and max(z) <= 4
    section = _section()
    assert f"{within} of the {len(z)} values" in section
    assert f"the largest {max(z):.2f}" in section


@source_tree
def test_check_3_against_the_independent_implementation():
    rows = _rows("raman_layers.csv")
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
