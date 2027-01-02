"""Mie scattering in the package: mie_junge, mie_lognormal and
MieScattering, DECISIONS.md section 169. Checks 1, 3 (in part) and 5 run
here; checks 2 to 4 are also recomputed from the stored runs and found in
the section."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

import jerlov
from jerlov import MissingQuantityError, _mie

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "mie"
TOOLS = ROOT / "tools"
source_tree = pytest.mark.skipif(not (TOOLS / "mie.py").exists(),
                                 reason="not running from a source tree")

KW = dict(slope=4.0, r_min_um=0.05, r_max_um=2.0, refractive_index=1.05,
          medium_refractive_index=1.34)


@pytest.fixture(scope="module")
def small():
    return jerlov.mie_junge(550.0, **KW)


def _rows(name):
    with open(DATA / name, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 169. ")[1].split("\n## ")[0].split())


def _unit(s):
    s = s.strip()
    if "E" in s:
        mant, exp = s.split("E")
        return 10.0 ** (int(exp) - len(mant.split(".")[1]))
    return 10.0 ** -len(s.split(".")[1])


# -- check 1: one sphere ------------------------------------------------------

@source_tree
def test_check_1_wiscombe_appendix_iii_again():
    rows = _rows("wiscombe1979_check.csv")
    cases = {}
    for r in rows:
        cases.setdefault((r["page"], r["x"], r["m_re"], r["m_im"]),
                         []).append(r)
    values = []
    for (page, x, mre, mim), rs in cases.items():
        angles = [float(r["angle"]) for r in rs if r["angle"] != ""]
        s = _mie.sphere(float(x), complex(float(mre), -float(mim)),
                        np.cos(np.radians(angles)))
        k = 0
        for r in rs:
            if r["angle"] == "":
                mine = dict(qext=s["qext"], qsca=s["qsca"], qabs=s["qabs"],
                            g=s["g"])
            else:
                s1, s2 = s["s1"][k], s["s2"][k]
                i1, i2 = abs(s1) ** 2, abs(s2) ** 2
                mine = dict(s1_re=s1.real, s1_im=s1.imag, s2_re=s2.real,
                            s2_im=s2.imag, intensity=(i1 + i2) / 2,
                            polarisation=(i2 - i1) / (i2 + i1))
                k += 1
            for name, v in mine.items():
                if r[name] != "":
                    values.append(((page, r["angle"], name),
                                   abs(v - float(r[name])) / _unit(r[name])))
    within = sum(d <= 1 for _, d in values)
    assert len(values) == 1796 and within >= 0.99 * len(values)
    assert [key for key, d in values if d > 10] == [("A22", "10", "s2_re")]
    assert f"{within} of the {len(values)} values" in _section()


@source_tree
def test_check_1_mvtstnew_again():
    ok = 0
    rows = _rows("mvtstnew.csv")
    angles = np.arange(0, 181, 30.0)
    mu = np.cos(np.radians(angles))
    mu[3], mu[-1] = 0.0, -1.0
    for r in rows:
        s = _mie.sphere(float(r["x"]), complex(float(r["m_re"]),
                                               -float(r["m_im"])), mu)
        q, part = r["quantity"], r["part"]
        if q in ("QE", "QS", "GQ"):
            v = {"QE": s["qext"], "QS": s["qsca"],
                 "GQ": s["g"] * s["qsca"]}[q]
        else:
            amp = {"SF": s["s1"][0], "SB": s["s1"][-1]}.get(q)
            if amp is None:
                amp = s["s1" if q == "S1" else "s2"][
                    int(float(r["angle"]) / 30)]
            v = amp.real if part == "re" else amp.imag
        t = float(r["wiscombe"])
        ok += abs(v - t) <= 1e-6 * abs(t) + 1e-7 * float(
            r["s_forward_abs"] or 0)
    assert len(rows) == 525 and ok >= 0.99 * len(rows)
    assert f"{ok} of the {len(rows)} values" in _section()


@source_tree
def test_check_1_the_package_sphere_is_the_tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import mie as tool
    finally:
        sys.path.remove(str(TOOLS))
    mu = np.cos(np.radians([0.0, 33.0, 90.0, 147.0, 180.0]))
    for x, m in ((0.05, 1.5 - 1j), (10.0, 1.5 - 0.1j), (1000.0, 1.33 - 1e-5j),
                 (3.0, 0.75 + 0j)):
        a, b = tool.sphere(x, m, mu), _mie.sphere(x, m, mu)
        for key in ("qext", "qsca", "g"):
            assert b[key] == pytest.approx(a[key], rel=1e-12)
        for key in ("s1", "s2"):
            scale = np.max(np.abs(a[key]))
            assert np.max(np.abs(b[key] - a[key])) <= 1e-12 * scale


# -- check 2: distributions -----------------------------------------------------

@source_tree
def test_check_2_osoaa_sums_again():
    for name in ("j35", "j40", "j45", "lnd"):
        rows = _rows(f"package_granu_{name}.csv")
        for r in rows[:3]:
            assert float(r["tool"]) == pytest.approx(float(r["osoaa"]),
                                                     rel=1e-4)
        for r in rows[3:]:
            o = float(r["osoaa"])
            unit = 10.0 ** (math.floor(math.log10(abs(o))) - 3) if o else 1e-4
            assert abs(float(r["tool"]) - o) <= unit


@source_tree
def test_check_2_and_3_quadrature_and_table():
    rows = _rows("package_sums.csv")
    assert len(rows) == 5
    for r in rows:
        for q in ("ext", "sca"):
            assert float(r[q]) == pytest.approx(float(r[q + "_doubled"]),
                                                rel=1e-4)
        assert float(r["g"]) == pytest.approx(float(r["g_doubled"]), rel=1e-4)
        phase = float(r["phase_largest_rel_diff_above_0.1deg"])
        if r["distribution"] in ("junge_3.5", "junge_4.0"):
            # not met: the glory at 180 degrees of spheres to x = 3800
            # (section 169), recorded as it is
            assert phase <= 2e-2
            assert f"{phase:.1e}" in _section()
        else:
            assert phase <= 1e-3
        assert float(r["table_mean_cosine"]) == pytest.approx(
            float(r["g"]), abs=1e-3)
        assert float(r["table_backscatter_ratio"]) == pytest.approx(
            float(r["series_backscatter_ratio"]), rel=1e-3)
        assert float(r["table_cumulative_180"]) == 1.0


# -- check 3: the table ---------------------------------------------------------

def test_check_3_the_table(small):
    assert float(small.cumulative(180.0)) == 1.0
    assert float(small.cumulative(0.0)) == 0.0
    assert small.mean_cosine() == pytest.approx(small.asymmetry_factor,
                                                abs=1e-3)
    assert small.backscatter_ratio == pytest.approx(
        1 - float(small.cumulative(90.0)))
    assert isinstance(small.matrix, jerlov.ScatteringMatrix)
    assert small.absorption_cross_section_um2 == pytest.approx(0.0, abs=1e-12)
    assert small.single_scattering_albedo == pytest.approx(1.0)
    p = small.phase_function(np.array([0.0, 1.0, 90.0, 180.0]))
    assert np.all(p > 0) and p[0] > p[1] > p[2]


def test_absorbing_particles_absorb():
    r = jerlov.mie_lognormal(550.0, r_mode_um=0.5, sigma=0.3,
                             refractive_index=1.05 + 0.01j,
                             medium_refractive_index=1.34)
    assert 0 < r.single_scattering_albedo < 1
    assert r.absorption_cross_section_um2 > 0


# -- check 4: in the Monte Carlo, against an independent implementation -------

@source_tree
def test_check_4_against_the_independent_implementation():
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
    agree_v, agree_s = sum(vector), sum(scalar)
    assert agree_v >= 0.95 * 48 and agree_s >= 0.95 * 16
    assert f"{agree_v} of the 48 values" in _section()
    assert f"{agree_s} of the 16" in _section()


RUN = dict(salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
           sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
           depths_m=[1.0, 3.0], slab_m=0.2, zenith_step_deg=10.0,
           azimuth_step_deg=45.0, photons=400, batches=2, seed=3,
           wind="flat", surface_facets=None)


def test_the_monte_carlo_functions_take_it(small):
    r = jerlov.monte_carlo_light_field(
        0.1, 0.5, 550.0, pure_water_b=0.002, phase_function=small,
        station_salinity_psu=None, polarisation=small.matrix, **RUN)
    assert r.inputs["phase_function"].startswith("Mie, Junge")
    layer = jerlov.WaterLayer(0.0, 0.1, 0.5, 0.002, small, None, small.matrix)
    two = jerlov.monte_carlo_layered_light_field(
        [layer, jerlov.WaterLayer(2.0, 0.2, 1.0, 0.002, small, None,
                                  small.matrix)], 550.0, **RUN)
    assert two.inputs["layers"][0]["phase_function"].startswith("Mie")
    with pytest.raises(ValueError, match="Mie result"):
        jerlov.monte_carlo_light_field(
            0.1, 0.5, 550.0, pure_water_b=0.002, phase_function=small,
            station_salinity_psu=35.0, polarisation=None, **RUN)


# -- check 5: the inputs ----------------------------------------------------------

@pytest.mark.parametrize("change,error", [
    (dict(slope=None), MissingQuantityError),
    (dict(r_min_um=None), MissingQuantityError),
    (dict(r_max_um=None), MissingQuantityError),
    (dict(refractive_index=None), MissingQuantityError),
    (dict(medium_refractive_index=None), MissingQuantityError),
    (dict(slope=0.0), ValueError),
    (dict(slope=float("inf")), ValueError),
    (dict(r_min_um=-0.1), ValueError),
    (dict(r_min_um=3.0), ValueError),
    (dict(refractive_index=1.05 - 0.01j), ValueError),
    (dict(refractive_index=-1.05), ValueError),
    (dict(refractive_index="1.05"), ValueError),
    (dict(refractive_index=[1.05]), TypeError),
    (dict(medium_refractive_index=0.9), ValueError),
    (dict(slope=True), ValueError),
    (dict(r_max_um=5000.0), ValueError),          # beyond x = 20 000
])
def test_check_5_junge_refuses(change, error):
    with pytest.raises(error):
        jerlov.mie_junge(550.0, **dict(KW, **change))


@pytest.mark.parametrize("change,error", [
    (dict(r_mode_um=None), MissingQuantityError),
    (dict(sigma=None), MissingQuantityError),
    (dict(sigma=0.0), ValueError),
    (dict(r_mode_um=0.0), ValueError),
])
def test_check_5_lognormal_refuses(change, error):
    kw = dict(r_mode_um=0.5, sigma=0.3, refractive_index=1.05,
              medium_refractive_index=1.34)
    with pytest.raises(error):
        jerlov.mie_lognormal(550.0, **dict(kw, **change))


def test_check_5_the_wavelength_and_angles(small):
    with pytest.raises(ValueError):
        jerlov.mie_junge(-550.0, **KW)
    with pytest.raises(MissingQuantityError):
        jerlov.mie_junge(None, **KW)
    with pytest.raises(ValueError):
        small.phase_function(181.0)
    with pytest.raises(ValueError):
        small.cumulative(-1.0)
