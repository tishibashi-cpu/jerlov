"""Spheroids beyond x = 150 in tools/pgoh.py (rays) and
tools/forward_wave.py (a one-way wave), DECISIONS.md sections 193 to 195."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "large"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "forward_wave.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tools():
    sys.path.insert(0, str(TOOLS))
    try:
        import forward_wave
        import mie
        import pgoh
        yield pgoh, forward_wave, mie
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


# -- the rays -----------------------------------------------------------------

@pytest.mark.parametrize("m", [1.05, 1.05 + 0.005j, 1.53 + 0.008j])
def test_the_rays_keep_the_power(tools, m):
    pgoh, _, _ = tools
    semi = pgoh.spheroid_semi(2.0, 50.0)
    power = pgoh.sources(semi, complex(m), 0.6, 60, 80, 6)[3]
    out = sum(power["out"]) + power["absorbed"] + power["left"]
    # with absorption the complex index in the Fresnel coefficients does
    # not split the power exactly into reflected and refracted
    assert out == pytest.approx(power["in"],
                                rel=1e-12 if m == 1.05 else 5e-4)
    # what enters is the spheroid's shadow
    a, b = semi
    shadow = math.pi * a * math.hypot(a * math.cos(0.6), b * math.sin(0.6))
    assert power["in"] == pytest.approx(shadow, rel=1e-12)


@pytest.mark.parametrize("form", ["surface", "volume"])
def test_a_sphere_has_no_orientation(tools, form):
    pgoh, _, _ = tools
    th, ph = np.radians([0.0, 5.0, 60.0, 180.0]), np.full(4, 0.7)
    kw = {"form": form, "method": "direct", "grid": (24, 40, 24)}
    one = np.stack(pgoh.fixed((8.0, 8.0), 1.1, 0.0, th, ph, **kw)["s"])
    two = np.stack(pgoh.fixed((8.0, 8.0), 1.1, 0.9, th, ph, **kw)["s"])
    assert abs(one - two).max() < 1e-8 * abs(one).max()
    assert abs(one[1:3]).max() < 1e-8 * abs(one).max()


def test_finufft_and_the_direct_sum_agree(tools):
    pytest.importorskip("finufft")
    pgoh, _, _ = tools
    th, ph = np.radians([0.0, 5.0, 60.0, 180.0]), np.array([0.7, 1, 2, 3])
    semi = pgoh.spheroid_semi(2.0, 10.0)
    for form in ("surface", "volume"):
        kw = {"form": form, "grid": (24, 40, 24)}
        one = np.stack(pgoh.fixed(semi, 1.1, 0.5, th, ph,
                                  method="direct", **kw)["s"])
        two = np.stack(pgoh.fixed(semi, 1.1, 0.5, th, ph,
                                  method="finufft", **kw)["s"])
        assert abs(one - two).max() < 1e-6 * abs(one).max()


def test_focal_lines_are_counted(tools):
    pgoh, _, _ = tools
    one, zero = np.ones(1), np.zeros(1)
    # (1 - s)(1 - s / 2) = 1 - 1.5 s + 0.5 s^2
    count = [int(pgoh._roots_within(one, -1.5 * one, 0.5 * one, t * one)[0])
             for t in (0.5, 1.5, 2.5)]
    assert count == [0, 1, 2]
    assert pgoh._roots_within(one, -one, zero, 2 * one)[0] == 1
    assert pgoh._roots_within(one, zero, one, 2 * one)[0] == 0


# -- the wave -----------------------------------------------------------------

def test_chords_are_those_of_the_spheroid(tools):
    _, fw, _ = tools
    lo, hi = fw.chords((3.0, 2.0), 0.0, np.array([0.0, 1.5, 4.0]), 0.0)
    assert hi - lo == pytest.approx([4.0, 4 * math.sqrt(0.75), 0.0])
    lo, hi = fw.chords((3.0, 2.0), math.pi / 2, 0.0, np.array([0.0]))
    assert hi - lo == pytest.approx([6.0])
    # the chords fill the volume at any tilt
    g = np.linspace(-3.2, 3.2, 801)
    lo, hi = fw.chords((3.0, 2.0), 0.7, g[:, None], g[None, :])
    volume = float((hi - lo).sum()) * (g[1] - g[0]) ** 2
    assert volume == pytest.approx(4 / 3 * math.pi * 18, rel=1e-3)


@pytest.mark.parametrize("m, ext, sca", [(1.02, 1e-3, 1e-3),
                                         (1.05, 2e-3, 2e-3),
                                         (1.05 + 0.005j, 2e-3, 4e-3),
                                         (1.2 + 0.005j, 1e-2, 4e-2)])
def test_the_wave_through_a_sphere(tools, m, ext, sca):
    _, fw, mie = tools
    x = 60.0
    r = fw.one((x, x), m, 0.4)
    # tools/mie.py takes n - ik
    want = mie.sphere(x, np.conj(complex(m)))
    area = math.pi * x * x
    assert r["cext"] == pytest.approx(want["qext"] * area, rel=ext)
    assert r["cext"] - r["cabs"] == pytest.approx(want["qsca"] * area,
                                                  rel=sca)
    # the sum over directions agrees with the optical theorem
    assert fw.moments(r)[0] == pytest.approx(r["cext"] - r["cabs"], rel=5e-3)


def test_a_weak_particle_is_rayleigh_gans(tools):
    """As m goes to 1 the amplitude is the transform of the volume."""
    _, fw, _ = tools
    semi, m = (12.0, 6.0), 1 + 1e-6
    r = fw.one(semi, m, 0.5, step=0.5, step_z=0.1)
    qx = 2 * math.pi * np.fft.fftfreq(r["grid"][0], 0.5)
    k = np.flatnonzero((qx >= 0) & (qx < 0.6))
    cz = np.sqrt(1 - qx[k] ** 2)
    # momentum transfer times the semi-axes, across and along the axis
    dq = np.stack([-qx[k], 1 - cz])
    axis = np.array([math.sin(0.5), math.cos(0.5)])
    along = axis @ dq
    across = np.hypot(*(dq - axis[:, None] * along))
    u = np.maximum(np.hypot(across * semi[0], along * semi[1]), 1e-6)
    form = 3 * (np.sin(u) - u * np.cos(u)) / u ** 3
    volume = 4 / 3 * math.pi * semi[0] ** 2 * semi[1]
    want = (m * m - 1) * volume / (4 * math.pi) * form
    got = r["forward"][k, 0]
    assert abs(abs(got) - abs(want)).max() < 5e-3 * abs(want).max()


# -- the stored checks --------------------------------------------------------

def _worst(rows, column):
    return max(abs(float(r[column])) for r in rows)


def _soft(rows):
    return [r for r in rows if float(r["m"].split("+")[0]) <= 1.05]


def test_the_steps_are_fine_enough():
    assert _worst(_rows("steps.csv"), "rel_cext") < 1e-3


def test_the_wave_meets_the_cross_sections_on_spheres():
    rows = _rows("spheres.csv")
    assert {r["x"] for r in rows} == {"60", "100", "150", "300", "600"}
    large = [r for r in _soft(rows) if float(r["x"]) >= 150]
    assert len(large) == 9
    for column in ("rel_cext", "rel_csca", "rel_csca_angles"):
        assert _worst(large, column) < 0.01
    # the backscattered fraction does not pass, as section 195 says
    assert _worst(large, "rel_back") > 0.9


def test_the_rays_miss_them():
    rows = [r for r in _rows("rays_spheres.csv")
            if r["x"] == "150" and r["m"] == "1.05+0i"]
    assert {r["form"] for r in rows} == {"surface", "volume"}
    assert min(abs(float(r["rel_cext"])) for r in rows) > 0.01


def test_a_stored_sphere_is_reproduced(tools):
    _, fw, _ = tools
    row = fw.sphere_row(60.0, 1.05, 5)
    want = next(r for r in _rows("spheres.csv")
                if r["x"] == "60" and r["m"] == row["m"])
    for column in ("rel_cext", "rel_csca_angles"):
        assert float(row[column]) == pytest.approx(float(want[column]),
                                                   abs=1e-5)


def test_the_wave_against_the_t_matrix(tools):
    _, fw, _ = tools
    refs = {(r["a_over_b"], r["x_v"]): r for r in _rows("tmatrix.csv")}
    rows = _rows("spheroids.csv")
    wave = [r for r in rows if r["form"] == "wave"]
    assert {(r["a_over_b"], r["x_v"]) for r in wave} == set(refs)
    for column in ("rel_cext", "rel_csca", "rel_csca_angles"):
        assert _worst(wave, column) < 0.01
    rays = [r for r in rows if r["form"] != "wave"]
    assert min(abs(float(r["rel_cext"])) for r in rays) > 0.05
    # run one again, with fewer tilts
    r = fw.random_orientation(2.0, 60.0, 1.05, 8)
    exact = fw.read_reference(refs["2", "60"])
    assert r["cext"] == pytest.approx(exact["cext"], rel=3e-3)


def test_the_wave_against_adda():
    rows = _rows("adda.csv")
    sphere = next(r for r in rows if r["a_over_b"] == "1")
    own = abs(float(sphere["rel"]))
    tilted = [r for r in rows if r["a_over_b"] != "1"]
    assert {r["tilt"] for r in tilted} == {"0", "45", "90"}
    assert _worst(tilted, "rel") < 0.01 + own
