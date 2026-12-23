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
