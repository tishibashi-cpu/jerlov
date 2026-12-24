"""The volume integral equation for large soft spheroids,
tools/volume_wave.py, DECISIONS.md sections 196 and 197."""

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
pytestmark = pytest.mark.skipif(not (TOOLS / "volume_wave.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import volume_wave
        yield volume_wave
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def test_the_cut_green_function(tool):
    # against 4 pi r^2 exp(ir) / (4 pi r) sinc(pr) summed over radii, with
    # the smooth cut as a weight
    r0, r1 = 30.0, 46.0
    r = (np.arange(200000) + 0.5) * r1 / 200000
    t = np.clip((r - r0) / (r1 - r0) * 2 - 1, -1, 1)
    # one less the integral of (1 - t^2)^4, normalised
    done = np.polynomial.Polynomial([1, 0, -4, 0, 6, 0, -4, 0, 1]).integ()
    keep = 1 - (done(t) - done(-1)) / (done(1) - done(-1))
    p = np.array([0.0, 0.3, 1.0, 1.7, 3.0])
    want = [np.sum(np.exp(1j * r) * r * np.sinc(q * r / math.pi) * keep)
            * r1 / 200000 for q in p]
    # the tool steps 1e-6 away from the removable singularity at p = 1
    assert tool.cut_green(p, r0, r1) == pytest.approx(np.array(want),
                                                      rel=1e-4, abs=2e-4)


def test_the_shape_holds_the_volume(tool):
    semi, step = (12.0, 6.0), 1.25
    chi = tool.shape(semi, 0.6, [30, 30, 30], step)
    volume = 4 / 3 * math.pi * semi[0] ** 2 * semi[1]
    assert chi.sum() * step ** 3 == pytest.approx(volume, rel=1e-5)
    # 1 at the centre, 0 in a corner, but for the frequencies cut off
    assert chi[15, 15, 15] == pytest.approx(1, abs=0.1)
    assert chi[0, 0, 0] == pytest.approx(0, abs=0.05)


@pytest.mark.parametrize("m", [1.05, 1.05 + 0.005j])
def test_a_sphere_against_lorenz_mie(tool, m):
    row = tool.sphere_row(20.0, m)
    assert abs(float(row["rel_cext"])) < 2e-3
    assert abs(float(row["rel_csca"])) < 2e-3
    assert abs(float(row["rel_csca_angles"])) < 2e-3
    assert abs(float(row["rel_one_minus_g"])) < 0.02
    assert abs(float(row["rel_back"])) < 0.05


def test_a_spheroid_scatters_what_it_takes(tool):
    # no absorption: the optical theorem against the sum over directions,
    # which see the solution in different ways
    r = tool.one((16.0, 8.0), 1.05, 0.7)
    assert r["cabs"] == 0
    assert r["moments"][0] == pytest.approx(r["cext"], rel=3e-3)
    assert r["moments"][3:].sum() == pytest.approx(r["moments"][0], rel=1e-9)


def test_no_convergence_is_said(tool):
    with pytest.raises(RuntimeError, match="residual"):
        tool.Particle((10.0, 10.0), 1.2).solve(residual=1e-6, most=2)


# -- the stored checks of section 196 -----------------------------------------

def test_the_steps():
    rows = _rows("volume_steps.csv")
    base = rows[0]
    assert base["change"] == "none" and len(rows) == 6
    for r in rows[1:]:
        assert abs(float(r["rel_cext"]) - float(base["rel_cext"])) < 1e-3
        assert float(r["back_tool"]) == pytest.approx(
            float(base["back_tool"]), rel=0.05)


def _within(row):
    assert abs(float(row["rel_cext"])) < 0.01
    assert abs(float(row["rel_csca"])) < 0.01
    assert abs(float(row["rel_one_minus_g"])) < 0.05
    assert abs(float(row["rel_back"])) < 0.10
    assert abs(float(row["band_140_180"]) - 1) < 0.10


def test_the_spheres():
    rows = _rows("volume_spheres.csv")
    soft = {(r["x"], r["m"]) for r in rows if float(
        complex(r["m"].replace("i", "j")).real) <= 1.05}
    assert soft >= {(x, m) for x in ("60", "100", "150", "200")
                    for m in ("1.02+0i", "1.05+0i", "1.05+0.005i")}
    for r in rows:
        if (r["x"], r["m"]) in soft:
            _within(r)


def test_the_random_spheroids():
    rows = _rows("volume_spheroids.csv")
    assert {(r["x_v"], r["a_over_b"]) for r in rows} >= {
        ("60", "2"), ("60", "0.5"), ("60", "3"), ("100", "2")}
    for r in rows:
        _within(r)


def test_the_tilts_against_adda():
    rows = _rows("volume_adda.csv")
    assert [r["tilt"] for r in rows] == ["0", "45", "90"]
    for r in rows:
        assert abs(float(r["cext"]) / float(r["cext_adda"]) - 1) < 0.015


def test_no_rays_for_one_soft_size():
    # section 197: the rays' surface integral at m = 1.05 leaves a limit at
    # every size up to 1000
    rows = [r for r in _rows("volume_rays.csv") if r["m"] == "1.05+0i"]
    spheres = {r["x"]: r for r in rows if r["shape"] == "sphere"}
    want = {"150": 0.63, "200": -0.06, "250": -0.33, "400": 0.68,
            "600": -0.23, "1000": 0.14}
    for x, rel in want.items():
        assert float(spheres[x]["rel_back"]) == pytest.approx(rel, abs=0.006)
    assert 0.54 <= float(spheres["200"]["band_10_20"]) < 0.57
    assert 0.54 < float(spheres["200"]["band_20_40"]) < 0.575
    tilted = [r for r in rows if r["shape"] == "a/b 2" and r["x"] == "100"]
    assert [r["tilt"] for r in tilted] == ["0", "45", "90"]
    assert all(4.2 < 1 + float(r["rel_back"]) < 6.1 for r in tilted)
    assert [round(1 + float(r["rel_back"]), 1) for r in rows
            if r["x"] == "160"] == [1.9, 2.7]
