"""The volume integral equation for large soft spheroids,
tools/volume_wave.py, DECISIONS.md sections 196, 197, 200, 201 and
220."""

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


# -- harder particles (sections 200 and 201) ----------------------------------

def test_undoing_the_scattering_leaves_little(tool):
    # (I - scattered) after undone is nearly the identity, for a field that
    # travels as light in the medium inside does
    p = tool.Particle((12.0, 12.0), 1.2 + 0.005j)
    u = np.zeros((3, len(p.inside)), np.complex64)
    u[0] = p.incident
    v = p.undone(u)
    left = v - p.scattered(v) - u
    plain = p.scattered(u)
    p.pool.shutdown()
    assert np.linalg.norm(left) < 0.5 * np.linalg.norm(plain)


def test_the_two_solvers_agree_and_one_needs_fewer_products(tool):
    ahead = tool.one((15.0, 15.0), 1.2 + 0.005j, pols=(0,))
    plain = tool.one((15.0, 15.0), 1.2 + 0.005j, pols=(0,), plain=True)
    assert ahead["cext"] == pytest.approx(plain["cext"], rel=5e-4)
    back = [r["moments"][2] / r["moments"][0] for r in (ahead, plain)]
    assert back[0] == pytest.approx(back[1], rel=0.01)
    assert ahead["products"] <= plain["products"]


def test_the_steps_of_a_hard_sphere():
    rows = _rows("hard_steps.csv")
    base = rows[0]
    assert base["change"] == "none" and len(rows) == 6
    assert {r["m"] for r in rows} == {"1.2+0.005i"}
    for r in rows[1:]:
        assert abs(float(r["rel_cext"]) - float(base["rel_cext"])) < 1e-3
        assert float(r["back_tool"]) == pytest.approx(
            float(base["back_tool"]), rel=0.05)


def _by_case(name, *keys):
    return {tuple(r[k] for k in keys): r for r in _rows(name)}


def test_the_new_solver_against_the_old_at_60():
    new = _by_case("hard_spheres.csv", "x", "m")
    old = _by_case("volume_spheres.csv", "x", "m")
    for m, limit in (("1.05+0i", 0.01), ("1.2+0.005i", 0.0105)):
        n, o = new["60", m], old["60", m]
        assert abs(float(n["rel_cext"]) - float(o["rel_cext"])) < 5e-4
        # 1.04 percent at the harder index, where the plan had set 1
        assert abs(float(n["back_tool"]) / float(o["back_tool"]) - 1) < limit
    hard = "60", "1.2+0.005i"
    assert int(old[hard]["products"]) == 356
    assert int(new[hard]["products"]) == 44


#: Hard spheres outside a limit, and which (section 201).
MISSED = {("150", "1.1+0i"), ("200", "1.15+0i")}


def test_the_hard_spheres():
    rows = _by_case("hard_spheres.csv", "x", "m")
    indices = ("1.1+0i", "1.15+0i", "1.2+0i", "1.2+0.005i")
    assert set(rows) >= {(x, m) for x in ("60", "100", "150", "200")
                         for m in indices} - {("200", "1.2+0i")}
    for (x, m), r in rows.items():
        if m not in indices or (x, m) in MISSED:
            continue
        _within(r)
    r = rows["150", "1.1+0i"]
    assert abs(float(r["rel_cext"])) < 0.01
    assert 0.05 < float(r["rel_one_minus_g"]) < 0.055
    assert 0.10 < float(r["rel_back"]) < 0.11
    assert 1.16 < float(r["band_140_180"]) < 1.18
    assert ("200", "1.2+0i") not in rows         # did not converge in 600
    r = rows["200", "1.15+0i"]
    assert abs(float(r["rel_cext"])) < 0.01
    assert -0.07 < float(r["rel_one_minus_g"]) < -0.065
    assert -0.11 < float(r["rel_back"]) < -0.10
    assert 0.75 < float(r["band_140_180"]) < 0.77


def test_a_mineral_index_is_beyond_it():
    rows = _by_case("hard_spheres.csv", "x", "m")
    for x in ("40", "60"):
        r = rows[x, "1.53+0.008i"]
        assert abs(float(r["rel_cext"])) < 0.01
        assert -0.12 < float(r["rel_back"]) < -0.10


def test_the_hard_random_spheroids():
    rows = _rows("hard_spheroids.csv")
    assert {(r["x_v"], r["a_over_b"]) for r in rows} >= {
        (x, eps) for x in ("30", "60") for eps in ("0.5", "2", "3")}
    for r in rows:
        assert r["m"] == "1.2+0.005i"
        _within(r)
        assert abs(float(r["rel_cext"])) < 0.0022
        assert abs(float(r["rel_back"])) < 0.004


def test_the_spheres_outside_a_limit_sit_on_resonances(tool):
    look = {r["change"]: r for r in _rows("hard_look.csv")}
    # neither a smaller residual nor a finer step brings it within
    assert 0.07 < float(look["residual=1e-05"]["rel_back"]) < 0.08
    assert 0.10 < float(look["step=0.9375"]["rel_back"]) < 0.11
    rows = _by_case("hard_near.csv", "x", "added")
    near = {d: r for (x, d), r in rows.items() if x == "150"}
    back = [float(r["rel_back"]) for r in near.values()]
    assert min(back) < -0.10 and max(back) > 0.38
    # the exact result of a sphere 0.017 percent larger is the tool's
    larger, got = near["0.0250"], look["residual=1e-05"]
    for key, limit in (("rel_cext", 2e-4), ("rel_one_minus_g", 0.003),
                       ("rel_back", 0.002), ("band_140_180", 0.002)):
        assert float(larger[key]) == pytest.approx(float(got[key]),
                                                   abs=limit)
    # at 200 a peak a few thousandths wide, and the tool's result is that
    # of a sphere 0.04 percent larger, beside it
    near = {float(d): r for (x, d), r in rows.items() if x == "200"}
    assert float(near[-0.005]["rel_back"]) > 0.17
    assert float(near[-0.0125]["rel_back"]) < -0.019
    assert float(near[0.0025]["rel_back"]) < -0.03
    got = _by_case("hard_spheres.csv", "x", "m")["200", "1.15+0i"]
    for key, limit in (("rel_cext", 0.002), ("rel_one_minus_g", 0.004),
                       ("rel_back", 0.002), ("band_140_180", 0.012)):
        assert float(near[0.075][key]) == pytest.approx(float(got[key]),
                                                        abs=limit)
    again = tool.near_rows(20.0, 1.1, 0.0, 1)[0]
    assert float(again["rel_cext"]) == 0 and again["band_0_10"] == "1.0000"


def test_the_time_of_a_random_soft_spheroid():
    rows = _by_case("hard_soft.csv", "x_v", "a_over_b")
    old = _by_case("volume_spheroids.csv", "x_v", "a_over_b")
    for r in rows.values():
        _within(r)
    seconds = [int(rows[x, "2"]["seconds"]) for x in ("60", "100")]
    assert seconds == [568, 2579]
    assert [int(old[x, "2"]["seconds"]) for x in ("60", "100")] == [856, 5715]


# -- a mineral's index, sections 218 and 220 ------------------------------------

def _section_220():
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split("## 220. ")[1].split("\n## ")[0].split())


def _meets(row):
    try:
        _within(row)
    except AssertionError:
        return False
    return True


def test_the_step_for_a_mineral():
    s = _section_220()
    rows = _by_case("mineral_spheres.csv", "step", "x")
    for x in ("20", "40", "60"):
        for step in ("1.25", "0.9375"):
            r = rows[step, x]
            assert (f"| {x} | {step} | {100 * float(r['rel_back']):+.1f} % | "
                    f"{100 * float(r['rel_one_minus_g']):+.1f} % | "
                    f"{float(r['band_140_180']):.2f} |") in s
        for step in ("0.9375", "0.75", "0.625"):
            _within(rows[step, x])
    assert [_meets(rows["1.25", x]) for x in ("20", "40", "60")] == [
        True, False, False]
    old, new = rows["1.25", "60"], rows["0.9375", "60"]
    assert f"from {old['products']} to {new['products']} at x = 60" in s
    assert f"from {old['seconds']} to {new['seconds']} s" in s


def _worst(rows, key):
    return 100 * max(abs(float(r[key])) for r in rows)


def test_the_mineral_at_other_sizes():
    s = _section_220()
    rows = _by_case("mineral_spheres.csv", "step", "x")
    fresh = [rows["0.9375", x] for x in ("30", "50", "80", "100")]
    for r in fresh:
        _within(r)
    assert f"within {_worst(fresh, 'rel_cext') + 0.005:.2f} percent" in s
    assert _worst(fresh, "rel_one_minus_g") < 0.91
    assert _worst(fresh, "rel_back") < 0.68
    bands = [float(r["band_140_180"]) for r in fresh]
    assert 1.02 < min(bands) and max(bands) < 1.0745
    last = rows["0.9375", "100"]
    assert f"{last['products']} products and {last['seconds']} s" in s


def test_the_mineral_in_random_orientation():
    s = _section_220()
    rows = _rows("mineral_spheroids.csv")
    assert {(r["x_v"], r["a_over_b"]) for r in rows} == {
        (x, eps) for x in ("20", "30") for eps in ("0.5", "2", "3")}
    for r in rows:
        assert (r["m"], r["tilts"], r["step"]) == ("1.53+0.008i", "24",
                                                  "0.9375")
        _within(r)
    assert _worst(rows, "rel_cext") < 0.55
    assert _worst(rows, "rel_one_minus_g") < 1.3
    assert _worst(rows, "rel_back") < 2.0
    bands = [float(r["band_140_180"]) for r in rows]
    assert 1.03 < min(bands) and max(bands) < 1.0745
    seconds = [int(r["seconds"]) for r in rows]
    assert f"in {min(seconds)} to {max(seconds)} s each" in s
