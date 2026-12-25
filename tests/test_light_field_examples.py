"""The three examples of light fields (DECISIONS.md sections 204 and 205):
what they say, checked against their own results, and the figures the
documents quote."""

from __future__ import annotations

import contextlib
import io
import math
import pathlib
import runpy

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples"
pytestmark = pytest.mark.skipif(
    not (EXAMPLES / "raman_red_light.py").exists(),
    reason="not running from a source tree")


def _run(name):
    module = runpy.run_path(str(EXAMPLES / f"{name}.py"), run_name=name)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        result = module["main"]()
    return module, result, out.getvalue()


def _readme(name):
    text = " ".join((EXAMPLES / "README.md").read_text().split())
    return text.split(f"**`{name}.py`** — ")[1].split(" **`")[0]


@pytest.fixture(scope="module")
def raman():
    return _run("raman_red_light")


@pytest.fixture(scope="module")
def profile():
    return _run("chlorophyll_profile")


@pytest.fixture(scope="module")
def particles():
    return _run("particles_to_light_field")


# -- raman_red_light.py -------------------------------------------------------

def test_raman_light_overtakes_the_suns_and_the_readme_says_where(raman):
    _, r, _ = raman
    readme = _readme("raman_red_light")
    depth = {wl: f["overtakes"] for wl, f in r["fields"].items()}
    assert (f"at {depth[600.0]:.0f} m at 600 nm and at {depth[650.0]:.0f} m "
            "at 650 nm") in readme
    for f in r["fields"].values():
        assert (np.diff(f["share"]) > 0).all()
        assert f["share"][0] < 0.001 and f["share"][-1] > 0.99
    for wl in depth:
        found = [d[wl] for d in r["coefficient"].values()]
        assert max(abs(x - depth[wl]) for x in found) < 0.5


def test_deep_red_fades_as_the_light_that_makes_it(raman):
    _, r, _ = raman
    f = r["fading"][650.0]
    a = r["fields"][650.0]["a"]
    for x in r["fading"].values():
        assert abs(x["raman"] / x["exciting"] - 1) < 0.1
        assert x["shallow"] > 4 * x["deep"]
    assert f["deep"] < a / 5
    assert (f"{f['raman']:.3f} per metre at 650 nm where water absorbs "
            f"{a:.3f}") in _readme("raman_red_light")


def test_the_suns_part_is_continued_only_where_it_ran_out(raman):
    module, r, out = raman
    assert out.count("*") > 1
    for f in r["fields"].values():
        batches = np.asarray(f["field"].sun.batch_ed, dtype=float)
        with np.errstate(invalid="ignore"):     # none of 50 000 got there
            rel = batches.std(axis=0, ddof=1) / math.sqrt(len(batches)) \
                / batches.mean(axis=0)
        for z, e in zip(module["DEPTHS"], rel):
            assert (e < module["TRUSTED"]) == (z < f["continued"])


def test_the_raman_share_of_what_comes_up(raman):
    _, r, _ = raman
    shares = [f"{x['ratio']:.0%}" for x in r["surface"].values()]
    assert len(set(shares)) == 1
    assert shares[0].replace("%", " percent") in _readme("raman_red_light")
    assert all(x["ratio"] > 20 * x["se"] for x in r["surface"].values())


# -- chlorophyll_profile.py ---------------------------------------------------

def test_thick_layers_make_the_sea_too_dark(profile):
    _, r, _ = profile
    a = [x["a_depth"] for x in r["layers"].values()]
    assert a[0] > a[1] > a[2]
    (dark, dark_se), (mid, mid_se), (thin, thin_se) = (
        x["ed40"] for x in r["layers"].values())
    assert (thin - dark) > 3 * math.hypot(thin_se, dark_se)
    assert abs(thin / mid - 1) < 0.03


def test_the_weighted_mean_tells_what_the_sea_looks_like(profile):
    _, r, _ = profile
    for s in r["seen"].values():
        assert s["low"] < s["looks"] < s["high"]
        assert abs(s["weighted"] / s["looks"] - 1) < 0.25
    looks = [s["looks"] for s in r["seen"].values()]
    assert looks == sorted(looks, reverse=True)
    assert (np.diff(r["seas"]["r"]) < 0).all()


def test_the_uniform_sea_is_wrong_both_ways(profile):
    _, r, _ = profile
    ratios = {z: d["ratio"] for z, d in r["deep"].items()}
    assert ratios[10.0] < 0.1 and ratios[70.0] > 3
    readme = _readme("chlorophyll_profile")
    s = r["seen"][50.0]
    assert f"like a uniform one of {s['looks']:.2f} mg/m3" in readme
    assert f"exp(-2 Kd z), is {s['weighted']:.2f} too" in readme
    assert f"is {ratios[50.0]:.1f} times too bright at 100 m" in readme
    assert f"the other way, {ratios[10.0]:.2f} times" in readme


# -- particles_to_light_field.py ----------------------------------------------

def test_the_volume_per_particle_by_formula_and_by_summing(particles):
    module, _, _ = particles
    for slope in module["SLOPES"]:
        edges = np.geomspace(module["R_MIN"], module["R_MAX"], 20_001)
        r = np.sqrt(edges[1:] * edges[:-1])
        n = r ** -slope * np.diff(edges)
        summed = (n * 4 / 3 * math.pi * r ** 3).sum() / n.sum()
        assert abs(module["mean_volume"](slope) / summed - 1) < 1e-3


def test_the_energy_balance_of_each_light_field(particles):
    _, r, _ = particles
    for f in r["light"].values():
        assert abs(f["balance"] - 1) < 0.02


def test_what_the_particles_do(particles):
    _, r, _ = particles
    readme = _readme("particles_to_light_field")
    hard, watery = (r["water"][k, 4.0] for k in ("mineral-like",
                                                 "organic-like"))
    assert (f"slope of 4 scatters {hard['b']:.2f} per metre, of watery ones "
            f"(1.05) {watery['b']:.2f}") in readme
    ratio = (r["light"]["mineral-like", 4.0]["r"]
             / r["light"]["organic-like", 4.0]["r"])
    assert 9 < ratio < 11
    small = r["sizes"]["organic-like", 0.5]
    assert (f"give {small['bb']:.0%} of the watery ones' backscattering and "
            f"{small['b']:.0%} of their scattering").replace(
                "%", " percent") in readme
    for kind in ("organic-like", "mineral-like"):
        steep, flat = r["water"][kind, 4.0], r["water"][kind, 3.5]
        assert steep["ratio"] > flat["ratio"]
        for cut in (0.5, 1.0, 5.0):
            s = r["sizes"][kind, cut]
            assert s["bb"] > s["b"]
    assert hard["b"] > 1.5 * r["water"]["mineral-like", 3.5]["b"]


def test_flat_particles_against_spheres(particles):
    _, r, _ = particles
    flat, round_ = r["shapes"]["flat"], r["shapes"]["spheres"]
    change = flat["r"] / round_["r"] - 1
    for key, se in (("r", "r_se"), ("kd", "kd_se")):
        assert round_[key] - flat[key] > 3 * math.hypot(flat[se], round_[se])
    assert (f"the same volumes (`spheroid_junge`): {-change:.0%} less "
            "Eu/Ed").replace("%", " percent") in _readme(
                "particles_to_light_field")
