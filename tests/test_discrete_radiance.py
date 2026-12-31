"""The radiance by direction from discrete_ordinates_light_field: DECISIONS.md
sections 240 and 241. The checks against the tool and the stored Monte Carlo
are tools/ordinates_radiance.py's."""

from __future__ import annotations

import csv
import json
import math
import pathlib
import pickle

import numpy as np
import pytest

import jerlov
from jerlov import _ordinates

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
source_tree = pytest.mark.skipif(not (ROOT / "DECISIONS.md").exists(),
                                 reason="not running from a source tree")
FF = jerlov.mobley2002_fournier_forand(0.0183)
RUN = dict(salinity_psu=35.0, cut_deg=0.1, refractive_index=1.34,
           sun_zenith_deg=30.0, sky_share=0.3, depth_m=10.0,
           bottom_albedo=0.2, depths_m=[0.0, 2.0, 10.0], directions=16,
           wind="flat", surface_facets=None)
WAVES = dict(wind=5.0, surface_facets="all")


def solve(a=0.1, b=0.3, bw=0.003, **change):
    layers = [jerlov.WaterLayer(top, a, b, bw, FF, None, None)
              for top in (0.0, 3.0)]
    return jerlov.discrete_ordinates_light_field(layers, 500.0,
                                                 **{**RUN, **change})


@pytest.fixture(scope="module")
def field():
    return solve()


@pytest.fixture(scope="module")
def rough():
    return solve(**WAVES)


# -- closed forms and laws, without the tools ----------------------------------

def test_the_associated_functions_add_up():
    x, y, phi = 0.3, -0.8, 1.1
    angle = x * y + math.sqrt((1 - x * x) * (1 - y * y)) * math.cos(phi)
    total = sum((2 if m else 1) * math.cos(m * phi)
                * _ordinates.legendre(30, x, m)
                * _ordinates.legendre(30, y, m) for m in range(31))
    assert total == pytest.approx(_ordinates.legendre(30, angle), abs=1e-12)


def test_one_scattering_in_closed_form():
    """Water that hardly scatters, over a black bottom, under a flat surface:
    the light scattered once, up and down."""
    f = solve(a=0.2, b=2e-6, bw=1e-6, sky_share=0.0, bottom_albedo=0.0,
              depths_m=[0.0, 4.0])
    zenith, azimuth = np.array([150.0, 70.0]), np.array([60.0, 120.0])
    got = f.radiance(zenith, azimuth).radiance
    sun = math.sqrt(1 - math.sin(math.radians(30)) ** 2 / 1.34 ** 2)
    light = (1 - float(_ordinates.fresnel(math.cos(math.radians(30)), 1.0,
                                          1.34))) / sun
    water = jerlov.monte_carlo._water_phase(500.0, 35.0)
    own = jerlov.monte_carlo._particle_phase(FF, 0.1, None)

    def beta(zenith, azimuth):
        z, p = math.radians(zenith), math.radians(azimuth)
        angle = math.acos(math.cos(z) * sun + math.sin(z)
                          * math.sqrt(1 - sun ** 2) * math.cos(p))
        return 1e-6 * sum(np.interp(angle, t["angles"], t["per_sr"])
                          for t in (water, own))

    def upward(z, zenith, azimuth, a=0.2):
        mu = -math.cos(math.radians(zenith))
        k = a * (1 / sun + 1 / mu)
        return (light * beta(zenith, azimuth) / mu / k * (
            math.exp(-a * z / sun)
            - math.exp(-a * 10 / sun - a * (10 - z) / mu)))
    assert got[0, 0] == pytest.approx(upward(0.0, 150.0, 60.0), rel=2e-5)
    assert got[1, 0] == pytest.approx(upward(4.0, 150.0, 60.0), rel=2e-5)
    # looking up: from above, and what went up and came down again
    mu = math.cos(math.radians(70.0))
    turned = float(_ordinates.fresnel(mu, 1.34, 1.0)) * upward(0.0, 110.0,
                                                               120.0)
    assert got[0, 1] == pytest.approx(turned, rel=2e-5)
    along = light * beta(70.0, 120.0) / mu * (
        math.exp(-0.8 / sun) - math.exp(-0.8 / mu)) / (0.2 / mu - 0.2 / sun)
    assert got[1, 1] == pytest.approx(
        along + turned * math.exp(-0.8 / mu), rel=2e-5)


@pytest.mark.parametrize("change", [{}, WAVES])
def test_straight_up_and_the_upward_half(change, field, rough):
    f = rough if change else field
    assert f.radiance(180.0, 77.0).radiance == pytest.approx(
        f.lu, rel=3e-5 if change else 1e-9)
    t, w = np.polynomial.legendre.leggauss(10)
    edge = math.sqrt(1 - 1 / 1.34 ** 2)
    x = np.r_[(t + 1) / 2 * edge, edge + (t + 1) / 2 * (1 - edge)]
    w = np.r_[w / 2 * edge, w / 2 * (1 - edge)] * x
    r = f.radiance(180 - np.degrees(np.arccos(x))[:, None],
                   (np.arange(12) + 0.5) * 15).radiance
    assert 2 * math.pi * r.mean(axis=2) @ w == pytest.approx(f.eu, rel=1e-3)


def test_an_overhead_sun_and_an_overcast_have_no_azimuth():
    for change in (dict(sun_zenith_deg=0.0),
                   dict(sun_zenith_deg=None, sky_share=1.0)):
        r = solve(**change).radiance([[130.0], [40.0]], [0.0, 90.0, 200.0])
        assert r.radiance == pytest.approx(np.broadcast_to(
            r.radiance[..., :1], r.radiance.shape), rel=1e-9)
    assert r.from_beam_deg is None
    assert "beam" not in r.left_out[-1]


def test_the_two_sides_are_alike(field):
    r = field.radiance(130.0, [100.0, 260.0]).radiance
    assert r[:, 0] == pytest.approx(r[:, 1], rel=1e-12)


def test_the_share_mixes_the_sun_and_the_sky(field):
    d = ([140.0, 60.0], [135.0, 100.0])
    sun = solve(sky_share=0.0).radiance(*d).radiance
    sky = solve(sun_zenith_deg=None, sky_share=1.0).radiance(*d).radiance
    assert field.radiance(*d).radiance == pytest.approx(
        0.7 * sun + 0.3 * sky, rel=1e-7)


def test_many_directions_are_each_as_alone(field):
    zenith = np.linspace(95.0, 175.0, 15)
    azimuth = np.linspace(0.0, 180.0, 15)
    many = field.radiance(zenith, azimuth).radiance
    for i in (0, 7, 14):
        one = field.radiance(zenith[i], azimuth[i]).radiance
        assert one.shape == (3,)
        assert many[:, i] == pytest.approx(one, rel=1e-7)


def test_waves_that_hardly_are_waves(field):
    from jerlov import ordinates
    water, particles = ordinates._shapes(field.layers, field.inputs, 16)
    surface = _ordinates.Waves(1e-6, "all", 1.34, 16, 160)
    stack = [(h, 0.1, _ordinates.Scattering((0.003, water),
                                            (0.297, particles[0])))
             for h in (3.0, 7.0)]
    d = np.array([140.0, 60.0]), np.array([135.0, 100.0])
    got = _ordinates.Radiance(
        stack, math.cos(math.radians(30.0)), 0.3, 1.34, [0.0, 2.0, 10.0], 0.2,
        16, surface, np.cos(np.radians(d[0])), np.radians(d[1])).value
    assert got == pytest.approx(field.radiance(*d).radiance, rel=2e-4)


def test_against_the_monte_carlo():
    """Light from the sun low over waves, by cells: among them those lit by
    what a second facet lets in, sharp in azimuth."""
    layers = [jerlov.WaterLayer(0.0, 0.5, 0.5, 0.003, FF, None, None)]
    run = {**RUN, **WAVES, "sun_zenith_deg": 75.0, "depths_m": [0.5]}
    f = jerlov.discrete_ordinates_light_field(layers, 500.0, **{
        **run, "sky_share": 0.0})
    del run["sky_share"], run["directions"]
    m = jerlov.monte_carlo_layered_light_field(
        layers, 500.0, slab_m=0.05, zenith_step_deg=30.0,
        azimuth_step_deg=60.0, photons=40_000, batches=10, seed=5, **run)
    t, w = np.polynomial.legendre.leggauss(6)
    z = []
    for i, j in ((0, 1), (0, 2), (1, 2), (2, 1), (2, 2), (3, 1), (4, 0),
                 (5, 1)):
        lo, hi = np.cos(np.radians([30.0 * i, 30.0 * i + 30]))
        x = (lo + hi) / 2 + (hi - lo) / 2 * t
        r = f.radiance(np.degrees(np.arccos(x))[:, None],
                       60 * j + 30 + 30 * t).radiance[0]
        v = m.batch_radiance[:, 0, i, j]
        z.append((w @ r @ w / 4 - v.mean())
                 / (v.std(ddof=1) / math.sqrt(10)))
    assert np.sum(np.abs(z) > 3) <= 1 and np.max(np.abs(z)) < 5


# -- the result ------------------------------------------------------------------

def test_the_result_is_a_value(field):
    r = field.radiance([[140.0], [60.0]], [135.0, 90.0, 180.0])
    assert r.radiance.shape == r.radiance_error.shape == (3, 2, 3)
    assert r.zenith_deg.shape == r.from_beam_deg.shape == (2, 3)
    assert r == field.radiance([[140.0], [60.0]], [135.0, 90.0, 180.0])
    assert r != field.radiance([[140.0], [61.0]], [135.0, 90.0, 180.0])
    assert pickle.loads(pickle.dumps(r)) == r
    with pytest.raises(ValueError, match="read-only"):
        r.radiance[0, 0, 0] = 1.0
    d = json.loads(json.dumps(r.as_dict(), allow_nan=False))
    assert d["radiance"] == r.radiance.tolist()
    assert "own beam" in d["left_out"][-1]
    # the error is the change from half the directions
    finer = solve(directions=32).radiance(140.0, 135.0)
    assert finer.radiance_error == pytest.approx(np.abs(
        finer.radiance - r.radiance[:, 0, 0]), abs=1e-9)


def test_the_angle_from_the_beam(field):
    down = math.degrees(math.asin(0.5 / 1.34))
    r = field.radiance([down + 20, 180.0], [0.0, 0.0])
    assert r.from_beam_deg == pytest.approx([20.0, 180 - down])


# -- its derivatives -------------------------------------------------------------

@pytest.mark.parametrize("wind", [{}, WAVES])
@pytest.mark.parametrize("quantity", [("radiance", 1, 140.0, 135.0),
                                      ("radiance_over_ed", 0, 60.0, 100.0)])
def test_the_sensitivities_against_differences(quantity, wind, field, rough):
    f = rough if wind else field
    s = f.sensitivity(quantity)

    def value(g):
        v = g.radiance(*quantity[2:]).radiance[quantity[1]]
        return float(v / g.ed[quantity[1]] if quantity[0].endswith("ed")
                     else v)
    assert s.value == pytest.approx(value(f), rel=1e-7)
    for got, change, h in (
            (s.by_a.sum(), "a", 1e-3), (s.by_particle_b.sum(), "b", 1e-3),
            (s.by_bottom_albedo, "bottom_albedo", 1e-2),
            (s.by_sky_share, "sky_share", 1e-2)):
        at = {**RUN, "a": 0.1, "b": 0.3}[change]
        up, down = (value(solve(**{**wind, change: at + k * h}))
                    for k in (1, -1))
        assert got == pytest.approx((up - down) / (2 * h), rel=2e-3)


def test_the_uncertainty_takes_them(field):
    towards = ("radiance_over_ed", 0, 140.0, 135.0)
    u = field.uncertainty([towards, "rrs"], deviations={
        ("a", 0): 0.1, ("a", 1): 0.1}, correlation=np.ones((2, 2)),
        logarithms=True)
    s = field.sensitivity(towards)
    assert u.deviation[0] == pytest.approx(
        abs(s.by_a.sum()) * 0.1 * 0.1 / s.value)
    assert u.correlation[0, 1] == pytest.approx(1.0)


# -- refusals --------------------------------------------------------------------

@pytest.mark.parametrize("zenith, azimuth, error, match", [
    (None, 0.0, jerlov.MissingQuantityError, "zenith_deg"),
    (140.0, None, jerlov.MissingQuantityError, "azimuth_deg"),
    ("140", 0.0, ValueError, "zenith_deg"), (True, 0.0, ValueError, "bool"),
    (140.0, [math.nan], ValueError, "azimuth_deg must be finite"),
    ([], [], ValueError, "at least one"),
    (181.0, 0.0, ValueError, "0 to 180"), (-1.0, 0.0, ValueError, "0 to 180"),
    (140.0, 361.0, ValueError, "0 to 360"),
    ([140.0, 150.0], [0.0, 1.0, 2.0], ValueError, "broadcast"),
    (90.0, 0.0, ValueError, "horizontal"),
    ([140.0, 89.95], 0.0, ValueError, "horizontal")])
def test_the_directions_are_refused(field, zenith, azimuth, error, match):
    with pytest.raises(error, match=match):
        field.radiance(zenith, azimuth)


def test_near_the_beam_is_refused(field, rough):
    beam = math.degrees(math.asin(0.5 / 1.34))
    limit = 180 / 16
    with pytest.raises(ValueError, match="from the sun's beam .* 16 direc"):
        field.radiance([140.0, beam + limit - 0.01], 0.0)
    field.radiance(beam + limit + 0.01, 0.0)
    # waves spread the beam, more directions go closer
    with pytest.raises(ValueError, match="and these waves"):
        rough.radiance(beam + limit + 0.01, 0.0)
    solve(directions=32).radiance(beam + 180 / 32 + 0.01, 0.0)
    with pytest.raises(ValueError, match="from the sun's beam"):
        field.sensitivity(("radiance", 0, beam, 0.0))
    solve(sun_zenith_deg=None, sky_share=1.0).radiance(beam, 0.0)


def test_the_quantities_are_refused(field):
    for quantity in (("radiance", 0), ("radiance", 0, 140.0),
                     ("ed", 0, 140.0, 0.0), ("radiance", 0, [140.0], [0.0])):
        with pytest.raises(ValueError):
            field.sensitivity(quantity)
    with pytest.raises(ValueError, match="no index 3"):
        field.sensitivity(("radiance", 3, 140.0, 0.0))


# -- the stored checks and what DECISIONS.md says of them --------------------------

def _rows(name):
    with open(DATA / f"radiance_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 241. ")[1].split("\n## ")[0].split())


@source_tree
def test_against_the_tool(section):
    rows = _rows("tools")
    flat = [r for r in rows if r["wind_m_s"] == "flat"]
    waves = [r for r in rows if r["wind_m_s"] != "flat"]
    assert len(flat) == len(waves) == 20
    worst = max(_column(flat, "up").max(), _column(flat, "down").max())
    assert worst < 1e-6 and f"flat cases within {worst:.1e}" in section
    up = _column(waves, "up").max()
    assert up < 2e-3 and f"going up is within {up:.1e}" in section
    far = [r for r in waves if float(r["down"]) > 2e-3]
    assert f"in {len(far)} the light going down" in section
    assert f"up to {100 * _column(far, 'down').max():.0f} percent" in section
    low = sum(float(r["sun_deg"]) > 20 for r in far)
    assert f"{low} of them with the sun beyond 20 degrees" in section
    mended = int(np.sum(_column(far, "down_finer") < 2e-3))
    assert f"within 2e-3 in {mended} of the {len(far)}" in section


@source_tree
def test_the_drawn_cases(section):
    rows = _rows("drawn")
    assert len({r["case"] for r in rows}) == 160
    assert all(r["failed"] == "" and r["positive"] == "1" for r in rows)
    off = {}
    for r in rows:
        where = "sky" if r["sun_deg"] == "sky" else r["where"]
        off.setdefault(where, []).extend(map(float, r["off"].split()))
    every = np.concatenate(list(off.values()))
    covered = sum(int(r["covered"]) for r in rows)
    # the file has two figures
    near = int(np.sum(every < 0.01))
    assert f"Of the {every.size} values {near} are within 1" in section
    assert every.size - near == 3 and every.max() < 0.0105
    assert near > 0.95 * every.size < covered
    assert f"stated error covers {covered}" in section
    one, half, three = (f"{100 * np.percentile(off[k], 95):.2f}"
                        for k in ("1", "1.5", "3"))
    assert (f"within {one} percent, at 1.5 times it {half}, at three times "
            f"{three}") in section


@source_tree
def test_within_itself(section):
    worst = {}
    for r in _rows("within"):
        key = r["check"], r["case"].startswith("wind")
        worst[key] = max(worst.get(key, 0.0), abs(float(r["off"])))
    flat = {k: v for (k, wind), v in worst.items() if not wind}
    waves = {k: v for (k, wind), v in worst.items() if wind}
    assert flat["straight up"] < 1e-9 and flat["sun overhead"] < 1e-9
    assert flat["over the upward half"] < 1e-3 and flat["isotropic"] < 1e-5
    for text in (f"within {flat['straight up']:.1e} of `lu`",
                 f"within {flat['over the upward half']:.1e} of `eu`",
                 f"within {flat['isotropic']:.1e} of Chandra",
                 f"within {waves['straight up']:.1e}, where",
                 f"overhead sun by {waves['sun overhead']:.1e}"):
        assert text in section
    assert waves["over the upward half"] < 1e-3


@source_tree
def test_the_stored_monte_carlo(section):
    rows = _rows("cells")
    found = []
    for runs in ("flat", "waves"):
        some = [r for r in rows if r["runs"] == runs]
        near = int(np.sum(np.abs(_column(some, "z")) <= 3))
        assert near >= 0.95 * len(some)
        found += [near, len(some), _column(some, "from_beam_deg").min()]
    assert f"{found[0]} of the {found[1]} cells" in section
    assert f"{found[3]} of the {found[4]} under waves" in section
    assert f"are {found[2]:.1f} and {found[5]:.1f} degrees" in section


@source_tree
def test_the_low_sun(section):
    rows = _rows("low_sun")
    z, tool = (np.abs(_column(rows, k)) for k in ("z", "z_tool"))
    assert f"{np.sum(z <= 3)} of the {len(rows)} downward cells" in section
    assert f"the tool in {np.sum(tool <= 3)}" in section
    off = np.abs(_column(rows, "tool") / _column(rows, "monte_carlo") - 1)
    assert f"off by up to {100 * off.max():.0f} percent" in section


@source_tree
def test_the_derivatives_the_times_and_the_oldest_numpy(section):
    rows = _rows("sensitivity")
    off = np.abs(_column(rows, "package") / _column(rows, "difference") - 1)
    assert off.max() < 1e-5
    worst = np.abs(_column(rows, "off")).max()
    assert f"{len(rows)} against differences within {worst:.1e}" in section
    took = {(r["wind_m_s"], r["directions"], r["zenith_deg"]):
            (float(r["first_s"]), float(r["after_s"])) for r in _rows(
                "timing")}
    assert max(took["flat", "32", z][1] for z in ("140.0", "60.0")) < 1
    up, down = (took["5.0", "32", z] for z in ("140.0", "60.0"))
    assert f"with waves {up[0]:.1f} s for light going up and {down[0]:.1f}" \
        in section
    assert f"{up[1]:.1f} and {down[1]:.1f} after" in section
    made: dict = {}
    for r in _rows("numpy"):
        made.setdefault(r["numpy"], []).append(
            np.array(r["radiance"].split(), dtype=float))
    one, two = made.values()
    far = max(np.max(np.abs(a / b - 1)) for a, b in zip(one, two))
    assert far < 1e-8 and f"within {far:.1e}" in section
