"""examples/slanted_sensor.py (DECISIONS.md sections 242 to 245): what it
says, checked against its own results, and the figures quoted elsewhere."""

from __future__ import annotations

import contextlib
import io
import pathlib
import runpy

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples"
pytestmark = pytest.mark.skipif(
    not (EXAMPLES / "slanted_sensor.py").exists(),
    reason="not running from a source tree")


@pytest.fixture(scope="module")
def run():
    module = runpy.run_path(str(EXAMPLES / "slanted_sensor.py"),
                            run_name="slanted_sensor")
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        result = module["main"]()
    return module, result, " ".join(out.getvalue().split())


def test_straight_down_is_one_and_more_directions_change_nothing(run):
    m, r, _ = run
    f = m["solve"]()
    assert m["over_nadir"](f, 0.0, 135.0) == pytest.approx(1, abs=1e-9)
    more = m["over_nadir"](m["solve"](directions=64), 40.0,
                           np.array([90.0, 135.0]))
    assert more == pytest.approx(r["sun"][30.0], rel=1e-3)


def test_the_light_let_through(run):
    m, _, _ = run
    # Fresnel straight down, and the package's own at 40 degrees
    assert m["let_through"](0.0) == pytest.approx(
        1 - (0.34 / 2.34) ** 2, abs=1e-6)
    from jerlov import _ordinates
    assert m["let_through"](40.0) == pytest.approx(1 - float(
        _ordinates.fresnel(np.cos(np.radians(40.0)), 1.0, 1.34)))


def test_the_tilt_and_the_sun(run):
    _, r, _ = run
    tilt = r["tilt"] - 1
    assert np.abs(tilt[:2]).max() < 0.04            # "within 4 percent"
    assert np.all(tilt[3] > 0) and np.argmax(tilt[3]) == 4
    by_sun = np.array([r["sun"][s] for s in (0., 15., 30., 45., 60., 75.)])
    assert np.all(np.diff(by_sun[:5], axis=0) > 0)
    assert by_sun[0, 0] == pytest.approx(by_sun[0, 1], abs=1e-9)


def test_the_water_hardly_matters_and_the_function_does(run):
    m, r, _ = run
    assert r["spread"][0, 1] < 0.01 < r["spread"][0, 0] < 0.05
    for heading, slopes in r["slopes"].items():
        assert max(map(abs, slopes)) < 0.05
    # the derivative against the water solved again
    f = m["solve"]()
    w = f.layers[0]
    import dataclasses

    import jerlov
    more = jerlov.discrete_ordinates_light_field(
        [dataclasses.replace(w, a=1.01 * w.a)], 500.0, **{
            k: v for k, v in f.inputs.items()
            if k not in ("wavelength_nm", "layers")}, depths_m=[0.0])
    change = np.log(m["over_nadir"](more, 40.0, 90.0)
                    / m["over_nadir"](f, 40.0, 90.0)) / np.log(1.01)
    assert change == pytest.approx(r["slopes"][90.0][0], abs=1e-3)
    rest = r["rest"]
    petzold = np.array([rest[f"Petzold {s}"][0, 0] for s in m["STATIONS"]])
    others = [v[0, 0] for k, v in rest.items() if "Petzold" not in k]
    assert np.ptp(petzold) > 3 * np.ptp(others)
    wind = np.abs(rest["wind 5 m/s"] - rest["as before"]).max()
    assert wind < 0.0025


def test_light_scattered_once(run):
    m, r, _ = run
    nadir, side, back = r["angles"]
    assert (round(nadir), round(side), round(back)) == (158, 144, 160)
    # the sign and the order of the full result
    for station in m["STATIONS"]:
        once = r["single"][f"Petzold {station}"]
        full = r["rest"][f"Petzold {station}"][0]
        assert once[1] == pytest.approx(full[1], abs=0.045)
        assert once[0] < full[0] < full[1]


def test_the_heading_of_equal_angles(run):
    m, r, _ = run
    for sun, (heading, _) in r["heading"].items():
        assert m["turned"](sun, 40.0, heading)[0] == pytest.approx(
            m["turned"](sun, 0.0, 0.0)[0], abs=1e-9)
    here, side, back = r["spreads"]
    assert here < 0.006 < 0.1 < min(side, back)
    assert m["equal_heading"](r["lowest"] - 0.1, 40.0) is None
    assert m["equal_heading"](r["lowest"] + 0.1, 40.0) > 170
    assert m["equal_heading"](0.0, 40.0) is None
    assert r["sky"][0] < 0.02 < 0.1 < r["sky"][1]


def test_the_heading_for_the_sky(run):
    m, r, text = run
    # Harmel's (2023) own two examples, which he rounds: 90 and 150 degrees
    assert m["sky_heading"](20.0, 40.0) == pytest.approx(90, abs=6)
    assert m["sky_heading"](80.0, 40.0) == pytest.approx(150, abs=6)
    assert m["sky_heading"](5.0, 40.0) is None
    suns = sorted(r["heading"])
    sky = [m["sky_heading"](s, 40.0) for s in suns]
    own = [r["heading"][s][0] for s in suns]
    assert np.all(np.diff(sky) > 0) and np.all(np.diff(own) < 0)
    both = m["equal_heading"](r["meet"], 40.0)
    assert both == pytest.approx(m["sky_heading"](r["meet"], 40.0), abs=1e-4)
    section = " ".join((ROOT / "DECISIONS.md").read_text(
        encoding="utf-8").split("## 244. ")[1].split("\n## ")[0].split())
    for words in (
            f"They meet with the sun at {r['meet']:.0f} degrees, at a heading "
            f"of {both:.0f}.",
            f"{sky[0]:.0f} degrees for the sun at 30 and {sky[-1]:.0f} at 75",
            f"shrinks, {own[0]:.0f} and {own[-1]:.0f}."):
        assert words in section, words
    assert f"with the sun at {r['meet']:.0f}, at a heading" in text


def test_turbid_water(run):
    _, r, text = run
    section = " ".join((ROOT / "DECISIONS.md").read_text(
        encoding="utf-8").split("## 245. ")[1].split("\n## ")[0].split())
    ratios, spread = zip(*r["thick"].values())
    spread = 100 * np.array(spread)
    assert spread[:, 0].max() < 1.5
    # this heading the best of the three in each, and the rest fall
    assert np.all(spread[:, 0] < spread[:, 1:].min(axis=1))
    assert np.all(np.diff(spread[:, 1:], axis=0) < 0)
    for ratio, (here, side, back) in zip(ratios, spread):
        assert (f"| {ratio:.1f} | {here:.1f} | {side:.1f} | {back:.1f} |"
                in section)


def test_lee_et_al(run):
    _, r, _ = run
    assert len(r["lee"]) == 6 and r["off"] < 0.05


def test_the_figures_quoted(run):
    _, r, _ = run
    readme = " ".join((EXAMPLES / "README.md").read_text(
        encoding="utf-8").split())
    readme = readme.split("**`slanted_sensor.py`** — ")[1].split(" **`")[0]
    section = " ".join((ROOT / "DECISIONS.md").read_text(
        encoding="utf-8").split("## 243. ")[1].split("\n## ")[0].split())
    one = [f"{100 * (v - 1):.1f}" for v in r["sun"][30.0]]
    low = [f"{100 * (v - 1):.1f}" for v in r["sun"][60.0]]
    petzold = [100 * (v[0, 0] - 1) for k, v in r["rest"].items()
               if "Petzold" in k]
    ends = f"from {min(petzold):+.1f} to {max(petzold):+.1f} percent"
    here, side, back = (100 * v for v in r["spreads"])
    headings = [f"{h:.0f}" for h, _ in r["heading"].values()]
    for text, words in (
            (readme, (f"{one[0]} percent brighter at 90 degrees from the sun "
                      f"and {one[1]} at 135", ends,
                      f"{headings[0]} degrees here",
                      f"agree within {here:.1f} percent",
                      f"views agree within {100 * r['off']:.1f} percent")),
            (section, (
                f"within {100 * r['off']:.1f} percent, where 5",
                f"is {one[0]} percent brighter", f"sun and {one[1]} at 135; "
                f"with the sun at 60, {low[0]} and {low[1]}.", ends,
                f"at 135 changes by {100 * r['spread'][0, 1]:.1f} percent and "
                f"the one at 90 by {100 * r['spread'][0, 0]:.1f}.",
                "It is {} degrees for the sun at 30, {} at 45, {} at 60 and "
                "{} at 75".format(*headings),
                f"less than {r['lowest']:.0f} from the vertical",
                f"differ by {here:.1f} percent at most, where they differ by "
                f"up to {side:.0f} at 90 and {back:.0f} at 135",
                f"it is {100 * r['sky'][0]:.1f} and {100 * r['sky'][1]:.1f} "
                "at 90"))):
        for w in words:
            assert w in text, w
