"""docs/pages/light.html and the runs behind it (tools/light_page.py),
DECISIONS.md sections 208 and 209."""

from __future__ import annotations

import csv
import json
import math
import pathlib
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "light_page.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import light_page
        yield light_page
    finally:
        sys.path.remove(str(TOOLS))


@pytest.fixture(scope="module")
def rows(tool):
    return tool.read()


@pytest.fixture(scope="module")
def page():
    return (ROOT / "docs" / "pages" / "light.html").read_text()


@pytest.fixture(scope="module")
def data(page):
    line = re.search(r"^const DATA = (\{.*\});$", page, re.M)
    return json.loads(line.group(1))


def test_every_choice_was_run(tool, rows, data):
    assert len(rows) == 780 == len(tool.cases())
    assert len({c[4] for c in tool.cases()}) == 780
    assert len(data["runs"]) == 60


def test_a_stored_run_is_what_the_tool_computes(tool, rows):
    case = next(c for c in tool.cases()
                if c[:4] == ("80", "10", "30", 600))
    made, kept = tool.row(case), rows["80", "10", "30", "600"]
    for z in tool.DEPTHS[:3]:
        assert float(made[f"ed_{z:g}"]) == pytest.approx(
            float(kept[f"ed_{z:g}"]), rel=0.02)


def test_the_water_is_the_example_s(tool):
    made = tool.example()
    made["layer"].__globals__["WAVELENGTH"] = 443.0
    want = made["cut"](30.0, 5.0)
    got = tool.layers("30", 443)
    assert [(x.top_m, x.a, x.b) for x in got] == [
        (x.top_m, x.a, x.b) for x in want]


def test_the_absorption_is_that_of_the_layers(tool):
    for peak in ("none", "30"):
        water = tool.layers(peak, 450)
        tops = [x.top_m for x in water]
        for k, z in enumerate(tool.DEPTHS):
            want = sum(x.a * (min(z, below) - x.top_m)
                       for x, below in zip(water, [*tops[1:], math.inf])
                       if x.top_m < z)
            assert tool.absorbed(peak, (450,))[0, k] == pytest.approx(
                want, rel=1e-9)


def test_par_does_not_need_the_wavelengths_between(tool, rows):
    between = tool.read("between.csv")
    both = {**rows, **between}
    every = tuple(sorted(tool.WAVELENGTHS + tool.BETWEEN))
    for case in tool.BETWEEN_CASES:
        few, _ = tool.par(rows, case)
        many, _ = tool.par(both, case, every)
        assert many.min() > 1e-3
        assert np.max(np.abs(few / many - 1)) < 0.007      # the plan: 0.02


def test_the_page_carries_the_runs(tool, rows, data):
    with open(ROOT / "examples" / "data" / "light_page" / "runs.csv",
              newline="") as handle:
        for r in csv.DictReader(handle):
            kept = data["runs"][f"{r['sun']}|{r['wind']}|{r['peak']}"]
            i = data["wl"].index(int(r["nm"]))
            for k, z in enumerate(data["depths"]):
                assert kept["ed"][i][k] == pytest.approx(
                    float(r[f"ed_{z:g}"]), rel=1e-3)
            assert kept["r"][i] == pytest.approx(
                float(r["eu_1"]) / float(r["ed_1"]), rel=1e-3)


def test_the_page_is_small_and_says_what_it_leaves_out(page):
    assert len(page.encode()) < 300_000
    flat = " ".join(page.split())
    for said in ("no sliders", "no dissolved coloured matter",
                 "a choice and not a measurement", "13 wavelengths",
                 "40,000 photons", "not in its flicker"):
        assert said in flat, said


CASES = [({"sun": "30", "wind": "flat", "peak": "none"},
          {"sun": "30", "wind": "flat", "peak": "70"}, "par"),
         ({"sun": "80", "wind": "flat", "peak": "none"},
          {"sun": "80", "wind": "10", "peak": "none"}, "par"),
         ({"sun": "30", "wind": "flat", "peak": "none"},
          {"sun": "80", "wind": "flat", "peak": "none"}, "500"),
         ({"sun": "60", "wind": "5", "peak": "10"},
          {"sun": "overcast", "wind": "5", "peak": "50"}, "650")]


@pytest.fixture(scope="module")
def script(data, tmp_path_factory):
    if shutil.which("node") is None:
        pytest.skip("node is not installed")
    tmp = tmp_path_factory.mktemp("light")
    (tmp / "data.json").write_text(json.dumps(data))
    core = TOOLS / "site_pages" / "light_core.js"
    (tmp / "run.js").write_text(f"""
const L = require({json.dumps(str(core))}).make(require("./data.json"));
const out = {json.dumps(CASES)}.map(([a, b, light]) => ({{
  kd: [L.kd(a, light), L.kd(b, light)], one: [L.depthOf(a, light, 0.01), L.depthOf(b, light, 0.01)],
  last: [L.at(a, light, 100), L.at(b, light, 100)], back: [L.back(a, light), L.back(b, light)],
  said: [L.verdict(L.kd(a, light), L.kd(b, light)), L.beyond(a, b, light, 0.01),
    L.verdict(L.back(a, light), L.back(b, light))] }}));
const v = (x, y) => L.verdict({{ v: 1, se: 0.01 }}, {{ v: x, se: y }});
console.log(JSON.stringify([out, [v(1.01, 0.01), v(1.034, 0.01), v(1.05, 0.01), v(0.2, 0.01), v(3, 0.01)]]));
""")
    done = subprocess.run(["node", str(tmp / "run.js")], capture_output=True,
                          text=True, check=True, cwd=tmp)
    return json.loads(done.stdout)


def test_the_pages_own_script_against_numpy(script, data):
    depths = np.array(data["depths"])
    for (a, b, light), got in zip(CASES, script[0]):
        for n, case in enumerate((a, b)):
            r = data["runs"]["|".join((case["sun"], case["wind"],
                                       case["peak"]))]
            i = None if light == "par" else data["wl"].index(int(light))
            v = r["par"] if i is None else r["ed"][i]
            assert got["kd"][n]["v"] == pytest.approx(
                math.log(v[0] / v[1]) / 9, rel=1e-5)
            se = r["par_se"] if i is None else r["ed_se"][i]
            good = [s is not None and s < 0.1 for s in se]
            end = len(good) if all(good) else good.index(False)
            if min(v[:end]) <= 0.01:
                want = np.interp(-math.log(0.01), -np.log(v[:end]),
                                 depths[:end])
                assert got["one"][n]["v"] == pytest.approx(want, rel=1e-5)
            else:
                assert got["one"][n] is None
            assert (got["last"][n] is None) == (not good[-1])
            back = data["wl"].index(450) if i is None else i
            assert got["back"][n]["v"] == r["r"][back]


def test_the_words_follow_the_errors(script):
    none, perhaps, yes, less, more = script[1]
    assert none == "not that these runs can show"
    assert perhaps == "perhaps (up 3 %); these runs cannot tell"
    assert yes == "yes: up 5 %"
    assert less == "yes: 0.20 times as much"
    assert more == "yes: 3.0 times as much"


def test_the_things_to_try_do_what_they_promise(script):
    hidden, low_wind, low_sun, _ = script[0]
    # a peak at 70 m: seen below, not from above
    assert hidden["said"][1] == "yes: shallower now"
    assert hidden["said"][2] == "not that these runs can show"
    assert low_wind["said"][0].startswith("yes: up")
    assert low_sun["said"][0].startswith("yes: up")
