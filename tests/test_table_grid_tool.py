"""The grid of a table of large soft spheroids, tools/table_grid.py,
DECISIONS.md sections 210 to 215."""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "large"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(
    not (TOOLS / "table_grid.py").exists(),
    reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import table_grid
        yield table_grid
    finally:
        sys.path.remove(str(TOOLS))


def _pick(rows, **want):
    out = [r for r in rows if all(r[k] == v for k, v in want.items())]
    assert out
    return out


def _passed(rows):
    return f"{sum(r['pass'] == 'yes' for r in rows)}/{len(rows)}"


def _worst(rows, key):
    return max(abs(float(r[key])) for r in rows)


def test_the_polynomial_weights(tool):
    x = [1.01, 1.02, 1.03, 1.04, 1.05]
    w = tool.weights(x, 1.035, 5)
    assert sum(w.values()) == pytest.approx(1)
    assert sum(v * (x[j] - 1) ** 4 for j, v in w.items()) == pytest.approx(
        0.035 ** 4)
    assert set(tool.weights(range(0, 57, 4), 22, 4)) == {4, 5, 6, 7}


def test_the_sphere_two_ways(tool):
    # the T matrix and Lorenz-Mie, and the absorbed light left out of |m-1|^2
    t = next(tool._tmatrix_many([(1.0, 1.05, 0.005, 88)]))
    x = tool.size("tmatrix", 88)
    i = 64 * math.log(100 / x)
    assert t == pytest.approx(tool._mie_one(1.0, 1.05, 0.005, i), rel=1e-5,
                              abs=1e-6 * t[0])
    two = tool.mix_apart([t, t], [(1.05, 0.005)] * 2, (1.05, 0.005),
                         [0.5, 0.5], "log")
    assert two == pytest.approx(t, rel=1e-10)


def test_the_matrix_of_the_volume_integral_equation(tool):
    # one tilt of a sphere is every orientation of it
    import volume_wave
    r = volume_wave.matrix_one((8.0, 8.0), 1.05 + 0.005j, tool.MU)
    exact = tool._mie_one(1.0, 1.05, 0.005, 64 * math.log(100 / 8))
    got = np.concatenate([[r["cext"]], r["matrix"].ravel()])
    err = tool.errors(got, exact)
    assert abs(err["cext"]) < 0.01
    assert abs(err["one_minus_g"]) < 0.02
    # element by element where the light is not near a minimum, F34's sign too
    want, ahead = exact[1:].reshape(6, -1), tool.MU > 0.5
    ahead &= want[0] > 1e-2 * want[0].max()
    assert ahead.sum() > 50
    np.testing.assert_allclose((r["matrix"] / r["matrix"][0])[:, ahead],
                               (want / want[0])[:, ahead], atol=0.02)
    assert abs(want[4] / want[0])[ahead].max() > 0.01
    assert float(tool.W @ r["matrix"][0]) / 2 == pytest.approx(
        r["cext"] - r["cabs"], rel=2e-3)


def test_sizes(tool):
    rows = tool.read(DATA / "table_sizes.csv")
    for by, eight in (("tmatrix", "8/9"), ("wave", "9/9")):
        for form in ("plain", "log"):
            assert _passed(_pick(rows, by=by, nodes="16", form=form)) == "9/9"
            assert _passed(_pick(rows, by=by, nodes="8", form=form)) == eight
    assert round(_worst(_pick(rows, by="mie", nodes="16"), "ratio"), 2) == 0.33


def test_indices(tool):
    rows = tool.read(DATA / "table_grid.csv")
    three = [_pick(rows, by="wave", axis="real", nodes="3, apart", form=f)
             for f in ("plain", "log")]
    assert [_passed(r) for r in three] == ["0/12"] * 2
    assert [round(100 * _worst(r, "cext"), 1) for r in three] == [5.0, 6.7]
    five = [_pick(rows, by="wave", axis="real", nodes="5, apart", form=f)
            for f in ("plain", "log")]
    assert [_passed(r) for r in five] == ["12/12"] * 2
    assert [round(100 * _worst(r, "cext"), 2) for r in five] == [0.46, 0.29]
    below = _pick(rows, by="tmatrix", axis="real", form="log")
    assert _passed(_pick(below, nodes="3, apart")) == "12/12"
    assert round(_worst(_pick(below, nodes="5, apart"), "ratio"), 4) == 0.0013
    for by in ("tmatrix", "wave"):
        k = _pick(rows, by=by, axis="imag")
        assert _passed(_pick(k, nodes="3, apart", form="log")) == "12/12"
        for form in ("plain", "log"):
            assert _passed(_pick(k, nodes="2, apart", form=form)) != "12/12"


def test_everything_at_once(tool):
    rows = _pick(tool.read(DATA / "table_grid.csv"), form="log",
                 axis="indices and size")
    old = _pick(rows, nodes="3 in n, 3 in k, 16 sizes, apart")
    assert _passed(old) == "16/24"
    missed = [r for r in old if r["pass"] == "no"]
    assert {r["case"][:10] for r in missed} == {
        "a/b 0.5 1.", "a/b 1.5 1."}
    assert {r["case"].split()[2][:4] for r in missed} == {"1.04"}
    ratios = [float(r["ratio"]) for r in missed]
    assert (round(min(ratios), 4), round(max(ratios), 4)) == (0.0206, 0.0223)
    assert _passed(_pick(rows, nodes="3 in n, 3 in k, 8 sizes, apart")
                   ) == "12/24"
    new = _pick(rows, nodes="5 in n, 3 in k, 16 sizes, apart")
    assert _passed(new) == "12/12"
    assert [round(100 * _worst(new, k), 2) for k in tool.LIMITS] == [
        0.13, 0.20, 0.63, 1.84, 1.90]


def test_the_shape_is_not_interpolated(tool):
    rows = _pick(tool.read(DATA / "table_grid.csv"), axis="shape")
    for nodes in {r["nodes"] for r in rows}:
        assert _passed(_pick(rows, nodes=nodes, form="plain")) != "12/12"


def test_the_matrix_rows(tool):
    rows = tool.read(DATA / "table_matrix.csv")
    assert _passed(rows) == "5/6"
    (miss,) = _pick(rows, **{"pass": "no"})
    assert (miss["a_over_b"], miss["m"]) == ("2", "1.05+0i")
    assert (round(float(miss["f44"]), 3), miss["ratio_at_deg"]) == (
        0.031, "180.0")


def test_the_time(tool):
    rows = tool.read(DATA / "table_time.csv")
    assert len(rows) == 90
    found = tool.hours(rows)
    assert len(found) == 45
    total = sum(found.values())
    assert (round(total), round(2 * total)) == (126, 252)
    assert round(31 / 24 * total) == 163

    def by(i):
        return {key: round(sum(v for k, v in found.items() if k[i] == key))
                for key in {k[i] for k in found}}
    assert by(0) == {"0.5": 43, "2": 37, "3": 46}
    assert (by(1)["1.01"], by(1)["1.05"]) == (19, 33)
    assert sorted(by(2).values()) == [40, 42, 44]


def test_the_tilts(tool):
    rows = tool.read(DATA / "table_tilts.csv")
    assert [(r["tilts"], r["pass"]) for r in rows] == [
        ("24", "no"), ("31", "no")]
    for key in ("cext", "one_minus_g", "back", "band_140_180"):
        assert _worst(rows, key) < 1e-3
    assert [round(float(r["ratio"]), 3) for r in rows] == [0.071, 0.027]
    assert [round(float(r["ratio_at_deg"])) for r in rows] == [174, 180]
    assert rows[0]["ratio"] == rows[0]["f12"]
    assert rows[1]["ratio"] == rows[1]["f44"]
