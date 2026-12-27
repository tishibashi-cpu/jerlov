"""The solver with an adjoint, tools/adjoint.py, and its first use,
tools/adjoint_phase.py: DECISIONS.md sections 222 to 225."""

from __future__ import annotations

import csv
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(not (TOOLS / "adjoint.py").exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import adjoint
        yield adjoint
    finally:
        sys.path.remove(str(TOOLS))


@pytest.fixture(scope="module")
def phase(tool):
    import adjoint_phase
    return adjoint_phase


def _rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def _section(number):
    text = (ROOT / "DECISIONS.md").read_text()
    return " ".join(text.split(f"## {number}. ")[1].split("\n## ")[0].split())


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


# -- the solver ----------------------------------------------------------------

def test_the_closed_forms(tool, tmp_path):
    rows = tool.check_closed(tmp_path / "closed.csv")
    limit = {"decay": 4.85e-8, "Eu/Ed deep": 4.85e-8,
             "Lu without a surface": 2.3e-8, "Beer": 1e-12, "Gershun": 1e-12}
    for r in rows:
        assert abs(float(r["rel"])) < limit[r["check"]], r
    assert {(r["check"], r["case"]) for r in rows} == {
        (r["check"], r["case"]) for r in _rows("closed.csv")}


def test_the_h_function(tool):
    # its zeroth moment is known: 2 (1 - sqrt(1 - w)) / w
    t, g = np.polynomial.legendre.leggauss(60)
    for w in (0.5, 0.9):
        h = [tool.h_function(w, (x + 1) / 2) for x in t]
        assert np.dot(g / 2, h) == pytest.approx(
            2 * (1 - math.sqrt(1 - w)) / w, rel=1e-8)


def test_moments(tool):
    g = 0.8                                 # Henyey-Greenstein: g^l
    psi = np.linspace(0, math.pi, 20001)
    p = (1 - g * g) / (4 * math.pi * (1 + g * g - 2 * g * np.cos(psi)) ** 1.5)
    assert tool.moments(psi, p, 40) == pytest.approx(
        g ** np.arange(41), rel=1e-5, abs=1e-6)


def test_the_published_problems(tool):
    rows = tool.problem_rows()
    stored = _rows("problems.csv")
    assert len(rows) == len(stored) == 51
    agree = near = 0
    for r, old in zip(rows, stored):
        value, mean = float(r["adjoint_tool"]), float(r["table5"])
        assert value == pytest.approx(float(old["adjoint_tool"]), rel=2e-6)
        agree += abs(value - mean) <= (2 * float(r["table5_s_over_x"])
                                       + 0.005) * mean
        z = abs(value - float(r["monte_carlo"])) / float(r["monte_carlo_se"])
        near += z <= 3
        if z > 3:
            assert (r["problem"], r["omega0"], r["depth"], r["quantity"],
                    f"{z:.1f}") == ("2", "0.2", "10", "Eou", "3.4")
    s = _section(223)
    assert f"met, {agree} of the 51 entries" in s
    assert f"met, {near} of the 51 entries" in s
    for name, text in (("Ed", "Ed is {:.3f} to {:.3f}"),
                       ("Eou", "Eou {:.3f} to {:.3f}"),
                       ("Lu", "Lu {:.3f} to {:.3f}")):
        part = [r for r in stored if r["quantity"] == name]
        ratio = _column(part, "adjoint_tool") / _column(part, "table5")
        assert text.format(ratio.min(), ratio.max()) in s


def test_the_directions(tool):
    rows = {int(r["streams"]): r for r in _rows("streams.csv")}

    def passes(r):
        return (max(float(r[q]) for q in ("ed", "eu", "eo")) < 1e-3
                and float(r["lu"]) < 5e-3)
    assert min(n for n in rows if passes(rows[n])) == tool.STREAMS == 16
    assert all(passes(r) for n, r in rows.items() if n >= 16)
    r = rows[16]
    assert 100 * max(float(r[q]) for q in ("ed", "eu", "eo")) < 0.045
    assert 100 * float(r["lu"]) < 0.17
    assert 1.4e-2 < float(rows[8]["lu"]) < 1.5e-2


def test_the_adjoint(tool):
    rows = _rows("adjoint.csv")
    slopes = [r for r in rows if r["adjoint"]]
    assert len(slopes) == 57
    worst = max(slopes, key=lambda r: abs(float(r["rel"])))
    assert abs(float(worst["rel"])) < 1.6e-6
    assert abs(float(worst["adjoint"])) == pytest.approx(1.6e-7, rel=0.05)
    assert all(abs(float(r["rel"])) < 1e-15 for r in rows if not r["adjoint"])
    # and here, one input of each kind
    s = tool._three()
    layers = tool.three_layers()[0]
    for j, (_, _, slope) in enumerate(tool._three_results(s.results())):
        grad = s.gradient(slope)
        for what, where, h in (("a", 0, 1e-3), ("b", 1, 1e-3), (90.0, 1, 1e-4),
                               ("albedo", None, 1e-3)):
            up, down = (tool._three_results(tool._three(
                (what, where, m * h)).results())[j][1] for m in (1, -1))
            assert tool.by_change(s, grad, layers, what, where) == \
                pytest.approx((up - down) / (2 * h), rel=2e-4, abs=1e-9)


def test_light_scattered_by_no_angle_changes_nothing(tool):
    s = tool._three()
    grad = s.gradient({"ed": [0, 0, 0, 1.0]})
    for i in range(3):
        k = tool.kernel(grad, i, np.arange(181.0))
        assert abs(k[0]) < 1e-12 * np.max(np.abs(k))


def test_refusals(tool):
    iso = tool.isotropic()
    with pytest.raises(ValueError, match="bottom"):
        tool.Solution([(1.0, 0.1, iso)], 30.0, 1.34, [0.0])
    with pytest.raises(ValueError, match="bottom"):
        tool.Solution([(math.inf, 0.1, iso)], 30.0, 1.34, [0.0], 0.1)
    with pytest.raises(ValueError, match="moments"):
        tool.Solution([(math.inf, 0.1, iso)], 30.0, 1.34, [0.0], streams=150)


# -- the first use, section 225 ----------------------------------------------------

def test_the_stored_runs():
    rows = _rows("phase_runs.csv")
    count = {k: sum(r["runs"] == k for r in rows) for k in (
        "monte_carlo", "black_bottom", "fournier_forand", "halves")}
    assert list(count.values()) == [270, 48, 72, 144]
    z = np.abs(_column(rows, "z"))
    s = _section(225)
    assert f"met, {np.sum(z <= 3)} of {len(z)}" in s
    assert f"({100 * np.mean(z <= 3):.1f} percent" in s
    assert "{:.1f}, {:.1f} and {:.1f}".format(*sorted(z)[-3:]) in s


def test_the_errors_of_the_far_runs():
    rows = _rows("phase_seeds.csv")
    z = np.abs(_column(rows, "rrs") - _column(rows, "monte_carlo")) \
        / _column(rows, "standard_error")
    assert z.max() < 1.1
    runs = max(_rows("phase_runs.csv"), key=lambda r: abs(float(r["z"])))
    assert float(runs["rrs"]) == float(rows[0]["rrs"])
    s = _section(225)
    assert "scatter by 8.2e-5" in s and rows[0]["one_run_scatter"] == "8.16e-05"
    assert "gave 2.42e-6" in s and runs["standard_error"] == "2.42e-06"


def test_the_misses_of_question_5_stand():
    ours = [r for r in _rows("phase_runs.csv") if r["runs"] == "monte_carlo"]
    with open(ROOT / "examples" / "data" / "shallow_rrs_mc"
              / "monte_carlo.csv", newline="") as f:
        old = list(csv.DictReader(f))
    model = _column(old, "model")
    dark = [r["albedo"] == "0.0" and r["depth_m"] in ("1.0", "4.0")
            for r in old]
    counts = [(int(np.sum(np.abs(model / x - 1) <= 0.1)),
               int(np.sum((model / x > 1.1) & dark)))
              for x in (_column(old, "monte_carlo"), _column(ours, "rrs"))]
    assert counts == [(236, 13), (239, 11)]
    assert "in 239 of the 270 runs, not 236" in _section(225)
    assert "11 black-bottom cells, not 13" in _section(225)


def test_the_halves_without_noise():
    rows = _rows("phase_pairs.csv")
    s = _section(225)
    back, front = (np.abs(_column(rows, k)) for k in ("backward", "forward"))
    larger = back > front
    assert len(rows) == 72 and f"in {larger.sum()} of the 72 pairs" in s
    near = np.array([r["station"] == "NUC 2240" for r in rows])
    assert f"it is {larger[~near].sum()} of 48" in s
    assert f"it is {larger[near].sum()} of 24" in s
    assert (f"by {np.median(back[near]):.3f} and "
            f"{np.median(front[near]):.3f} in the median") in s
    lead = (_column(rows, "bp_over_a") == 3) & (_column(rows, "sun_deg") <= 30)
    r = np.corrcoef(_column(rows, "backward")[lead],
                    _column(rows, "ln_p_ratio")[lead])[0, 1]
    assert f"scattering is {r:.3f} in the 8 cells" in s


def test_the_parts_by_angle():
    rows = _rows("phase_pairs.csv")
    s, text = _section(225), (ROOT / "OPEN_QUESTIONS.md").read_text()
    text = " ".join(text.split())
    keys = ("to_10", "to_90", "to_180", "single")
    part = {}
    for ratio in ("3", "30"):
        some = [r for r in rows if float(r["bp_over_a"]) == float(ratio)]
        assert len(some) == 36
        part[ratio] = [float(np.median(_column(some, k))) for k in keys]
        assert f"| {ratio} | " + " | ".join(
            f"{v:.3f}" for v in part[ratio]) + " |" in s
    assert f"moves the rrs by {np.abs(_column(rows, 'to_10')).max():.3f}" in s
    three, thirty = part["3"], part["30"]
    assert (f"carries {three[3]:.2f} of the change of ln rrs in the median, "
            f"the other backward angles {three[2]:.2f}") in text
    assert (f"the backward angles carry {thirty[2]:.2f}, those from 10 to 90 "
            f"degrees {thirty[1]:.2f} and the one angle {thirty[3]:.2f}") in text


def test_the_kernel_predicts():
    rows = _rows("phase_pairs.csv")
    own, other = _column(rows, "rrs_station"), _column(rows, "rrs_ff")
    miss = np.abs(_column(rows, "told_by_kernel") - (own - other))
    assert np.max(miss / np.minimum(own, other)) < 0.0012
    assert np.max(miss / np.abs(own - other)) < 0.041
    cut = np.abs(_column(rows, "rrs_cut") / own - 1)
    assert cut.max() < 0.00017


def test_a_stored_pair_again(phase):
    r = _rows("phase_pairs.csv")[40]
    base = phase.table(phase.mc.STATION)[2]
    a = float(r["a"])
    bp = base * float(r["bp_over_a"]) * a / phase.table(r["station"])[2]
    for key, halves in (("rrs_station", ("station", "station")),
                        ("rrs_h2", ("ff", "station"))):
        got = phase.solve(a, bp, float(r["depth_m"]), 0.0,
                          float(r["sun_deg"]),
                          phase.particles(r["station"], *halves, cut=False))[1]
        assert got == pytest.approx(float(r[key]), rel=1e-6)
