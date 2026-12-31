"""examples/which_error_matters.py (DECISIONS.md sections 238 and 239): what it
says, checked against its own results, and the figures the README quotes."""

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
    not (EXAMPLES / "which_error_matters.py").exists(),
    reason="not running from a source tree")


@pytest.fixture(scope="module")
def run():
    module = runpy.run_path(str(EXAMPLES / "which_error_matters.py"),
                            run_name="which_error_matters")
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        result = module["main"]()
    return module, result, " ".join(out.getvalue().split())


def test_rrs_answers_to_ratios_alone(run):
    _, r, _ = run
    assert len(r["percent"]) == 5
    for kd, rrs in r["percent"].values():
        assert abs(sum(rrs)) < 1e-6
        # "Kd follows a almost percent for percent, and b far less"
        assert 0.85 < kd[0] < 1 and 0 < kd[1] < kd[0] / 5


def test_the_same_by_solving_again(run):
    """The derivatives of the table against the water solved with a little
    more of each, and rrs unchanged when all grow alike."""
    m, r, _ = run
    a, bp, bw = m["coefficients"](500.0)
    f = r["field"]
    for k, change in enumerate(((1.001, 1, 1), (1, 1.001, 1), (1, 1, 1.001))):
        g = m["solve"](a * change[0], bp * change[1], bw * change[2], 500.0)
        for q, v in enumerate((np.log(g.kd[0] / f.kd[0]),
                               np.log(g.rrs / f.rrs))):
            assert v / np.log(1.001) == pytest.approx(
                r["percent"][500.0][q][k], abs=2e-3)
    g = m["solve"](2 * a, 2 * bp, 2 * bw, 500.0)
    assert g.rrs == pytest.approx(f.rrs, rel=1e-10)


def test_what_the_budget_says(run):
    _, r, _ = run
    kd, rrs = (np.array([u.deviation[i] for u in r["budget"].values()])
               for i in (0, 1))
    # errors in the same direction spare rrs and add up in Kd
    assert np.all(np.diff(kd) > 0) and np.all(np.diff(rrs) < 0)
    now, halved = r["budget"][0.0].deviation, r["halved"]
    # "Measure a better for Kd"
    assert halved["a halved"][0] < 0.6 * now[0] < halved["b halved"][0]
    # "For rrs the two weigh about alike", and the correlation as much
    assert halved["a halved"][1] == pytest.approx(halved["b halved"][1],
                                                  rel=0.03)
    assert rrs[0] - rrs[-1] > now[1] - min(v[1] for v in halved.values())


def test_the_depths(run):
    _, r, _ = run
    by_a, by_b, rule = r["depth"]
    for v in (by_a, by_b, rule):
        assert v.sum() == pytest.approx(1, abs=1e-9)
        assert np.all(np.diff(v[:6]) < 0)
    # "The rule is close, and gives the top a little too much"
    assert 0 < rule[0] - by_a[0] < 0.08 and 0 < rule[0] - by_b[0] < 0.08
    # "missed most of what rrs is made of"
    assert by_a[0] > 0.5 and by_b[0] > 0.5


def test_the_phase_function_and_the_check(run):
    _, r, text = run
    worst = [max(u.deviation[i] for u in r["budget"].values())
             for i in (0, 1)]
    for kd, rrs in r["phase"].values():
        assert 0.7 * worst[0] < abs(kd) < 1.3 * worst[0]
        assert abs(rrs) > 2 * worst[1]
    off = max(abs(t - s) for true, told in r["check"].values()
              for t, s in zip(true, told))
    assert off < 0.01 and f"off by {100 * off:.1f}." in text


def test_the_readme(run):
    _, r, _ = run
    text = " ".join((EXAMPLES / "README.md").read_text(
        encoding="utf-8").split())
    text = text.split("**`which_error_matters.py`** — ")[1].split(" **`")[0]
    kd, rrs = r["percent"][500.0]
    u, share = r["budget"], r["share"]
    for words in (
            f"raises Kd by {kd[0]:.2f} percent and lowers rrs by "
            f"{-rrs[0]:.2f};",
            f"raises them by {kd[1]:.2f} and {rrs[1]:.2f}.",
            f"a has {100 * share[0, 0]:.0f} percent of the variance of Kd and "
            f"{100 * share[1, 0]:.0f} of that of rrs",
            f"known to {100 * u[-0.5].deviation[1]:.1f} percent or to "
            f"{100 * u[0.5].deviation[1]:.1f}",
            f"The upper 10 m hold {100 * r['depth'][0][:2].sum():.0f} percent",
            f"moves rrs by {100 * r['phase'][0.03][1]:.0f} percent"):
        assert words in text, words
    assert "a known to 7.8 percent" in text
