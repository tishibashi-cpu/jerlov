"""Whether the solver with an adjoint goes into the package,
tools/adjoint_in_package.py: DECISIONS.md sections 234 and 235."""

from __future__ import annotations

import csv
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "examples" / "data" / "adjoint"
TOOLS = ROOT / "tools"
pytestmark = pytest.mark.skipif(
    not (TOOLS / "adjoint_in_package.py").exists(),
    reason="not running from a source tree")
QUANTITIES = ("ed", "eu", "eo", "lu")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import adjoint_in_package
        yield adjoint_in_package
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / f"package_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _column(rows, key):
    return np.array([float(r[key]) for r in rows])


@pytest.fixture(scope="module")
def section():
    text = (ROOT / "DECISIONS.md").read_text(encoding="utf-8")
    return " ".join(text.split("## 235. ")[1].split("\n## ")[0].split())


def test_the_drawn_cases(tool, section):
    rows = _rows("drawn")
    assert len(rows) == 600 and not any(r["failed"] for r in rows)
    assert np.abs(_column(rows, "gershun")).max() < 1e-6
    words = []
    for q in QUANTITIES:
        limit = 0.01 if q == "lu" else 0.005
        off = _column(rows, f"off_{q}")
        assert np.mean(off <= limit) >= 0.95 and off.max() < 0.05
        words.append(int(np.sum(off <= limit)))
        assert f"{100 * off.max():.2f}" in section
    assert "{}, {}, {} and {} of the 600".format(*words) in section
    covered = _column(rows, "covered").sum() / _column(rows, "values").sum()
    assert covered >= 0.95 and f"{100 * covered:.1f} percent" in section


def test_a_few_drawn_again(tool):
    rows = _rows("drawn")
    some = [c for c in tool.cases()[:12]
            if c["wind_m_s"] is None and c["sun_deg"] is not None]
    assert len(some) >= 3
    for case in some:
        old, new = rows[case["case"]], tool._task(case)
        assert new["failed"] == "" and new["a"] == old["a"]
        assert float(new["off_eu"]) == pytest.approx(float(old["off_eu"]),
                                                     rel=0.02, abs=1e-9)


def test_against_the_monte_carlo(tool, section):
    rows = [r for r in _rows("runs") if r["z"]]
    z = np.abs(_column(rows, "z"))
    near = int(np.sum(z <= 3))
    assert near >= 0.95 * z.size
    assert f"{near} of the {z.size}" in section
    assert f"the largest {z.max():.1f}" in section


def test_the_oldest_numpy(tool, section):
    rows = _rows("numpy")
    heads = [i for i, r in enumerate(rows) if r["case"] == "-1"]
    old, new = (rows[i + 1:j] for i, j in zip(heads, (*heads[1:], len(rows))))
    assert rows[0]["numpy"] == "1.24.0" and len(old) == len(new) == 30

    def flat(some):
        return np.array([[float(x) for q in QUANTITIES for x in r[q].split()]
                         for r in some])
    assert np.abs(flat(old) / flat(new) - 1).max() < 1e-11
    here = tool.same_everywhere()[1:]
    assert flat(here) == pytest.approx(flat(old), rel=1e-8)
