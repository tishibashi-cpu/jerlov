"""Whether large particles go into the package, tools/large_in_package.py,
DECISIONS.md sections 198 and 199."""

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
pytestmark = pytest.mark.skipif(
    not (TOOLS / "large_in_package.py").exists(),
    reason="not running from a source tree")


@pytest.fixture(scope="module")
def tool():
    sys.path.insert(0, str(TOOLS))
    try:
        import large_in_package
        yield large_in_package
    finally:
        sys.path.remove(str(TOOLS))


def _rows(name):
    with open(DATA / f"package_{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def _span(rows, key, scale=100):
    v = [scale * float(r[key]) for r in rows]
    return round(min(v)), round(max(v))


@pytest.mark.parametrize("eps", [0.5, 2.0, 3.0])
def test_the_mean_projected_area(tool, eps):
    # a quarter of the surface, against the surface summed over latitude
    a, b = eps ** (1 / 3), eps ** (-2 / 3)
    t = (np.arange(20000) + 0.5) * math.pi / 20000
    s = 2 * math.pi * a * np.sum(np.sin(t) * np.hypot(
        a * np.cos(t), b * np.sin(t))) * math.pi / 20000
    assert tool.area_radius(eps) == pytest.approx(
        math.sqrt(s / (4 * math.pi)), rel=1e-7)


def test_the_shares_are_remade(tool):
    # a coarser grid of sizes, up to a smaller sphere, in one process
    x = np.exp(np.linspace(math.log(1.0), math.log(60.0), 80))
    c = np.array([tool._sphere((v, 1.05)) for v in x[::20]])
    import jerlov
    for v, (sca, back) in zip(x[::20], c, strict=True):
        r = v / tool.K
        one = jerlov.mie_junge(
            tool.WAVELENGTH, slope=4.0, r_min_um=r * 0.9999,
            r_max_um=r * 1.0001, refractive_index=1.05,
            medium_refractive_index=tool.WATER)
        assert sca / tool.K ** 2 == pytest.approx(
            one.scattering_cross_section_um2, rel=1e-4)
        assert back / sca == pytest.approx(one.backscatter_ratio, rel=1e-3)


def test_the_quoted_shares():
    want = {"3.5": ((41, 81), (8, 36)), "4": ((22, 64), (1, 6)),
            "4.5": ((10, 41), (0, 1))}
    for slope, (sca, back) in want.items():
        rows = [r for r in _rows("share") if r["slope"] == slope]
        assert len(rows) == 3
        assert _span(rows, "scattering_40") == sca
        assert _span(rows, "back_40") == back
    assert max(float(r["back_40"]) for r in rows) < 0.01


def test_the_quoted_spheres():
    def of(name, same, **keep):
        return [r for r in _rows(name) if r["same"] == same
                and all(r[k] == v for k, v in keep.items())]
    for same in ("volume", "area"):
        assert _span(of("spheres", same, x_v="60"), "rel_cext") == (-33, -20)
    assert _span(of("spheres", "volume", x_v="100"), "rel_cext") == (9, 9)
    assert _span(of("spheres", "area", x_v="100"), "rel_cext") == (24, 24)
    assert _span(of("laws", "volume"), "rel_cext") == (4, 13)
    assert _span(of("laws", "area"), "rel_cext") == (18, 63)
    assert all(abs(float(r["rel_back"])) < 0.07 for r in of("laws", "volume"))
    assert _span(of("wave_laws", "volume"), "rel_cext") == (-24, -11)
    assert _span(of("wave_laws", "area"), "rel_cext") == (-11, -7)


def test_the_cost(tool):
    rows = _rows("cost")
    assert [{k: str(v) for k, v in r.items()}
            for r in tool.cost_rows()] == rows
    hours = {(r["method"], r["to"]): float(r["hours"]) for r in rows}
    assert hours["wave", "100"] * 60 == pytest.approx(11, abs=0.5)
    assert hours["volume", "100"] == pytest.approx(14, abs=0.6)
    assert hours["volume", "250"] == pytest.approx(410, abs=5)
