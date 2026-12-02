"""examples/polarised_light.py (DECISIONS.md section 152): what it shows
checked against symmetry, and every figure the documents quote checked
against the example's own output."""

from __future__ import annotations

import contextlib
import io
import pathlib
import runpy

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXAMPLE = ROOT / "examples" / "polarised_light.py"
pytestmark = pytest.mark.skipif(not EXAMPLE.exists(),
                                reason="not running from a source tree")


@pytest.fixture(scope="module")
def result():
    module = runpy.run_path(str(EXAMPLE), run_name="polarised_light")
    with contextlib.redirect_stdout(io.StringIO()):
        return module["main"]()


def _section():
    text = " ".join((ROOT / "DECISIONS.md").read_text().split())
    return text.split("## 152. ")[1]


def test_the_polarisation_is_a_degree_and_symmetric(result):
    section = _section()
    for label, cap in (("clear", "0.49"), ("turbid", "0.19")):
        f = result["polarised"][label]["field"]
        dolp = np.hypot(f.radiance_q, f.radiance_u) / f.radiance
        assert np.nanmax(dolp) <= 1
        assert f"{np.nanmax(dolp):.2f}" == cap
        assert abs(f.lu_u[0]) <= 3 * f.lu_u_se[0]
    assert "at most 0.49 in any cell of the clear water and 0.19" in section
    z = [float(result["polarised"][k]["field"].lu_u[0]
               / result["polarised"][k]["field"].lu_u_se[0])
         for k in ("clear", "turbid")]
    assert f"`lu`'s U is {z[0]:.1f} and {z[1]:.1f} standard errors" \
        in section


def test_the_quoted_figures_are_the_example_s(result):
    section = _section()
    clear = result["polarised"]["clear"]
    turbid = result["polarised"]["turbid"]
    best = int(np.argmax(clear["dolp"]))
    tilt = np.abs(clear["angle"])
    assert (f"polarised by {clear['dolp'].min():.2f} to "
            f"{clear['dolp'].max():.2f}, most looking {30 * best} to "
            f"{30 * best + 30} degrees from the sun, its plane "
            f"{tilt.min():.0f} to {tilt.max():.0f} degrees from the "
            "vertical") in section
    assert (f"by {turbid['dolp'].min():.2f} to {turbid['dolp'].max():.2f}"
            in section)
    s = result["scalar"]
    for key, text in (("ed", "Ed"), ("eu", "Eu"), ("rrs", "rrs")):
        assert (f"{text} {s['clear'][key]:.3f} and {s['turbid'][key]:.3f}"
                in section)
    assert (f"straight up {s['clear']['lu']:.3f} and "
            f"{s['turbid']['lu']:.3f}") in section
    c = result["caveat"]
    assert (f"{100 * c['clear']['share']:.1f} percent of the scattering at "
            f"90 degrees in the clear water ("
            f"{100 * c['turbid']['share']:.1f} in the turbid)") in section
    assert (f"is {c['clear']['bulk']:.3f} ({c['turbid']['bulk']:.3f}) "
            f"against the matrix's {c['p_matrix']:.2f}") in section
    log = " ".join((ROOT / "CHANGELOG.md").read_text().split())
    assert f"by up to {clear['dolp'].max():.2f}" in log
