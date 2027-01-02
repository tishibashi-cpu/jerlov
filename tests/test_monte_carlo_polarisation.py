"""Polarisation in monte_carlo_light_field: DECISIONS.md section 149."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import jerlov
from jerlov import polarisation as pol
from jerlov._data import trapezoid


def _sphere_like():
    """A made-up matrix that is a scattering matrix: Rayleigh-like
    ratios, for the engine's tests (the comparison with Table S1a is in
    test_polarisation.py)."""
    angles = np.linspace(0.0, 180.0, 181)
    c = np.cos(np.radians(angles))
    p11 = 1 + c * c
    return jerlov.ScatteringMatrix(
        angles_deg=angles, f12=-(1 - c * c) / p11 * 0.5,
        f22=np.ones_like(c), f33=2 * c / p11 * 0.9,
        f34=np.zeros_like(c), f44=2 * c / p11 * 0.9,
        source="a test matrix, not a measurement")


def _run(polarisation=..., **kw):
    args = dict(pure_water_b=float(jerlov.pure_water_scattering(
                    450.0, salinity_psu=35.0)),
                salinity_psu=35.0,
                phase_function=jerlov.fournier_forand(refractive_index=1.10,
                                                      junge_slope=3.8),
                cut_deg=1.0, refractive_index=1.34, sun_zenith_deg=30.0,
                depth_m=math.inf, bottom_albedo=None, depths_m=[1.0, 3.0],
                slab_m=0.2, zenith_step_deg=30.0, azimuth_step_deg=45.0,
                photons=2000, batches=2, seed=5, wind="flat")
    args.update(kw)
    if polarisation is not ...:
        args["polarisation"] = polarisation
    return jerlov.monte_carlo_light_field(0.1, 0.5, 450.0, **args)


def test_none_and_left_out_are_the_scalar_equation_bit_for_bit():
    plain = _run(None)
    with pytest.warns(FutureWarning, match="polarisation was left out"):
        left = _run()
    assert plain == left
    assert plain.radiance_q is None and plain.lu_q is None
    assert plain.inputs["polarisation"] is None
    assert any(x.startswith("polarisation: the scalar equation")
               for x in plain.left_out)


def test_pure_water_matrix_has_pure_water_vsf_s_shape():
    angles = np.linspace(0.0, 180.0, 1801)
    th = np.radians(angles)
    vsf = np.asarray(jerlov.pure_water_vsf(angles, 450.0, salinity_psu=35.0))
    a = vsf / trapezoid(vsf * 2 * np.pi * np.sin(th), th)
    h = pol.water_p11(th)
    h = h / trapezoid(h * 2 * np.pi * np.sin(th), th)
    assert np.max(np.abs(a / h - 1)) < 1e-12


def test_fresnel_keeps_the_flux_from_either_side():
    rng = np.random.default_rng(1)
    for n1, n2 in ((1.0, 1.34), (1.34, 1.0)):
        ci = rng.random(10_000)
        q, u, v = (rng.uniform(-0.5, 0.5, 10_000) for _ in range(3))
        rp, rs, tp, ts, ct = pol.fresnel(ci, n1, n2)
        ir = pol.reflect(q, u, v, rp, rs)[0]
        it = pol.transmit(q, u, v, tp, ts, ci, ct, n1, n2)[0]
        assert np.max(np.abs(ir + it - 1)) < 1e-12


@pytest.mark.parametrize("change, message", [
    (dict(f12=np.full(3, 1.2)), "above 1"),
    (dict(f22=np.array([1.0, 0.1, 1.0]), f12=np.array([0.0, -0.5, 0.0])),
     "F22 cannot be below"),
    (dict(f33=np.full(3, 0.9), f34=np.full(3, 0.6)), "F33"),
    (dict(angles_deg=np.array([0.0, 180.0, 180.0])), "increase"),
    (dict(angles_deg=np.array([1.0, 90.0, 180.0])), "from 0 to 180"),
    (dict(f12=np.zeros(2)), "one value for each angle"),
])
def test_what_cannot_be_a_scattering_matrix_is_refused(change, message):
    args = dict(angles_deg=np.array([0.0, 90.0, 180.0]), f12=np.zeros(3),
                f22=np.ones(3), f33=np.ones(3), f34=np.zeros(3),
                f44=np.ones(3), source="test")
    args.update(change)
    with pytest.raises(ValueError, match=message):
        jerlov.ScatteringMatrix(**args)


def test_a_matrix_needs_its_source():
    with pytest.raises(jerlov.MissingQuantityError):
        jerlov.ScatteringMatrix(angles_deg=[0.0, 180.0], f12=[0.0, 0.0],
                                f22=[1.0, 1.0], f33=[1.0, -1.0],
                                f34=[0.0, 0.0], f44=[1.0, -1.0], source=" ")


def test_the_matrix_is_interpolated_linearly():
    m = jerlov.ScatteringMatrix(angles_deg=[0.0, 90.0, 180.0],
                                f12=[0.0, -0.8, 0.0], f22=[1.0, 1.0, 1.0],
                                f33=[1.0, 0.2, -1.0], f34=[0.0, 0.1, 0.0],
                                f44=[1.0, 0.2, -1.0], source="test")
    f12, _, f33, f34, _ = m.ratios(np.radians(45.0))
    assert np.isclose(f12, -0.4) and np.isclose(f33, 0.6)
    assert np.isclose(f34, 0.05)


def test_polarisation_must_be_a_matrix():
    with pytest.raises(TypeError, match="ScatteringMatrix"):
        _run(0.5)
    with pytest.raises(ValueError, match="not the text"):
        _run("Voss and Fry")


def test_the_vector_result_holds_stokes_vectors():
    r = _run(_sphere_like(), photons=4000)
    assert r.radiance_q.shape == r.radiance.shape
    assert r.batch_radiance_u.shape == r.batch_radiance.shape
    assert r.lu_q.shape == r.lu.shape and r.lu_u_se.shape == r.lu.shape
    dolp = np.hypot(r.radiance_q, r.radiance_u) / r.radiance
    assert np.nanmax(dolp) <= 1 + 1e-9
    assert r.inputs["polarisation"] == "a test matrix, not a measurement"
    assert not any(x.startswith("polarisation: the scalar")
                   for x in r.left_out)
    d = r.as_dict()
    assert len(d["lu_q"]) == 2 and d["lu_u_se"] is not None
    # Q and U of lu in the sun's plane: U is zero by symmetry
    assert np.all(np.abs(r.lu_u) <= 3 * r.lu_u_se + 1e-12)


def test_an_overcast_sky_s_polarisation_does_not_vary_with_azimuth():
    m = _sphere_like()
    r = _run(m, sun_zenith_deg=None, photons=20_000, batches=6,
             depths_m=[2.0], slab_m=0.4)
    worst = 0.0
    for name in ("q", "u"):
        b = getattr(r, "batch_radiance_" + name)[:, 0]
        mean = b.mean(0)
        se = b.std(0, ddof=1) / math.sqrt(b.shape[0])
        dev = np.abs(mean - mean.mean(1, keepdims=True)) / np.maximum(
            se, 1e-30)
        worst = max(worst, float(dev.max()))
    assert worst < 3.5


def test_the_monte_carlo_module_says_what_is_left_out():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = _run(None)
    assert len(r.left_out) == len(jerlov.monte_carlo.LEFT_OUT)


# -- under waves, DECISIONS.md section 150 -----------------------------------

@pytest.mark.parametrize("facets", ["one", "all"])
def test_waves_carry_stokes_vectors(facets):
    r = _run(_sphere_like(), wind=8.0, surface_facets=facets, photons=4000)
    assert r.radiance_q is not None
    assert np.all(np.abs(r.lu_u) <= 3 * r.lu_u_se + 1e-12)
    assert r.inputs["surface_facets"] == facets


def test_the_engine_s_facets_keep_the_flux():
    from jerlov import monte_carlo as mc
    rng = np.random.default_rng(3)
    worst = 0.0
    for down in (True, False):
        n = 10_000
        mu = rng.uniform(0.05, 1.0, n) * (1 if down else -1)
        phi = rng.uniform(0, 2 * np.pi, n)
        s = np.sqrt(1 - mu * mu)
        d = np.array([s * np.cos(phi), s * np.sin(phi), mu])
        normal, cos_i, _ = mc._facets(d, 0.0542, rng)
        n1, n2 = (1.0, 1.34) if down else (1.34, 1.0)
        rp, rs, tp, ts, ct = pol.fresnel(cos_i, n1, n2)
        q, u, v = (rng.uniform(-0.5, 0.5, n) for _ in range(3))
        r = pol.reflect(q, u, v, rp, rs)[0]
        t = pol.transmit(q, u, v, tp, ts, cos_i, ct, n1, n2)[0]
        worst = max(worst, float(np.max(np.abs(r + t - 1))))
    assert worst < 1e-12


# -- a published matrix, DECISIONS.md section 151 ----------------------------

def _section_151():
    import pathlib
    root = pathlib.Path(__file__).resolve().parent.parent
    path = root / "DECISIONS.md"
    if not path.exists():
        pytest.skip("not running from a source tree")
    return " ".join(path.read_text(encoding="utf-8").split()).split("## 151. ")[1]


def test_voss_and_fry_s_table_as_shipped():
    v = jerlov.voss1984_scattering_matrix()
    assert v.angles_deg.tolist() == list(range(10, 156, 5))
    assert v.wavelength_nm == 488.0
    assert np.all(v.f12_std > 0) and np.all(v.f22_std > 0)
    assert np.all(v.f33_std > 0)
    assert v.f12[16] == -0.66 and v.f22[16] == 0.69 and v.f33[16] == 0.07
    assert "whole water" in v.note
    assert "doi:10.1364/AO.23.004427" in v.citation


def test_kokhanovsky_s_fit_against_the_table_as_quoted():
    from jerlov.polarisation import kokhanovsky2003_elements
    v = jerlov.voss1984_scattering_matrix()
    fit = dict(zip(("f12", "f22", "f33"),
                   kokhanovsky2003_elements(v.angles_deg)))
    inside, within5, outside, worst = 0, 0, [], {}
    for k, f in fit.items():
        m, s = getattr(v, k), getattr(v, k + "_std")
        ok = np.abs(f - m) <= s
        inside += int(ok.sum())
        outside += [(k, float(a)) for a in v.angles_deg[~ok]]
        rel = (f - m) / np.abs(m)
        within5 += int(np.sum(np.abs(rel) <= 0.05))
        i = int(np.argmax(np.abs(rel)))
        worst[k] = (float(v.angles_deg[i]), float(f[i]), abs(float(rel[i])))
    assert (inside, outside, within5) == (89, [("f12", 155.0)], 72)
    section = _section_151()
    assert "89 of 90 values within one standard deviation" in section
    assert "72 of the 90 are within 5 percent" in section
    for k, text in (("f12", "p12 at {:.0f} degrees ({:.3f} for -0.02, "
                            "{:.0f} percent)"),
                    ("f33", "p33 at {:.0f} degrees ({:.3f} for -0.05, "
                            "{:.0f} percent)"),
                    ("f22", "p22 at {:.0f} degrees ({:.3f} for 0.85, "
                            "{:.1f} percent)")):
        a, f, r = worst[k]
        assert text.format(a, f, 100 * r) in section


def test_kokhanovsky_s_fit_is_a_scattering_matrix():
    m = jerlov.kokhanovsky2003_scattering_matrix()
    assert m.angles_deg.size == 1801
    gap = m.f22 - np.abs(m.f12)
    section = _section_151()
    assert f"The smallest p22 - |p12| is {gap.min():.3f}, at " \
        f"{m.angles_deg[np.argmin(gap)]:.1f} degrees" in section
    assert f"the largest p33^2 is {np.max(m.f33 ** 2):.3f}" in section
    assert f"At 0 degrees p22 = p33 = {m.f22[0]:.3f}" in section
    assert abs(m.f22[0] - m.f33[0]) < 1e-4
    assert (f"at 180 degrees p22 = {m.f22[-1]:.3f} and p33 = "
            f"{m.f33[-1]:.3f}") in section
    assert "whole water" in m.source and "Kokhanovsky" in m.source
    assert np.all(m.f34 == 0) and np.array_equal(m.f33, m.f44)


def test_the_double_count_as_quoted():
    from jerlov import monte_carlo as mc
    bw = float(jerlov.pure_water_scattering(450.0, salinity_psu=35.0))
    ff = jerlov.fournier_forand(refractive_index=1.10, junge_slope=3.8)
    water = mc._water_phase(450.0, 35.0)
    parts = mc._particle_phase(ff, 1.0, None)
    t = np.array([math.pi / 2])
    pw = float(mc._per_sr(water, t)[0])
    pp = float(mc._per_sr(parts, t)[0])
    w12 = float(pol.water_ratios(t)[0][0])
    section = _section_151()
    for b, share_text in ((0.2, "16.7 percent"), (2.0, "1.9 percent")):
        bp = b - bw
        share = bw * pw / (bw * pw + bp * pp)
        bulk = (bw * pw * w12 - bp * pp * 0.66) / (bw * pw + bp * pp)
        assert f"{100 * share:.1f} percent" == share_text
        assert share_text in section
        assert f"{bulk:.3f}" in section
