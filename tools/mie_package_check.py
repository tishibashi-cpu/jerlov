"""Checks of DECISIONS.md section 169: the package's Mie scattering.

    python tools/mie_package_check.py sums OUT.csv       # checks 2 and 3
    python tools/mie_package_check.py --case W SUN PART.csv  # check 4
    python tools/mie_package_check.py --merge OUT.csv PART.csv ...

Checks 2 and 3: for section 167's four distributions and an absorbing
one, the package's quadrature beside one of twice as many nodes, and its
table's mean cosine and backscatter ratio beside the series' (the
backscatter ratio by Gauss-Legendre in the cosine over each sphere's
amplitudes). Check 4: ``tools/polarised_underwater.py``'s own photons
given the package's MieScattering (its ``CutParticles`` takes any object
with ``phase_function`` and ``cumulative``) and the matrix's table,
beside ``monte_carlo_light_field`` given it as ``phase_function`` and
``polarisation``: a clear water and a turbid one (that tool's), the sun
at 30 and 60 degrees, lu's I, Q and U, and the scalar lu.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import polarised_underwater as pu  # noqa: E402

import jerlov  # noqa: E402
from jerlov import _mie  # noqa: E402
from jerlov import mie as package_mie  # noqa: E402

#: Section 167's distributions (0.44 micrometre, water of index 1.34)
#: and an absorbing one.
DISTRIBUTIONS = (
    ("junge_3.5", "junge", dict(slope=3.5, r_min_um=0.01, r_max_um=200.0),
     1.05),
    ("junge_4.0", "junge", dict(slope=4.0, r_min_um=0.01, r_max_um=200.0),
     1.05),
    ("junge_4.5", "junge", dict(slope=4.5, r_min_um=0.01, r_max_um=200.0),
     1.05),
    ("lognormal", "lognormal", dict(r_mode_um=1.0, sigma=0.5), 1.05),
    ("junge_4.0_absorbing", "junge",
     dict(slope=4.0, r_min_um=0.01, r_max_um=50.0), 1.20 + 0.01j),
)
WAVELENGTH, N_MEDIUM = 440.0, 1.34

#: Check 4's particles, at the tool's wavelength (450 nm).
MIE_4 = dict(slope=4.0, r_min_um=0.05, r_max_um=20.0,
             refractive_index=1.05 + 0.0005j, medium_refractive_index=1.34)
PHOTONS, PKG_PHOTONS, BATCHES, SEED = 20_000, 100_000, 10, 169


def _make(kind, params, m):
    f = package_mie.mie_junge if kind == "junge" else package_mie.mie_lognormal
    return f(WAVELENGTH, refractive_index=m,
             medium_refractive_index=N_MEDIUM, **params)


def _series_backscatter(result, kind, params, m):
    """The share of scattering beyond 90 degrees, from each sphere's
    amplitudes by Gauss-Legendre in the cosine (400 nodes on the backward
    half) over each sphere's total x^2 Q_sca / 2,
    summed on the package's own radii (``jerlov.mie._nodes``)."""
    k = 2 * math.pi * N_MEDIUM / (WAVELENGTH * 1e-3)
    if kind == "junge":
        lo, hi = math.log(params["r_min_um"]), math.log(params["r_max_um"])
    else:
        w = package_mie._LOGNORMAL_WIDTH * params["sigma"]
        lo, hi = (math.log(params["r_mode_um"]) - w,
                  math.log(params["r_mode_um"]) + w)
    r, dr = package_mie._nodes(lo, hi, k)
    if kind == "junge":
        dn = r ** -params["slope"] * dr
    else:
        b = np.log(r / params["r_mode_um"]) / params["sigma"]
        dn = (np.exp(-b * b / 2) / (r * params["sigma"]
                                    * math.sqrt(2 * math.pi)) * dr)
    # the backward half by Gauss-Legendre in the cosine; the total exactly,
    # x^2 Q_sca / 2 for each sphere (the forward peak of the largest
    # spheres is too narrow for any quadrature in the cosine)
    tc, wc = np.polynomial.legendre.leggauss(400)
    mu, wb = (tc - 1) / 2, wc / 2
    total = back_sum = 0.0
    for ri, dni in zip(r, dn):
        x = k * ri
        s = _mie.sphere(x, complex(m.real, -m.imag), mu)
        f11 = _mie.mueller(s["s1"], s["s2"])["f11"]
        back_sum += dni * float(np.sum(f11 * wb))
        total += dni * x * x * s["qsca"] / 2
    return back_sum / total


def sums():
    rows = []
    for name, kind, params, m in DISTRIBUTIONS:
        one = _make(kind, params, m)
        saved = (package_mie._NODES_PER_E, package_mie._PANEL_NODES)
        package_mie._NODES_PER_E = 2 * saved[0]
        package_mie._PANEL_NODES = 2 * saved[1]
        try:
            two = _make(kind, params, m)
        finally:
            package_mie._NODES_PER_E, package_mie._PANEL_NODES = saved
        above = one.angles_deg > 0.1
        phase_rel = float(np.max(np.abs(one.phase_values[above]
                                        / two.phase_values[above] - 1)))
        rows.append({
            "distribution": name, "law": one.inputs["law"],
            "refractive_index": f"{m}",
            "nodes": one.inputs["nodes"], "nodes_doubled": two.inputs["nodes"],
            "ext": f"{one.extinction_cross_section_um2:.10e}",
            "ext_doubled": f"{two.extinction_cross_section_um2:.10e}",
            "sca": f"{one.scattering_cross_section_um2:.10e}",
            "sca_doubled": f"{two.scattering_cross_section_um2:.10e}",
            "g": f"{one.asymmetry_factor:.10f}",
            "g_doubled": f"{two.asymmetry_factor:.10f}",
            "phase_largest_rel_diff_above_0.1deg": f"{phase_rel:.3e}",
            "table_mean_cosine": f"{one.mean_cosine():.10f}",
            "table_cumulative_180": f"{float(one.cumulative(180.0)):.15f}",
            "table_backscatter_ratio": f"{one.backscatter_ratio:.10e}",
            "series_backscatter_ratio":
                f"{_series_backscatter(one, kind, params, m):.10e}"})
        print(rows[-1], flush=True)
    return rows


def _mie_4():
    return package_mie.mie_junge(pu.WAVELENGTH, **MIE_4)


def case(w: int, sun: float, particles=None) -> list[dict]:
    """Check 4 for one water and sun; ``particles`` another
    MieScattering-like result (a SpheroidScattering, DECISIONS.md section
    188's check 5) in place of the Mie one."""
    mie = _mie_4() if particles is None else particles
    m = mie.matrix
    table = tuple(np.asarray(x, dtype=float) for x in
                  (m.angles_deg, m.f12, m.f22, m.f33, m.f34, m.f44))
    name, a, b = pu.WATERS[w]
    layers = [(0.0, a, b, mie, table)]
    base = (SEED if particles is None else 188) * 1000 + 100 * w + int(sun)
    out = {}
    for polarised in (True, False):
        runs = np.array([pu.run(None, None, sun, base + 1000 * k + (
            0 if polarised else 500), PHOTONS, polarised=polarised,
            layers=layers) for k in range(BATCHES)])
        out[polarised] = (runs.mean(0),
                          runs.std(0, ddof=1) / math.sqrt(BATCHES))
    bw = float(jerlov.pure_water_scattering(pu.WAVELENGTH,
                                            salinity_psu=pu.SALINITY))
    common = dict(pure_water_b=bw, salinity_psu=pu.SALINITY,
                  phase_function=mie, cut_deg=pu.CUT,
                  refractive_index=pu.N_WATER, sun_zenith_deg=sun,
                  depth_m=math.inf, bottom_albedo=None,
                  depths_m=list(pu.DEPTHS), slab_m=0.1, zenith_step_deg=90.0,
                  azimuth_step_deg=180.0, photons=PKG_PHOTONS,
                  batches=BATCHES, wind="flat", surface_facets=None)
    vec = jerlov.monte_carlo_light_field(a, b, pu.WAVELENGTH, seed=base,
                                         polarisation=m, **common)
    sca = jerlov.monte_carlo_light_field(a, b, pu.WAVELENGTH,
                                         seed=base + 50, polarisation=None,
                                         **common)
    (mv, sv), (ms, ss) = out[True], out[False]
    rows = []
    for k, depth in enumerate(pu.DEPTHS):
        rows.append(dict(
            water=name, sun=sun, depth=depth,
            I=f"{mv[0, k]:.8e}", I_se=f"{sv[0, k]:.2e}",
            Q=f"{mv[1, k]:.8e}", Q_se=f"{sv[1, k]:.2e}",
            U=f"{mv[2, k]:.8e}", U_se=f"{sv[2, k]:.2e}",
            pkg_I=f"{vec.lu[k]:.8e}", pkg_I_se=f"{vec.lu_se[k]:.2e}",
            pkg_Q=f"{vec.lu_q[k]:.8e}", pkg_Q_se=f"{vec.lu_q_se[k]:.2e}",
            pkg_U=f"{vec.lu_u[k]:.8e}", pkg_U_se=f"{vec.lu_u_se[k]:.2e}",
            scalar_I=f"{ms[0, k]:.8e}", scalar_I_se=f"{ss[0, k]:.2e}",
            pkg_scalar=f"{sca.lu[k]:.8e}",
            pkg_scalar_se=f"{sca.lu_se[k]:.2e}"))
    print(name, sun, flush=True)
    return rows


def _write(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def merge(path, parts):
    rows = []
    for part in parts:
        with open(part, newline="") as f:
            rows.extend(csv.DictReader(f))
    order = {w[0]: i for i, w in enumerate(pu.WATERS)}
    rows.sort(key=lambda r: (order[r["water"]], float(r["sun"]),
                             float(r["depth"])))
    _write(path, rows)


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["sums"]:
        _write(args[1], sums())
    elif args[:1] == ["--case"]:
        _write(args[3], case(int(args[1]), float(args[2])))
    elif args[:1] == ["--merge"]:
        merge(args[1], args[2:])
    else:
        sys.exit(__doc__)
