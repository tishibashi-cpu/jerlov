"""K_inf against Loisel et al.'s (2023) HydroLight database
(DECISIONS.md section 162).

Loisel, Jorge, Reynolds & Stramski (2023), Earth Syst. Sci. Data 15,
3711-3731, doi:10.5194/essd-15-3711-2023; the data doi:10.6076/D1630T
(Zenodo record 8180786, CC0), not shipped. The tool reads the user's
copies of ``Hydrolight100.nc`` (the IOPs) and ``Hydrolight100_profile.nc``
(Ed at depth; a Raman run, section 162), picks cells whose deep Kd
elastic light dominates, and compares HydroLight's Kd over 45-50 m with
K_inf from the band method of section 160 (``webbook_check``), on
HydroLight's quads and on 1-degree bands.

The share of light passing between bands is linear in the phase function,
so it is computed once for each part (pure water, phytoplankton,
non-algal particles) and mixed by each cell's scattering coefficients.

    python tools/loisel2023_check.py DATABASE_DIR OUT.csv
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from webbook_check import FINE_EDGES, HYDROLIGHT_EDGES, band_transfer  # noqa: E402

import jerlov  # noqa: E402

#: Zenodo's MD5s of the profile files (record 8180786): 130 = 230 and
#: 160 = 260 (section 162).
PROFILE_MD5 = {
    "100": "b66c07d13e3429d1fd666d17b4de9ae1",
    "130": "9a7a76248ce5d6d1346354628424134c",
    "160": "256c795a751d1195885612d15eebacf2",
    "200": "3abd0f64d9a1d53f792f28bf0d31359f",
    "230": "9a7a76248ce5d6d1346354628424134c",
    "260": "256c795a751d1195885612d15eebacf2",
    "400": "bb3b8295fa4e0a9a31aa04565cc9f84b",
    "430": "09f984e118bb11665039cbad1bf7ba9d",
    "460": "8ee15f34b5f7218f55df9229e438efdb",
}
RAMAN_SHIFT_CM = 3400.0
SEED, CELLS = 162, 200
SETTLED = 0.002
RAMAN_DECAY = 5.0
RAMAN_DEPTH_M = 40.0
#: Pure water's depolarisation ratio, as pure_water_vsf takes it.
WATER_DELTA = 0.09
LAYOUTS = (("hydrolight", HYDROLIGHT_EDGES, 60), ("1deg", FINE_EDGES, 12))


def angles():
    return np.concatenate([np.logspace(-4.0, 0.0, 300, endpoint=False),
                           np.logspace(0.0, math.log10(180.0), 1200)])


def phase_functions(theta):
    """Per sr: pure water, phytoplankton (FF, 0.01), non-algal (FF, 0.018)."""
    c = np.cos(np.radians(theta))
    q = (1 - WATER_DELTA) / (1 + WATER_DELTA)
    water = 3 / (4 * math.pi * (3 + q)) * (1 + q * c * c)
    ph = np.asarray(jerlov.mobley2002_fournier_forand(0.01).phase_function(theta))
    nap = np.asarray(jerlov.mobley2002_fournier_forand(0.018).phase_function(theta))
    return water, ph, nap


def transfers():
    """For each layout: (the three parts' band transfer, mean cosines)."""
    theta = angles()
    parts = phase_functions(theta)
    out = {}
    for name, edges, n_mu in LAYOUTS:
        ps = []
        for per_sr in parts:
            p, mean_mu = band_transfer(edges, theta, per_sr, n_mu)
            ps.append(p)
        out[name] = (ps, mean_mu)
    return out


def k_inf(t, a, bw, bph, bd) -> float:
    ps, mean_mu = t
    b = bw + bph + bd
    p = (bw * ps[0] + bph * ps[1] + bd * ps[2]) / b
    matrix = (a + b) * np.eye(len(mean_mu)) - b * p
    values = np.linalg.eigvals(matrix / mean_mu[:, None])
    real = values.real[(np.abs(values.imag) < 1e-9) & (values.real > 0)]
    return float(real.min())


def exciting_index(wavelengths, i):
    lam = float(wavelengths[i])
    exc = 1e7 / (1e7 / lam + RAMAN_SHIFT_CM)
    k = int(np.argmin(np.abs(wavelengths - exc)))
    return k if abs(wavelengths[k] - exc) <= 2.5 else None


def rows(database: str) -> list[dict]:
    import h5py
    f = h5py.File(os.path.join(database, "Hydrolight100.nc"), "r")
    wl = f["Lambda"][:].astype(float)
    a, b, bnw, bph, bd = (f[k][:].astype(float)
                          for k in ("a", "b", "bnw", "bph", "bd"))
    bw = b - bnw
    p = h5py.File(os.path.join(database, "Hydrolight100_profile.nc"), "r")
    z = p["z"][:]
    e40, e45, e50 = (p["Ed_z"][int(np.where(z == d)[0][0])].astype(float)
                     for d in (40.0, 45.0, 50.0))
    with np.errstate(all="ignore"):
        k_a = np.log(e40 / e45) / 5.0
        k_b = np.log(e45 / e50) / 5.0
    settled = (np.isfinite(k_a) & np.isfinite(k_b) & (e50 > 0)
               & (np.abs(k_a / k_b - 1) < SETTLED))
    cells = [(int(s), int(i)) for s, i in np.argwhere(settled)
             if exciting_index(wl, i) is not None]
    t = transfers()
    order = np.random.default_rng(SEED).permutation(len(cells))
    out = []
    for q in order:
        s, i = cells[q]
        e = exciting_index(wl, i)
        here = (a[s, i], bw[s, i], bph[s, i], bd[s, i])
        there = (a[s, e], bw[s, e], bph[s, e], bd[s, e])
        k = k_inf(t["hydrolight"], *here)
        k_exc = k_inf(t["hydrolight"], *there)
        if (k_exc - k) * RAMAN_DEPTH_M < RAMAN_DECAY:
            continue
        fine = k_inf(t["1deg"], *here)
        out.append(dict(
            scenario=s, wavelength=f"{wl[i]:g}", exciting=f"{wl[e]:g}",
            a=f"{here[0]:.6g}", b_water=f"{here[1]:.6g}",
            b_phytoplankton=f"{here[2]:.6g}", b_nonalgal=f"{here[3]:.6g}",
            a_exc=f"{there[0]:.6g}", b_water_exc=f"{there[1]:.6g}",
            b_phytoplankton_exc=f"{there[2]:.6g}",
            b_nonalgal_exc=f"{there[3]:.6g}",
            kd_40_45=f"{k_a[s, i]:.6g}", kd_45_50=f"{k_b[s, i]:.6g}",
            k_inf_quads=f"{k:.6g}", k_inf_exc_quads=f"{k_exc:.6g}",
            k_inf_1deg=f"{fine:.6g}",
            ratio_quads=f"{k / k_b[s, i]:.5f}",
            ratio_1deg=f"{fine / k_b[s, i]:.5f}"))
        if len(out) == CELLS:
            break
    return out


def main(database: str, path: str) -> None:
    table = rows(database)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
