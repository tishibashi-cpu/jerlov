"""Raman light deep in Loisel et al.'s (2023) HydroLight runs
(DECISIONS.md section 163; a report, no pass mark).

Reads the user's copies of ``Hydrolight100.nc`` and
``Hydrolight100_profile.nc`` (a Raman run, section 162), takes cells where
only Raman light is left at 40-50 m (HydroLight's Kd settled and below 0.8
a), and compares HydroLight's Kd over 45-50 m with the decay the light
exciting it predicts: Walrafen's four Gaussians in the wavenumber shift
(HydroLight Technical Note 10; L&W Table 5.3), b_R ~ (488/lambda')^5.5,
the file's Ed(0+), and K_inf from section 162's band method on
HydroLight's quads.

    python tools/loisel2023_raman.py DATABASE_DIR OUT.csv
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from loisel2023_check import k_inf, transfers  # noqa: E402

#: (weight, centre per cm, full width at half maximum per cm).
WALRAFEN = ((0.41, 3250.0, 210.0), (0.39, 3425.0, 175.0),
            (0.10, 3530.0, 140.0), (0.10, 3625.0, 140.0))
SHIFTS = np.arange(2900.0, 4000.0, 10.0)
EXPONENT = 5.5
SEED, CELLS = 163, 100
SETTLED = 0.002
RAMAN_ONLY = 0.8
MEAN_SHIFT = sum(w * c for w, c, _ in WALRAFEN)


def walrafen(kappa):
    return sum(w * np.exp(-4 * math.log(2) * (kappa - c) ** 2 / fw ** 2) / fw
               for w, c, fw in WALRAFEN)


def exciting(lam, kappa):
    return 1e7 / (1e7 / lam + kappa)


def rows(database: str) -> list[dict]:
    import h5py
    f = h5py.File(os.path.join(database, "Hydrolight100.nc"), "r")
    wl = f["Lambda"][:].astype(float)
    a, b, bnw, bph, bd, ed0 = (f[k][:].astype(float)
                               for k in ("a", "b", "bnw", "bph", "bd", "Ed_0+"))
    bw = b - bnw
    p = h5py.File(os.path.join(database, "Hydrolight100_profile.nc"), "r")
    z = p["z"][:]
    e40, e45, e50 = (p["Ed_z"][int(np.where(z == d)[0][0])].astype(float)
                     for d in (40.0, 45.0, 50.0))
    with np.errstate(all="ignore"):
        k_a = np.log(e40 / e45) / 5.0
        k_b = np.log(e45 / e50) / 5.0
    raman = (np.isfinite(k_a) & np.isfinite(k_b) & (e50 > 0)
             & (np.abs(k_a / k_b - 1) < SETTLED) & (k_b < RAMAN_ONLY * a))
    t = transfers()["hydrolight"]

    def k_at(s, lam):
        def g(arr):
            return float(np.interp(lam, wl, arr[s]))
        return k_inf(t, g(a), g(bw), g(bph), g(bd))

    cells = [(int(s), int(i)) for s, i in np.argwhere(raman)
             if exciting(wl[i], SHIFTS[-1]) >= wl[0]]
    order = np.random.default_rng(SEED).permutation(len(cells))
    weights = walrafen(SHIFTS)
    out = []
    for q in order[:CELLS]:
        s, i = cells[q]
        lam = float(wl[i])
        here = k_at(s, lam)
        lp = exciting(lam, SHIFTS)
        ks = np.array([k_at(s, x) for x in lp])
        w = (weights * (488.0 / lp) ** EXPONENT * np.interp(lp, wl, ed0[s])
             / np.maximum(here - ks, 1e-6))

        def r(depth):
            return float(np.sum(w * np.exp(-ks * depth)))
        predicted = math.log(r(45.0) / r(50.0)) / 5.0
        below = np.where(ks <= k_b[s, i])[0]
        shift = float(SHIFTS[below[0]]) if len(below) else float("nan")
        out.append(dict(
            scenario=s, wavelength=f"{lam:g}", a=f"{a[s, i]:.6g}",
            kd_40_45=f"{k_a[s, i]:.6g}", kd_45_50=f"{k_b[s, i]:.6g}",
            kd_model=f"{predicted:.6g}",
            ratio=f"{k_b[s, i] / predicted:.5f}",
            k_inf_3250=f"{k_at(s, exciting(lam, 3250.0)):.6g}",
            k_inf_mean=f"{k_at(s, exciting(lam, MEAN_SHIFT)):.6g}",
            k_inf_3625=f"{k_at(s, exciting(lam, 3625.0)):.6g}",
            k_inf_min=f"{ks.min():.6g}",
            effective_shift=f"{shift:g}"))
        print(out[-1], flush=True)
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
