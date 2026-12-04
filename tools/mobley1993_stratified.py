"""Problem 3 of Mobley et al. (1993), stratified water, by a Monte Carlo
of its own: DECISIONS.md section 164.

    C. D. Mobley, B. Gentili, H. R. Gordon, Z. Jin, G. W. Kattawar,
    A. Morel, P. Reinersman, K. Stamnes and R. H. Stavn (1993),
    "Comparison of numerical models for computing underwater light
    fields", Appl. Opt. 32(36), 7484-7504, doi:10.1364/AO.32.007484.

The package's engine has one homogeneous water. Here the inherent optical
properties vary continuously with depth, Eqs. (6) to (8) (p. 7492, read
from the page image): a chlorophyll profile C(z) = C0 + h / (s sqrt(2 pi))
exp(-(z - z_max)^2 / (2 s^2)), particles a_p = 0.04 C^0.602 and
b_p = 0.33 C^0.620, pure sea water a_w = 0.0257 and b_w = 0.0029 per
metre, and the phase function Eq. (5), b_w / b times the Rayleigh
function Eq. (3) plus b_p / b times Table 2's.

The profile is not cut into layers. Free paths are drawn with the largest
c anywhere, C_MAX, and a path's end is a real collision with probability
c(z) / C_MAX, else the photon goes on unchanged (the null-collision, or
delta-tracking, method), which is exact for any profile. At a real
collision the weight is multiplied by b(z) / c(z) and the phase function
is the water's with probability b_w / b(z), else the particles'.

Ed counts the weight crossing each depth downwards; Eou the path length
of upward light within HALF_SLAB of it, as the engine does; Lu, the
radiance looking straight down, a collision estimator: each real
collision below the depth sends towards straight up the weight times the
phase function there, attenuated by exp(-(tau(z) - tau(depth))) with tau
the optical depth, tabulated on a fine grid. The surface is flat with
n = 1.340, the sun 60 degrees from the zenith, no sky, the water
infinitely deep (Table 3, p. 7493); the values are per 1 W m-2 nm-1 on a
plane normal to the sun, as in Table 5 (p. 7496).

    python tools/mobley1993_stratified.py OUT.csv           # problem 3
    python tools/mobley1993_stratified.py OUT.csv --check   # check 1

``--check`` runs the same code on homogeneous water (C = C0 at every
depth) with C_MAX doubled, so that half the collisions drawn are null,
beside the package's engine on the same water.

This is a tool for the comparison, not part of the package.
"""

from __future__ import annotations

import csv
import math
import sys

import numpy as np

from jerlov import monte_carlo as mc

import mobley1993_benchmark as bench

N_WATER = bench.N_WATER
SUN = 60.0
PHOTONS, BATCHES, SEED = 100_000, 10, 1641
HALF_SLAB = 0.1
DEPTHS = (5.0, 25.0, 60.0)
#: Just below the surface, then about the 1 percent level of Ed.
LEVELS = (0.001, 19.0, 20.0, 21.0, 22.0, 23.0)

#: Eqs. (7b) to (7e) and (8a), (8b).
C0, S, Z_MAX, H = 0.2, 9.0, 17.0, 144.0
A_W, B_W = 0.0257, 0.0029

#: Table 5, problem 3 (N = 6): depth in metres -> ((Ed, Eou, Lu), s/x).
TABLE5 = {5.0: ((2.30e-1, 4.34e-2, 3.13e-3), (0.006, 0.025, 0.054)),
          25.0: ((1.62e-3, 2.86e-4, 2.12e-5), (0.028, 0.038, 0.061)),
          60.0: ((5.23e-5, 5.13e-6, 3.57e-7), (0.071, 0.036, 0.434))}

#: The optical depth is tabulated to this depth on this step; below it the
#: water is C0's to within 1e-12 of its c.
GRID_DEPTH, GRID_STEP = 300.0, 0.001


def chlorophyll(z, h=H):
    """Eq. (7a), mg m-3."""
    z = np.asarray(z, dtype=float)
    return C0 + h / (S * math.sqrt(2 * math.pi)) * np.exp(
        -0.5 * ((z - Z_MAX) / S) ** 2)


def iops(z, h=H):
    """a and b per metre at depth z by Eqs. (6) and (8)."""
    c = chlorophyll(z, h)
    return A_W + 0.04 * c ** 0.602, B_W + 0.33 * c ** 0.620


class Water:
    """The profile, its optical depth and the largest c."""

    def __init__(self, h=H, majorant=1.0):
        self.h = h
        self.grid = np.arange(0.0, GRID_DEPTH + GRID_STEP / 2, GRID_STEP)
        a, b = iops(self.grid, h)
        c = a + b
        self.tau = np.concatenate(
            [[0.0], np.cumsum(0.5 * (c[1:] + c[:-1]) * GRID_STEP)])
        self.c_deep = float(c[-1])
        self.c_max = majorant * float(c.max()) * (1 + 1e-9)

    def at(self, z):
        return iops(z, self.h)

    def optical_depth(self, z):
        z = np.asarray(z, dtype=float)
        inside = np.interp(z, self.grid, self.tau)
        return np.where(z > GRID_DEPTH, self.tau[-1]
                        + (z - GRID_DEPTH) * self.c_deep, inside)


def simulate(water, seed, photons, depths=DEPTHS, particles=None, ray=None):
    """One batch: Ed, Eou and Lu at ``depths`` per unit planar
    irradiance just above the surface (the engine's convention)."""
    rng = np.random.default_rng(seed)
    depths = np.asarray(depths, dtype=float)
    mu_air = math.cos(math.radians(SUN))
    weight = np.full(photons, 1 - float(mc._fresnel(np.array([mu_air]),
                                                    1.0, N_WATER)[0]))
    sin_w = math.sqrt(1 - mu_air ** 2) / N_WATER
    ux = np.full(photons, sin_w)
    uy = np.zeros(photons)
    uz = np.full(photons, math.sqrt(1 - sin_w ** 2))
    z = np.zeros(photons)
    ed, e0u, lu = (np.zeros(depths.size) for _ in range(3))
    tau_k = water.optical_depth(depths)
    alive = np.arange(photons)
    while alive.size:
        i = alive
        mu = uz[i]
        step = -np.log(1.0 - rng.random(i.size)) / water.c_max
        z0 = z[i]
        z1 = z0 + step * mu
        surfaced = z1 < 0
        z1 = np.where(surfaced, 0.0, z1)
        step = np.where(surfaced, z0 / np.maximum(-mu, 1e-12), step)
        lo, hi = np.minimum(z0, z1), np.maximum(z0, z1)
        for k, zk in enumerate(depths):
            dz = np.clip(np.minimum(hi, zk + HALF_SLAB)
                         - np.maximum(lo, zk - HALF_SLAB), 0.0, None)
            path = np.minimum(np.where(np.abs(mu) > 1e-9,
                                       dz / np.maximum(np.abs(mu), 1e-9),
                                       step * (dz > 0)), step)
            e0u[k] += np.sum((weight[i] * path)[mu < 0]) / (2 * HALF_SLAB)
            cross = (z0 - zk) * (z1 - zk) < 0
            ed[k] += np.sum(weight[i][cross & (mu > 0)])
        z[i] = z1

        up = i[surfaced]
        weight[up] *= mc._fresnel(uz[up], N_WATER, 1.0)
        uz[up] = -uz[up]

        moved = i[~surfaced]
        a, b = water.at(z[moved])
        real = rng.random(moved.size) < (a + b) / water.c_max
        hit = moved[real]
        a, b = a[real], b[real]
        weight[hit] *= b / (a + b)
        angle = np.arccos(np.clip(-uz[hit], -1.0, 1.0))
        p_up = (B_W * mc._per_sr(ray, angle)
                + (b - B_W) * mc._per_sr(particles, angle)) / b
        tau_hit = water.optical_depth(z[hit])
        for k, zk in enumerate(depths):
            below = z[hit] > zk
            lu[k] += float(np.sum((weight[hit] * p_up)[below] * np.exp(
                -(tau_hit[below] - tau_k[k]))))
        by_water = rng.random(hit.size) < B_W / b
        cos_t = np.empty(hit.size)
        cos_t[by_water] = np.interp(rng.random(int(by_water.sum())),
                                    ray["cdf"], ray["cos"])
        n_part = int((~by_water).sum())
        cos_t[~by_water] = np.interp(rng.random(n_part), particles["cdf"],
                                     particles["cos"])
        ux[hit], uy[hit], uz[hit] = mc._turn(ux[hit], uy[hit], uz[hit],
                                             cos_t, rng)

        weak = alive[weight[alive] < mc._WEIGHT_FLOOR]
        keep = rng.random(weak.size) < 0.1
        weight[weak[keep]] *= 10.0
        weight[weak[~keep]] = 0.0
        alive = alive[weight[alive] > 0]
    return dict(ed=ed / photons, e0u=e0u / photons, lu=lu / photons)


def _summary(per):
    per = np.asarray(per)
    scale = math.cos(math.radians(SUN))
    return (per.mean(axis=0) * scale,
            per.std(axis=0, ddof=1) / math.sqrt(len(per)) * scale)


def run(photons=PHOTONS, batches=BATCHES):
    """Table 5's depths, then Ed at LEVELS for the 1 percent level."""
    particles, ray = bench.table2(), bench.rayleigh()
    water = Water()
    every = DEPTHS + LEVELS
    out = [simulate(water, SEED + k, photons, depths=every,
                    particles=particles, ray=ray) for k in range(batches)]
    rows = []
    for j, zk in enumerate(every):
        mean, se = _summary([[r["ed"][j], r["e0u"][j], r["lu"][j]]
                             for r in out])
        table, spread = TABLE5.get(zk, (None, None))
        for q, name in enumerate(("Ed", "Eou", "Lu")):
            if table is None and name != "Ed":
                continue
            rows.append({
                "depth_m": f"{zk:g}", "quantity": name,
                "jerlov": f"{mean[q]:.6e}", "jerlov_se": f"{se[q]:.2e}",
                "table5": "" if table is None else f"{table[q]:.3e}",
                "table5_s_over_x": "" if table is None
                else f"{spread[q]:.3f}"})
    return rows


def one_percent(rows):
    """The depth where Ed falls to 1 percent of Ed just below the surface
    (at LEVELS[0]), log-linear between LEVELS; the paper reads
    "approximately z = 21 m" (p. 7497) from its Fig. 4."""
    ed = {float(r["depth_m"]): float(r["jerlov"]) for r in rows
          if r["quantity"] == "Ed"}
    zs = np.array(LEVELS[1:])
    ratio = np.log(np.array([ed[z] for z in zs]) / ed[LEVELS[0]])
    return float(np.interp(math.log(0.01), ratio[::-1], zs[::-1]))


def check(photons=PHOTONS, batches=BATCHES):
    """Check 1: homogeneous water (h = 0), C_MAX doubled, beside the
    package's engine on the same water and phase functions."""
    particles, ray = bench.table2(), bench.rayleigh()
    water = Water(h=0.0, majorant=2.0)
    a, b = (float(x) for x in iops(0.0, h=0.0))
    tool = [simulate(water, SEED + 100 + k, photons, particles=particles,
                     ray=ray) for k in range(batches)]
    engine = [mc._simulate(
        a, b, B_W, particles, ray, SUN, SEED + 200 + k, photons=photons,
        depths=np.array(DEPTHS), half_slab=HALF_SLAB, n_water=N_WATER,
        d_zenith=5.0, d_azimuth=45.0) for k in range(batches)]
    rows = []
    for j, zk in enumerate(DEPTHS):
        m1, s1 = _summary([[r["ed"][j], r["e0u"][j], r["lu"][j]]
                           for r in tool])
        m2, s2 = _summary([[r["ed"][j], r["e0u"][j], r["lu"][j]]
                           for r in engine])
        for q, name in enumerate(("Ed", "Eou", "Lu")):
            rows.append({
                "depth_m": f"{zk:g}", "quantity": name,
                "tool": f"{m1[q]:.6e}", "tool_se": f"{s1[q]:.2e}",
                "engine": f"{m2[q]:.6e}", "engine_se": f"{s2[q]:.2e}"})
    return rows


def main(path: str, checking: bool = False) -> None:
    rows = check() if checking else run()
    for r in rows:
        print(r, flush=True)
    if not checking:
        print(f"1 percent of Ed(0-) at {one_percent(rows):.2f} m")
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    args = sys.argv[1:]
    main(args[0], "--check" in args[1:])
