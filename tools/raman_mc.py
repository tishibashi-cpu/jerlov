"""Raman scattering in a Monte Carlo, against Mobley et al.'s (1993)
problem 7: DECISIONS.md section 153.

    C. D. Mobley, B. Gentili, H. R. Gordon, Z. Jin, G. W. Kattawar,
    A. Morel, P. Reinersman, K. Stamnes and R. H. Stavn (1993),
    "Comparison of numerical models for computing underwater light
    fields", Appl. Opt. 32(36), 7484-7504, doi:10.1364/AO.32.007484.

Problem 7 (p. 7493) and Table 6 (p. 7497) are transcribed below from the
page images. Pure sea water is lit at 417 nm by the sun at 60 degrees
through a flat surface; every Raman-scattered photon is shifted to 486
nm, where Ed and Eu are tallied at 0 (just below the surface), 50 and
100 m.

    python tools/raman_mc.py OUT.csv

The transport is written here, with numpy only, and does not use the
package's engine; measure 1 of section 153 checks the 417 nm light
against that engine (``jerlov.monte_carlo._simulate``).

This is a tool for the comparison, not part of the package.
"""

from __future__ import annotations

import csv
import math
import sys

import numpy as np

N_WATER = 1.340
SUN_DEG = 60.0
EXCITATION_NM, EMISSION_NM = 417, 486
#: Smith & Baker's pure sea water as problem 7 gives it, per metre.
A = {417: 0.0156, 486: 0.0188}
B = {417: 0.0063, 486: 0.0032}
#: b_Ram = b_w at the exciting wavelength (section 153), within a_w.
B_RAMAN = B[417]
RHO = 0.17
DEPTHS = (0.0, 50.0, 100.0)
PHOTONS, BATCHES, SEED = 400_000, 10, 1993
ROULETTE, SURVIVE = 1e-4, 0.1

#: Table 6: depth (m) -> (Ed, Eu) for MC1, MC2, MC3 and MC5, W m-2 nm-1
#: for 1 W m-2 nm-1 at 417 nm on a plane normal to the sun.
TABLE6 = {
    0.0: ((0.01875, 0.01874, 0.01739, 0.01873),
          (0.03532, 0.03512, 0.03478, 0.03523)),
    50.0: ((0.02489, 0.02488, 0.02470, 0.02490),
           (0.01034, 0.01042, 0.01027, 0.01039)),
    100.0: ((0.01136, 0.01136, 0.01123, 0.01138),
            (0.00287, 0.00296, 0.00292, 0.00296)),
}


def fresnel(mu, n1, n2):
    """Unpolarised reflectance for light meeting the surface at cosine mu
    in a medium of index n1; 1 beyond the critical angle."""
    mu = np.abs(mu)
    sin_t = n1 / n2 * np.sqrt(np.maximum(0.0, 1 - mu ** 2))
    total = sin_t >= 1
    cos_t = np.sqrt(np.maximum(0.0, 1 - sin_t ** 2))
    rs = ((n1 * mu - n2 * cos_t) / (n1 * mu + n2 * cos_t)) ** 2
    rp = ((n1 * cos_t - n2 * mu) / (n1 * cos_t + n2 * mu)) ** 2
    return np.where(total, 1.0, 0.5 * (rs + rp))


def cos_from(gamma, rng, n):
    """Cosines drawn from a density proportional to 1 + gamma cos^2 (the
    Rayleigh phase function is gamma = 1, Eq. (9) is (1-rho)/(1+3rho)),
    by rejection."""
    out = np.empty(n)
    todo = np.arange(n)
    while todo.size:
        mu = 2 * rng.random(todo.size) - 1
        keep = rng.random(todo.size) * (1 + gamma) < 1 + gamma * mu ** 2
        out[todo[keep]] = mu[keep]
        todo = todo[~keep]
    return out


def turn(u, cos_t, rng):
    """Turn the unit vectors u (3, n) by angles of cosine cos_t, at a
    uniform azimuth."""
    phi = 2 * math.pi * rng.random(cos_t.size)
    sin_t = np.sqrt(np.maximum(0.0, 1 - cos_t ** 2))
    ux, uy, uz = u
    near = np.abs(uz) > 0.99999
    den = np.sqrt(np.maximum(1e-300, 1 - uz ** 2))
    nx = np.where(near, sin_t * np.cos(phi),
                  sin_t * (ux * uz * np.cos(phi) - uy * np.sin(phi)) / den
                  + ux * cos_t)
    ny = np.where(near, sin_t * np.sin(phi),
                  sin_t * (uy * uz * np.cos(phi) + ux * np.sin(phi)) / den
                  + uy * cos_t)
    nz = np.where(near, np.sign(uz) * cos_t,
                  -sin_t * np.cos(phi) * den + uz * cos_t)
    v = np.array([nx, ny, nz])
    return v / np.linalg.norm(v, axis=0)


def transport(z, u, w, a, b, rng, *, emit=None):
    """Follow photons at depths z (positive down), directions u, weights
    w (changed in place), in water of absorption a and scattering b
    (Rayleigh). Returns the
    plane irradiances Ed, Eu and the scalar irradiance E0 at DEPTHS, per
    photon weight. With ``emit`` = b_Ram, also returns the Raman photons
    started at each collision: (z, u, w) at the new wavelength."""
    c = a + b
    depths = np.array(DEPTHS)
    ed, eu, e0 = (np.zeros(depths.size) for _ in range(3))
    born = []
    gamma = (1 - RHO) / (1 + 3 * RHO)
    while w.size:
        step = -np.log(rng.random(w.size)) / c
        z_new = z + step * u[2]
        # crossings of the planes below the surface (not 0: the surface)
        for k, d in enumerate(depths):
            if d == 0.0:
                continue
            cross = (z - d) * (z_new - d) < 0
            down = cross & (u[2] > 0)
            ed[k] += w[down].sum()
            eu[k] += w[cross & (u[2] < 0)].sum()
            e0[k] += (w[cross] / np.abs(u[2][cross])).sum()
        # reaching the surface from below: the part reflected goes on
        # down from there (a new step is drawn: the path is memoryless)
        top = z_new <= 0
        if top.any():
            r = fresnel(u[2][top], N_WATER, 1.0)
            eu[0] += w[top].sum()
            e0[0] += (w[top] / np.abs(u[2][top])).sum()
            wr = w[top] * r
            ed[0] += wr.sum()
            e0[0] += (wr / np.abs(u[2][top])).sum()
            w[top] = wr
            z_new[top] = 0.0
            u[2][top] = -u[2][top]
        z = z_new
        hit = ~top
        if emit is not None and hit.any():
            n = int(hit.sum())
            born.append((z[hit].copy(),
                         turn(u[:, hit], cos_from(gamma, rng, n), rng),
                         w[hit] * emit / c))
        if hit.any():
            n = int(hit.sum())
            w[hit] *= b / c
            u[:, hit] = turn(u[:, hit], cos_from(1.0, rng, n), rng)
        low = w < ROULETTE
        lucky = rng.random(w.size) < SURVIVE
        w = np.where(low, np.where(lucky, w / SURVIVE, 0.0), w)
        keep = w > 0
        z, u, w = z[keep], u[:, keep], w[keep]
    raman = None
    if emit is not None:
        raman = (np.concatenate([p[0] for p in born]),
                 np.concatenate([p[1] for p in born], axis=1),
                 np.concatenate([p[2] for p in born]))
    return ed, eu, e0, raman


def batch(seed, photons=PHOTONS):
    """One batch: (Ed, Eu, E0) at 417 and at 486 nm, per unit irradiance on
    a plane normal to the sun."""
    rng = np.random.default_rng(seed)
    mu_air = math.cos(math.radians(SUN_DEG))
    t = 1 - float(fresnel(np.array([mu_air]), 1.0, N_WATER)[0])
    sin_w = math.sin(math.radians(SUN_DEG)) / N_WATER
    u = np.tile(np.array([[sin_w], [0.0], [math.sqrt(1 - sin_w ** 2)]]),
                (1, photons))
    w = np.full(photons, t)
    ex = transport(np.zeros(photons), u, w.copy(), A[417], B[417], rng,
                   emit=B_RAMAN)
    z, u2, w2 = ex[3]
    em = transport(z, u2, w2, A[486], B[486], rng)
    scale = mu_air / photons
    # E0 by the plane crossings counts the light just below the surface,
    # the beam going in included, at 0
    e0_in = w.sum() / math.sqrt(1 - sin_w ** 2)
    return {
        "ed417": (ex[0] + np.array([w.sum(), 0, 0])) * scale,
        "e0_417": (ex[2] + np.array([e0_in, 0, 0])) * scale,
        "ed486": em[0] * scale, "eu486": em[1] * scale,
        "e0_486": em[2] * scale}


def engine_417(photons=PHOTONS):
    """Measure 1: the package's engine for the 417 nm light, Ed and E0 at
    50 and 100 m (per unit irradiance on a plane normal to the sun)."""
    from mobley1993_benchmark import rayleigh

    from jerlov import monte_carlo as mc
    ray = rayleigh()
    out = [mc._simulate(A[417], B[417], B[417], ray, ray, SUN_DEG,
                        SEED + 100 + k, photons=photons,
                        depths=np.array([50.0, 100.0]), half_slab=0.5,
                        n_water=N_WATER, d_zenith=5.0, d_azimuth=45.0)
           for k in range(BATCHES)]
    scale = math.cos(math.radians(SUN_DEG))
    ed = np.array([r["ed"] for r in out]) * scale
    e0 = np.array([r["e0"] for r in out]) * scale
    return ed, e0


def main(path: str) -> None:
    runs = [batch(SEED + k) for k in range(BATCHES)]

    def mean_se(key):
        v = np.array([r[key] for r in runs])
        return v.mean(axis=0), v.std(axis=0, ddof=1) / math.sqrt(BATCHES)

    rows = []
    agree = 0
    for name, key, col in (("Ed", "ed486", 0), ("Eu", "eu486", 1)):
        x, se = mean_se(key)
        for k, d in enumerate(DEPTHS):
            models = np.array(TABLE6[d][col])
            m, s = models.mean(), models.std(ddof=1)
            ok = abs(x[k] - m) <= 2 * s + 3 * se[k] + 0.005 * m
            agree += ok
            rows.append({"wavelength_nm": EMISSION_NM, "depth_m": d,
                         "quantity": name, "jerlov": f"{x[k]:.6e}",
                         "jerlov_se": f"{se[k]:.2e}",
                         "table6_mean": f"{m:.6e}", "table6_sd": f"{s:.2e}",
                         "agrees": int(ok)})
    ed_e, e0_e = engine_417()
    checks = 0
    for name, key, eng in (("Ed", "ed417", ed_e), ("E0", "e0_417", e0_e)):
        x, se = mean_se(key)
        em = eng.mean(axis=0)
        ese = eng.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        for j, d in enumerate((50.0, 100.0)):
            k = DEPTHS.index(d)
            ok = abs(x[k] - em[j]) <= 3 * math.hypot(se[k], ese[j])
            checks += ok
            rows.append({"wavelength_nm": EXCITATION_NM, "depth_m": d,
                         "quantity": name, "jerlov": f"{x[k]:.6e}",
                         "jerlov_se": f"{se[k]:.2e}",
                         "engine": f"{em[j]:.6e}", "engine_se": f"{ese[j]:.2e}",
                         "agrees": int(ok)})
    fields = ["wavelength_nm", "depth_m", "quantity", "jerlov", "jerlov_se",
              "table6_mean", "table6_sd", "engine", "engine_se", "agrees"]
    with open(path, "w", newline="") as f:
        out = csv.DictWriter(f, fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    for r in rows:
        print(r)
    print(f"Table 6: {agree} of 6 agree; the engine at 417 nm: {checks} of 4")


if __name__ == "__main__":
    main(sys.argv[1])
