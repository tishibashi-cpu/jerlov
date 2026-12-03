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
    python tools/raman_mc.py --question7 OUT.csv
    python tools/raman_mc.py --question7-chain OUT.csv

The second form takes OPEN_QUESTIONS.md question 7's case (pure water,
Raman light at 600, 675 and 700 nm under Gregg & Carder's sun at 30
degrees) to 10, 20 and 30 m, beside Marshall & Smith's (1990) two-stream
figures from ``examples/jerlov_kd_below_pure_water.py``: DECISIONS.md
section 154.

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


def transport(z, u, w, a, b, rng, *, emit=None, sigma=None, gamma=1.0,
              depths=DEPTHS):
    """Follow photons at depths z (positive down), directions u, weights
    w (changed in place), in water of absorption a and scattering b, with
    a phase function proportional to 1 + gamma cos^2 (Rayleigh's by
    default). Returns the plane irradiances Ed, Eu and the scalar
    irradiance E0 at ``depths``, per photon weight. With ``emit`` = b_Ram,
    also returns the Raman photons started at each collision: (z, u, w) at
    the new wavelength.

    Paths are drawn by the collision rate ``sigma`` (c by default) and the
    weight carries exp(-(c - sigma) s) between collisions (DECISIONS.md
    section 154); with sigma = c nothing of it is computed."""
    c = a + b
    sigma = c if sigma is None else sigma
    thin = sigma != c
    depths = np.array(depths)
    ed, eu, e0 = (np.zeros(depths.size) for _ in range(3))
    born = []
    gamma_raman = (1 - RHO) / (1 + 3 * RHO)
    while w.size:
        step = -np.log(rng.random(w.size)) / sigma
        z_new = z + step * u[2]
        # crossings of the planes below the surface (not 0: the surface)
        for k, d in enumerate(depths):
            if d == 0.0:
                continue
            cross = (z - d) * (z_new - d) < 0
            wc = w
            if thin and cross.any():
                wc = w.copy()
                wc[cross] *= np.exp(-(c - sigma) * (d - z[cross])
                                    / u[2][cross])
            down = cross & (u[2] > 0)
            ed[k] += wc[down].sum()
            eu[k] += wc[cross & (u[2] < 0)].sum()
            e0[k] += (wc[cross] / np.abs(u[2][cross])).sum()
        # reaching the surface from below: the part reflected goes on
        # down from there (a new step is drawn: the path is memoryless)
        top = z_new <= 0
        if top.any():
            if thin:
                w[top] *= np.exp(-(c - sigma) * z[top] / -u[2][top])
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
        if thin and hit.any():
            w[hit] *= np.exp(-(c - sigma) * step[hit])
        if emit is not None and hit.any():
            n = int(hit.sum())
            born.append((z[hit].copy(),
                         turn(u[:, hit], cos_from(gamma_raman, rng, n), rng),
                         w[hit] * emit / sigma))
        if hit.any():
            n = int(hit.sum())
            w[hit] *= b / sigma
            u[:, hit] = turn(u[:, hit], cos_from(gamma, rng, n), rng)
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



# --- question 7 (DECISIONS.md section 154) ---------------------------------

Q7_DEPTHS = (0.0, 10.0, 20.0, 30.0)
Q7_SUN_DEG = 30.0
Q7_CENTRES = (600.0, 675.0, 700.0)
Q7_SOURCES = ("smith1981", "pope1997")
Q7_PHOTONS, Q7_SEED = 400_000, 1990


def _example():
    import pathlib
    import runpy
    path = (pathlib.Path(__file__).resolve().parent.parent / "examples"
            / "jerlov_kd_below_pure_water.py")
    return runpy.run_path(str(path), run_name="raman_mc")


def q7_batch(emitted, source, seed, ex, caught, photons=Q7_PHOTONS):
    """Ed at Q7_DEPTHS of the sun's own light at ``emitted`` nm and of the
    Raman light excited from it, per unit Ed of the sun's light just below
    the surface (both beams refracted alike)."""
    import jerlov
    rng = np.random.default_rng(seed)
    lp = ex["exciting_nm"](emitted)
    both = np.array([emitted, lp])
    a, ap = ex["aw"](both, source, caught)
    bb, bbp = jerlov.pure_water_backscattering(both, salinity_psu=35.0)
    b, bp = 2 * bb, 2 * bbp
    delta = 0.09
    gamma = (1 - delta) / (1 + delta)
    grid = np.arange(350.0, 701.0)
    sky = np.asarray(jerlov.gregg1990_irradiance(grid, **ex["SKY"]).below)
    ratio = float(np.interp(lp, grid, sky) / np.interp(emitted, grid, sky))
    mu_air = math.cos(math.radians(Q7_SUN_DEG))
    t = 1 - float(fresnel(np.array([mu_air]), 1.0, N_WATER)[0])
    sin_w = math.sin(math.radians(Q7_SUN_DEG)) / N_WATER
    mu_w = math.sqrt(1 - sin_w ** 2)

    def beam(weight):
        u = np.tile(np.array([[sin_w], [0.0], [mu_w]]), (1, photons))
        return np.zeros(photons), u, np.full(photons, weight)

    z, u, w = beam(t)
    sun = transport(z, u, w.copy(), float(a), float(b), rng,
                    sigma=float(b), gamma=gamma, depths=Q7_DEPTHS)
    z, u, w = beam(t * ratio)
    ex_run = transport(z, u, w.copy(), float(ap), float(bp), rng,
                       emit=ex["RAMAN_B"], gamma=gamma, depths=Q7_DEPTHS)
    z2, u2, w2 = ex_run[3]
    ram = transport(z2, u2, w2, float(a), float(b), rng, sigma=float(b),
                    gamma=gamma, depths=Q7_DEPTHS)
    # Ed just below the surface: the beam going in, and what the surface
    # sends back down
    sun_ed = sun[0] + np.array([photons * t, 0, 0, 0])
    norm = photons * t
    return sun_ed / norm, ram[0] / norm


def q7_once(emitted, source, depth, ex, caught):
    """A check found after the first run (DECISIONS.md section 154): the
    Raman light's Ed at ``depth`` over the sun's, in the same case, with
    no elastic scattering and no surface below: the Raman light is
    emitted by Eq. (9) about the refracted beam's direction where the
    beam's scalar irradiance excites it, and reaches the depth unscattered
    (an exponential integral over directions)."""
    import jerlov
    from jerlov._data import trapezoid
    lp = ex["exciting_nm"](emitted)
    both = np.array([emitted, lp])
    a, ap = ex["aw"](both, source, caught)
    bb, bbp = jerlov.pure_water_backscattering(both, salinity_psu=35.0)
    c, cp = float(a + 2 * bb), float(ap + 2 * bbp)
    grid = np.arange(350.0, 701.0)
    sky = np.asarray(jerlov.gregg1990_irradiance(grid, **ex["SKY"]).below)
    ratio = float(np.interp(lp, grid, sky) / np.interp(emitted, grid, sky))
    sin_w = math.sin(math.radians(Q7_SUN_DEG)) / N_WATER
    mu_w = math.sqrt(1 - sin_w ** 2)
    g = (1 - RHO) / (1 + 3 * RHO)
    mu = np.linspace(1e-6, 1.0, 4001)
    # cos^2 of the angle to the beam, averaged over azimuth
    cos2 = mu ** 2 * mu_w ** 2 + (1 - mu ** 2) * (1 - mu_w ** 2) / 2
    weight = (1 + g * cos2) / (1 + g / 3)
    zp = np.linspace(0.0, depth, 4001)
    source_z = ex["RAMAN_B"] * ratio * np.exp(-cp * zp / mu_w) / mu_w
    e2 = trapezoid(weight[None, :] * np.exp(
        -(c * (depth - zp))[:, None] / mu[None, :]), mu, axis=1)
    return float(trapezoid(source_z / 2 * e2, zp)
                 / math.exp(-c * depth / mu_w))


def question7(path: str) -> None:
    ex = _example()
    caught: set = set()
    rows = []
    for source in Q7_SOURCES:
        for centre in Q7_CENTRES:
            runs = [q7_batch(centre, source, Q7_SEED + k, ex, caught)
                    for k in range(BATCHES)]
            sun = np.array([r[0] for r in runs])
            ram = np.array([r[1] for r in runs])
            for scale, label in ((1.0, "b_r"),
                                 (ex["RAMAN_HIGHER"], "b_r_plus_35")):
                for j, depth in enumerate(Q7_DEPTHS[1:], start=1):
                    kd0 = -np.log(sun[:, j] / sun[:, 0]) / depth
                    tot = sun + scale * ram
                    kd = -np.log(tot[:, j] / tot[:, 0]) / depth
                    red = 1 - kd / kd0
                    two = ex["raman_kd"](centre, source, caught,
                                         b_r=ex["RAMAN_B"] * scale,
                                         depth_m=depth)
                    r2 = 1 - two["kd"] / two["k"]
                    se = red.std(ddof=1) / math.sqrt(BATCHES)
                    share = (ram[:, j] / sun[:, j]).mean()
                    rows.append({
                        "source": source, "emitted_nm": centre,
                        "exciting_nm": f"{two['exciting']:.1f}",
                        "b_r": label, "depth_m": depth,
                        "kd_without": f"{kd0.mean():.6e}",
                        "kd_with": f"{kd.mean():.6e}",
                        "reduction": f"{red.mean():.6e}",
                        "reduction_se": f"{se:.2e}",
                        "two_stream_k": f"{two['k']:.6e}",
                        "two_stream_kd": f"{two['kd']:.6e}",
                        "two_stream_reduction": f"{r2:.6e}",
                        "raman_over_sun": f"{share:.6e}",
                        "once": f"{q7_once(centre, source, depth, ex, caught):.6e}"})
                    print(source, centre, label, depth,
                          f"MC {red.mean():.4f}+-{se:.4f}  2s {r2:.4f}")
    with open(path, "w", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print("warnings:", sorted(caught))


# --- the two streams taken apart (DECISIONS.md section 155) -----------------

CHAIN_STEPS = ("S1", "S2", "S3", "S4", "S5")


def q7_step(step, emitted, source, depth, ex, caught):
    """The Raman light's Ed at ``depth`` over the sun's own, and the sun's
    Kd, at one step of section 155's chain: S1 is ``q7_once``; each later
    step changes one thing of the one before."""
    import jerlov
    from jerlov._data import trapezoid
    k = CHAIN_STEPS.index(step)
    lp = ex["exciting_nm"](emitted)
    both = np.array([emitted, lp])
    a, ap = (float(v) for v in ex["aw"](both, source, caught))
    bb, bbp = (float(v) for v in jerlov.pure_water_backscattering(
        both, salinity_psu=35.0))
    c, cp = a + 2 * bb, ap + 2 * bbp
    grid = np.arange(350.0, 701.0)
    sky = np.asarray(jerlov.gregg1990_irradiance(grid, **ex["SKY"]).below)
    ratio = float(np.interp(lp, grid, sky) / np.interp(emitted, grid, sky))
    sin_w = math.sin(math.radians(Q7_SUN_DEG)) / N_WATER
    mu_w = math.sqrt(1 - sin_w ** 2)
    zp = np.linspace(0.0, depth, 4001)
    if k < 2:                       # S1, S2: the refracted beam
        source_z = ex["RAMAN_B"] * ratio * np.exp(-cp * zp / mu_w) / mu_w
        kd_sun = c / mu_w
    else:                           # S3 on: straight down, E0 = Ed, K'
        source_z = ex["RAMAN_B"] * ratio * np.exp(-(ap + bbp) * zp)
        kd_sun = a + bb
    if k < 3:                       # S1 to S3: over the directions
        mu = np.linspace(1e-6, 1.0, 4001)
        if k == 0:                  # Eq. (9) about the beam
            g = (1 - RHO) / (1 + 3 * RHO)
            cos2 = mu ** 2 * mu_w ** 2 + (1 - mu ** 2) * (1 - mu_w ** 2) / 2
            weight = (1 + g * cos2) / (1 + g / 3)
        else:                       # S2 on: evenly
            weight = np.ones_like(mu)
        reach = trapezoid(weight[None, :] * np.exp(
            -(c * (depth - zp))[:, None] / mu[None, :]), mu, axis=1)
    else:                           # S4 on: the diffuse stream, 1.5 a
        reach = np.exp(-ex["AR_OVER_A"] * a * (depth - zp))
    half = 0.5 if k == 4 else 1.0   # S5: mu_r = 1/2 in Eq. (15a)
    ed_raman = float(trapezoid(half * source_z / 2 * reach, zp))
    return ed_raman / math.exp(-kd_sun * depth), kd_sun


def q7_chain(path: str) -> None:
    ex = _example()
    caught: set = set()
    mc_rows = {(r["source"], r["emitted_nm"], r["depth_m"]): r
               for r in csv.DictReader(open(
                   pathlib_root() / "examples" / "data" / "raman_question7"
                   / "runs.csv"))
               if r["b_r"] == "b_r"}
    rows = []
    for (source, centre, depth), r in mc_rows.items():
        out = {"source": source, "emitted_nm": centre, "depth_m": depth,
               "S0": r["reduction"]}
        z = float(depth)
        for step in CHAIN_STEPS:
            share, kd_sun = q7_step(step, float(centre), source, z, ex,
                                    caught)
            out[step] = f"{math.log1p(share) / (z * kd_sun):.6e}"
        out["S6"] = r["two_stream_reduction"]
        rows.append(out)
        print(out)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pathlib_root():
    import pathlib
    return pathlib.Path(__file__).resolve().parent.parent

if __name__ == "__main__":
    if sys.argv[1] == "--question7":
        question7(sys.argv[2])
    elif sys.argv[1] == "--question7-chain":
        q7_chain(sys.argv[2])
    else:
        main(sys.argv[1])
