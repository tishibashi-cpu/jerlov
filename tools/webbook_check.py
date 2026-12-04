"""The Ocean Optics Web Book's HydroLight runs beside jerlov's Monte Carlo:
DECISIONS.md section 159.

Three parts, each written to its own CSV in OUT_DIR:

``kinf.csv``
    K_inf of the "K functions" page's two waters (a = 0.2, b = 0.8 and
    a = 0.8, b = 0.2 per metre, the average-particle phase function, taken
    as Mobley et al.'s (1993) Table 2 for all of b), computed without
    photons: the asymptotic radiance L(mu) exp(-K z) solves
    (c - b P W) L = K mu L on N Gauss points in mu, P the azimuth-averaged
    phase function, K_inf the smallest positive eigenvalue. Scattering by
    less than theta_c is taken as going straight on (b reduced by its
    share), since the forward peak is narrower than any grid tried.
``mc_kd.csv``
    Kd from the package's engine over 5 m steps in the scattering water
    (sun 40 degrees, flat surface, n = 1.34), and over 2 m steps in the
    absorbing one, for comparison with K_inf.
``surface.csv``
    The "Energy Conservation" page's Table 2 (b = 0, sun 60 degrees, black
    sky, flat, n = 1.34): the engine's light just below and reflected,
    Fresnel's at 60 degrees, and Fresnel's averaged over solid angle from 55
    to 65 degrees (the quad HydroLight spreads the sun over), Eo from it by
    the quads' mean cosines.

    python tools/webbook_check.py OUT_DIR [kinf|mc_kd|surface ...]
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mobley1993_benchmark import rayleigh, table2  # noqa: E402

from jerlov import monte_carlo as mc  # noqa: E402

N_WATER = 1.34
#: (name, a, b, the page's K_inf).
WATERS = (("scattering", 0.2, 0.8, 0.3082), ("absorbing", 0.8, 0.2, 0.8681))
#: (theta_c degrees, N) for the eigenvalue; the last is the one reported.
GRID = ((3.0, 200), (3.0, 400), (2.0, 200), (2.0, 400))
AZIMUTHS = {200: 1440, 400: 2880}
#: The backscattering fraction usually quoted for the phase function.
QUOTED_BB = 0.0183
SUN_K, SEED, PHOTONS, BATCHES = 40.0, 159, 500_000, 10
DEPTHS = {"scattering": np.arange(5.0, 55.0, 5.0),
          "absorbing": np.arange(2.0, 14.0, 2.0)}
#: Table 2 of "Energy Conservation": in air Eu, Eou; just below Ed, Eod.
PAGE_SURFACE = dict(eu_air=0.063209, eou_air=0.12690, ed_below=0.93693,
                    eod_below=1.2277)
SUN_SURFACE, A_SURFACE = 60.0, 0.1


def _phase():
    """Table 2 as section 140 normalises it: angles (rad), per sr, and the
    cumulative share scattered within each angle."""
    p = table2()
    ang = np.asarray(p["angles"])
    per_sr = np.asarray(p["per_sr"])
    f = per_sr * 2 * math.pi * np.sin(ang)
    cum = np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) / 2
                                           * np.diff(ang))])
    return ang, per_sr, cum


def backscattering(ang, cum) -> float:
    return float(cum[-1] - np.interp(math.pi / 2, ang, cum))


def k_inf(a: float, b: float, theta_c: float, n: int,
          scale: float = 1.0) -> float:
    """The smallest positive eigenvalue; ``scale`` multiplies the phase
    function beyond theta_c (the straight-on part takes the rest)."""
    ang, per_sr, cum = _phase()
    forward = 1.0 - (1.0 - np.interp(math.radians(theta_c), ang, cum)) * scale
    mu, w = np.polynomial.legendre.leggauss(n)
    n_az = AZIMUTHS[n]
    phi = (np.arange(n_az) + 0.5) * math.pi / n_az
    sin_mu = np.sqrt(1 - mu ** 2)
    cos_cut = math.cos(math.radians(theta_c))
    p = np.zeros((n, n))
    for i in range(n):
        c = (mu[i] * mu[:, None]
             + math.sqrt(1 - mu[i] ** 2) * sin_mu[:, None]
             * np.cos(phi)[None, :])
        beta = np.interp(np.arccos(np.clip(c, -1, 1)), ang, per_sr)
        p[i] = 2 * math.pi * (beta * (c < cos_cut)).mean(axis=1)
    p /= (p @ w)[:, None]
    b_left = b * (1 - forward)
    matrix = (a + b_left) * np.eye(n) - b_left * p * w[None, :]
    values = np.linalg.eigvals(matrix / mu[:, None])
    real = values.real[(np.abs(values.imag) < 1e-9) & (values.real > 0)]
    return float(real.min())


def kinf_rows() -> list[dict]:
    ang, _, cum = _phase()
    bb = backscattering(ang, cum)
    rows = []
    for name, a, b, page in WATERS:
        cases = [(t, n, bb, 1.0) for t, n in GRID]
        t, n = GRID[-1]
        cases.append((t, n, QUOTED_BB, QUOTED_BB / bb))
        for t, n, frac, scale in cases:
            k = k_inf(a, b, t, n, scale)
            rows.append(dict(water=name, a=a, b=b, theta_c_deg=t, n=n,
                             backscattering=f"{frac:.5f}",
                             k_inf=f"{k:.5f}", page=page,
                             ratio=f"{k / page:.4f}"))
            print(rows[-1], flush=True)
    return rows


def mc_kd_rows() -> list[dict]:
    particles, water = table2(), rayleigh()
    rows = []
    for name, a, b, page in WATERS:
        depths = DEPTHS[name]
        runs = [mc._simulate(
            a, b, 0.0, particles, water, SUN_K, SEED + k, photons=PHOTONS,
            depths=depths, half_slab=0.1, n_water=N_WATER, d_zenith=5.0,
            d_azimuth=45.0, depth=math.inf, albedo=None,
            slope_variance=None, surface_facets=None)
            for k in range(BATCHES)]
        ed = np.array([r["ed"] for r in runs])
        with np.errstate(divide="ignore", invalid="ignore"):
            kd = -np.diff(np.log(ed), axis=1) / np.diff(depths)
        for j in range(len(depths) - 1):
            col = kd[:, j]
            ok = np.isfinite(col).all()
            rows.append(dict(
                water=name, z0=depths[j], z1=depths[j + 1],
                kd=f"{col.mean():.5f}" if ok else "",
                kd_se=f"{col.std(ddof=1) / math.sqrt(BATCHES):.5f}"
                if ok else "", page_k_inf=page))
        print(name, flush=True)
    return rows


def fresnel(theta_air):
    t = np.arcsin(np.sin(theta_air) / N_WATER)
    rs = ((np.cos(theta_air) - N_WATER * np.cos(t))
          / (np.cos(theta_air) + N_WATER * np.cos(t))) ** 2
    rp = ((N_WATER * np.cos(theta_air) - np.cos(t))
          / (N_WATER * np.cos(theta_air) + np.cos(t))) ** 2
    return (rs + rp) / 2, t


def _quad_mean(f, lo_deg: float, hi_deg: float) -> float:
    """The mean of f over solid angle between two zenith angles."""
    grid = np.radians(np.linspace(lo_deg, hi_deg, 100_001))
    weight = np.sin(grid)
    return float((f(grid) * weight).sum() / weight.sum())


def surface_rows() -> list[dict]:
    ray = rayleigh()
    runs = [mc._simulate(
        A_SURFACE, 1e-9, 0.0, ray, ray, SUN_SURFACE, SEED + k,
        photons=20_000, depths=np.array([1.0]), half_slab=0.01,
        n_water=N_WATER, d_zenith=5.0, d_azimuth=45.0, depth=math.inf,
        albedo=None, slope_variance=None, surface_facets=None)
        for k in range(2)]
    point_r, point_t = fresnel(math.radians(SUN_SURFACE))
    quad_r = _quad_mean(lambda g: fresnel(g)[0], 55.0, 65.0)
    # Eo from E over the mean cosine of the quad the light is in: 55 to
    # 65 degrees in air, 35 to 45 in water (the refracted 40.26 degrees)
    quad_eou = quad_r / _quad_mean(np.cos, 55.0, 65.0)
    quad_eod = (1 - quad_r) / _quad_mean(np.cos, 35.0, 45.0)
    engine_t = float(np.mean([x["ed_surface"] for x in runs]))
    engine_r = float(np.mean([x["reflected"] for x in runs]))
    values = dict(
        eu_air=(engine_r, float(point_r), quad_r),
        eou_air=(2 * engine_r, 2 * float(point_r), quad_eou),
        ed_below=(engine_t, 1 - float(point_r), 1 - quad_r),
        eod_below=(engine_t / math.cos(float(point_t)),
                   (1 - float(point_r)) / math.cos(float(point_t)),
                   quad_eod))
    rows = []
    for name, (engine, point, quad) in values.items():
        page = PAGE_SURFACE[name]
        rows.append(dict(quantity=name, engine=f"{engine:.9f}",
                         fresnel_60=f"{point:.9f}",
                         fresnel_55_65=f"{quad:.6f}", page=page,
                         quad_over_page=f"{quad / page:.5f}"))
    return rows


PARTS = {"kinf": kinf_rows, "mc_kd": mc_kd_rows, "surface": surface_rows}


def main(out_dir: str, parts: list[str]) -> None:
    for part in parts:
        rows = PARTS[part]()
        with open(os.path.join(out_dir, part + ".csv"), "w",
                  newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) < 2 or any(p not in PARTS for p in sys.argv[2:]):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:] or list(PARTS))
