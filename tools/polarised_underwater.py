"""An independent check of monte_carlo_light_field's Stokes vectors:
DECISIONS.md section 149, check 4.

The same problem posed to this module's own photons, built from the
parts of ``tools/polarised_coupled.py`` and ``tools/polarised_ocean.py``
that sections 145 to 148 checked against four published references: a
flat surface (Fresnel's matrices), one water of pure water (Rayleigh's
matrix with the depolarisation ratio 0.09, the shape of the package's
``pure_water_vsf``) and particles (a Fournier-Forand phase function with
Table S1a's ratios as their matrix), infinitely deep, the sun's beam
unpolarised above the surface. The particles' scattering by less than
``cut_deg`` goes straight on, as in the package; here it is taken out of
the extinction instead (c' = c - b_p times that share), which is the
same transport.

The estimate is the package's ``lu``: at each scattering, the light it
sends straight up, attenuated to each depth, Q and U referred to the
plane of azimuth 0. It is written in this module's own code, not the
package's.

    python tools/polarised_underwater.py OUT.csv

The CSV holds this module's I, Q and U (looking straight down, per unit
planar irradiance above the surface) beside the package's, and the
package's scalar run of the same problem (another seed) for the error
of the scalar equation.
"""

from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from polarised_coupled import Medium, Rayleigh  # noqa: E402
from polarised_mc import _cross, _meridian_e1, _rotate, _unit  # noqa: E402
from polarised_ocean import (  # noqa: E402
    _plane_normal, _to_plane, fresnel, reflect_matrix, transmit_matrix)

import jerlov  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE_S1 = os.path.join(HERE, "examples", "data", "polarisation",
                        "chowdhary2020_particles.csv")

WAVELENGTH, SALINITY, N_WATER, CUT = 450.0, 35.0, 1.34, 1.0
FF = dict(refractive_index=1.10, junge_slope=3.8)
#: (name, a, b) in 1/m: a clear water and a turbid one.
WATERS = (("clear", 0.05, 0.2), ("turbid", 0.3, 2.0))
SUNS = (30.0, 60.0)
DEPTHS = (1.0, 2.0, 5.0, 10.0)
PHOTONS, BATCHES, SEED = 100_000, 10, 149
_WEIGHT_FLOOR = 1e-4


def table_s1a():
    """Table S1a's angles and its ratios to F11, as the package's
    ScatteringMatrix is given them."""
    with open(TABLE_S1) as handle:
        rows = [r for r in csv.DictReader(handle) if r["table"] == "S1a"]
    angle = np.array([float(r["angle"]) for r in rows])
    f = {k: np.array([float(r[k]) for r in rows])
         for k in ("F11", "F21", "F33", "F43")}
    return (angle, f["F21"] / f["F11"], np.ones_like(angle),
            f["F33"] / f["F11"], -f["F43"] / f["F11"], f["F33"] / f["F11"])


class CutParticles:
    """The Fournier-Forand above ``cut_deg``, renormalised, with Table
    S1a's ratios (F12, F22, F33, F34, F44 over F11) interpolated linearly
    in the angle; drawn from a grid of 400 001 angles."""

    def __init__(self, ff, cut_deg):
        self.straight = float(ff.cumulative(cut_deg))
        grid = np.linspace(math.radians(cut_deg), math.pi, 400_001)
        f = np.asarray(ff.phase_function(np.degrees(grid)), dtype=float)
        dens = f * np.sin(grid) * 2 * math.pi
        cdf = np.concatenate([[0.0], np.cumsum(
            (dens[1:] + dens[:-1]) / 2 * np.diff(grid))])
        self.grid, self.cdf = grid, cdf / cdf[-1]
        self.norm = float(cdf[-1])        # ~ 1 - straight
        self.ff, self.cut = ff, math.radians(cut_deg)
        self.table = table_s1a()

    def phase(self, cos_t):
        t = np.arccos(np.clip(cos_t, -1.0, 1.0))
        f = np.asarray(self.ff.phase_function(np.degrees(t)), dtype=float)
        return np.where(t >= self.cut, f / self.norm, 0.0)

    def _ratios(self, cos_t):
        deg = np.degrees(np.arccos(np.clip(cos_t, -1.0, 1.0)))
        a = self.table[0]
        return [np.interp(deg, a, r) for r in self.table[1:]]

    def _apply(self, S, cos_t):
        f12, f22, f33, f34, f44 = self._ratios(cos_t)
        out = np.empty_like(S)
        out[0] = S[0] + f12 * S[1]
        out[1] = f12 * S[0] + f22 * S[1]
        out[2] = f33 * S[2] + f34 * S[3]
        out[3] = -f34 * S[2] + f44 * S[3]
        return out

    def per_sr(self, S, cos_t):
        return self._apply(S, cos_t) * self.phase(cos_t)

    def reduced(self, S, cos_t):
        return self._apply(S, cos_t)

    def draw(self, rng, n):
        return np.cos(np.interp(rng.random(n), self.cdf, self.grid))


def medium(a, b):
    """(c' in 1/m, the Medium): pure water and the particles above the cut,
    each with its share of the scattering that turns light."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    parts = CutParticles(jerlov.fournier_forand(**FF), CUT)
    bp = (b - bw) * (1 - parts.straight)
    c = a + bw + bp
    return c, Medium((bw + bp) / c, [(bw / (bw + bp), Rayleigh(0.09)),
                                     (bp / (bw + bp), parts)])


def _flat(d, e1, S, from_air, polarised):
    """A flat surface: from the air the light is transmitted (the rest
    leaves), from below it is reflected (the rest leaves). Returns the
    new (d, e1, S)."""
    normal = np.tile([[0.0], [0.0], [-1.0 if from_air else 1.0]],
                     d.shape[1])
    cos_i = np.abs(d[2])
    n1, n2 = (1.0, N_WATER) if from_air else (N_WATER, 1.0)
    rp, rs, tp, ts, cos_t = fresnel(cos_i, n1, n2)
    fallback = _cross(d, e1)
    s = _plane_normal(d, normal, fallback)
    Sp, _ = _to_plane(S, e1, d, s)
    if from_air:
        eta = n1 / n2
        out = _unit(eta * d + (eta * cos_i - cos_t) * normal)
        Sn = transmit_matrix(Sp, tp, ts, cos_i, cos_t, n1, n2)
    else:
        out = d.copy()
        out[2] = -out[2]
        Sn = reflect_matrix(Sp, rp, rs).real
    if not polarised:
        Sn[1:] = 0.0
    return out, _cross(s, out), Sn


def run(a, b, sun, seed, photons, polarised=True):
    """One batch: (3, depths) I, Q and U of the light travelling straight
    up at each depth, per unit planar irradiance above the surface."""
    rng = np.random.default_rng(seed)
    c, water = medium(a, b)
    tau_k = c * np.array(DEPTHS)
    mu0 = math.cos(math.radians(sun))
    d = np.tile([[math.sqrt(1 - mu0 * mu0)], [0.0], [mu0]], photons)
    e1 = _meridian_e1(d)
    S = np.zeros((4, photons))
    S[0] = 1.0
    d, e1, S = _flat(d, e1, S, True, polarised)
    z = np.zeros(photons)
    up = np.tile([[0.0], [0.0], [-1.0]], 1)
    ref = np.array([[1.0], [0.0], [0.0]])
    total = np.zeros((3, len(DEPTHS)))
    while d.shape[1]:
        z = z + -np.log(1.0 - rng.random(d.shape[1])) * d[2]
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            d[:, i], e1[:, i], S[:, i] = _flat(d[:, i], e1[:, i], S[:, i],
                                               False, polarised)
            z[i] = 0.0
        c_ = np.flatnonzero(~at)
        if c_.size:
            S[:, c_] *= water.omega
            cd, ce, cS = d[:, c_], e1[:, c_], S[:, c_]
            u = np.repeat(up, c_.size, axis=1)
            cos_t = np.clip(np.sum(cd * u, axis=0), -1.0, 1.0)
            e2 = _cross(cd, ce)
            nrm = _plane_normal(cd, u, e2)
            Sr = cS
            if polarised:
                e1s = _cross(nrm, cd)
                Sr = _rotate(cS, np.sum(e1s * ce, axis=0),
                             np.sum(e1s * e2, axis=0))
            Su = water.per_sr(Sr, cos_t, polarised)
            if polarised:
                e1o = _cross(nrm, u)
                Su = _rotate(Su, np.sum(ref * e1o, axis=0),
                             np.sum(ref * nrm, axis=0))
            for k, tk in enumerate(tau_k):
                below = z[c_] > tk
                att = np.exp(-(z[c_][below] - tk))
                total[:, k] += np.sum(Su[:3][:, below] * att, axis=1)
            cos_s, reduce = water.scatter(cS, rng, polarised)
            sin_s = np.sqrt(np.maximum(0.0, 1 - cos_s * cos_s))
            psi = 2 * math.pi * rng.random(c_.size)
            nrm2 = np.cos(psi) * e2 + np.sin(psi) * ce
            e1sp = _cross(nrm2, cd)
            if polarised:
                cS = _rotate(cS, np.sum(e1sp * ce, axis=0),
                             np.sum(e1sp * e2, axis=0))
                cS = reduce(cS)
            nd = _unit(cos_s * cd + sin_s * e1sp)
            d[:, c_], e1[:, c_], S[:, c_] = nd, _cross(nrm2, nd), cS
        weak = S[0] < _WEIGHT_FLOOR
        lucky = rng.random(d.shape[1]) < 0.1
        S[:, weak & lucky] *= 10.0
        alive = ~weak | lucky
        d, e1, S, z = d[:, alive], e1[:, alive], S[:, alive], z[alive]
    return total / photons


def package(a, b, sun, polarisation, seed):
    """The package posed the same problem (its own seeds)."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    return jerlov.monte_carlo_light_field(
        a, b, WAVELENGTH, pure_water_b=bw, salinity_psu=SALINITY,
        phase_function=jerlov.fournier_forand(**FF), cut_deg=CUT,
        refractive_index=N_WATER, sun_zenith_deg=sun, depth_m=math.inf,
        bottom_albedo=None, depths_m=list(DEPTHS), slab_m=0.1,
        zenith_step_deg=90.0, azimuth_step_deg=180.0, photons=PHOTONS,
        batches=BATCHES, seed=seed, wind="flat", polarisation=polarisation)


def main(path: str) -> None:
    angle, f12, f22, f33, f34, f44 = table_s1a()
    matrix = jerlov.ScatteringMatrix(
        angles_deg=angle, f12=f12, f22=f22, f33=f33, f34=f34, f44=f44,
        source="Chowdhary et al. (2020), Table S1a")
    rows = []
    for name, a, b in WATERS:
        for sun in SUNS:
            base = SEED + 1000 * WATERS.index((name, a, b)) + int(sun)
            runs = np.array([run(a, b, sun, base + 100 * k, PHOTONS)
                             for k in range(BATCHES)])
            m = runs.mean(0)
            se = runs.std(0, ddof=1) / math.sqrt(BATCHES)
            vec = package(a, b, sun, matrix, base)
            sca = package(a, b, sun, None, base + 50)
            for k, depth in enumerate(DEPTHS):
                rows.append(dict(
                    water=name, a=a, b=b, sun=sun, depth=depth,
                    I=f"{m[0, k]:.8e}", I_se=f"{se[0, k]:.2e}",
                    Q=f"{m[1, k]:.8e}", Q_se=f"{se[1, k]:.2e}",
                    U=f"{m[2, k]:.8e}", U_se=f"{se[2, k]:.2e}",
                    pkg_I=f"{vec.lu[k]:.8e}", pkg_I_se=f"{vec.lu_se[k]:.2e}",
                    pkg_Q=f"{vec.lu_q[k]:.8e}",
                    pkg_Q_se=f"{vec.lu_q_se[k]:.2e}",
                    pkg_U=f"{vec.lu_u[k]:.8e}",
                    pkg_U_se=f"{vec.lu_u_se[k]:.2e}",
                    scalar_lu=f"{sca.lu[k]:.8e}",
                    scalar_lu_se=f"{sca.lu_se[k]:.2e}",
                    ed=f"{vec.ed[k]:.8e}", scalar_ed=f"{sca.ed[k]:.8e}",
                    eu=f"{vec.eu[k]:.8e}", scalar_eu=f"{sca.eu[k]:.8e}",
                    e0=f"{vec.e0[k]:.8e}", scalar_e0=f"{sca.e0[k]:.8e}",
                    rrs=f"{vec.rrs:.8e}", rrs_se=f"{vec.rrs_se:.2e}",
                    scalar_rrs=f"{sca.rrs:.8e}",
                    scalar_rrs_se=f"{sca.rrs_se:.2e}"))
            print(name, sun, flush=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        main(sys.argv[1])
    else:
        sys.exit(__doc__)
