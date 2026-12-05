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
    python tools/polarised_underwater.py --waves OUT.csv   (section 150)
    python tools/polarised_underwater.py --layers OUT.csv  (section 165)

The CSV holds this module's I, Q and U (looking straight down, per unit
planar irradiance above the surface) beside the package's, and the
package's scalar run of the same problem (another seed) for the error
of the scalar equation.
"""

from __future__ import annotations

import csv
import functools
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
from jerlov._data import trapezoid  # noqa: E402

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

    def __init__(self, ff, cut_deg, table=None):
        self.straight = float(ff.cumulative(cut_deg))
        grid = np.linspace(math.radians(cut_deg), math.pi, 400_001)
        f = np.asarray(ff.phase_function(np.degrees(grid)), dtype=float)
        dens = f * np.sin(grid) * 2 * math.pi
        cdf = np.concatenate([[0.0], np.cumsum(
            (dens[1:] + dens[:-1]) / 2 * np.diff(grid))])
        self.grid, self.cdf = grid, cdf / cdf[-1]
        self.norm = float(cdf[-1])        # ~ 1 - straight
        self.ff, self.cut = ff, math.radians(cut_deg)
        self.table = table_s1a() if table is None else table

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


def medium(a, b, ff=None, table=None):
    """(c' in 1/m, the Medium): pure water and the particles above the cut,
    each with its share of the scattering that turns light; ``ff`` the
    Fournier-Forand's parameters (FF if None), ``table`` its ratios
    (Table S1a's if None)."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    # a dict is a Fournier-Forand's parameters; an object with
    # phase_function and cumulative (a MieScattering, DECISIONS.md
    # section 169) is taken as it is
    phase = (jerlov.fournier_forand(**(ff or FF))
             if ff is None or isinstance(ff, dict) else ff)
    parts = CutParticles(phase, CUT, table)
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


#: Section 150: the wind for the waves, and Cox and Munk's (1954) clean
#: surface mean square slope 0.003 + 5.12e-3 W, here in this module's own
#: code.
WIND = 10.0
_MAX_FACETS = 50


@functools.lru_cache(maxsize=4)
def _mean_share_table(slope_variance):
    """The mean over the facets that face the light of the share each
    intercepts, cos i / (mu_n mu), on a grid of the light's cosine, by
    numerical integration over the slope along the light's horizontal
    direction (the slope across it does not enter): not the package's
    closed form."""
    s = math.sqrt(slope_variance / 2)
    x = np.linspace(-12.0, 12.0, 24_001) * s
    pdf = np.exp(-0.5 * (x / s) ** 2)
    mus = np.concatenate([np.geomspace(1e-4, 0.3, 1500, endpoint=False),
                          np.linspace(0.3, 1.0, 701)])
    out = []
    for mu in mus:
        tan = math.sqrt(max(0.0, 1 - mu * mu)) / mu
        share = 1 - tan * x
        facing = share > 0
        out.append(trapezoid((share * pdf)[facing], x[facing])
                   / trapezoid(pdf[facing], x[facing]))
    return mus, np.array(out)


def _facets(d, slope_variance, rng):
    """A facet facing the light for each direction (drawn again until it
    does), and its weight, its share of the beam over the mean share."""
    n = d.shape[1]
    s = math.sqrt(slope_variance / 2)
    normal = np.empty((3, n))
    todo = np.arange(n)
    while todo.size:
        zx, zy = rng.normal(0.0, s, todo.size), rng.normal(0.0, s, todo.size)
        side = np.where(d[2, todo] > 0, -1.0, 1.0)
        cand = np.array([-zx * side, -zy * side, side]) / np.sqrt(
            1 + zx * zx + zy * zy)
        ok = np.sum(cand * d[:, todo], axis=0) < 0
        normal[:, todo[ok]] = cand[:, ok]
        todo = todo[~ok]
    cos_i = -np.sum(normal * d, axis=0)
    w = cos_i / (np.abs(normal[2]) * np.abs(d[2]))
    mus, share = _mean_share_table(slope_variance)
    return normal, cos_i, w / np.interp(np.abs(d[2]), mus, share)


def _wavy(d, e1, S, from_air, mode, rng, polarised):
    """Waves, as the package models them (DECISIONS.md sections 139, 141,
    150), with Fresnel's matrices at each facet. ``mode`` "one": from the
    air the refracted light goes on (gone if it points up), from below the
    reflected light stays (gone if it still points up); "all": light a
    facet sends towards the surface again meets another facet, and at
    each facet a branch that leaves takes its share, else one branch is
    drawn with its share as the probability. Returns (d, e1, S) of the
    light in the water, S zero for light gone."""
    slope_variance = 0.003 + 5.12e-3 * WIND
    d, e1, S = d.copy(), e1.copy(), S.copy()
    air = np.full(d.shape[1], from_air)
    todo = np.arange(d.shape[1])
    for k in range(_MAX_FACETS if mode == "all" else 1):
        if not todo.size:
            break
        dk, ak = d[:, todo], air[todo]
        normal, cos_i, w = _facets(dk, slope_variance, rng)
        n1 = np.where(ak, 1.0, N_WATER)
        n2 = np.where(ak, N_WATER, 1.0)
        rp, rs, tp, ts, cos_t = fresnel(cos_i, n1, n2)
        s = _plane_normal(dk, normal, _cross(dk, e1[:, todo]))
        Sp, _ = _to_plane(S[:, todo], e1[:, todo], dk, s)
        Sr = reflect_matrix(Sp, rp, rs).real
        St = transmit_matrix(Sp, tp, ts, cos_i, cos_t, n1, n2)
        if not polarised:
            Sr[1:] = 0.0
            St[1:] = 0.0
        eta = n1 / n2
        refl = _unit(dk + 2 * cos_i * normal)
        trans = _unit(eta * dk + (eta * cos_i - cos_t) * normal)
        I0 = np.where(Sp[0] > 0, Sp[0], 1.0)
        r = Sr[0] / I0
        if mode == "one":
            # from the air the refracted light, from below the reflected
            take_refl = ~ak
            out = np.where(take_refl, refl, trans)
            Sn = np.where(take_refl, Sr, St) * w
            ok = np.where(ak, out[2] > 0, out[2] > 0) & (
                np.where(ak, cos_t > 0, True))
            Sn = np.where(ok, Sn, 0.0)
            d[:, todo], e1[:, todo], S[:, todo] = out, _cross(s, out), Sn
            air[todo] = False
            break
        refl_leaves = ak & (refl[2] < 0)
        trans_leaves = ~ak & (trans[2] < 0) & (r < 1)
        pick = rng.random(todo.size) < r
        reflect = np.where(refl_leaves, False,
                           np.where(trans_leaves, True, pick))
        # the branch that stays carries its own Stokes vector; when the
        # other leaves the stayer keeps only its share (no division)
        either_leaves = refl_leaves | trans_leaves
        share = np.where(reflect, r, 1 - r)
        Sn = np.where(reflect, Sr, St)
        Sn = np.where(either_leaves, Sn,
                      Sn / np.where(share > 0, share, 1.0)) * w
        out = np.where(reflect, refl, trans)
        side_now = np.where(reflect, ak, ~ak)
        d[:, todo], e1[:, todo], S[:, todo] = out, _cross(s, out), Sn
        air[todo] = side_now
        again = np.where(side_now, out[2] > 0, out[2] <= 0)
        todo = todo[again]
    S[:, air] = 0.0                      # light left in the air is gone
    S[:, todo if mode == "all" else np.array([], int)] = 0.0
    d[2] = np.maximum(d[2], 1e-12)
    return d, e1, S


def run(a, b, sun, seed, photons, polarised=True, surface="flat",
        layers=None):
    """One batch: (3, depths) I, Q and U of the light travelling straight
    up at each depth, per unit planar irradiance above the surface.

    ``layers`` (DECISIONS.md section 165), in place of ``a`` and ``b``: a
    list of (top in metres, a, b, the Fournier-Forand's parameters, the
    ratios' table), the first top 0. The photons travel in optical depth
    (by c'), in which a free path does not depend on the layer; a
    scattering is by the medium of the layer its optical depth lies in."""
    rng = np.random.default_rng(seed)
    if layers is None:
        c, water = medium(a, b)
        media, tau_tops = [water], np.array([0.0])
        tau_k = c * np.array(DEPTHS)
    else:
        built = [medium(la, lb, ff, table) for _, la, lb, ff, table in layers]
        media = [m for _, m in built]
        tops = np.array([x[0] for x in layers], dtype=float)
        cs = np.array([cc for cc, _ in built])
        tau_tops = np.concatenate([[0.0], np.cumsum(cs[:-1] * np.diff(tops))])
        depth = np.array(DEPTHS)
        k = np.searchsorted(tops, depth, side="right") - 1
        tau_k = tau_tops[k] + cs[k] * (depth - tops[k])
    mu0 = math.cos(math.radians(sun))
    d = np.tile([[math.sqrt(1 - mu0 * mu0)], [0.0], [mu0]], photons)
    e1 = _meridian_e1(d)
    S = np.zeros((4, photons))
    S[0] = 1.0
    if surface == "flat":
        d, e1, S = _flat(d, e1, S, True, polarised)
    else:
        d, e1, S = _wavy(d, e1, S, True, surface, rng, polarised)
    z = np.zeros(photons)
    up = np.tile([[0.0], [0.0], [-1.0]], 1)
    ref = np.array([[1.0], [0.0], [0.0]])
    total = np.zeros((3, len(DEPTHS)))
    while d.shape[1]:
        z = z + -np.log(1.0 - rng.random(d.shape[1])) * d[2]
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            if surface == "flat":
                d[:, i], e1[:, i], S[:, i] = _flat(
                    d[:, i], e1[:, i], S[:, i], False, polarised)
            else:
                d[:, i], e1[:, i], S[:, i] = _wavy(
                    d[:, i], e1[:, i], S[:, i], False, surface, rng,
                    polarised)
            z[i] = 0.0
        c_ = np.flatnonzero(~at)
        if c_.size:
            which = np.searchsorted(tau_tops, z[c_], side="right") - 1
            for m, water in enumerate(media):
                S[:, c_[which == m]] *= water.omega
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
            Su = np.empty_like(Sr)
            for m, water in enumerate(media):
                sel = which == m
                Su[:, sel] = water.per_sr(Sr[:, sel], cos_t[sel], polarised)
            if polarised:
                e1o = _cross(nrm, u)
                Su = _rotate(Su, np.sum(ref * e1o, axis=0),
                             np.sum(ref * nrm, axis=0))
            for k, tk in enumerate(tau_k):
                below = z[c_] > tk
                att = np.exp(-(z[c_][below] - tk))
                total[:, k] += np.sum(Su[:3][:, below] * att, axis=1)
            cos_s = np.empty(c_.size)
            reducers = []
            for m, water in enumerate(media):
                sel = which == m
                cos_m, reduce_m = water.scatter(cS[:, sel], rng, polarised)
                cos_s[sel] = cos_m
                reducers.append((sel, reduce_m))

            def reduce(Sp):
                out = np.empty_like(Sp)
                for sel, reduce_m in reducers:
                    out[:, sel] = reduce_m(Sp[:, sel])
                return out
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


def package(a, b, sun, polarisation, seed, surface="flat"):
    """The package posed the same problem (its own seeds)."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    return jerlov.monte_carlo_light_field(
        a, b, WAVELENGTH, pure_water_b=bw, salinity_psu=SALINITY,
        phase_function=jerlov.fournier_forand(**FF), cut_deg=CUT,
        refractive_index=N_WATER, sun_zenith_deg=sun, depth_m=math.inf,
        bottom_albedo=None, depths_m=list(DEPTHS), slab_m=0.1,
        zenith_step_deg=90.0, azimuth_step_deg=180.0, photons=PHOTONS,
        batches=BATCHES, seed=seed,
        wind="flat" if surface == "flat" else WIND,
        surface_facets=None if surface == "flat" else surface,
        polarisation=polarisation)


def main(path: str, surfaces=("flat",)) -> None:
    angle, f12, f22, f33, f34, f44 = table_s1a()
    matrix = jerlov.ScatteringMatrix(
        angles_deg=angle, f12=f12, f22=f22, f33=f33, f34=f34, f44=f44,
        source="Chowdhary et al. (2020), Table S1a")
    rows = []
    for surface in surfaces:
        for name, a, b in WATERS:
            for sun in SUNS:
                base = SEED + 1000 * WATERS.index((name, a, b)) + int(sun) + \
                    {"flat": 0, "one": 10_000, "all": 20_000}[surface]
                runs = np.array([run(a, b, sun, base + 100 * k, PHOTONS,
                                     surface=surface) for k in range(BATCHES)])
                m = runs.mean(0)
                se = runs.std(0, ddof=1) / math.sqrt(BATCHES)
                vec = package(a, b, sun, matrix, base, surface)
                sca = package(a, b, sun, None, base + 50, surface)
                for k, depth in enumerate(DEPTHS):
                    rows.append(dict(
                        **({} if surfaces == ("flat",) else
                           dict(surface=surface)),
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
                print(surface, name, sun, flush=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


#: Section 165, check 4: two layers, the top one SPLIT_M thick, each with
#: its own Fournier-Forand and matrix (Table S1a's ratios, Kokhanovsky's).
SPLIT_M = 4.0
FF_TURBID = dict(refractive_index=1.05, junge_slope=3.5)
SEED_LAYERS = 165


def kokhanovsky_table():
    m = jerlov.kokhanovsky2003_scattering_matrix()
    return tuple(np.asarray(x, dtype=float) for x in
                 (m.angles_deg, m.f12, m.f22, m.f33, m.f34, m.f44))


def layered_package(stack, sun, polarised, seed):
    """The package's monte_carlo_layered_light_field on the same layers."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    layers = []
    for top, a, b, ff, table in stack:
        matrix = None
        if polarised:
            angle, f12, f22, f33, f34, f44 = table
            matrix = jerlov.ScatteringMatrix(
                angles_deg=angle, f12=f12, f22=f22, f33=f33, f34=f34,
                f44=f44, source="the tool's table")
        layers.append(jerlov.WaterLayer(top, a, b, bw,
                                        jerlov.fournier_forand(**ff), None,
                                        matrix))
    return jerlov.monte_carlo_layered_light_field(
        layers, WAVELENGTH, salinity_psu=SALINITY, cut_deg=CUT,
        refractive_index=N_WATER, sun_zenith_deg=sun, depth_m=math.inf,
        bottom_albedo=None, depths_m=list(DEPTHS), slab_m=0.1,
        zenith_step_deg=90.0, azimuth_step_deg=180.0, photons=PHOTONS,
        batches=BATCHES, seed=seed, wind="flat", surface_facets=None)


def layered_main(path: str) -> None:
    """Check 4 of section 165: the tool's I, Q, U and scalar I of lu beside
    the package's, for a clear layer over a turbid one and the reverse."""
    clear = (WATERS[0][1], WATERS[0][2], FF, table_s1a())
    turbid = (WATERS[1][1], WATERS[1][2], FF_TURBID, kokhanovsky_table())
    rows = []
    for name, upper, lower in (("clear_over_turbid", clear, turbid),
                               ("turbid_over_clear", turbid, clear)):
        stack = [(0.0, *upper), (SPLIT_M, *lower)]
        for sun in SUNS:
            base = SEED_LAYERS * 1000 + int(sun) + (
                0 if name == "clear_over_turbid" else 500)
            out = {}
            for polarised in (True, False):
                runs = np.array([run(None, None, sun, base + 100 * k + (
                    0 if polarised else 50), PHOTONS, polarised=polarised,
                    layers=stack) for k in range(BATCHES)])
                out[polarised] = (runs.mean(0), runs.std(0, ddof=1)
                                  / math.sqrt(BATCHES))
            vec = layered_package(stack, sun, True, base)
            sca = layered_package(stack, sun, False, base + 50)
            (m, se), (ms, ses) = out[True], out[False]
            for k, depth in enumerate(DEPTHS):
                rows.append(dict(
                    water=name, sun=sun, depth=depth,
                    I=f"{m[0, k]:.8e}", I_se=f"{se[0, k]:.2e}",
                    Q=f"{m[1, k]:.8e}", Q_se=f"{se[1, k]:.2e}",
                    U=f"{m[2, k]:.8e}", U_se=f"{se[2, k]:.2e}",
                    pkg_I=f"{vec.lu[k]:.8e}", pkg_I_se=f"{vec.lu_se[k]:.2e}",
                    pkg_Q=f"{vec.lu_q[k]:.8e}",
                    pkg_Q_se=f"{vec.lu_q_se[k]:.2e}",
                    pkg_U=f"{vec.lu_u[k]:.8e}",
                    pkg_U_se=f"{vec.lu_u_se[k]:.2e}",
                    scalar_I=f"{ms[0, k]:.8e}", scalar_I_se=f"{ses[0, k]:.2e}",
                    pkg_scalar=f"{sca.lu[k]:.8e}",
                    pkg_scalar_se=f"{sca.lu_se[k]:.2e}"))
            print(name, sun, flush=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--layers":
        layered_main(sys.argv[2])
    elif len(sys.argv) == 2:
        main(sys.argv[1])
    elif len(sys.argv) == 3 and sys.argv[1] == "--waves":
        main(sys.argv[2], ("one", "all"))
    else:
        sys.exit(__doc__)
