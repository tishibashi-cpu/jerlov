"""An independent check of monte_carlo_raman_light_field's Stokes vectors:
DECISIONS.md section 158, check 4.

The Raman light of ``monte_carlo_raman_light_field(..., polarisation=)``
posed to this module's own photons, built from the parts of
``tools/polarised_coupled.py``, ``tools/polarised_ocean.py``,
``tools/polarised_mc.py`` and ``tools/polarised_underwater.py`` that
sections 145 to 150 checked: a flat surface (Fresnel's matrices), pure
water (Rayleigh's matrix with the depolarisation 0.09) and particles (a
Fournier-Forand with Table S1a's ratios) at both wavelengths, the depth
in metres. The Raman matrix is written here from Kattawar & Xu's (1994)
Eq. (1) itself, not from the package's ``water_ratios``:

    m12 = m21 = (1 - rho)(c^2 - 1) / D, m22 = (1 - rho)(c^2 + 1) / D,
    m33 = 2 (1 - rho) c / D, m44 = 2 (1 - 3 rho) c / D,
    D = (1 + c^2) + (3 - c^2) rho,

with Mobley et al.'s (1993) Eq. (9) as its (1,1) element.

At each collision of the exciting light a Raman photon is started with
the exciting photon's Stokes vector times b_r / c' turned by that matrix;
the light it sends straight up feeds the estimate at once (as the
package does since 1.39.1). The estimate is the Raman light travelling
straight up at each depth, I, Q and U, Q and U referred to the plane of
azimuth 0.

    python tools/polarised_raman.py OUT.csv

or one case at a time (WATER_INDEX 0 or 1, SUN 30 or 60), then joined:

    python tools/polarised_raman.py --case WATER_INDEX SUN PART.csv
    python tools/polarised_raman.py --merge OUT.csv PART.csv ...

Section 166, check 3: water in two layers (``--layers-case WATER_INDEX
SUN PART.csv``, then ``--layers-merge OUT.csv PART.csv ...``). The light
is tracked exactly through the layers, not by null collisions: a free
path drawn in optical depth (by c') moves the photon to the depth where
the vertical optical depth has changed by it times the direction's
cosine; a scattering is by the layer that depth lies in, at either
wavelength, and the Raman photons travel the layers at the emitted
wavelength from where they were born. Each layer has its own
Fournier-Forand and ratios; both runs, with and without polarisation.
"""

from __future__ import annotations

import csv
import math
import multiprocessing
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from polarised_coupled import Medium, Rayleigh  # noqa: E402
from polarised_mc import _cross, _meridian_e1, _rotate, _unit  # noqa: E402
from polarised_ocean import _plane_normal  # noqa: E402
from polarised_underwater import (  # noqa: E402
    CUT, FF, N_WATER, SALINITY, CutParticles, _flat, table_s1a)

import jerlov  # noqa: E402

EMITTED = 600.0
EXCITING = 1.0 / (1.0 / EMITTED + 3.4e-4)
RHO, RAMAN_B, RATIO = 0.17, 2.6e-4, 1.0
#: (name, a and b at the emitted wavelength, a and b at the exciting one).
WATERS = (("clear", 0.25, 0.2, 0.03, 0.25),
          ("turbid", 0.5, 2.0, 0.3, 2.2))
SUNS = (30.0, 60.0)
DEPTHS = (1.0, 2.0, 5.0, 10.0)
#: This module's photons per batch; the package's are PKG_PHOTONS.
PHOTONS, BATCHES, SEED = 20_000, 10, 158
PKG_PHOTONS = 100_000
_WEIGHT_FLOOR = 1e-4


class KattawarXuRaman:
    """Raman scattering: Kattawar & Xu's (1994) Eq. (1) on Stokes vectors
    referred to the scattering plane, Mobley et al.'s (1993) Eq. (9) its
    (1,1) element per steradian."""

    def __init__(self, rho):
        self.rho = rho
        self.g = (1 - rho) / (1 + 3 * rho)

    def phase(self, c):
        return (3 / (16 * math.pi) * (1 + 3 * self.rho) / (1 + 2 * self.rho)
                * (1 + self.g * c * c))

    def reduced(self, S, c):
        r = self.rho
        den = (1 + c * c) + (3 - c * c) * r
        m12 = (1 - r) * (c * c - 1) / den
        m22 = (1 - r) * (c * c + 1) / den
        m33 = 2 * (1 - r) * c / den
        m44 = 2 * (1 - 3 * r) * c / den
        out = np.empty_like(S)
        out[0] = S[0] + m12 * S[1]
        out[1] = m12 * S[0] + m22 * S[1]
        out[2] = m33 * S[2]
        out[3] = m44 * S[3]
        return out

    def per_sr(self, S, c):
        return self.reduced(S, c) * self.phase(c)

    def draw(self, rng, n):
        out = np.empty(n)
        todo = np.arange(n)
        while todo.size:
            x = 2 * rng.random(todo.size) - 1
            ok = rng.random(todo.size) * (1 + self.g) < 1 + self.g * x * x
            out[todo[ok]] = x[ok]
            todo = todo[~ok]
        return out


def medium_at(wavelength, a, b, ff=None, table=None):
    """(c' per metre, c_sight, the Medium) at one wavelength: pure water
    and the particles above the cut (c' leaves the straight-on share out,
    as tools/polarised_underwater.py does); ``ff`` and ``table`` the
    Fournier-Forand's parameters and its ratios (FF and Table S1a's if
    None)."""
    bw = float(jerlov.pure_water_scattering(wavelength,
                                            salinity_psu=SALINITY))
    parts = CutParticles(jerlov.fournier_forand(**(ff or FF)), CUT, table)
    bp = (b - bw) * (1 - parts.straight)
    c = a + bw + bp
    return c, bw, Medium((bw + bp) / c, [(bw / (bw + bp), Rayleigh(0.09)),
                                         (bp / (bw + bp), parts)])


def _estimate(total, z, d, e1, S, per_sr, c_sight, factor):
    """Add what each photon sends straight up, attenuated at c_sight to
    each depth above it, Q and U referred to the plane of azimuth 0."""
    up = np.tile([[0.0], [0.0], [-1.0]], d.shape[1])
    ref = np.array([[1.0], [0.0], [0.0]])
    cos_t = np.clip(np.sum(d * up, axis=0), -1.0, 1.0)
    e2 = _cross(d, e1)
    nrm = _plane_normal(d, up, e2)
    e1s = _cross(nrm, d)
    Sr = _rotate(S, np.sum(e1s * e1, axis=0), np.sum(e1s * e2, axis=0))
    Su = per_sr(Sr, cos_t) * factor
    e1o = _cross(nrm, up)
    Su = _rotate(Su, np.sum(ref * e1o, axis=0), np.sum(ref * nrm, axis=0))
    for k, zk in enumerate(DEPTHS):
        below = z > zk
        att = np.exp(-c_sight * (z[below] - zk))
        total[:, k] += np.sum(Su[:3][:, below] * att, axis=1)


def _turn(d, e1, S, cos_s, reduce, rng):
    """Scatter by cos_s at a uniform azimuth: S turned into the new
    scattering plane and reduced by ``reduce``."""
    e2 = _cross(d, e1)
    sin_s = np.sqrt(np.maximum(0.0, 1 - cos_s * cos_s))
    psi = 2 * math.pi * rng.random(cos_s.size)
    nrm2 = np.cos(psi) * e2 + np.sin(psi) * e1
    e1sp = _cross(nrm2, d)
    S = _rotate(S, np.sum(e1sp * e1, axis=0), np.sum(e1sp * e2, axis=0))
    S = reduce(S)
    nd = _unit(cos_s * d + sin_s * e1sp)
    return nd, _cross(nrm2, nd), S


def run(water, sun, seed, photons):
    """One batch: (3, depths) I, Q and U of the Raman light travelling
    straight up, per unit planar irradiance above the surface at the
    emitted wavelength."""
    _, a_em, b_em, a_ex, b_ex = water
    rng = np.random.default_rng(seed)
    c_ex, _, m_ex = medium_at(EXCITING, a_ex, b_ex)
    c_em, _, m_em = medium_at(EMITTED, a_em, b_em)
    raman = KattawarXuRaman(RHO)
    total = np.zeros((3, len(DEPTHS)))
    mu0 = math.cos(math.radians(sun))
    d = np.tile([[math.sqrt(1 - mu0 * mu0)], [0.0], [mu0]], photons)
    e1 = _meridian_e1(d)
    S = np.zeros((4, photons))
    S[0] = RATIO
    d, e1, S = _flat(d, e1, S, True, True)
    z = np.zeros(photons)
    born = []
    # the exciting light
    while d.shape[1]:
        z = z - np.log(1.0 - rng.random(d.shape[1])) / c_ex * d[2]
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            d[:, i], e1[:, i], S[:, i] = _flat(d[:, i], e1[:, i], S[:, i],
                                               False, True)
            z[i] = 0.0
        c_ = np.flatnonzero(~at)
        if c_.size:
            cd, ce, cS, cz = d[:, c_], e1[:, c_], S[:, c_], z[c_]
            share = RAMAN_B / c_ex
            _estimate(total, cz, cd, ce, cS, raman.per_sr, c_em, share)
            cos_r = raman.draw(rng, c_.size)
            rd, re1, rS = _turn(cd, ce, cS * share, cos_r,
                                lambda X, c=cos_r: raman.reduced(X, c), rng)
            born.append((cz.copy(), rd, re1, rS))
            cS = cS * m_ex.omega
            cos_s, reduce = m_ex.scatter(cS, rng, True)
            d[:, c_], e1[:, c_], S[:, c_] = _turn(cd, ce, cS, cos_s, reduce,
                                                  rng)
        weak = S[0] < _WEIGHT_FLOOR * RATIO
        lucky = rng.random(d.shape[1]) < 0.1
        S[:, weak & lucky] *= 10.0
        alive = ~weak | lucky
        d, e1, S, z = d[:, alive], e1[:, alive], S[:, alive], z[alive]
    # the Raman light, at the emitted wavelength
    z = np.concatenate([b[0] for b in born])
    d = np.concatenate([b[1] for b in born], axis=1)
    e1 = np.concatenate([b[2] for b in born], axis=1)
    S = np.concatenate([b[3] for b in born], axis=1)
    norm = S[0].copy()                    # roulette relative to the birth
    while d.shape[1]:
        z = z - np.log(1.0 - rng.random(d.shape[1])) / c_em * d[2]
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            d[:, i], e1[:, i], S[:, i] = _flat(d[:, i], e1[:, i], S[:, i],
                                               False, True)
            z[i] = 0.0
        c_ = np.flatnonzero(~at)
        if c_.size:
            cd, ce, cS = d[:, c_], e1[:, c_], S[:, c_] * m_em.omega
            _estimate(total, z[c_], cd, ce, cS,
                      lambda X, c: m_em.per_sr(X, c, True), c_em, 1.0)
            cos_s, reduce = m_em.scatter(cS, rng, True)
            d[:, c_], e1[:, c_], S[:, c_] = _turn(cd, ce, cS, cos_s, reduce,
                                                  rng)
        weak = S[0] < _WEIGHT_FLOOR * norm
        lucky = rng.random(d.shape[1]) < 0.1
        S[:, weak & lucky] *= 10.0
        alive = (~weak | lucky) & (S[0] > 0)
        d, e1, S, z, norm = (d[:, alive], e1[:, alive], S[:, alive],
                             z[alive], norm[alive])
    return total / photons


def package(water, sun, seed, matrix):
    """The package posed the same problem (its own seeds)."""
    _, a_em, b_em, a_ex, b_ex = water
    bw = float(jerlov.pure_water_scattering(EMITTED, salinity_psu=SALINITY))
    bwx = float(jerlov.pure_water_scattering(EXCITING,
                                             salinity_psu=SALINITY))
    return jerlov.monte_carlo_raman_light_field(
        a_em, b_em, EMITTED, pure_water_b=bw, salinity_psu=SALINITY,
        phase_function=jerlov.fournier_forand(**FF), cut_deg=CUT,
        excitation_nm=EXCITING, excitation_a=a_ex, excitation_b=b_ex,
        excitation_pure_water_b=bwx, excitation_ratio=RATIO,
        raman_b=RAMAN_B, raman_depolarisation=RHO, raman_units="energy",
        raman_in_absorption=True, refractive_index=N_WATER,
        sun_zenith_deg=sun, depth_m=math.inf, bottom_albedo=None,
        depths_m=list(DEPTHS), slab_m=0.1, zenith_step_deg=90.0,
        azimuth_step_deg=180.0, photons=PKG_PHOTONS, batches=BATCHES,
        seed=seed,
        wind="flat", surface_facets=None, polarisation=matrix)


def case(w: int, sun: float) -> list[dict]:
    """One water and one sun: the rows for its four depths."""
    angle, f12, f22, f33, f34, f44 = table_s1a()
    matrix = jerlov.ScatteringMatrix(
        angles_deg=angle, f12=f12, f22=f22, f33=f33, f34=f34, f44=f44,
        source="Chowdhary et al. (2020), Table S1a")
    water = WATERS[w]
    base = SEED + 1000 * w + int(sun)
    runs = np.array([run(water, sun, base + 100 * k, PHOTONS)
                     for k in range(BATCHES)])
    m = runs.mean(0)
    se = runs.std(0, ddof=1) / math.sqrt(BATCHES)
    pkg = package(water, sun, base, matrix)
    rows = []
    for k, depth in enumerate(DEPTHS):
        rows.append(dict(
            water=water[0], sun=sun, depth=depth,
            I=f"{m[0, k]:.8e}", I_se=f"{se[0, k]:.2e}",
            Q=f"{m[1, k]:.8e}", Q_se=f"{se[1, k]:.2e}",
            U=f"{m[2, k]:.8e}", U_se=f"{se[2, k]:.2e}",
            pkg_I=f"{pkg.raman_lu[k]:.8e}",
            pkg_I_se=f"{pkg.raman_lu_se[k]:.2e}",
            pkg_Q=f"{pkg.raman_lu_q[k]:.8e}",
            pkg_Q_se=f"{pkg.raman_lu_q_se[k]:.2e}",
            pkg_U=f"{pkg.raman_lu_u[k]:.8e}",
            pkg_U_se=f"{pkg.raman_lu_u_se[k]:.2e}",
            sun_I=f"{pkg.sun.lu[k]:.8e}",
            sun_Q=f"{pkg.sun.lu_q[k]:.8e}",
            sun_U=f"{pkg.sun.lu_u[k]:.8e}"))
    print(water[0], sun, flush=True)
    return rows


def _write(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(path: str) -> None:
    """The four cases, two processes at a time (the seeds fix them; each
    takes up to about 6 GB, so four at once need more than 16 GB)."""
    cases = [(w, sun) for w in range(len(WATERS)) for sun in SUNS]
    with multiprocessing.Pool(2) as pool:
        rows = [r for part in pool.starmap(case, cases) for r in part]
    _write(path, rows)


def merge(path: str, parts: list[str]) -> None:
    """Join files written by ``--case`` in the order of ``main``."""
    rows = []
    for part in parts:
        with open(part, newline="") as f:
            rows.extend(csv.DictReader(f))
    order = {(w[0], s): i for i, (w, s) in enumerate(
        (w, s) for w in WATERS for s in SUNS)}
    rows.sort(key=lambda r: (order[(r["water"], float(r["sun"]))],
                             float(r["depth"])))
    _write(path, rows)


# -- section 166, check 3: two layers ---------------------------------------

SPLIT_M = 3.0
FF_TURBID = dict(refractive_index=1.05, junge_slope=3.5)
SEED_LAYERS = 166


class Stack:
    """Layers at one wavelength: each layer's c' and Medium, and the exact
    move of a photon by an optical path through them."""

    def __init__(self, wavelength, layers):
        self.tops = np.array([x[0] for x in layers], dtype=float)
        built = [medium_at(wavelength, a, b, ff, table)
                 for _, a, b, ff, table in layers]
        self.c = np.array([x[0] for x in built])
        self.media = [x[2] for x in built]
        self.tau_tops = np.concatenate(
            [[0.0], np.cumsum(self.c[:-1] * np.diff(self.tops))])

    def layer(self, z):
        return np.searchsorted(self.tops, z, side="right") - 1

    def tau(self, z):
        k = self.layer(z)
        return self.tau_tops[k] + self.c[k] * (z - self.tops[k])

    def depth(self, tau):
        k = np.searchsorted(self.tau_tops, tau, side="right") - 1
        return self.tops[k] + (tau - self.tau_tops[k]) / self.c[k]

    def move(self, z, mu, rng):
        """The new depth after a free path; at or above 0, the surface."""
        tau = self.tau(z) - np.log(1.0 - rng.random(z.size)) * mu
        out = np.zeros(z.size)
        below = tau > 0
        out[below] = self.depth(tau[below])
        return out


class ScalarRaman(KattawarXuRaman):
    """Eq. (9) alone: the (1,1) element, nothing else of the matrix."""

    def reduced(self, S, c):
        return S

    def per_sr(self, S, c):
        out = np.zeros_like(S)
        out[0] = S[0] * self.phase(c)
        return out


def _layer_estimate(total, z, d, e1, S, per_sr, tau, factor):
    """As _estimate, attenuated by the optical depth ``tau`` (a function
    of depth) between each photon and each depth above it."""
    up = np.tile([[0.0], [0.0], [-1.0]], d.shape[1])
    ref = np.array([[1.0], [0.0], [0.0]])
    cos_t = np.clip(np.sum(d * up, axis=0), -1.0, 1.0)
    e2 = _cross(d, e1)
    nrm = _plane_normal(d, up, e2)
    e1s = _cross(nrm, d)
    Sr = _rotate(S, np.sum(e1s * e1, axis=0), np.sum(e1s * e2, axis=0))
    Su = per_sr(Sr, cos_t) * factor
    e1o = _cross(nrm, up)
    Su = _rotate(Su, np.sum(ref * e1o, axis=0), np.sum(ref * nrm, axis=0))
    tz = tau(z)
    for k, tk in enumerate(tau(np.array(DEPTHS))):
        below = tz > tk
        att = np.exp(-(tz[below] - tk))
        total[:, k] += np.sum(Su[:3][:, below] * att, axis=1)


def _layer_scatter(stack, which, d, e1, S, rng, polarised):
    """Weight by each photon's layer's albedo, the light it sends straight
    up is left to the caller; draw each layer's scatterer and turn."""
    cos_s = np.empty(S.shape[1])
    reducers = []
    for m, medium in enumerate(stack.media):
        sel = which == m
        if np.any(sel):
            c_m, r_m = medium.scatter(S[:, sel], rng, polarised)
            cos_s[sel] = c_m
            reducers.append((sel, r_m))

    def reduce(X):
        out = np.empty_like(X)
        for sel, r_m in reducers:
            out[:, sel] = r_m(X[:, sel])
        return out
    return _turn(d, e1, S, cos_s, reduce, rng)


def _albedo(stack, which):
    return np.array([m.omega for m in stack.media])[which]


def _layer_per_sr(stack, which, polarised):
    def per_sr(X, c):
        out = np.empty_like(X)
        for m, medium in enumerate(stack.media):
            sel = which == m
            out[:, sel] = medium.per_sr(X[:, sel], c[sel], polarised)
        return out
    return per_sr


def run_layers(layers, sun, seed, photons, polarised):
    """One batch in layers: (3, depths) I, Q and U of the Raman light
    travelling straight up. ``layers``: (top, a and b at the emitted
    wavelength, a and b at the exciting one, Fournier-Forand parameters,
    ratios' table)."""
    rng = np.random.default_rng(seed)
    ex = Stack(EXCITING, [(x[0], x[3], x[4], x[5], x[6]) for x in layers])
    em = Stack(EMITTED, [(x[0], x[1], x[2], x[5], x[6]) for x in layers])
    raman = KattawarXuRaman(RHO) if polarised else ScalarRaman(RHO)
    total = np.zeros((3, len(DEPTHS)))
    mu0 = math.cos(math.radians(sun))
    d = np.tile([[math.sqrt(1 - mu0 * mu0)], [0.0], [mu0]], photons)
    e1 = _meridian_e1(d)
    S = np.zeros((4, photons))
    S[0] = RATIO
    d, e1, S = _flat(d, e1, S, True, polarised)
    z = np.zeros(photons)
    born = []
    while d.shape[1]:
        z = ex.move(z, d[2], rng)
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            d[:, i], e1[:, i], S[:, i] = _flat(d[:, i], e1[:, i], S[:, i],
                                               False, polarised)
        c_ = np.flatnonzero(~at)
        if c_.size:
            cd, ce, cS, cz = d[:, c_], e1[:, c_], S[:, c_], z[c_]
            which = ex.layer(cz)
            share = RAMAN_B / ex.c[which]
            _layer_estimate(total, cz, cd, ce, cS * share, raman.per_sr,
                            em.tau, 1.0)
            cos_r = raman.draw(rng, c_.size)
            rd, re1, rS = _turn(cd, ce, cS * share, cos_r,
                                lambda X, c=cos_r: raman.reduced(X, c), rng)
            born.append((cz.copy(), rd, re1, rS))
            cS = cS * _albedo(ex, which)
            d[:, c_], e1[:, c_], S[:, c_] = _layer_scatter(
                ex, which, cd, ce, cS, rng, polarised)
        weak = S[0] < _WEIGHT_FLOOR * RATIO
        lucky = rng.random(d.shape[1]) < 0.1
        S[:, weak & lucky] *= 10.0
        alive = ~weak | lucky
        d, e1, S, z = d[:, alive], e1[:, alive], S[:, alive], z[alive]
    z = np.concatenate([b[0] for b in born])
    d = np.concatenate([b[1] for b in born], axis=1)
    e1 = np.concatenate([b[2] for b in born], axis=1)
    S = np.concatenate([b[3] for b in born], axis=1)
    norm = S[0].copy()
    while d.shape[1]:
        z = em.move(z, d[2], rng)
        at = z <= 0
        if np.any(at):
            i = np.flatnonzero(at)
            d[:, i], e1[:, i], S[:, i] = _flat(d[:, i], e1[:, i], S[:, i],
                                               False, polarised)
        c_ = np.flatnonzero(~at)
        if c_.size:
            which = em.layer(z[c_])
            cd, ce = d[:, c_], e1[:, c_]
            cS = S[:, c_] * _albedo(em, which)
            _layer_estimate(total, z[c_], cd, ce, cS,
                            _layer_per_sr(em, which, polarised), em.tau, 1.0)
            d[:, c_], e1[:, c_], S[:, c_] = _layer_scatter(
                em, which, cd, ce, cS, rng, polarised)
        weak = S[0] < _WEIGHT_FLOOR * norm
        lucky = rng.random(d.shape[1]) < 0.1
        S[:, weak & lucky] *= 10.0
        alive = (~weak | lucky) & (S[0] > 0)
        d, e1, S, z, norm = (d[:, alive], e1[:, alive], S[:, alive],
                             z[alive], norm[alive])
    return total / photons


def _kokhanovsky_table():
    m = jerlov.kokhanovsky2003_scattering_matrix()
    return tuple(np.asarray(x, dtype=float) for x in
                 (m.angles_deg, m.f12, m.f22, m.f33, m.f34, m.f44))


def layer_waters():
    """(name, layers) for the two waters of check 3."""
    clear = (WATERS[0][1], WATERS[0][2], WATERS[0][3], WATERS[0][4], FF,
             table_s1a())
    turbid = (WATERS[1][1], WATERS[1][2], WATERS[1][3], WATERS[1][4],
              FF_TURBID, _kokhanovsky_table())
    return (("clear_over_turbid", [(0.0, *clear), (SPLIT_M, *turbid)]),
            ("turbid_over_clear", [(0.0, *turbid), (SPLIT_M, *clear)]))


def layered_package(layers, sun, seed, polarised):
    """The package's monte_carlo_layered_raman_light_field on the same
    layers (its own seeds)."""
    bw = float(jerlov.pure_water_scattering(EMITTED, salinity_psu=SALINITY))
    bwx = float(jerlov.pure_water_scattering(EXCITING,
                                             salinity_psu=SALINITY))
    em, ex = [], []
    for top, a, b, ax, bx, ff, table in layers:
        matrix = None
        if polarised:
            angle, f12, f22, f33, f34, f44 = table
            matrix = jerlov.ScatteringMatrix(
                angles_deg=angle, f12=f12, f22=f22, f33=f33, f34=f34,
                f44=f44, source="the tool's table")
        phase = jerlov.fournier_forand(**ff)
        em.append(jerlov.WaterLayer(top, a, b, bw, phase, None, matrix))
        ex.append(jerlov.WaterLayer(top, ax, bx, bwx, phase, None, matrix))
    return jerlov.monte_carlo_layered_raman_light_field(
        em, ex, EMITTED, salinity_psu=SALINITY, cut_deg=CUT,
        excitation_nm=EXCITING, excitation_ratio=RATIO, raman_b=RAMAN_B,
        raman_depolarisation=RHO, raman_units="energy",
        raman_in_absorption=True, refractive_index=N_WATER,
        sun_zenith_deg=sun, depth_m=math.inf, bottom_albedo=None,
        depths_m=list(DEPTHS), slab_m=0.1, zenith_step_deg=90.0,
        azimuth_step_deg=180.0, photons=PKG_PHOTONS, batches=BATCHES,
        seed=seed, wind="flat", surface_facets=None)


def layers_case(w: int, sun: float) -> list[dict]:
    """One two-layer water and one sun: the rows for its four depths."""
    name, layers = layer_waters()[w]
    base = SEED_LAYERS * 1000 + 100 * w + int(sun)
    out = {}
    for polarised in (True, False):
        runs = np.array([run_layers(layers, sun, base + 1000 * k + (
            0 if polarised else 500), PHOTONS, polarised)
            for k in range(BATCHES)])
        out[polarised] = (runs.mean(0),
                          runs.std(0, ddof=1) / math.sqrt(BATCHES))
    vec = layered_package(layers, sun, base, True)
    sca = layered_package(layers, sun, base + 50, False)
    (m, se), (ms, ses) = out[True], out[False]
    rows = []
    for k, depth in enumerate(DEPTHS):
        rows.append(dict(
            water=name, sun=sun, depth=depth,
            I=f"{m[0, k]:.8e}", I_se=f"{se[0, k]:.2e}",
            Q=f"{m[1, k]:.8e}", Q_se=f"{se[1, k]:.2e}",
            U=f"{m[2, k]:.8e}", U_se=f"{se[2, k]:.2e}",
            pkg_I=f"{vec.raman_lu[k]:.8e}",
            pkg_I_se=f"{vec.raman_lu_se[k]:.2e}",
            pkg_Q=f"{vec.raman_lu_q[k]:.8e}",
            pkg_Q_se=f"{vec.raman_lu_q_se[k]:.2e}",
            pkg_U=f"{vec.raman_lu_u[k]:.8e}",
            pkg_U_se=f"{vec.raman_lu_u_se[k]:.2e}",
            scalar_I=f"{ms[0, k]:.8e}", scalar_I_se=f"{ses[0, k]:.2e}",
            pkg_scalar=f"{sca.raman_lu[k]:.8e}",
            pkg_scalar_se=f"{sca.raman_lu_se[k]:.2e}"))
    print(name, sun, flush=True)
    return rows


def layers_merge(path: str, parts: list[str]) -> None:
    rows = []
    for part in parts:
        with open(part, newline="") as f:
            rows.extend(csv.DictReader(f))
    order = {n: i for i, (n, _) in enumerate(layer_waters())}
    rows.sort(key=lambda r: (order[r["water"]], float(r["sun"]),
                             float(r["depth"])))
    _write(path, rows)


if __name__ == "__main__":
    args = sys.argv[1:]
    if len(args) == 4 and args[0] == "--layers-case":
        _write(args[3], layers_case(int(args[1]), float(args[2])))
    elif len(args) >= 3 and args[0] == "--layers-merge":
        layers_merge(args[1], args[2:])
    elif len(args) == 4 and args[0] == "--case":
        # One case alone: --case WATER_INDEX SUN PART.csv.
        _write(args[3], case(int(args[1]), float(args[2])))
    elif len(args) >= 3 and args[0] == "--merge":
        merge(args[1], args[2:])
    elif len(args) == 1:
        main(args[0])
    else:
        sys.exit(__doc__)
