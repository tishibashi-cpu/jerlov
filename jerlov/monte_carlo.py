"""A light field under water by Monte Carlo. DECISIONS.md sections 38 to
40 and 138.

Photons enter through the surface, refracted and thinned by Fresnel
transmission: a flat surface, or, since 1.34.0, one facet of Cox and
Munk's isotropic wave slopes at each crossing (DECISIONS.md section 139).
Each travels a free path drawn from exp(-c s), and at its end is
scattered, never absorbed: instead its weight is multiplied by
b / c. Scattering is by pure water or by particles in proportion to their
share of b, at an angle drawn from that one's phase function and an
azimuth drawn uniformly. Light reaching the surface from below is
reflected back by the Fresnel reflectance (at a facet, if there are
waves) and the rest leaves; with waves, light that a facet sends towards
the surface again meets another facet, if the caller asks for it (since
1.35.0, DECISIONS.md section 141); light
reaching a bottom, if there is one, is reflected by its albedo into a
cosine-weighted direction. A photon whose weight falls below 1e-4
survives with probability 1/10 and ten times the weight.

Radiance and scalar irradiance at a depth are the path length photons
spend in a slab around it, per unit thickness; planar irradiance is the
weight crossing the depth. The radiance looking straight down at a depth
is also estimated the way rrs is, from every scattering below it (since
1.36.0, DECISIONS.md section 144). rrs straight up just below the surface
is a collision estimator: each scattering adds its weight times the phase
function towards straight up times exp(-c' z), each arrival at the bottom
its weight times albedo / pi times exp(-c' H), over the planar irradiance
just below the surface; c' is c less the particles' scattering that goes
straight on, which does not turn light out of the line of sight.

The engine is the one examples/radiance_distribution.py carried from
0.14.4 to 1.32.4 (checked against the exact solution for isotropic
scattering, Gershun's law, Jerlov's Kd and Tyler's lake; DECISIONS.md
sections 38 to 40), moved here with a bottom and the rrs estimator, which
draw no random number when not used: with no bottom it gives that
example's numbers bit for bit. Against Mobley et al.'s (1993) canonical
problems, solved by seven codes with HydroLight among them, it agrees in
46 of 51 published values (DECISIONS.md section 140).

Since 1.37.0 the light can be carried as Stokes vectors, with the
particles' scattering matrix as a required argument (DECISIONS.md section
149), under a flat surface and since 1.37.1 under waves (section 150),
checked against an independent implementation in ``tools/`` that
sections 145 to 148 checked against published tables.

Every choice that sets the result is a required argument; nothing is
defaulted (DECISIONS.md section 138, which amends section 12). Since
1.39.0 :func:`monte_carlo_raman_light_field` adds Raman scattering from one
exciting wavelength (section 156). Since 1.41.0
:func:`monte_carlo_layered_light_field` takes water in homogeneous layers,
drawing free paths with the largest c and rejecting the excess (null
collisions, section 165), and since 1.42.0
:func:`monte_carlo_layered_raman_light_field` the Raman light in them
(section 166). Left out: an atmosphere, the sky's
polarisation, fluorescence, water that varies within a layer, and of the
waves the wind's direction, whitecaps, and either light meeting a second
facet or the surface's shape between one facet and the next.
"""

from __future__ import annotations

import dataclasses
import functools
import math
import warnings
from dataclasses import dataclass
from typing import Any

import numpy as np

from . import _backend

from . import _data
from . import _parallel
from .fournier_forand import FournierForand
from .mie import MieScattering
from .petzold import ScatteringFunction
from . import polarisation as _pol
from .polarisation import ScatteringMatrix
from .backscattering import pure_water_scattering, pure_water_vsf
from .water import MissingQuantityError

#: What the method does not include, said in every result; the second
#: entry is for a flat surface, the third for waves.
LEFT_OUT = (
    "an atmosphere: the sun's beam or a sky of uniform radiance is given "
    "just above the surface",
    "waves: the surface is flat",
    "polarisation: the scalar equation",
    "inelastic scattering: no Raman scattering, no fluorescence",
    "water that varies with depth: one homogeneous layer",
)
_LEFT_OUT_WAVES = (
    "of the waves: the wind's direction (Cox and Munk's isotropic slopes), "
    "whitecaps and foam, and light meeting a second facet")
_LEFT_OUT_POLARISED = (
    "the sky's polarisation: the sun's beam or the sky is unpolarised "
    "above the surface")
_LEFT_OUT_ALL_FACETS = (
    "of the waves: the wind's direction (Cox and Munk's isotropic slopes), "
    "whitecaps and foam, and the surface's shape between one facet and the "
    "next: each facet light meets is drawn independently")

#: Cox and Munk (1954), J. Opt. Soc. Am. 44, 838-850, eq. (42), p. 221,
#: clean surface, converted from cm/s: the mean square slope is
#: 0.003 + 5.12e-3 W, W the wind in m/s at 12.5 m (41 ft, p. 199); as
#: transcribed in examples/wave_focusing.py (DECISIONS.md sections 44, 139).
COX_MUNK_MEAN_SQUARE_SLOPE = (0.003, 5.12e-3)

#: Below this weight a photon plays Russian roulette: it survives with
#: probability 1/10 at ten times the weight.
_WEIGHT_FLOOR = 1e-4


# -- the phase functions -----------------------------------------------------

def _inverse_cdf(angles_deg, vsf):
    """Cumulative probability against cos(angle), to draw angles from."""
    th = np.radians(angles_deg)
    f = vsf * 2 * np.pi * np.sin(th)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1])
                                           * np.diff(th))])
    return cdf / cdf[-1], np.cos(th), cdf[-1]


#: The particles' phase functions the Monte Carlo functions take: a
#: Petzold station (water and particles), a Fournier-Forand, or a Mie
#: result (the particles' alone; DECISIONS.md section 169), a spheroids'
#: result among them (a subclass, section 189).
_PHASES = (ScatteringFunction, FournierForand, MieScattering)


def _phase_name(p):
    """How ``inputs`` names the particles' phase function."""
    if isinstance(p, ScatteringFunction):
        return p.station
    if isinstance(p, MieScattering):
        if "shape" in p.inputs:                # a SpheroidScattering
            return f"spheroids {p.inputs['shape']}, {p.inputs['law']}"
        return f"Mie, {p.inputs['law']}"
    return (f"Fournier-Forand, n = {p.refractive_index:g}, mu = "
            f"{p.junge_slope:g}")


def _particle_phase(phase_function, cut_deg, salinity_psu):
    """The particles' phase function from ``cut_deg``: a table to draw
    from, the share of the particles' scattering below the cut (taken to
    go straight on), and the phase function per steradian on the table's
    angles, for the rrs estimator."""
    grid = np.geomspace(cut_deg, 180.0, 3000)
    grid[-1] = 180.0
    if isinstance(phase_function, ScatteringFunction):
        p = phase_function
        particles = np.asarray(p.vsf_at(grid)) - np.asarray(pure_water_vsf(
            grid, p.wavelength_nm, salinity_psu=salinity_psu))
        if np.any(particles <= 0):
            raise ValueError(
                f"{p.station}: pure water at salinity {salinity_psu:g} "
                "exceeds the measurement at some angle")
        cdf, cos_angle, measured = _inverse_cdf(grid, particles)
        b_particles = p.b - float(pure_water_scattering(
            p.wavelength_nm, salinity_psu=salinity_psu))
        per_sr = particles / b_particles
        straight = 1 - measured / b_particles
    else:
        per_sr = np.asarray(phase_function.phase_function(grid), dtype=float)
        cdf, cos_angle, measured = _inverse_cdf(grid, per_sr)
        straight = float(phase_function.cumulative(cut_deg))
        # the table's integral is 1 - straight, to the trapezoid's error;
        # its shape is what is drawn from, the share below is exact
    return dict(cdf=cdf, cos=cos_angle, straight=straight,
                angles=np.radians(grid), per_sr=per_sr,
                log_per_sr=_log_table(per_sr))


def _water_phase(wavelength_nm, salinity_psu):
    grid = np.linspace(0.0, 180.0, 1801)
    vsf = np.asarray(pure_water_vsf(grid, wavelength_nm,
                                    salinity_psu=salinity_psu))
    cdf, cos_angle, total = _inverse_cdf(grid, vsf)
    per_sr = vsf / total
    return dict(cdf=cdf, cos=cos_angle, angles=np.radians(grid),
                per_sr=per_sr, log_per_sr=_log_table(per_sr))


def _log_table(values):
    """The logarithm :func:`_per_sr` interpolates in, taken once with the
    table rather than at every call (DECISIONS.md section 168)."""
    return np.log(np.maximum(values, 1e-300))


def _lookup(query, grid, values):
    """Use the original grid and RNG, accelerating large 1-D lookups."""
    if (_backend.native is not None and np.ndim(query) == 1
            and len(query) >= 512 and len(grid) > 1 and grid[-1] > grid[0]):
        return _backend.native.interp(query, grid, values)
    return np.interp(query, grid, values)


def _per_sr(table, angle):
    """A phase function per steradian at ``angle`` (radians), from its
    table, log-linear between the table's angles; 0 below the table."""
    angles = table["angles"]
    logs = table.get("log_per_sr")
    if logs is None:            # a table built elsewhere (the tools')
        logs = _log_table(table["per_sr"])
    out = _lookup(angle, angles, logs)
    return np.where(angle < angles[0], 0.0, np.exp(out))


def _kind_per_sr(kinds, kind, angle):
    """The particles' phase function per steradian at ``angle``, each
    photon by its layer's table (DECISIONS.md section 165)."""
    if len(kinds) == 1:
        return _per_sr(kinds[0][0], angle)
    out = np.empty(angle.size)
    for k, (table, _) in enumerate(kinds):
        sel = kind == k
        if np.any(sel):
            out[sel] = _per_sr(table, angle[sel])
    return out


# -- the photons -------------------------------------------------------------

def _fresnel(mu, n1, n2):
    """Reflectance of a flat surface for unpolarised light; 1 beyond the
    critical angle."""
    mu = np.abs(mu)
    sin_t = n1 / n2 * np.sqrt(np.maximum(0.0, 1 - mu * mu))
    out = np.ones_like(mu)
    ok = sin_t < 1
    ct, ci = np.sqrt(1 - sin_t[ok] ** 2), mu[ok]
    rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
    rp = (n1 * ct - n2 * ci) / (n1 * ct + n2 * ci)
    out[ok] = 0.5 * (rs * rs + rp * rp)
    return out


def _turn(ux, uy, uz, cos_t, rng):
    """Turn each direction by its scattering angle, at a random azimuth."""
    phi = 2 * np.pi * rng.random(ux.size)
    sin_t = np.sqrt(np.maximum(0.0, 1 - cos_t ** 2))
    cp, sp = np.cos(phi), np.sin(phi)
    perp = np.sqrt(np.maximum(1e-12, 1 - uz * uz))
    pole = np.abs(uz) > 1 - 1e-12
    nx = np.where(pole, sin_t * cp,
                  sin_t * (ux * uz * cp - uy * sp) / perp + ux * cos_t)
    ny = np.where(pole, sin_t * sp,
                  sin_t * (uy * uz * cp + ux * sp) / perp + uy * cos_t)
    nz = np.where(pole, np.sign(uz) * cos_t, -sin_t * cp * perp + uz * cos_t)
    norm = np.sqrt(nx * nx + ny * ny + nz * nz)
    return nx / norm, ny / norm, nz / norm


def _front_share(mu, slope_variance):
    """For light meeting the surface at cosine ``mu`` (to the vertical),
    the mean over the facets that face it, slopes Gaussian, of the share
    of the beam each intercepts over a flat surface's, by its closed form
    (DECISIONS.md section 143): with x along the light's horizontal
    direction the share is 1 - tan(theta) z_x and the facet faces the
    light when z_x < cot(theta), so the mean is that of a truncated
    Gaussian, 1 + tan(theta) s phi(a) / Phi(a), a = cot(theta) / s, s^2
    the slope variance in one direction."""
    s = math.sqrt(slope_variance / 2)
    out = []
    for m in np.atleast_1d(np.asarray(mu, dtype=float)):
        sin = math.sqrt(max(0.0, 1.0 - m * m))
        if sin == 0.0:
            out.append(1.0)
            continue
        a = m / sin / s
        density = math.exp(-a * a / 2) / math.sqrt(2 * math.pi)
        below = 0.5 * math.erfc(-a / math.sqrt(2))
        out.append(1.0 + sin / m * s * density / below)
    return np.array(out)


@functools.lru_cache(maxsize=16)
def _front_share_table(slope_variance):
    """:func:`_front_share` on a grid of cosines, to interpolate in: within
    1e-5 of it up to 89.9 degrees (DECISIONS.md section 143). Facets turned
    away from the light are in shadow; dividing by this mean keeps the
    light that reaches the surface equal to what crosses a horizontal
    plane (DECISIONS.md section 140)."""
    mus = np.concatenate([np.geomspace(1e-4, 0.3, 1500, endpoint=False),
                          np.linspace(0.3, 1.0, 701)])
    return mus, _front_share(mus, slope_variance)


def _facets(d, slope_variance, rng):
    """Facet normals for directions ``d`` (3 x n, unit) meeting a surface
    whose slopes are Gaussian, each direction with variance
    ``slope_variance`` / 2 (Cox and Munk's isotropic form), and the weight
    of each, the share of the beam it intercepts over a flat surface's.

    The normal is the one on the side the light comes from (z is positive
    downwards: upward for light from the air, downward for light from the
    water). A facet that faces away from the light is drawn again.
    """
    n = d.shape[1]
    from_air = d[2] > 0
    normal = np.empty((3, n))
    todo = np.arange(n)
    sd = math.sqrt(slope_variance / 2)
    while todo.size:
        zx = rng.normal(0.0, sd, todo.size)
        zy = rng.normal(0.0, sd, todo.size)
        norm = np.sqrt(1 + zx * zx + zy * zy)
        side = np.where(from_air[todo], -1.0, 1.0)
        cand = np.array([-zx * side, -zy * side, side]) / norm
        ok = np.sum(cand * d[:, todo], axis=0) < 0
        normal[:, todo[ok]] = cand[:, ok]
        todo = todo[~ok]
    cos_i = -np.sum(normal * d, axis=0)
    w = cos_i / (np.abs(normal[2]) * np.abs(d[2]))
    mus, share = _front_share_table(slope_variance)
    w = w / np.interp(np.abs(d[2]), mus, share)
    return normal, cos_i, w


def _fresnel_cos(cos_i, n1, n2):
    """Fresnel's reflectance for unpolarised light at a local angle of
    incidence, and the cosine of the refracted angle (0 where all is
    reflected)."""
    sin_t = n1 / n2 * np.sqrt(np.maximum(0.0, 1 - cos_i * cos_i))
    out = np.ones_like(cos_i)
    cos_t = np.zeros_like(cos_i)
    ok = sin_t < 1
    ct, ci = np.sqrt(1 - sin_t[ok] ** 2), cos_i[ok]
    rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
    rp = (n1 * ct - n2 * ci) / (n1 * ct + n2 * ci)
    out[ok] = 0.5 * (rs * rs + rp * rp)
    cos_t[ok] = ct
    return out, cos_t


#: With ``surface_facets="all"``, light still at the surface after this many
#: facets is dropped (DECISIONS.md section 141; not expected to happen).
_MAX_FACETS = 50


def _follow_surface(d, from_air, slope_variance, n_water, rng):
    """Light at a wavy surface followed from facet to facet until it
    leaves (DECISIONS.md section 141).

    ``d`` (3 x n, unit) are the directions arriving, ``from_air`` whether
    each arrives from the air. Returns the directions it leaves in, the
    factor on each weight that stays in the water (0 for light that left
    to the air), the factor that left to the air, and the factor that
    reached a second facet. At each facet a branch that leaves to the air
    takes its Fresnel share of the weight; when neither does, one branch
    is chosen with its share as the probability and the weight is kept.
    """
    d = d.copy()
    n = d.shape[1]
    air = np.asarray(from_air, bool).copy()
    stay = np.ones(n)
    gone = np.zeros(n)
    second = np.zeros(n)
    todo = np.arange(n)
    for k in range(_MAX_FACETS):
        if not todo.size:
            break
        if k == 1:
            second[todo] = stay[todo]
        dk, ak = d[:, todo], air[todo]
        normal, cos_i, w = _facets(dk, slope_variance, rng)
        r = np.empty(todo.size)
        cos_t = np.empty(todo.size)
        for side, n1, n2 in ((ak, 1.0, n_water), (~ak, n_water, 1.0)):
            r[side], cos_t[side] = _fresnel_cos(cos_i[side], n1, n2)
        eta = np.where(ak, 1.0 / n_water, n_water)
        refl = dk + 2 * cos_i * normal
        refl /= np.linalg.norm(refl, axis=0)
        trans = eta * dk + (eta * cos_i - cos_t) * normal
        trans /= np.maximum(np.linalg.norm(trans, axis=0), 1e-300)
        stay[todo] *= w
        # from the air, reflected light travelling up leaves; from below,
        # refracted light travelling up leaves (none if all is reflected)
        refl_leaves = ak & (refl[2] < 0)
        trans_leaves = ~ak & (trans[2] < 0) & (r < 1)
        share_left = np.where(refl_leaves, r, np.where(trans_leaves, 1 - r,
                                                       0.0))
        gone[todo] += stay[todo] * share_left
        stay[todo] *= 1 - share_left
        pick = rng.random(todo.size) < r
        reflect = np.where(refl_leaves, False,
                           np.where(trans_leaves, True, pick))
        out = np.where(reflect, refl, trans)
        # a reflection keeps the side; a refraction crosses it
        side_now = np.where(reflect, ak, ~ak)
        d[:, todo] = out
        air[todo] = side_now
        # in the water travelling down it is done; anything else meets the
        # surface again (in the air travelling down, below travelling up)
        again = np.where(side_now, out[2] > 0, out[2] <= 0)
        todo = todo[again]
    stay[todo] = 0.0
    d[2] = np.maximum(d[2], 1e-12)
    return d, stay, gone, second


def _follow_surface_vector(d, from_air, state, slope_variance, n_water,
                           rng):
    """:func:`_follow_surface` for Stokes vectors (DECISIONS.md section
    150): ``state`` is (q, u, v, e1), each photon's Q, U and V over I and
    its reference axis. At each facet the shares are those of the
    photon's own Stokes vector in the facet's plane of incidence, and the
    branch taken carries its own state. Returns as :func:`_follow_surface`
    does, and the state."""
    d = d.copy()
    n = d.shape[1]
    q, u, v, e1 = (np.array(x, dtype=float, copy=True) for x in state)
    air = np.asarray(from_air, bool).copy()
    stay = np.ones(n)
    gone = np.zeros(n)
    second = np.zeros(n)
    todo = np.arange(n)
    for k in range(_MAX_FACETS):
        if not todo.size:
            break
        if k == 1:
            second[todo] = stay[todo]
        dk, ak = d[:, todo], air[todo]
        normal, cos_i, w = _facets(dk, slope_variance, rng)
        n1 = np.where(ak, 1.0, n_water)
        n2 = np.where(ak, n_water, 1.0)
        rp, rs, tp, ts, cos_t = _pol.fresnel(cos_i, n1, n2)
        s_plane = _pol.cross(dk, normal)
        line = np.linalg.norm(s_plane, axis=0) < 1e-12
        s_plane = _pol.unit(np.where(line, _pol.cross(dk, e1[:, todo]),
                                     s_plane))
        qa, ua = _pol.turn_to(q[todo], u[todo], e1[:, todo], dk,
                              _pol.cross(s_plane, dk))
        r, qr, ur, vr = _pol.reflect(qa, ua, v[todo], rp, rs)
        tr, qt, ut, vt = _pol.transmit(qa, ua, v[todo], tp, ts, cos_i, cos_t,
                                       n1, n2)
        eta = n1 / n2
        refl = dk + 2 * cos_i * normal
        refl /= np.linalg.norm(refl, axis=0)
        trans = eta * dk + (eta * cos_i - cos_t) * normal
        trans /= np.maximum(np.linalg.norm(trans, axis=0), 1e-300)
        stay[todo] *= w
        refl_leaves = ak & (refl[2] < 0)
        trans_leaves = ~ak & (trans[2] < 0) & (r < 1)
        share_left = np.where(refl_leaves, r, np.where(trans_leaves, tr,
                                                       0.0))
        gone[todo] += stay[todo] * share_left
        stay[todo] *= 1 - share_left
        pick = rng.random(todo.size) < r
        reflect = np.where(refl_leaves, False,
                           np.where(trans_leaves, True, pick))
        out = np.where(reflect, refl, trans)
        q[todo] = np.where(reflect, qr, qt)
        u[todo] = np.where(reflect, ur, ut)
        v[todo] = np.where(reflect, vr, vt)
        e1[:, todo] = _pol.cross(s_plane, out)
        side_now = np.where(reflect, ak, ~ak)
        d[:, todo] = out
        air[todo] = side_now
        again = np.where(side_now, out[2] > 0, out[2] <= 0)
        todo = todo[again]
    stay[todo] = 0.0
    d[2] = np.maximum(d[2], 1e-12)
    return d, stay, gone, second, (q, u, v, e1)


def _simulate(a, b, bw, particles, water, sun_zenith, seed, *, photons,
              depths, half_slab, n_water, d_zenith, d_azimuth,
              depth=math.inf, albedo=None, slope_variance=None,
              surface_facets="one", matrix=None, start=None, emit=None,
              layers=None):
    """One batch. ``sun_zenith`` in degrees, or None for an overcast sky of
    uniform radiance. z is positive downwards; the sun's light travels
    towards +x, so azimuth 0 is the direction away from the sun.

    Everything is per unit planar irradiance just above the surface.

    ``matrix``, a :class:`ScatteringMatrix`, carries Stokes vectors
    (DECISIONS.md sections 149 and 150): each photon's weight is its I,
    and it carries (q, u, v), its Q, U and V over I, with a reference axis.
    With None nothing of this is done and no random number more is drawn.

    ``start`` (DECISIONS.md section 156), a tuple (z, ux, uy, uz, weight)
    of arrays of ``photons`` each, starts the photons in the water there
    instead of at the surface (Raman photons); the surface's entry is
    drawn as usual and then replaced, and nothing counts as transmitted.
    ``emit``, a dict with ``gamma`` (Eq. 9's 1 + gamma cos^2) and ``rng``
    (a generator of its own), records at each collision a Raman photon:
    the depth, a direction drawn about the photon's own, and the
    photon's weight before scattering, returned as ``raman_births``.
    With neither, nothing of this is done and no random number more is
    drawn from ``rng``.

    ``layers`` (DECISIONS.md section 165), from :func:`_layered`, stands
    in for ``a``, ``b``, ``bw``, ``particles`` and ``matrix`` with a stack
    of homogeneous layers: free paths are drawn with the largest c (times
    ``majorant``, above 1 only in a test) and a path's end is a real
    collision with probability c / c_max of the layer it ends in. With
    None nothing of this is done and no random number more is drawn.
    """
    rng = np.random.default_rng(seed)
    if layers is None:
        c = a + b
    else:
        c = layers["c_max"]
        lay_c, lay_b, lay_bw = layers["c"], layers["b"], layers["bw"]
        lay_kind, kinds = layers["kind"], layers["kinds"]
        layer_of, tau_sight, lay_straight = _stack_sight(layers)

        def kind_ratios(angle, kind):
            """The particles' (F12, F22, F33, F34, F44) over F11, each
            photon by its layer's matrix."""
            if len(kinds) == 1:
                return kinds[0][1].ratios(angle)
            out = tuple(np.empty(angle.size) for _ in range(5))
            for k, (_, m) in enumerate(kinds):
                sel = kind == k
                if np.any(sel):
                    for o, r in zip(out, m.ratios(angle[sel])):
                        o[sel] = r
            return out
    if sun_zenith is None:
        mu_air = np.sqrt(rng.random(photons))     # cosine-weighted
        azimuth = np.pi * rng.random(photons)     # symmetric: fold to 0-180
    else:
        mu_air = np.full(photons, np.cos(np.radians(sun_zenith)))
        azimuth = np.zeros(photons)
    rough = slope_variance is not None
    if not rough:
        weight = 1 - _fresnel(mu_air, 1.0, n_water)
        reflected_above = float(np.sum(1 - weight))
        sin_w = np.sqrt(1 - mu_air ** 2) / n_water
        ux, uy = sin_w * np.cos(azimuth), sin_w * np.sin(azimuth)
        uz = np.sqrt(1 - sin_w ** 2)
    elif surface_facets == "all":
        s_air = np.sqrt(1 - mu_air ** 2)
        d = np.array([s_air * np.cos(azimuth), s_air * np.sin(azimuth),
                      mu_air])
        if matrix is None:
            t, weight, gone, second = _follow_surface(
                d, np.ones(photons, bool), slope_variance, n_water, rng)
        else:
            zero = np.zeros(photons)
            t, weight, gone, second, state = _follow_surface_vector(
                d, np.ones(photons, bool), (zero, zero, zero,
                                            _pol.meridian_e1(d)),
                slope_variance, n_water, rng)
        reflected_above = float(np.sum(gone))
        ux, uy, uz = t[0].copy(), t[1].copy(), t[2].copy()
        again_in = float(np.sum(second))
    else:
        s_air = np.sqrt(1 - mu_air ** 2)
        d = np.array([s_air * np.cos(azimuth), s_air * np.sin(azimuth),
                      mu_air])
        normal, cos_i, w = _facets(d, slope_variance, rng)
        r, cos_t = _fresnel_cos(cos_i, 1.0, n_water)
        eta = 1.0 / n_water
        t = eta * d + (eta * cos_i - cos_t) * normal
        t /= np.linalg.norm(t, axis=0)
        weight = w * (1 - r)
        reflected_above = float(np.sum(w * r))
        ux, uy, uz = t[0].copy(), t[1].copy(), t[2].copy()
        # a refracted direction pointing up again would need a second facet
        lost = uz <= 0
        weight[lost] = 0.0
        uz[lost] = 1.0
    transmitted = float(np.sum(weight))
    ed_surface = transmitted
    vector = matrix is not None
    if vector:
        # the light refracted in is polarised in the plane of incidence,
        # the meridian plane of its direction (the sun's light is not)
        s_air = np.sqrt(1 - mu_air ** 2)
        d_air = np.array([s_air * np.cos(azimuth), s_air * np.sin(azimuth),
                          mu_air])
        d_in = np.array([ux, uy, uz])
        if not rough:
            facet, cos_e = np.array([[0.0], [0.0], [-1.0]]), mu_air
        else:
            facet, cos_e = normal if surface_facets == "one" else None, \
                cos_i if surface_facets == "one" else None
        if facet is None:               # "all": followed with the facets
            q, u, v, e1 = state
        else:
            s_plane = _pol.cross(d_air, facet)
            normal_in = np.linalg.norm(s_plane, axis=0) < 1e-12
            s_plane = _pol.unit(np.where(
                normal_in, _pol.cross(d_in, _pol.meridian_e1(d_in, azimuth)),
                s_plane))
            _, _, tp, ts, ct = _pol.fresnel(cos_e, 1.0, n_water)
            _, q, u, v = _pol.transmit(np.zeros(photons), np.zeros(photons),
                                       np.zeros(photons), tp, ts, cos_e, ct,
                                       1.0, n_water)
            e1 = _pol.cross(s_plane, d_in)
        up_axis = np.array([[0.0], [0.0], [-1.0]])
        lu_ref = np.array([[1.0], [0.0], [0.0]])   # the sun's plane
    z = np.zeros(photons)
    scattered = np.zeros(photons, bool)
    if start is not None:
        z, ux, uy, uz, weight = (np.array(x, dtype=float)
                                 for x in start[:5])
        if vector:                      # their Stokes state (section 158)
            q, u, v = (np.array(x, dtype=float) for x in start[5:8])
            e1 = np.array(start[8:11], dtype=float)
        scattered = np.ones(photons, bool)
        transmitted = reflected_above = ed_surface = 0.0
    births = []
    eu_surface = 0.0
    # the light the Raman births send straight up (section 157)
    birth_lu = 0.0
    birth_lu_depth = np.zeros(depths.size)
    birth_lu_qu = np.zeros((2, depths.size))
    n_th, n_ph = int(180 / d_zenith), int(180 / d_azimuth)
    radiance = np.zeros((depths.size, n_th, n_ph))
    if vector:
        radiance_qu = np.zeros((3, depths.size, n_th, n_ph))
        lu_qu = np.zeros((2, depths.size))
    e0, ed, eu, e0u = (np.zeros(depths.size) for _ in range(4))
    ed_bottom = 0.0
    lu = 0.0
    # the radiance travelling straight up at each depth, by the same
    # collision estimator as rrs, started at that depth (section 144)
    lu_depth = np.zeros(depths.size)
    arrived_below = again_below = 0.0
    bottom = math.isfinite(depth)
    # Scattering by less than the cut goes straight on and so does not turn
    # light out of the line of sight: towards the surface it attenuates by
    # c less that share (DECISIONS.md section 138).
    if layers is None:
        c_sight = c - (b - bw) * particles["straight"]

    alive = np.arange(photons)
    while alive.size:
        i = alive
        mu = uz[i]
        step = -np.log(1.0 - rng.random(i.size)) / c
        z0 = z[i]
        z1 = z0 + step * mu
        surfaced = z1 < 0
        z1 = np.where(surfaced, 0.0, z1)
        step = np.where(surfaced, z0 / np.maximum(-mu, 1e-12), step)
        if bottom:
            floored = z1 > depth
            z1 = np.where(floored, depth, z1)
            step = np.where(floored, (depth - z0) / np.maximum(mu, 1e-12),
                            step)
        else:
            floored = np.zeros(i.size, bool)
        lo, hi = np.minimum(z0, z1), np.maximum(z0, z1)
        th = np.minimum((np.degrees(np.arccos(np.clip(mu, -1, 1)))
                         / d_zenith).astype(int), n_th - 1)
        ph = np.minimum((np.abs(np.degrees(np.arctan2(uy[i], ux[i])))
                         / d_azimuth).astype(int), n_ph - 1)
        if vector:
            # Q, U and V in the meridian plane of each direction; the half
            # of azimuth folded onto the other is its mirror image, in which
            # U and V change sign (section 149)
            di = np.array([ux[i], uy[i], uz[i]])
            qm, um = _pol.turn_to(q[i], u[i], e1[:, i], di,
                                  _pol.meridian_e1(di))
            mirror = np.where(uy[i] < 0, -1.0, 1.0)
            stokes = (qm, um * mirror, v[i] * mirror)
        # the same values as before, each taken once (section 168)
        w_i = weight[i]
        abs_mu = np.abs(mu)
        steep = abs_mu > 1e-9
        dz_den = np.maximum(abs_mu, 1e-9)
        going_up, going_down = mu < 0, mu > 0
        scat_i = scattered[i]
        for k, zk in enumerate(depths):
            dz = np.clip(np.minimum(hi, zk + half_slab)
                         - np.maximum(lo, zk - half_slab), 0.0, None)
            path = np.minimum(np.where(steep, dz / dz_den,
                                       step * (dz > 0)), step)
            w_path = w_i * path
            e0[k] += np.sum(w_path) / (2 * half_slab)
            e0u[k] += np.sum(w_path[going_up]) / (2 * half_slab)
            seen = (path > 0) & scat_i
            if seen.any():
                cells = (th[seen], ph[seen])
                np.add.at(radiance[k], cells,
                          w_i[seen] * path[seen] / (2 * half_slab))
                if vector:
                    for m in range(3):
                        np.add.at(radiance_qu[m, k], cells,
                                  (w_path * stokes[m])[seen]
                                  / (2 * half_slab))
            cross = (z0 - zk) * (z1 - zk) < 0
            ed[k] += np.sum(w_i[cross & going_down])
            eu[k] += np.sum(w_i[cross & going_up])
        z[i] = z1

        up = i[surfaced]
        eu_surface += float(np.sum(weight[up]))
        if not rough and vector:
            d_up = np.array([ux[up], uy[up], uz[up]])
            s_plane = _pol.cross(d_up, np.array([[0.0], [0.0], [1.0]]))
            flat = np.linalg.norm(s_plane, axis=0) < 1e-12
            s_plane = _pol.unit(np.where(flat, _pol.cross(d_up, e1[:, up]),
                                         s_plane))
            qa, ua = _pol.turn_to(q[up], u[up], e1[:, up], d_up,
                                  _pol.cross(s_plane, d_up))
            rp, rs, _, _, _ = _pol.fresnel(-uz[up], n_water, 1.0)
            factor, q[up], u[up], v[up] = _pol.reflect(qa, ua, v[up], rp, rs)
            weight[up] *= factor
            uz[up] = -uz[up]
            e1[:, up] = _pol.cross(s_plane,
                                   np.array([ux[up], uy[up], uz[up]]))
        elif not rough:
            weight[up] *= _fresnel(uz[up], n_water, 1.0)
            uz[up] = -uz[up]
        elif up.size and surface_facets == "all" and vector:
            d = np.array([ux[up], uy[up], uz[up]])
            arrived_below += float(np.sum(weight[up]))
            out, stay, _, second, state = _follow_surface_vector(
                d, np.zeros(up.size, bool),
                (q[up], u[up], v[up], e1[:, up]), slope_variance, n_water,
                rng)
            q[up], u[up], v[up], e1[:, up] = state
            again_below += float(np.sum(weight[up] * second))
            weight[up] *= stay
            ux[up], uy[up], uz[up] = out[0], out[1], out[2]
        elif up.size and surface_facets == "all":
            d = np.array([ux[up], uy[up], uz[up]])
            arrived_below += float(np.sum(weight[up]))
            out, stay, _, second = _follow_surface(
                d, np.zeros(up.size, bool), slope_variance, n_water, rng)
            again_below += float(np.sum(weight[up] * second))
            weight[up] *= stay
            ux[up], uy[up], uz[up] = out[0], out[1], out[2]
        elif up.size and vector:
            d = np.array([ux[up], uy[up], uz[up]])
            normal, cos_i, w = _facets(d, slope_variance, rng)
            out = d + 2 * cos_i * normal
            out /= np.linalg.norm(out, axis=0)
            s_plane = _pol.cross(d, normal)
            line = np.linalg.norm(s_plane, axis=0) < 1e-12
            s_plane = _pol.unit(np.where(line, _pol.cross(d, e1[:, up]),
                                         s_plane))
            qa, ua = _pol.turn_to(q[up], u[up], e1[:, up], d,
                                  _pol.cross(s_plane, d))
            rp, rs, _, _, _ = _pol.fresnel(cos_i, n_water, 1.0)
            factor, q[up], u[up], v[up] = _pol.reflect(qa, ua, v[up], rp, rs)
            e1[:, up] = _pol.cross(s_plane, out)
            # reflected light still travelling up meets no second facet
            weight[up] *= np.where(out[2] > 0, w * factor, 0.0)
            ux[up], uy[up], uz[up] = out[0], out[1], np.maximum(out[2], 1e-12)
        elif up.size:
            d = np.array([ux[up], uy[up], uz[up]])
            normal, cos_i, w = _facets(d, slope_variance, rng)
            r, _ = _fresnel_cos(cos_i, n_water, 1.0)
            out = d + 2 * cos_i * normal
            out /= np.linalg.norm(out, axis=0)
            # reflected light still travelling up meets no second facet
            weight[up] *= np.where(out[2] > 0, w * r, 0.0)
            ux[up], uy[up], uz[up] = out[0], out[1], np.maximum(out[2], 1e-12)
        ed_surface += float(np.sum(weight[up]))

        if bottom:
            down = i[floored]
            ed_bottom += float(np.sum(weight[down]))
            if layers is None:
                lu += float(np.sum(weight[down])) * albedo / math.pi \
                    * math.exp(-c_sight * depth)
                lu_depth += float(np.sum(weight[down])) * albedo / math.pi \
                    * np.exp(-c_sight * (depth - depths))
            else:
                tau_b = float(tau_sight(np.array([depth]))[0])
                lu += float(np.sum(weight[down])) * albedo / math.pi \
                    * math.exp(-tau_b)
                lu_depth += float(np.sum(weight[down])) * albedo / math.pi \
                    * np.exp(-(tau_b - tau_sight(depths)))
            weight[down] *= albedo
            mu_b = np.sqrt(rng.random(down.size))
            phi_b = 2 * np.pi * rng.random(down.size)
            s_b = np.sqrt(1 - mu_b * mu_b)
            ux[down], uy[down], uz[down] = (s_b * np.cos(phi_b),
                                            s_b * np.sin(phi_b), -mu_b)
            scattered[down] = True
            if vector:              # a Lambertian bottom depolarises
                q[down] = u[down] = v[down] = 0.0
                e1[:, down] = _pol.meridian_e1(
                    np.array([ux[down], uy[down], uz[down]]))

        hit = i[~surfaced & ~floored]
        if layers is not None:
            # a real collision with probability c / c_max (section 165)
            k_hit = layer_of(z[hit])
            real = rng.random(hit.size) * c < lay_c[k_hit]
            hit, k_hit = hit[real], k_hit[real]
            b, bw = lay_b[k_hit], lay_bw[k_hit]
            kind = lay_kind[k_hit]
            hit_c = lay_c[k_hit]
        if emit is not None and hit.size:
            g = emit["gamma"]
            cos_r = np.empty(hit.size)
            todo = np.arange(hit.size)
            while todo.size:            # 1 + g cos^2, by rejection
                m = 2 * emit["rng"].random(todo.size) - 1
                ok = emit["rng"].random(todo.size) * (1 + g) < 1 + g * m * m
                cos_r[todo[ok]] = m[ok]
                todo = todo[~ok]
            rx, ry, rz = _turn(ux[hit], uy[hit], uz[hit], cos_r, emit["rng"])
            cs = emit["c_sight"]
            # in layers the birth's weight is divided here by the c of its
            # own layer, which one layer divides by afterwards (section 166)
            w_birth = weight[hit] if layers is None else weight[hit] / hit_c
            if layers is not None:
                tau_em = emit["tau_sight"]
                tau_birth = tau_em(z[hit])
                tau_em_k = tau_em(depths)
            if not vector:
                births.append((z[hit].copy(), rx, ry, rz,
                               w_birth.copy()))
                # Eq. (9) per steradian towards straight up, attenuated at
                # the emitted wavelength (section 157)
                up = -uz[hit]
                sent = w_birth * (1 + g * up * up) / (4 * math.pi
                                                      * (1 + g / 3))
            else:
                # the Raman matrix, Hansen and Travis's form with delta =
                # 2 rho / (1 + rho), in the scattering plane (section 158)
                d_old = np.array([ux[hit], uy[hit], uz[hit]])
                d_new = np.array([rx, ry, rz])
                nrm = _pol.cross(d_old, d_new)
                line = np.linalg.norm(nrm, axis=0) < 1e-12
                nrm = _pol.unit(np.where(line, _pol.cross(d_old, e1[:, hit]),
                                         nrm))
                qs, us = _pol.turn_to(q[hit], u[hit], e1[:, hit], d_old,
                                      _pol.cross(nrm, d_old))
                f, qn, un, vn = _pol.apply_ratios(
                    qs, us, v[hit], _pol.water_ratios(
                        np.arccos(np.clip(cos_r, -1.0, 1.0)),
                        emit["delta"]))
                e1n = _pol.cross(nrm, d_new)
                births.append((z[hit].copy(), rx, ry, rz, w_birth * f,
                               qn, un, vn, e1n[0], e1n[1], e1n[2]))
                # towards straight up, Q and U referred to the plane of
                # azimuth 0, as the elastic estimator does (section 149)
                nrm = _pol.cross(d_old, up_axis)
                line = np.linalg.norm(nrm, axis=0) < 1e-12
                nrm = _pol.unit(np.where(line, _pol.cross(d_old, e1[:, hit]),
                                         nrm))
                qs, us = _pol.turn_to(q[hit], u[hit], e1[:, hit], d_old,
                                      _pol.cross(nrm, d_old))
                up = -uz[hit]
                f, qn, un, _ = _pol.apply_ratios(
                    qs, us, v[hit], _pol.water_ratios(
                        np.arccos(np.clip(up, -1.0, 1.0)), emit["delta"]))
                sent = w_birth * f * (1 + g * up * up) / (
                    4 * math.pi * (1 + g / 3))
                qr, ur = _pol.turn_to(sent * qn, sent * un,
                                      _pol.cross(nrm, up_axis), up_axis,
                                      lu_ref)
                for k, zk in enumerate(depths):
                    below = z[hit] > zk
                    if layers is None:
                        att = np.exp(-cs * (z[hit][below] - zk))
                    else:
                        att = np.exp(-(tau_birth[below] - tau_em_k[k]))
                    birth_lu_qu[0, k] += float(np.sum(qr[below] * att))
                    birth_lu_qu[1, k] += float(np.sum(ur[below] * att))
            if layers is None:
                birth_lu += float(np.sum(sent * np.exp(-cs * z[hit])))
            else:
                birth_lu += float(np.sum(sent * np.exp(-tau_birth)))
            for k, zk in enumerate(depths):
                below = z[hit] > zk
                if layers is None:
                    att = np.exp(-cs * (z[hit][below] - zk))
                else:
                    att = np.exp(-(tau_birth[below] - tau_em_k[k]))
                birth_lu_depth[k] += float(np.sum(sent[below] * att))
        weight[hit] *= b / (c if layers is None else hit_c)
        # rrs: what this scattering sends straight up, to the surface
        angle = np.arccos(np.clip(-uz[hit], -1.0, 1.0))
        if vector:
            # the matrix towards straight up, in the scattering plane, then
            # referred to the plane of azimuth 0 (section 149)
            dh = np.array([ux[hit], uy[hit], uz[hit]])
            nrm = _pol.cross(dh, up_axis)
            line = np.linalg.norm(nrm, axis=0) < 1e-12
            nrm = _pol.unit(np.where(line, _pol.cross(dh, e1[:, hit]), nrm))
            qs, us = _pol.turn_to(q[hit], u[hit], e1[:, hit], dh,
                                  _pol.cross(nrm, dh))
            stokes_up = np.zeros((3, hit.size))
            if layers is None:
                part_sr, part_ratios = (_per_sr(particles, angle),
                                        matrix.ratios(angle))
            else:
                part_sr = _kind_per_sr(kinds, kind, angle)
                part_ratios = kind_ratios(angle, kind)
            for share, per_sr, ratios in (
                    (bw, _per_sr(water, angle), _pol.water_ratios(angle)),
                    (b - bw, part_sr, part_ratios)):
                f, qn, un, _ = _pol.apply_ratios(qs, us, v[hit], ratios)
                stokes_up += share * per_sr * f * np.array([np.ones_like(f),
                                                            qn, un]) / b
            qr, ur = _pol.turn_to(stokes_up[1], stokes_up[2],
                                  _pol.cross(nrm, up_axis), up_axis, lu_ref)
            p_up = stokes_up[0]
        elif layers is None:
            p_up = (bw * _per_sr(water, angle)
                    + (b - bw) * _per_sr(particles, angle)) / b
        else:
            p_up = (bw * _per_sr(water, angle)
                    + (b - bw) * _kind_per_sr(kinds, kind, angle)) / b
        if layers is None:
            lu += float(np.sum(weight[hit] * p_up
                               * np.exp(-c_sight * z[hit])))
        else:
            tau_hit = tau_sight(z[hit])
            tau_k = tau_sight(depths)
            lu += float(np.sum(weight[hit] * p_up * np.exp(-tau_hit)))
        for k, zk in enumerate(depths):
            below = z[hit] > zk
            if layers is None:
                att = np.exp(-c_sight * (z[hit][below] - zk))
            else:
                att = np.exp(-(tau_hit[below] - tau_k[k]))
            lu_depth[k] += float(np.sum((weight[hit] * p_up)[below] * att))
            if vector:
                att = weight[hit][below] * att
                lu_qu[0, k] += float(np.sum(att * qr[below]))
                lu_qu[1, k] += float(np.sum(att * ur[below]))
        by_water = rng.random(hit.size) < bw / b
        cos_t = np.empty(hit.size)
        cos_t[by_water] = _lookup(rng.random(by_water.sum()),
                                    water["cdf"], water["cos"])
        n_part = int((~by_water).sum())
        if layers is None:
            straight = rng.random(n_part) < particles["straight"]
            cos_t[~by_water] = np.where(
                straight, 1.0,
                _lookup(rng.random(n_part), particles["cdf"],
                          particles["cos"]))
        else:
            part_kind = kind[~by_water]
            straight = rng.random(n_part) < lay_straight[k_hit[~by_water]]
            draw = rng.random(n_part)
            drawn = np.empty(n_part)
            for k, (table, _) in enumerate(kinds):
                sel = part_kind == k
                drawn[sel] = _lookup(draw[sel], table["cdf"], table["cos"])
            cos_t[~by_water] = np.where(straight, 1.0, drawn)
        if vector:
            d_old = np.array([ux[hit], uy[hit], uz[hit]])
        ux[hit], uy[hit], uz[hit] = _turn(ux[hit], uy[hit], uz[hit], cos_t,
                                          rng)
        scattered[hit] = True
        if vector:
            d_new = np.array([ux[hit], uy[hit], uz[hit]])
            nrm = _pol.cross(d_old, d_new)
            line = np.linalg.norm(nrm, axis=0) < 1e-12
            nrm = _pol.unit(np.where(line, _pol.cross(d_old, e1[:, hit]),
                                     nrm))
            qs, us = _pol.turn_to(q[hit], u[hit], e1[:, hit], d_old,
                                  _pol.cross(nrm, d_old))
            theta = np.arccos(np.clip(cos_t, -1.0, 1.0))
            wr = _pol.water_ratios(theta)
            pr = (matrix.ratios(theta) if layers is None
                  else kind_ratios(theta, kind))
            ratios = tuple(np.where(by_water, w_, p_) for w_, p_ in
                           zip(wr, pr))
            f, qn, un, vn = _pol.apply_ratios(qs, us, v[hit], ratios)
            # light that goes straight on is not turned and keeps its state
            keep = cos_t >= 1.0
            weight[hit] *= np.where(keep, 1.0, f)
            q[hit] = np.where(keep, q[hit], qn)
            u[hit] = np.where(keep, u[hit], un)
            v[hit] = np.where(keep, v[hit], vn)
            e1[:, hit] = np.where(keep, e1[:, hit], _pol.cross(nrm, d_new))

        weak = alive[weight[alive] < _WEIGHT_FLOOR]
        keep = rng.random(weak.size) < 0.1
        weight[weak[keep]] *= 10.0
        weight[weak[~keep]] = 0.0
        alive = alive[weight[alive] > 0]

    edges = np.radians(np.arange(n_th + 1) * d_zenith)
    d_omega = ((np.cos(edges[:-1]) - np.cos(edges[1:]))
               * np.radians(d_azimuth) * 2)          # both folded halves
    out = dict(radiance=radiance / photons / d_omega[None, :, None],
               e0=e0 / photons, ed=ed / photons, eu=eu / photons,
               e0u=e0u / photons, ed_bottom=ed_bottom / photons,
               lu=lu_depth / photons,
               rrs=lu / ed_surface if ed_surface else math.nan,
               transmitted=transmitted / photons,
               reflected=reflected_above / photons)
    # the light at the surface from below, and what goes down from it (Ed
    # just below the surface), and Lu there unnormalised (section 156)
    out.update(eu_surface=eu_surface / photons,
               ed_surface=ed_surface / photons, lu_surface=lu / photons)
    if emit is not None:
        out.update(birth_lu=birth_lu / photons,
                   birth_lu_depth=birth_lu_depth / photons,
                   birth_lu_qu=birth_lu_qu / photons)
        out["raman_births"] = tuple(
            np.concatenate([x[k] for x in births]) if births
            else np.zeros(0) for k in range(11 if vector else 5))
    if vector:
        out.update(radiance_qu=radiance_qu / photons
                   / d_omega[None, None, :, None],
                   lu_qu=lu_qu / photons)
    if rough and surface_facets == "all":
        # the share of the light that met more than one facet (section 141)
        out.update(second_facet_entering=again_in / photons,
                   second_facet_below=(again_below / arrived_below
                                       if arrived_below else 0.0))
    return out


# -- the public function -----------------------------------------------------

@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class MonteCarloLightField:
    """What :func:`monte_carlo_light_field` returns.

    Everything is per unit planar irradiance just above the surface; the
    ``batch_*`` fields hold each batch, the others their means, and the
    ``*_se`` fields the standard error of the mean over the batches.
    ``lu`` (since 1.36.0) is the radiance travelling straight up, seen
    looking straight down, at each depth, by a collision estimator that
    every scattering below the depth feeds (DECISIONS.md section 144);
    ``radiance`` is the path length estimate in cells.

    With a :class:`ScatteringMatrix` as ``polarisation`` (since 1.37.0,
    DECISIONS.md section 149) the light is carried as Stokes vectors:
    ``radiance_q``, ``radiance_u`` and ``radiance_v`` are Q, U and V in the
    radiance's cells, each referred to the meridian plane of its own
    direction (Q = I_par - I_perp, the plane through the vertical); in the
    half of azimuth folded onto the other U and V change sign, so that
    they are those of azimuth 0 to 180. ``lu_q`` and ``lu_u`` are Q and U
    of ``lu``, referred to the plane of azimuth 0, the sun's. Without one
    they are None.
    """

    depths_m: np.ndarray
    zenith_edges_deg: np.ndarray
    azimuth_edges_deg: np.ndarray
    batch_ed: np.ndarray
    batch_eu: np.ndarray
    batch_e0: np.ndarray
    batch_radiance: np.ndarray
    batch_rrs: np.ndarray
    ed: np.ndarray
    eu: np.ndarray
    e0: np.ndarray
    radiance: np.ndarray
    kd: np.ndarray
    kd_se: np.ndarray
    mean_cosine: np.ndarray
    mean_cosine_se: np.ndarray
    eu_over_ed: np.ndarray
    eu_over_ed_se: np.ndarray
    e0_over_ed: np.ndarray
    e0_over_ed_se: np.ndarray
    rrs: float
    rrs_se: float
    reflected_at_surface: float
    reflected_at_surface_se: float
    transmitted_at_surface: float
    transmitted_at_surface_se: float
    batch_lu: np.ndarray
    lu: np.ndarray
    lu_se: np.ndarray
    inputs: dict
    left_out: tuple
    radiance_q: np.ndarray | None = None
    radiance_u: np.ndarray | None = None
    radiance_v: np.ndarray | None = None
    batch_radiance_q: np.ndarray | None = None
    batch_radiance_u: np.ndarray | None = None
    batch_radiance_v: np.ndarray | None = None
    batch_lu_q: np.ndarray | None = None
    batch_lu_u: np.ndarray | None = None
    lu_q: np.ndarray | None = None
    lu_q_se: np.ndarray | None = None
    lu_u: np.ndarray | None = None
    lu_u_se: np.ndarray | None = None

    def as_dict(self) -> dict[str, Any]:
        """The means, their standard errors, the inputs and what was left
        out, as plain lists and numbers."""
        out: dict[str, Any] = {}
        for name in ("depths_m", "ed", "eu", "e0", "kd", "kd_se",
                     "mean_cosine", "mean_cosine_se", "eu_over_ed",
                     "eu_over_ed_se", "e0_over_ed", "e0_over_ed_se", "lu",
                     "lu_se"):
            out[name] = np.asarray(getattr(self, name)).tolist()
        for name in ("lu_q", "lu_q_se", "lu_u", "lu_u_se"):
            value = getattr(self, name)
            out[name] = None if value is None else np.asarray(value).tolist()
        out.update(rrs=self.rrs, rrs_se=self.rrs_se,
                   reflected_at_surface=self.reflected_at_surface,
                   reflected_at_surface_se=self.reflected_at_surface_se,
                   transmitted_at_surface=self.transmitted_at_surface,
                   transmitted_at_surface_se=self.transmitted_at_surface_se,
                   inputs=dict(self.inputs), left_out=list(self.left_out),
                   method="Monte Carlo, DECISIONS.md sections 138 and 139")
        return out


def _number(name, value, *, low=None, high=None, low_open=False,
            high_open=False):
    if value is None:
        raise MissingQuantityError(f"{name} is required; there is no default")
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be a number, not {value!r}") from None
    if not math.isfinite(x):
        raise ValueError(f"{name} must be finite, not {value!r}")
    if low is not None and (x < low or (low_open and x == low)):
        side = "above" if low_open else "at least"
        raise ValueError(f"{name} must be {side} {low:g}, not {x:g}")
    if high is not None and (x > high or (high_open and x == high)):
        side = "below" if high_open else "at most"
        raise ValueError(f"{name} must be {side} {high:g}, not {x:g}")
    return x


def _count(name, value, low):
    if value is None:
        raise MissingQuantityError(f"{name} is required; there is no default")
    if isinstance(value, (float, np.floating)) or not isinstance(
            value, (int, np.integer)):
        raise TypeError(f"{name} must be a whole number, not {value!r}")
    if value < low:
        raise ValueError(f"{name} must be at least {low}, not {value}")
    return int(value)


def _required(name, value):
    if value is None:
        raise MissingQuantityError(f"{name} is required; there is no default")
    return value


def _frozen_f(x):
    return _data._frozen(np.asarray(x, dtype=float))


def _mean_se(values):
    v = np.asarray(values, dtype=float)
    return (v.mean(axis=0), v.std(axis=0, ddof=1) / math.sqrt(len(values)))


def _assemble(runs, depths, steps, inputs, left_out, polarisation):
    """A :class:`MonteCarloLightField` from the batches' runs."""
    frozen, mean_se = _frozen_f, _mean_se
    batch = {k: np.array([r[k] for r in runs])
             for k in ("ed", "eu", "e0", "radiance", "rrs", "lu")}
    with np.errstate(divide="ignore", invalid="ignore"):
        kd, kd_se = mean_se([np.log(r["ed"][:-1] / r["ed"][1:])
                             / np.diff(depths) for r in runs])
        mu, mu_se = mean_se([(r["ed"] - r["eu"]) / r["e0"] for r in runs])
        ratio_u, ratio_u_se = mean_se([r["eu"] / r["ed"] for r in runs])
        ratio_0, ratio_0_se = mean_se([r["e0"] / r["ed"] for r in runs])
    rrs, rrs_se = mean_se(batch["rrs"])
    lu, lu_se = mean_se(batch["lu"])
    reflected, reflected_se = mean_se([r["reflected"] for r in runs])
    transmitted, transmitted_se = mean_se([r["transmitted"] for r in runs])
    vector = {}
    if polarisation is not None:
        qu = np.array([r["radiance_qu"] for r in runs])
        lq = np.array([r["lu_qu"] for r in runs])
        lu_q, lu_q_se = mean_se(lq[:, 0])
        lu_u, lu_u_se = mean_se(lq[:, 1])
        vector = dict(radiance_q=frozen(qu[:, 0].mean(axis=0)),
                      radiance_u=frozen(qu[:, 1].mean(axis=0)),
                      radiance_v=frozen(qu[:, 2].mean(axis=0)),
                      batch_radiance_q=frozen(qu[:, 0]),
                      batch_radiance_u=frozen(qu[:, 1]),
                      batch_radiance_v=frozen(qu[:, 2]),
                      batch_lu_q=frozen(lq[:, 0]),
                      batch_lu_u=frozen(lq[:, 1]),
                      lu_q=frozen(lu_q), lu_q_se=frozen(lu_q_se),
                      lu_u=frozen(lu_u), lu_u_se=frozen(lu_u_se))
    return MonteCarloLightField(
        depths_m=frozen(depths),
        zenith_edges_deg=frozen(np.arange(0.0, 180.0 + steps[0] / 2,
                                          steps[0])),
        azimuth_edges_deg=frozen(np.arange(0.0, 180.0 + steps[1] / 2,
                                           steps[1])),
        batch_ed=frozen(batch["ed"]), batch_eu=frozen(batch["eu"]),
        batch_e0=frozen(batch["e0"]),
        batch_radiance=frozen(batch["radiance"]),
        batch_rrs=frozen(batch["rrs"]),
        ed=frozen(batch["ed"].mean(axis=0)),
        eu=frozen(batch["eu"].mean(axis=0)),
        e0=frozen(batch["e0"].mean(axis=0)),
        radiance=frozen(batch["radiance"].mean(axis=0)),
        kd=frozen(kd), kd_se=frozen(kd_se), mean_cosine=frozen(mu),
        mean_cosine_se=frozen(mu_se), eu_over_ed=frozen(ratio_u),
        eu_over_ed_se=frozen(ratio_u_se), e0_over_ed=frozen(ratio_0),
        e0_over_ed_se=frozen(ratio_0_se), rrs=float(rrs),
        rrs_se=float(rrs_se), reflected_at_surface=float(reflected),
        reflected_at_surface_se=float(reflected_se),
        transmitted_at_surface=float(transmitted),
        transmitted_at_surface_se=float(transmitted_se), inputs=inputs,
        batch_lu=frozen(batch["lu"]), lu=frozen(lu), lu_se=frozen(lu_se),
        left_out=left_out, **vector)


def _checked(a, b, wavelength_nm, pure_water_b, salinity_psu,
             phase_function, station_salinity_psu, cut_deg,
             refractive_index, sun_zenith_deg, depth_m, bottom_albedo,
             depths_m, slab_m, zenith_step_deg, azimuth_step_deg, photons,
             batches, seed):
    """The checks the two public functions share (DECISIONS.md sections
    138 and 156)."""
    a = _number("a", a, low=0.0)
    b = _number("b", b, low=0.0, low_open=True)
    wavelength_nm = _number("wavelength_nm", wavelength_nm, low=0.0,
                            low_open=True)
    pure_water_b = _number("pure_water_b", pure_water_b, low=0.0)
    if pure_water_b > b:
        raise ValueError(f"pure_water_b ({pure_water_b:g}) exceeds b "
                         f"({b:g}); it must be the pure water b includes")
    salinity_psu = _number("salinity_psu", salinity_psu, low=0.0, high=45.0)
    phase_function = _required("phase_function", phase_function)
    if not isinstance(phase_function, _PHASES):
        raise TypeError(
            "phase_function must be a ScatteringFunction, from "
            "petzold_scattering(), a FournierForand or a MieScattering, "
            "not "
            f"{type(phase_function).__name__}")
    cut_deg = _number("cut_deg", cut_deg, low=0.0, low_open=True, high=10.0)
    if isinstance(phase_function, ScatteringFunction):
        if station_salinity_psu is None:
            raise MissingQuantityError(
                "a Petzold station is water and particles: "
                "station_salinity_psu, of the sea water taken out of its "
                "vsf, is required; there is no default")
        station_salinity_psu = _number("station_salinity_psu",
                                       station_salinity_psu, low=0.0,
                                       high=45.0)
        p = phase_function
        first = float(np.asarray(p.angles_deg)[
            [s == "ok" for s in p.statuses]][0])
        if cut_deg < first:
            raise ValueError(
                f"cut_deg ({cut_deg:g}) is below {first:g} degree, the "
                f"first angle measured at {p.station}; below it lies the "
                "report's extension")
    elif station_salinity_psu is not None:
        raise ValueError("station_salinity_psu is for a Petzold station; a "
                         "Fournier-Forand or a Mie result is the particles' "
                         "alone")
    refractive_index = _number("refractive_index", refractive_index,
                               low=1.0, high=1.5)
    if sun_zenith_deg is ...:
        raise MissingQuantityError(
            "sun_zenith_deg is required (None for an overcast sky); there "
            "is no default")
    if sun_zenith_deg is not None:
        sun_zenith_deg = _number("sun_zenith_deg", sun_zenith_deg, low=0.0,
                                 high=90.0, high_open=True)
    if depth_m is None:
        raise MissingQuantityError(
            "depth_m is required (math.inf for no bottom); there is no "
            "default")
    depth_m = float(depth_m)
    if math.isnan(depth_m) or depth_m <= 0:
        raise ValueError(f"depth_m must be above 0, not {depth_m:g}")
    if bottom_albedo is ...:
        raise MissingQuantityError(
            "bottom_albedo is required (None with no bottom); there is no "
            "default")
    if math.isinf(depth_m):
        if bottom_albedo is not None:
            raise ValueError("bottom_albedo is for a bottom; with depth_m "
                             "infinite it must be None")
    else:
        if bottom_albedo is None:
            raise MissingQuantityError(
                "a bottom needs bottom_albedo, 0 to 1; there is no default")
        bottom_albedo = _number("bottom_albedo", bottom_albedo, low=0.0,
                                high=1.0)
    if depths_m is None:
        raise MissingQuantityError("depths_m is required; there is no "
                                   "default")
    depths = np.array(depths_m, dtype=float).ravel()
    slab_m = _number("slab_m", slab_m, low=0.0, low_open=True)
    if depths.size == 0 or not np.all(np.isfinite(depths)):
        raise ValueError("depths_m must be finite numbers, at least one")
    if np.any(np.diff(depths) <= 0):
        raise ValueError("depths_m must increase")
    if depths[0] - slab_m / 2 < 0 or depths[-1] + slab_m / 2 > depth_m:
        raise ValueError("every depth's slab must lie within the water")
    steps = []
    for name, value in (("zenith_step_deg", zenith_step_deg),
                        ("azimuth_step_deg", azimuth_step_deg)):
        x = _number(name, value, low=0.0, low_open=True, high=180.0)
        if abs(180.0 / x - round(180.0 / x)) > 1e-9:
            raise ValueError(f"{name} must divide 180, not {x:g}")
        steps.append(x)
    photons = _count("photons", photons, 1)
    batches = _count("batches", batches, 2)
    seed = _count("seed", seed, 0)
    return (a, b, wavelength_nm, pure_water_b, salinity_psu, phase_function,
            station_salinity_psu, cut_deg, refractive_index, sun_zenith_deg,
            depth_m, bottom_albedo, depths, slab_m, steps, photons, batches,
            seed)


def monte_carlo_light_field(a, b, wavelength_nm, /, *,
                            pure_water_b=None, salinity_psu=None,
                            phase_function=None,
                            station_salinity_psu=None, cut_deg=None,
                            refractive_index=None, sun_zenith_deg=...,
                            depth_m=None, bottom_albedo=...,
                            depths_m=None, slab_m=None,
                            zenith_step_deg=None, azimuth_step_deg=None,
                            photons=None, batches=None, seed=None,
                            wind=..., surface_facets=...,
                            polarisation=...):
    """The light field in one homogeneous water by Monte Carlo
    (DECISIONS.md section 138).

    A flat surface, the sun's beam or an overcast sky above it, one layer
    of water with ``a`` and ``b``, infinitely deep or over a Lambertian
    bottom. It gives Ed, Eu and Eo and the radiance in cells of zenith and
    azimuth at ``depths_m``, the radiance looking straight down there by a
    collision estimator (``lu``, since 1.36.0), Kd between them, the mean
    cosine, Eu / Ed and Eo / Ed, and rrs straight up just below the
    surface, each with its
    standard error over the batches. The method is in the module's
    docstring; what it leaves out is in ``left_out`` of the result. For
    more (an atmosphere), use a radiative transfer code such as OSOAA or
    HydroLight (see :func:`osoaa_user_profile`); for water in layers,
    :func:`monte_carlo_layered_light_field` (since 1.41.0); for Raman
    scattering, :func:`monte_carlo_raman_light_field` (since 1.39.0).

    Every argument is required; nothing is defaulted, because each sets
    the result and none is fixed by a water type (DECISIONS.md sections 4,
    38 and 138). A missing one raises :class:`MissingQuantityError`.

    Parameters
    ----------
    a, b:
        Absorption and scattering coefficients, 1/m, at ``wavelength_nm``;
        ``b`` includes ``pure_water_b``.
    wavelength_nm:
        The wavelength they are for; it sets pure water's phase function.
    pure_water_b:
        The pure water scattering inside ``b``, 1/m, for example
        :func:`pure_water_scattering`; the rest of ``b`` is the particles'.
    salinity_psu:
        Of this water, for pure water's phase function (the shape of
        :func:`pure_water_vsf`), and stated in the result.
    phase_function:
        The particles': a :class:`ScatteringFunction` from
        :func:`petzold_scattering`, which is water and particles, whose
        vsf less :func:`pure_water_vsf` at its own wavelength is taken as
        the particles'; or a :class:`FournierForand` or a
        :class:`MieScattering` (from :func:`mie_junge` or
        :func:`mie_lognormal`, or a :class:`SpheroidScattering` from
        :func:`spheroid_junge` or :func:`spheroid_lognormal`), the
        particles' alone.
    station_salinity_psu:
        For a Petzold station only: the salinity of the pure sea water
        taken out of its vsf, which is the station's water, not
        necessarily this one (a lake given a station's particles, for
        one). Refused with a Fournier-Forand.
    cut_deg:
        The particles' scattering by less than this, degrees, goes straight
        on. For a station it may not be below the first angle Petzold
        measured; below it lies the report's extension (DATA.md section
        21). At most 10.
    refractive_index:
        Of the water against air, 1 to 1.5; 1.34 for sea water in the
        visible.
    sun_zenith_deg:
        The sun's zenith angle in air, 0 to below 90, or None for an
        overcast sky of uniform radiance.
    depth_m:
        ``math.inf`` for no bottom, or the depth of a Lambertian bottom.
    bottom_albedo:
        0 to 1 with a bottom; None without one.
    depths_m:
        Where the field is reported, increasing, each slab within the
        water.
    slab_m:
        The thickness of the slab each depth's Eo and radiance are taken
        over.
    zenith_step_deg, azimuth_step_deg:
        The radiance's cells; each must divide 180. Azimuth runs from 0,
        away from the sun, to 180, the two halves folded.
    wind:
        ``"flat"``, or the wind speed in m/s at 12.5 m, for a surface of
        Cox and Munk's (1954) isotropic slopes, mean square slope 0.003 +
        5.12e-3 wind (DECISIONS.md section 139); ``surface_facets`` says
        what becomes of light that a facet sends towards the surface
        again. Since 1.34.0. Leaving it out takes the surface as flat, as
        1.33.0 did, with a FutureWarning; a later release will require it.
    surface_facets:
        With a wind: ``"one"``, each crossing of the surface meets one
        facet and light that it sends towards the surface again is taken
        as gone, as OSOAA does and as 1.34 did; or ``"all"``, such light
        meets another facet, drawn independently of the last, until it
        leaves the surface, as the Monte Carlo codes of Mobley et al.
        (1993) did (DECISIONS.md section 141). With the sun 80 degrees from
        the zenith the two differ by about 3 percent in the light that
        enters. ``None`` with ``wind="flat"``. Since 1.35.0. Leaving it out
        with a wind takes ``"one"``, as 1.34 did, with a FutureWarning; a
        later release will require it.
    photons, batches, seed:
        Photons per batch; at least 2 batches, for the standard errors;
        batch i uses the seed ``seed + i``.
    polarisation:
        ``None``, the scalar equation, as before 1.37.0; or the particles'
        :class:`ScatteringMatrix`, which no water type fixes (Petzold
        measured no polarisation), for the vector equation: the light
        carried as Stokes vectors, refracted and reflected by Fresnel's
        matrices and scattered by pure water's matrix (Hansen and Travis's,
        with the depolarisation ratio :func:`pure_water_vsf` takes) and by
        the particles' (``phase_function`` with this matrix's ratios). The
        sun's light or the sky is unpolarised above the surface. Since
        1.37.0 under a flat surface, since 1.37.1 under waves too, each
        facet acting by Fresnel's matrices in its own plane of incidence
        (DECISIONS.md section 150). Leaving it out takes ``None`` with a
        FutureWarning; a later release will require it (DECISIONS.md
        section 149).

    Returns
    -------
    :class:`MonteCarloLightField`.
    """
    (a, b, wavelength_nm, pure_water_b, salinity_psu, phase_function,
     station_salinity_psu, cut_deg, refractive_index, sun_zenith_deg,
     depth_m, bottom_albedo, depths, slab_m, steps, photons, batches,
     seed) = _checked(a, b, wavelength_nm, pure_water_b, salinity_psu,
                      phase_function, station_salinity_psu, cut_deg,
                      refractive_index, sun_zenith_deg, depth_m,
                      bottom_albedo, depths_m, slab_m, zenith_step_deg,
                      azimuth_step_deg, photons, batches, seed)
    if wind is ...:
        warnings.warn(
            "monte_carlo_light_field: wind was left out and the surface is "
            "taken as flat, as 1.33.0 did; pass wind='flat' or the wind "
            "speed in m/s at 12.5 m. A later release will require it "
            "(DECISIONS.md section 139).", FutureWarning,
            stacklevel=_data.caller_stacklevel())
        wind = "flat"
    if isinstance(wind, str):
        if wind != "flat":
            raise ValueError(f"wind must be 'flat' or a speed in m/s, not "
                             f"{wind!r}")
        slope_variance = None
    else:
        wind = _number("wind", wind, low=0.0)
        slope_variance = (COX_MUNK_MEAN_SQUARE_SLOPE[0]
                          + COX_MUNK_MEAN_SQUARE_SLOPE[1] * wind)
    if slope_variance is None:
        if surface_facets is ...:
            surface_facets = None
        elif surface_facets is not None:
            raise ValueError("surface_facets is for a wavy surface; with "
                             "wind='flat' it must be None")
    else:
        if surface_facets is ...:
            warnings.warn(
                "monte_carlo_light_field: surface_facets was left out and "
                "each crossing of the wavy surface meets one facet, as 1.34 "
                "did; pass surface_facets='one' or 'all'. A later release "
                "will require it (DECISIONS.md section 141).", FutureWarning,
                stacklevel=_data.caller_stacklevel())
            surface_facets = "one"
        if surface_facets not in ("one", "all"):
            raise ValueError("with a wind, surface_facets must be 'one' or "
                             f"'all', not {surface_facets!r}")
    if polarisation is ...:
        warnings.warn(
            "monte_carlo_light_field: polarisation was left out and the "
            "scalar equation is solved, as before 1.37.0; pass "
            "polarisation=None or the particles' ScatteringMatrix. A later "
            "release will require it (DECISIONS.md section 149).",
            FutureWarning, stacklevel=_data.caller_stacklevel())
        polarisation = None
    if polarisation is not None:
        if not isinstance(polarisation, ScatteringMatrix):
            raise TypeError("polarisation must be None or a "
                            "ScatteringMatrix, not "
                            f"{type(polarisation).__name__}")

    particles = _particle_phase(phase_function, cut_deg,
                                station_salinity_psu)
    water = _water_phase(wavelength_nm, salinity_psu)

    def simulate_batch(k):
        return _simulate(a, b, pure_water_b, particles, water, sun_zenith_deg,
                seed + k, photons=photons, depths=depths,
                half_slab=slab_m / 2, n_water=refractive_index,
                d_zenith=steps[0], d_azimuth=steps[1], depth=depth_m,
                albedo=bottom_albedo, slope_variance=slope_variance,
                surface_facets=surface_facets or "one",
                matrix=polarisation)

    runs = list(_parallel.ordered(simulate_batch, range(batches)))

    name = _phase_name(phase_function)
    inputs = dict(a=a, b=b, wavelength_nm=wavelength_nm,
                  pure_water_b=pure_water_b, salinity_psu=salinity_psu,
                  phase_function=name,
                  station_salinity_psu=station_salinity_psu, cut_deg=cut_deg,
                  straight_share=float(particles["straight"]),
                  refractive_index=refractive_index,
                  sun_zenith_deg=sun_zenith_deg, depth_m=depth_m,
                  bottom_albedo=bottom_albedo, slab_m=slab_m,
                  zenith_step_deg=steps[0], azimuth_step_deg=steps[1],
                  photons=photons, batches=batches, seed=seed, wind=wind,
                  surface_facets=surface_facets,
                  polarisation=(None if polarisation is None
                                else polarisation.source))
    waves = (_LEFT_OUT_ALL_FACETS if surface_facets == "all"
             else _LEFT_OUT_WAVES)
    left_out = (LEFT_OUT if slope_variance is None
                else LEFT_OUT[:1] + (waves,) + LEFT_OUT[2:])
    if polarisation is not None:
        left_out = tuple(_LEFT_OUT_POLARISED if x == LEFT_OUT[2] else x
                         for x in left_out)
    return _assemble(runs, depths, steps, inputs, left_out, polarisation)


# -- water in layers (DECISIONS.md section 165) ------------------------------

_LEFT_OUT_LAYERS = ("water that varies with depth: homogeneous within each "
                    "layer")


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class WaterLayer:
    """One homogeneous layer of water for
    :func:`monte_carlo_layered_light_field` (DECISIONS.md section 165).

    Every field is required; none is fixed by a water type.

    Attributes
    ----------
    top_m:
        The depth of the layer's top, metres; the first layer's is 0, and
        each layer reaches the next one's top (the last, the bottom).
    a, b:
        Absorption and scattering coefficients, 1/m, at the run's
        wavelength; ``b`` includes ``pure_water_b``.
    pure_water_b:
        The pure water scattering inside ``b``, 1/m; the rest is the
        particles'.
    phase_function:
        The particles': a :class:`ScatteringFunction` from
        :func:`petzold_scattering`, a :class:`FournierForand` or a
        :class:`MieScattering`, as in :func:`monte_carlo_light_field`.
    station_salinity_psu:
        For a Petzold station, the salinity of the sea water taken out of
        its vsf; None for a Fournier-Forand or a Mie result.
    polarisation:
        None for the scalar equation, or the particles'
        :class:`ScatteringMatrix` in this layer; either every layer of a
        run has one or none does.
    """

    top_m: float
    a: float
    b: float
    pure_water_b: float
    phase_function: Any
    station_salinity_psu: float | None
    polarisation: ScatteringMatrix | None

    def __post_init__(self) -> None:
        for name in ("top_m", "a", "b", "pure_water_b",
                     "station_salinity_psu"):
            _data._refuse(getattr(self, name), name, False, False)
        top = _number("top_m", self.top_m, low=0.0)
        a = _number("a", self.a, low=0.0)
        b = _number("b", self.b, low=0.0, low_open=True)
        bw = _number("pure_water_b", self.pure_water_b, low=0.0)
        if bw > b:
            raise ValueError(f"pure_water_b ({bw:g}) exceeds b ({b:g}); it "
                             "must be the pure water b includes")
        p = _required("phase_function", self.phase_function)
        if not isinstance(p, _PHASES):
            raise TypeError(
                "phase_function must be a ScatteringFunction, from "
                "petzold_scattering(), a FournierForand or a "
                "MieScattering, not "
                f"{type(p).__name__}")
        salinity = self.station_salinity_psu
        if isinstance(p, ScatteringFunction):
            if salinity is None:
                raise MissingQuantityError(
                    "a Petzold station is water and particles: "
                    "station_salinity_psu, of the sea water taken out of "
                    "its vsf, is required; there is no default")
            salinity = _number("station_salinity_psu", salinity, low=0.0,
                               high=45.0)
        elif salinity is not None:
            raise ValueError("station_salinity_psu is for a Petzold station;"
                             " a Fournier-Forand or a Mie result is the "
                             "particles' alone")
        m = self.polarisation
        if m is not None and not isinstance(m, ScatteringMatrix):
            raise TypeError("polarisation must be None or a ScatteringMatrix"
                            f", not {type(m).__name__}")
        for name, value in (("top_m", top), ("a", a), ("b", b),
                            ("pure_water_b", bw),
                            ("station_salinity_psu", salinity)):
            object.__setattr__(self, name, value)

    def _name(self) -> str:
        return _phase_name(self.phase_function)


def _layered(tops, a, b, bw, kind, kinds, majorant=1.0):
    """The engine's ``layers`` (DECISIONS.md section 165): each layer's top,
    a, b and pure water's b, the index of its (particles' table, matrix)
    in ``kinds``; ``majorant`` above 1 only in a test of the null
    collisions."""
    tops, a, b, bw = (np.asarray(x, dtype=float) for x in (tops, a, b, bw))
    c = a + b
    return dict(tops=tops, c=c, b=b, bw=bw,
                kind=np.asarray(kind, dtype=int), kinds=list(kinds),
                c_max=float(c.max()) * majorant)


def _stack_sight(stack):
    """For a ``_layered`` stack: the layer of each depth, the optical depth
    by c' (c less the particles' scattering that goes straight on) from
    the surface, and each layer's straight-on share."""
    tops, c, b, bw = stack["tops"], stack["c"], stack["b"], stack["bw"]
    kinds = stack["kinds"]
    straight = np.array([kinds[k][0]["straight"] for k in stack["kind"]])
    sight = c - (b - bw) * straight
    tau_top = np.concatenate([[0.0], np.cumsum(sight[:-1] * np.diff(tops))])

    def layer_of(zs):
        return np.searchsorted(tops, zs, side="right") - 1

    def tau_sight(zs):
        k = layer_of(zs)
        return tau_top[k] + sight[k] * (zs - tops[k])

    return layer_of, tau_sight, straight


def monte_carlo_layered_light_field(layers, wavelength_nm, /, *,
                                    salinity_psu=None, cut_deg=None,
                                    refractive_index=None,
                                    sun_zenith_deg=..., depth_m=None,
                                    bottom_albedo=..., depths_m=None,
                                    slab_m=None, zenith_step_deg=None,
                                    azimuth_step_deg=None, photons=None,
                                    batches=None, seed=None, wind=...,
                                    surface_facets=...):
    """The light field in water of homogeneous layers by Monte Carlo
    (DECISIONS.md section 165, since 1.41.0).

    As :func:`monte_carlo_light_field`, but the water is a stack of
    :class:`WaterLayer`, each with its own a, b, pure water's b, the
    particles' phase function and (or None) their scattering matrix.
    Free paths are drawn with the largest c of the layers, and a path's
    end is a scattering with probability c / c_max of the layer it ends
    in, else the light goes on unchanged (null collisions, exact for
    layers); a scattering is by that layer's pure water or particles. The
    radiance looking straight down (``lu``) and rrs attenuate through each
    layer by its own c less the particles' scattering that goes straight
    on. One layer gives :func:`monte_carlo_light_field`'s result bit for
    bit. For Raman scattering in layers, see
    :func:`monte_carlo_layered_raman_light_field` (since 1.42.0).

    Every argument is required; nothing is defaulted, and there is no
    FutureWarning: ``wind`` and ``surface_facets`` must be given
    (``surface_facets`` None with ``wind="flat"``). A missing one raises
    :class:`MissingQuantityError`.

    Parameters
    ----------
    layers:
        The :class:`WaterLayer` from the top down: the first's ``top_m``
        is 0 and the tops increase; the last reaches ``depth_m``. Either
        every layer has a ``polarisation`` matrix (the vector equation)
        or none does.
    wavelength_nm, salinity_psu:
        The run's; they set pure water's phase function (and its matrix)
        in every layer.
    cut_deg, refractive_index, sun_zenith_deg, depth_m, bottom_albedo, \
depths_m, slab_m, zenith_step_deg, azimuth_step_deg, photons, batches, \
seed, wind, surface_facets:
        As in :func:`monte_carlo_light_field`; ``cut_deg`` holds in every
        layer, and with a Petzold station may not be below its first
        measured angle.

    Returns
    -------
    :class:`MonteCarloLightField`, with ``inputs["layers"]`` the layers'
    values.
    """
    layers = _layer_list(layers, "layers")
    first = layers[0]
    (_, _, wavelength_nm, _, salinity_psu, _, _, cut_deg, refractive_index,
     sun_zenith_deg, depth_m, bottom_albedo, depths, slab_m, steps, photons,
     batches, seed) = _checked(
        first.a, first.b, wavelength_nm, first.pure_water_b, salinity_psu,
        first.phase_function, first.station_salinity_psu, cut_deg,
        refractive_index, sun_zenith_deg, depth_m, bottom_albedo, depths_m,
        slab_m, zenith_step_deg, azimuth_step_deg, photons, batches, seed)
    tops = _checked_stack(layers, "layers", depth_m, cut_deg)
    wind, slope_variance = _checked_surface(wind, surface_facets)
    matrix = first.polarisation

    water = _water_phase(wavelength_nm, salinity_psu)
    kind, kinds = _kinds_of(layers, cut_deg)
    common = dict(photons=photons, depths=depths, half_slab=slab_m / 2,
                  n_water=refractive_index, d_zenith=steps[0],
                  d_azimuth=steps[1], depth=depth_m, albedo=bottom_albedo,
                  slope_variance=slope_variance,
                  surface_facets=surface_facets or "one", matrix=matrix)
    if len(layers) == 1:
        particles = kinds[0][0]

        def simulate_batch(k):
            return _simulate(first.a, first.b, first.pure_water_b, particles,
                    water, sun_zenith_deg, seed + k, **common)

        runs = list(_parallel.ordered(simulate_batch, range(batches)))
    else:
        stack = _layered(tops, [x.a for x in layers], [x.b for x in layers],
                         [x.pure_water_b for x in layers], kind, kinds)

        def simulate_batch(k):
            return _simulate(None, None, None, None, water, sun_zenith_deg,
                    seed + k, layers=stack, **common)

        runs = list(_parallel.ordered(simulate_batch, range(batches)))

    inputs = dict(
        layers=_layers_inputs(layers, kind, kinds),
        wavelength_nm=wavelength_nm, salinity_psu=salinity_psu,
        cut_deg=cut_deg, refractive_index=refractive_index,
        sun_zenith_deg=sun_zenith_deg, depth_m=depth_m,
        bottom_albedo=bottom_albedo, slab_m=slab_m,
        zenith_step_deg=steps[0], azimuth_step_deg=steps[1],
        photons=photons, batches=batches, seed=seed, wind=wind,
        surface_facets=surface_facets)
    left_out = _left_out(slope_variance, surface_facets, matrix,
                         layered=True)
    return _assemble(runs, depths, steps, inputs, left_out, matrix)


def _layer_list(layers, name):
    """``layers`` as a tuple of :class:`WaterLayer`, at least one."""
    if layers is None:
        raise MissingQuantityError(f"{name} is required; there is no "
                                   "default")
    if isinstance(layers, WaterLayer) or not isinstance(layers,
                                                        (list, tuple)):
        raise TypeError(f"{name} must be a list or tuple of WaterLayer")
    layers = tuple(layers)
    if not layers:
        raise ValueError(f"{name} must hold at least one WaterLayer")
    for k, layer in enumerate(layers):
        if not isinstance(layer, WaterLayer):
            raise TypeError(f"{name}[{k}] must be a WaterLayer, not "
                            f"{type(layer).__name__}")
    return layers


def _checked_stack(layers, name, depth_m, cut_deg):
    """The tops (from 0, increasing, above the bottom), the matrices
    (every layer's or none) and ``cut_deg`` against each Petzold station;
    the tops as an array."""
    tops = np.array([layer.top_m for layer in layers])
    if tops[0] != 0.0:
        raise ValueError(f"the first layer's top_m must be 0, not "
                         f"{tops[0]:g}")
    if np.any(np.diff(tops) <= 0):
        raise ValueError(f"the {name}' top_m must increase")
    if tops[-1] >= depth_m:
        raise ValueError(f"the last layer's top ({tops[-1]:g} m) must be "
                         f"above the bottom ({depth_m:g} m)")
    polarised = [layer.polarisation is not None for layer in layers]
    if any(polarised) and not all(polarised):
        raise ValueError("either every layer has a polarisation matrix or "
                         "none does")
    for k, layer in enumerate(layers):
        p = layer.phase_function
        if isinstance(p, ScatteringFunction):
            angle = float(np.asarray(p.angles_deg)[
                [s == "ok" for s in p.statuses]][0])
            if cut_deg < angle:
                raise ValueError(
                    f"cut_deg ({cut_deg:g}) is below {angle:g} degree, the "
                    f"first angle measured at {p.station} ({name}[{k}]); "
                    "below it lies the report's extension")
    return tops


def _checked_surface(wind, surface_facets):
    """``wind`` and ``surface_facets``, both required: (wind, the slope
    variance or None)."""
    if wind is ...:
        raise MissingQuantityError("wind is required ('flat' or a speed in "
                                   "m/s at 12.5 m); there is no default")
    if surface_facets is ...:
        raise MissingQuantityError("surface_facets is required ('one' or "
                                   "'all' with a wind, None with "
                                   "wind='flat'); there is no default")
    if isinstance(wind, str):
        if wind != "flat":
            raise ValueError(f"wind must be 'flat' or a speed in m/s, not "
                             f"{wind!r}")
        if surface_facets is not None:
            raise ValueError("surface_facets is for a wavy surface; with "
                             "wind='flat' it must be None")
        return wind, None
    wind = _number("wind", wind, low=0.0)
    if surface_facets not in ("one", "all"):
        raise ValueError("with a wind, surface_facets must be 'one' or "
                         f"'all', not {surface_facets!r}")
    return wind, (COX_MUNK_MEAN_SQUARE_SLOPE[0]
                  + COX_MUNK_MEAN_SQUARE_SLOPE[1] * wind)


def _kinds_of(layers, cut_deg):
    """Each layer's index in the list of distinct (particles' table,
    matrix) pairs, and that list."""
    tables: dict = {}
    kinds: list = []
    kind = []
    for layer in layers:
        key = (id(layer.phase_function), layer.station_salinity_psu)
        if key not in tables:
            tables[key] = _particle_phase(layer.phase_function, cut_deg,
                                          layer.station_salinity_psu)
        pair = (tables[key], layer.polarisation)
        for k, (tab, m) in enumerate(kinds):
            if tab is pair[0] and m is pair[1]:
                kind.append(k)
                break
        else:
            kinds.append(pair)
            kind.append(len(kinds) - 1)
    return kind, kinds


def _layers_inputs(layers, kind, kinds):
    return [dict(top_m=x.top_m, a=x.a, b=x.b, pure_water_b=x.pure_water_b,
                 phase_function=x._name(),
                 station_salinity_psu=x.station_salinity_psu,
                 straight_share=float(kinds[k][0]["straight"]),
                 polarisation=(None if x.polarisation is None
                               else x.polarisation.source))
            for x, k in zip(layers, kind)]


def _left_out(slope_variance, surface_facets, matrix, layered):
    waves = (_LEFT_OUT_ALL_FACETS if surface_facets == "all"
             else _LEFT_OUT_WAVES)
    left_out = (LEFT_OUT if slope_variance is None
                else LEFT_OUT[:1] + (waves,) + LEFT_OUT[2:])
    if matrix is not None:
        left_out = tuple(_LEFT_OUT_POLARISED if x == LEFT_OUT[2] else x
                         for x in left_out)
    if layered:
        left_out = tuple(_LEFT_OUT_LAYERS if x == LEFT_OUT[4] else x
                         for x in left_out)
    return left_out


# -- Raman scattering (DECISIONS.md section 156) -----------------------------

_LEFT_OUT_RAMAN = (
    "inelastic scattering: Raman scattering from one exciting wavelength "
    "into one band, its width unchanged (per nm the Raman light would be "
    "(excitation_nm / wavelength_nm)^2 of this); no fluorescence")
_LEFT_OUT_RAMAN_SCALAR = (
    "polarisation: the scalar equation; the Raman light is unpolarised")
_LEFT_OUT_ONE_MATRIX = (
    "the particles' scattering matrix's change with wavelength: the same "
    "ratios at both wavelengths")
_LEFT_OUT_DEEP = (
    "strongly absorbed light: paths are drawn by c, so light attenuated by "
    "many optical depths (the sun's own red light deep down) reaches the "
    "depth in few photons; see the standard errors")


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class MonteCarloRamanLightField:
    """What :func:`monte_carlo_raman_light_field` returns (DECISIONS.md
    section 156).

    Everything is per unit planar irradiance just above the surface at
    ``wavelength_nm``. ``sun`` is the sun's own light at ``wavelength_nm``
    and ``excitation`` the light at ``excitation_nm`` (per unit irradiance
    there), each a :class:`MonteCarloLightField`. The ``raman_*`` fields
    are the Raman light at ``wavelength_nm`` at ``depths_m``, with each
    batch and the standard errors over the batches; ``raman_ed_surface``
    and ``raman_eu_surface`` are its Ed and Eu just below the surface, and
    ``sun_batch_ed_surface`` and ``raman_batch_ed_surface`` each batch's
    Ed just below the surface of the sun's light and of the Raman light.
    With a :class:`ScatteringMatrix` as ``polarisation`` (since 1.40.0,
    DECISIONS.md section 158) ``raman_radiance_q``, ``_u`` and ``_v`` and
    ``raman_lu_q`` and ``raman_lu_u`` are the Raman light's Q, U and V,
    referred as :class:`MonteCarloLightField`'s are; without one, None.
    ``ed``, ``kd`` and ``rrs`` are of the two together. Since 1.39.1 the
    Raman ``lu`` and the Raman part of ``rrs`` count the light each Raman
    scattering itself sends straight up (DECISIONS.md section 157).
    """

    sun: MonteCarloLightField
    excitation: MonteCarloLightField
    depths_m: np.ndarray
    raman_batch_ed: np.ndarray
    raman_batch_eu: np.ndarray
    raman_batch_e0: np.ndarray
    raman_batch_lu: np.ndarray
    raman_batch_radiance: np.ndarray
    raman_ed: np.ndarray
    raman_ed_se: np.ndarray
    raman_eu: np.ndarray
    raman_eu_se: np.ndarray
    raman_e0: np.ndarray
    raman_e0_se: np.ndarray
    raman_lu: np.ndarray
    raman_lu_se: np.ndarray
    raman_radiance: np.ndarray
    raman_ed_surface: float
    raman_ed_surface_se: float
    raman_eu_surface: float
    raman_eu_surface_se: float
    sun_batch_ed_surface: np.ndarray
    raman_batch_ed_surface: np.ndarray
    ed: np.ndarray
    ed_se: np.ndarray
    kd: np.ndarray
    kd_se: np.ndarray
    rrs: float
    rrs_se: float
    inputs: dict
    left_out: tuple
    raman_radiance_q: np.ndarray | None = None
    raman_radiance_u: np.ndarray | None = None
    raman_radiance_v: np.ndarray | None = None
    raman_batch_lu_q: np.ndarray | None = None
    raman_batch_lu_u: np.ndarray | None = None
    raman_lu_q: np.ndarray | None = None
    raman_lu_q_se: np.ndarray | None = None
    raman_lu_u: np.ndarray | None = None
    raman_lu_u_se: np.ndarray | None = None

    def as_dict(self) -> dict[str, Any]:
        """The means, their standard errors, the inputs and what was left
        out, as plain lists and numbers; ``sun`` and ``excitation`` as
        their own :meth:`MonteCarloLightField.as_dict`."""
        out: dict[str, Any] = {}
        for name in ("depths_m", "raman_ed", "raman_ed_se", "raman_eu",
                     "raman_eu_se", "raman_e0", "raman_e0_se", "raman_lu",
                     "raman_lu_se", "ed", "ed_se", "kd", "kd_se"):
            out[name] = np.asarray(getattr(self, name)).tolist()
        for name in ("raman_lu_q", "raman_lu_q_se", "raman_lu_u",
                     "raman_lu_u_se"):
            value = getattr(self, name)
            out[name] = None if value is None else np.asarray(value).tolist()
        out.update(sun=self.sun.as_dict(),
                   excitation=self.excitation.as_dict(),
                   raman_ed_surface=self.raman_ed_surface,
                   raman_ed_surface_se=self.raman_ed_surface_se,
                   raman_eu_surface=self.raman_eu_surface,
                   raman_eu_surface_se=self.raman_eu_surface_se,
                   rrs=self.rrs, rrs_se=self.rrs_se,
                   inputs=dict(self.inputs), left_out=list(self.left_out),
                   method="Monte Carlo, DECISIONS.md sections 138 and 156")
        return out


#: What a Raman run's tallies are, to be scaled to the exciting light.
_RAMAN_TALLIES = ("ed", "eu", "e0", "e0u", "radiance", "lu", "eu_surface",
                  "ed_surface", "lu_surface")


def _raman_batch(seed, *, a, b, bw, particles, water, excitation_a,
                 excitation_b, excitation_bw, excitation_water, ratio,
                 emit_b, gamma, sun_zenith, photons, depths, half_slab,
                 n_water, d_zenith, d_azimuth, depth, albedo, slope_variance,
                 surface_facets, matrix=None, delta=None, stacks=None):
    """One batch: the sun's own light at the emitted wavelength (as
    :func:`monte_carlo_light_field` with ``seed``), the exciting light,
    and the Raman light it makes, scaled to unit irradiance just above the
    surface at the emitted wavelength (DECISIONS.md section 156).

    ``stacks`` (section 166), the layers at the emitted and the exciting
    wavelength from :func:`_layered`, stand in for the waters; a birth's
    weight is then divided by its own layer's c at birth."""
    common = dict(photons=photons, depths=depths, half_slab=half_slab,
                  n_water=n_water, d_zenith=d_zenith, d_azimuth=d_azimuth,
                  depth=depth, albedo=albedo, slope_variance=slope_variance,
                  surface_facets=surface_facets, matrix=matrix)
    if stacks is None:
        sun = _simulate(a, b, bw, particles, water, sun_zenith, seed,
                        **common)
        c_sight = a + b - (b - bw) * particles["straight"]
        ex = _simulate(excitation_a, excitation_b, excitation_bw, particles,
                       excitation_water, sun_zenith, [seed, 1],
                       emit=dict(gamma=gamma, c_sight=c_sight, delta=delta,
                                 rng=np.random.default_rng([seed, 3])),
                       **common)
        c_birth = excitation_a + excitation_b
    else:
        emitted, exciting = stacks
        sun = _simulate(None, None, None, None, water, sun_zenith, seed,
                        layers=emitted, **common)
        ex = _simulate(None, None, None, None, excitation_water, sun_zenith,
                       [seed, 1], layers=exciting,
                       emit=dict(gamma=gamma, c_sight=None, delta=delta,
                                 tau_sight=_stack_sight(emitted)[1],
                                 rng=np.random.default_rng([seed, 3])),
                       **common)
        c_birth = 1.0           # divided at each birth by its layer's c
    births = ex.pop("raman_births")
    # the light the births send straight up, per exciting photon (section
    # 157): scaled as the Raman light is
    per_ex = ratio * emit_b / c_birth
    birth_lu = ex.pop("birth_lu") * per_ex
    birth_lu_depth = np.asarray(ex.pop("birth_lu_depth")) * per_ex
    birth_lu_qu = np.asarray(ex.pop("birth_lu_qu")) * per_ex
    tallies = _RAMAN_TALLIES + (("radiance_qu", "lu_qu") if matrix is not None
                                else ())
    n = births[0].size
    if n == 0:
        ram = {k: np.zeros_like(np.asarray(sun[k], dtype=float))
               for k in tallies}
    else:
        # the births start at the exciting photon's weight; the Raman
        # light is that times emit_b / c, a constant put back here, and
        # ratio for the exciting light's irradiance, per exciting photon
        common["photons"] = n
        if stacks is None:
            ram = _simulate(a, b, bw, particles, water, sun_zenith,
                            [seed, 2], start=births, **common)
        else:
            ram = _simulate(None, None, None, None, water, sun_zenith,
                            [seed, 2], start=births, layers=stacks[0],
                            **common)
        scale = ratio * emit_b / c_birth * n / photons
        ram = {k: np.asarray(ram[k], dtype=float) * scale for k in tallies}
    if matrix is not None:
        ram["lu_qu"] = ram["lu_qu"] + birth_lu_qu
    ram["lu"] = ram["lu"] + birth_lu_depth
    ram["lu_surface"] = ram["lu_surface"] + birth_lu
    return sun, ex, ram


def monte_carlo_raman_light_field(
        a, b, wavelength_nm, /, *, pure_water_b=None, salinity_psu=None,
        phase_function=None, station_salinity_psu=None, cut_deg=None,
        excitation_nm=None, excitation_a=None, excitation_b=None,
        excitation_pure_water_b=None, excitation_ratio=None, raman_b=None,
        raman_depolarisation=None, raman_units=None,
        raman_in_absorption: bool = ...,  # type: ignore[assignment]
        refractive_index=None, sun_zenith_deg=..., depth_m=None,
        bottom_albedo=..., depths_m=None, slab_m=None, zenith_step_deg=None,
        azimuth_step_deg=None, photons=None, batches=None, seed=None,
        wind=..., surface_facets=..., polarisation=...):
    """The light at ``wavelength_nm`` in one homogeneous water, the sun's
    own and that Raman scattering shifts into it from ``excitation_nm``,
    by Monte Carlo (DECISIONS.md section 156). Since 1.39.0.

    The sun's light at ``wavelength_nm`` is exactly
    :func:`monte_carlo_light_field`'s with the same arguments (and
    ``polarisation=None``). The light at ``excitation_nm`` is followed in
    the same way; at each of its collisions a Raman photon is started
    there, its direction drawn about the photon's own from
    1 + (1 - rho)/(1 + 3 rho) cos^2 (Porto 1966's form, Mobley et al.
    1993's Eq. 9), and followed at ``wavelength_nm``. The method was
    checked against Mobley et al.'s (1993) problem 7 (DECISIONS.md
    sections 153 and 156). One exciting wavelength into one band; no
    fluorescence; scalar.

    Every argument is required; nothing is defaulted. Those
    :func:`monte_carlo_light_field` also takes mean the same here (``wind``
    and ``surface_facets`` without a FutureWarning: leaving them out is
    refused). The rest:

    Parameters
    ----------
    excitation_nm:
        The exciting wavelength, below ``wavelength_nm``. Water's main
        Raman band is shifted by about 3400 per cm (Marshall & Smith 1990,
        p. 72): 1 / (1 / wavelength_nm + 3.4e-4).
    excitation_a, excitation_b, excitation_pure_water_b:
        The water at ``excitation_nm``, 1/m, as ``a``, ``b`` and
        ``pure_water_b`` are at ``wavelength_nm``; the particles' phase
        function is ``phase_function`` at both.
    excitation_ratio:
        The planar irradiance just above the surface at ``excitation_nm``
        over that at ``wavelength_nm``, of the same sun or sky, in the
        same units per nm (for example from :func:`gregg1990_irradiance`).
    raman_b:
        The Raman scattering coefficient b_r at ``excitation_nm``, 1/m, in
        units of energy. Measured at 488 nm: 2.6e-4 (Marshall & Smith
        1990), (2.7 +- 0.2)e-4 (Bartlett et al. 1998, who give it varying
        as the exciting wavelength to the power -5.5 +- 0.4 in units of
        energy), 2.4e-4 (Desiderio 2000, correcting Bartlett et al.'s);
        DATA.md section 56. None is a default.
    raman_depolarisation:
        rho, 0 to 0.75; 0.17 is the value Marshall & Smith (1990, p. 72)
        take for water from their references.
    raman_units:
        ``"energy"``: the irradiances are energy and the Raman light is
        b_r; ``"quanta"``: they count quanta and it is b_r,q = (nu_0 /
        nu_s) b_r = (wavelength_nm / excitation_nm) b_r (Desiderio 2000,
        Eq. 3).
    raman_in_absorption:
        True if ``excitation_a`` already counts the light Raman scattering
        takes out (Mobley et al. 1993 take Smith & Baker's absorption to);
        False adds b_r,q to it (Desiderio 2000, Eq. 4).
    polarisation:
        ``None``, the scalar equation, as 1.39; or the particles'
        :class:`ScatteringMatrix`, used at both wavelengths, for the vector
        equation at both (since 1.40.0, DECISIONS.md section 158). The
        Raman matrix is Kattawar & Xu's (1994) Eq. (1), the same as Zhai
        et al.'s (2015) Eq. (21): pure water's (Hansen and Travis's) form
        with delta = 2 rho / (1 + rho), rho ``raman_depolarisation``.
        Leaving it out takes ``None`` with a FutureWarning; a later release
        will require it.

    Returns
    -------
    :class:`MonteCarloRamanLightField`.
    """
    (a, b, wavelength_nm, pure_water_b, salinity_psu, phase_function,
     station_salinity_psu, cut_deg, refractive_index, sun_zenith_deg,
     depth_m, bottom_albedo, depths, slab_m, steps, photons, batches,
     seed) = _checked(a, b, wavelength_nm, pure_water_b, salinity_psu,
                      phase_function, station_salinity_psu, cut_deg,
                      refractive_index, sun_zenith_deg, depth_m,
                      bottom_albedo, depths_m, slab_m, zenith_step_deg,
                      azimuth_step_deg, photons, batches, seed)
    excitation_nm = _number("excitation_nm", excitation_nm, low=0.0,
                            low_open=True)
    if excitation_nm >= wavelength_nm:
        raise ValueError(f"excitation_nm ({excitation_nm:g}) must be below "
                         f"wavelength_nm ({wavelength_nm:g}): Raman "
                         "scattering shifts light to longer wavelengths")
    excitation_a = _number("excitation_a", excitation_a, low=0.0)
    excitation_b = _number("excitation_b", excitation_b, low=0.0,
                           low_open=True)
    excitation_pure_water_b = _number("excitation_pure_water_b",
                                      excitation_pure_water_b, low=0.0)
    if excitation_pure_water_b > excitation_b:
        raise ValueError(
            f"excitation_pure_water_b ({excitation_pure_water_b:g}) exceeds "
            f"excitation_b ({excitation_b:g}); it must be the pure water "
            "excitation_b includes")
    excitation_ratio = _number("excitation_ratio", excitation_ratio,
                               low=0.0, low_open=True)
    raman_b = _number("raman_b", raman_b, low=0.0, low_open=True)
    raman_depolarisation = _number("raman_depolarisation",
                                   raman_depolarisation, low=0.0, high=0.75)
    if raman_units is None:
        raise MissingQuantityError("raman_units ('energy' or 'quanta') is "
                                   "required; there is no default")
    if raman_units not in ("energy", "quanta"):
        raise ValueError("raman_units must be 'energy' or 'quanta', not "
                         f"{raman_units!r}")
    if raman_in_absorption is ...:
        raise MissingQuantityError(
            "raman_in_absorption is required: True if excitation_a already "
            "counts the Raman loss, False if not; there is no default")
    if not isinstance(raman_in_absorption, (bool, np.bool_)):
        raise TypeError("raman_in_absorption must be True or False, not "
                        f"{raman_in_absorption!r}")
    if wind is ...:
        raise MissingQuantityError(
            "wind is required ('flat' or a speed in m/s at 12.5 m); there "
            "is no default")
    if isinstance(wind, str):
        if wind != "flat":
            raise ValueError(f"wind must be 'flat' or a speed in m/s, not "
                             f"{wind!r}")
        slope_variance = None
    else:
        wind = _number("wind", wind, low=0.0)
        slope_variance = (COX_MUNK_MEAN_SQUARE_SLOPE[0]
                          + COX_MUNK_MEAN_SQUARE_SLOPE[1] * wind)
    if surface_facets is ...:
        raise MissingQuantityError(
            "surface_facets is required ('one' or 'all' with a wind, None "
            "with wind='flat'); there is no default")
    if slope_variance is None:
        if surface_facets is not None:
            raise ValueError("surface_facets is for a wavy surface; with "
                             "wind='flat' it must be None")
    elif surface_facets not in ("one", "all"):
        raise ValueError("with a wind, surface_facets must be 'one' or "
                         f"'all', not {surface_facets!r}")

    if polarisation is ...:
        warnings.warn(
            "monte_carlo_raman_light_field: polarisation was left out and "
            "the scalar equation is solved, as in 1.39; pass "
            "polarisation=None or the particles' ScatteringMatrix. A later "
            "release will require it (DECISIONS.md section 158).",
            FutureWarning, stacklevel=_data.caller_stacklevel())
        polarisation = None
    if polarisation is not None and not isinstance(polarisation,
                                                   ScatteringMatrix):
        raise TypeError("polarisation must be None or a ScatteringMatrix, "
                        f"not {type(polarisation).__name__}")
    quanta_b = raman_b * wavelength_nm / excitation_nm
    emit_b = raman_b if raman_units == "energy" else quanta_b
    absorbed = excitation_a if raman_in_absorption else excitation_a + quanta_b
    particles = _particle_phase(phase_function, cut_deg,
                                station_salinity_psu)
    water = _water_phase(wavelength_nm, salinity_psu)
    excitation_water = _water_phase(excitation_nm, salinity_psu)
    gamma = (1 - raman_depolarisation) / (1 + 3 * raman_depolarisation)

    def simulate_batch(k):
        return _raman_batch(
            seed + k, a=a, b=b, bw=pure_water_b, particles=particles,
            water=water, excitation_a=absorbed, excitation_b=excitation_b,
            excitation_bw=excitation_pure_water_b,
            excitation_water=excitation_water, ratio=excitation_ratio,
            emit_b=emit_b, gamma=gamma, sun_zenith=sun_zenith_deg,
            photons=photons, depths=depths, half_slab=slab_m / 2,
            n_water=refractive_index, d_zenith=steps[0], d_azimuth=steps[1],
            depth=depth_m, albedo=bottom_albedo, slope_variance=slope_variance,
            surface_facets=surface_facets or "one", matrix=polarisation,
            delta=2 * raman_depolarisation / (1 + raman_depolarisation))

    runs = list(_parallel.ordered(simulate_batch, range(batches)))

    name = _phase_name(phase_function)
    shared = dict(phase_function=name,
                  station_salinity_psu=station_salinity_psu, cut_deg=cut_deg,
                  straight_share=float(particles["straight"]),
                  salinity_psu=salinity_psu,
                  refractive_index=refractive_index,
                  sun_zenith_deg=sun_zenith_deg, depth_m=depth_m,
                  bottom_albedo=bottom_albedo, slab_m=slab_m,
                  zenith_step_deg=steps[0], azimuth_step_deg=steps[1],
                  photons=photons, batches=batches, seed=seed, wind=wind,
                  surface_facets=surface_facets)
    waves = (_LEFT_OUT_ALL_FACETS if surface_facets == "all"
             else _LEFT_OUT_WAVES)
    plain: tuple[str, ...] = (
        LEFT_OUT if slope_variance is None
        else LEFT_OUT[:1] + (waves,) + LEFT_OUT[2:])
    if polarisation is not None:
        plain = tuple(_LEFT_OUT_POLARISED if x == LEFT_OUT[2] else x
                      for x in plain)
    source = None if polarisation is None else polarisation.source
    inputs = dict(a=a, b=b, wavelength_nm=wavelength_nm,
                  pure_water_b=pure_water_b, excitation_nm=excitation_nm,
                  excitation_a=excitation_a, excitation_b=excitation_b,
                  excitation_pure_water_b=excitation_pure_water_b,
                  excitation_ratio=excitation_ratio, raman_b=raman_b,
                  raman_depolarisation=raman_depolarisation,
                  raman_units=raman_units,
                  raman_in_absorption=bool(raman_in_absorption),
                  raman_b_emitted=emit_b,
                  excitation_absorption_used=absorbed, **shared)
    if polarisation is not None:
        inputs["polarisation"] = source
    return _raman_result(
        runs, depths, steps,
        dict(a=a, b=b, wavelength_nm=wavelength_nm,
             pure_water_b=pure_water_b, **shared, polarisation=source),
        dict(a=absorbed, b=excitation_b, wavelength_nm=excitation_nm,
             pure_water_b=excitation_pure_water_b, **shared,
             polarisation=source),
        inputs, plain, polarisation)


def _raman_result(runs, depths, steps, sun_inputs, excitation_inputs,
                  inputs, plain, polarisation):
    """A :class:`MonteCarloRamanLightField` from the batches' runs
    (DECISIONS.md sections 156 and 166)."""
    sun = _assemble([r[0] for r in runs], depths, steps, sun_inputs, plain,
                    polarisation)
    excitation = _assemble([r[1] for r in runs], depths, steps,
                           excitation_inputs, plain, polarisation)

    ram = {k: np.array([r[2][k] for r in runs]) for k in _RAMAN_TALLIES}
    sun_ed = np.array([r[0]["ed"] for r in runs])
    total = sun_ed + ram["ed"]
    with np.errstate(divide="ignore", invalid="ignore"):
        kd, kd_se = _mean_se(np.log(total[:, :-1] / total[:, 1:])
                             / np.diff(depths))
        rrs_b = np.array([(r[0]["lu_surface"] + r[2]["lu_surface"])
                          / (r[0]["ed_surface"] + r[2]["ed_surface"])
                          for r in runs])
    rrs, rrs_se = _mean_se(rrs_b)
    out = {}
    for k in ("ed", "eu", "e0", "lu"):
        out[k], out[k + "_se"] = _mean_se(ram[k])
    eds, eds_se = _mean_se(ram["ed_surface"])
    eus, eus_se = _mean_se(ram["eu_surface"])
    ed, ed_se = _mean_se(total)
    left_out = tuple(_LEFT_OUT_RAMAN if x == LEFT_OUT[3]
                     else _LEFT_OUT_RAMAN_SCALAR if x == LEFT_OUT[2] else x
                     for x in plain) + (_LEFT_OUT_DEEP,)
    vector = {}
    if polarisation is not None:
        left_out += (_LEFT_OUT_ONE_MATRIX,)
        qu = np.array([r[2]["radiance_qu"] for r in runs])
        lq = np.array([r[2]["lu_qu"] for r in runs])
        lu_q, lu_q_se = _mean_se(lq[:, 0])
        lu_u, lu_u_se = _mean_se(lq[:, 1])
        f = _frozen_f
        vector = dict(raman_radiance_q=f(qu[:, 0].mean(axis=0)),
                      raman_radiance_u=f(qu[:, 1].mean(axis=0)),
                      raman_radiance_v=f(qu[:, 2].mean(axis=0)),
                      raman_batch_lu_q=f(lq[:, 0]),
                      raman_batch_lu_u=f(lq[:, 1]),
                      raman_lu_q=f(lu_q), raman_lu_q_se=f(lu_q_se),
                      raman_lu_u=f(lu_u), raman_lu_u_se=f(lu_u_se))
    f = _frozen_f
    return MonteCarloRamanLightField(
        sun=sun, excitation=excitation, depths_m=f(depths),
        raman_batch_ed=f(ram["ed"]), raman_batch_eu=f(ram["eu"]),
        raman_batch_e0=f(ram["e0"]), raman_batch_lu=f(ram["lu"]),
        raman_batch_radiance=f(ram["radiance"]),
        raman_ed=f(out["ed"]), raman_ed_se=f(out["ed_se"]),
        raman_eu=f(out["eu"]), raman_eu_se=f(out["eu_se"]),
        raman_e0=f(out["e0"]), raman_e0_se=f(out["e0_se"]),
        raman_lu=f(out["lu"]), raman_lu_se=f(out["lu_se"]),
        raman_radiance=f(ram["radiance"].mean(axis=0)),
        raman_ed_surface=float(eds), raman_ed_surface_se=float(eds_se),
        raman_eu_surface=float(eus), raman_eu_surface_se=float(eus_se),
        sun_batch_ed_surface=f([r[0]["ed_surface"] for r in runs]),
        raman_batch_ed_surface=f(ram["ed_surface"]),
        ed=f(ed), ed_se=f(ed_se), kd=f(kd), kd_se=f(kd_se),
        rrs=float(rrs), rrs_se=float(rrs_se), inputs=inputs,
        left_out=left_out, **vector)


# -- Raman scattering in layers (DECISIONS.md section 166) -------------------

def _same_phase(p, q):
    """The same particles' phase function: the same object, equal values,
    or for a Petzold station the same station at the same wavelength."""
    if p is q:
        return True
    if isinstance(p, ScatteringFunction) and isinstance(q,
                                                        ScatteringFunction):
        return p.station == q.station and p.wavelength_nm == q.wavelength_nm
    return type(p) is type(q) and bool(p == q)


def monte_carlo_layered_raman_light_field(
        layers, excitation_layers, wavelength_nm, /, *, salinity_psu=None,
        cut_deg=None, excitation_nm=None, excitation_ratio=None,
        raman_b=None, raman_depolarisation=None, raman_units=None,
        raman_in_absorption: bool = ...,  # type: ignore[assignment]
        refractive_index=None, sun_zenith_deg=..., depth_m=None,
        bottom_albedo=..., depths_m=None, slab_m=None, zenith_step_deg=None,
        azimuth_step_deg=None, photons=None, batches=None, seed=None,
        wind=..., surface_facets=...):
    """The light at ``wavelength_nm`` in water of homogeneous layers, the
    sun's own and that Raman scattering shifts into it from
    ``excitation_nm``, by Monte Carlo (DECISIONS.md section 166, since
    1.42.0).

    As :func:`monte_carlo_raman_light_field`, with the water given as two
    lists of :class:`WaterLayer` from the top down, as
    :func:`monte_carlo_layered_light_field` takes it: ``layers`` at
    ``wavelength_nm`` and ``excitation_layers`` at ``excitation_nm``. The
    two lists must have the same tops and, layer by layer, the same
    particles' phase function, station salinity and scattering matrix
    (or None in every layer, for the scalar equation), as one water at
    two wavelengths. Raman scattering is the water's own and is the same
    in every layer: ``raman_b``, ``raman_depolarisation``,
    ``excitation_ratio``, ``raman_units`` and ``raman_in_absorption`` are
    the run's. Each Raman photon is born where the exciting light
    scatters, with that layer's c at the exciting wavelength, and travels
    through the layers at the emitted one. One layer gives
    :func:`monte_carlo_raman_light_field`'s result bit for bit.

    Every argument is required, with no FutureWarning; a missing one
    raises :class:`MissingQuantityError`.

    Parameters
    ----------
    layers, excitation_layers:
        The water at the two wavelengths, lists of :class:`WaterLayer`
        with the same tops, phase functions and matrices.
    wavelength_nm, salinity_psu, cut_deg, excitation_nm, \
excitation_ratio, raman_b, raman_depolarisation, raman_units, \
raman_in_absorption, refractive_index, sun_zenith_deg, depth_m, \
bottom_albedo, depths_m, slab_m, zenith_step_deg, azimuth_step_deg, \
photons, batches, seed, wind, surface_facets:
        As in :func:`monte_carlo_raman_light_field`; with
        ``raman_in_absorption`` False each layer's absorption at the
        exciting wavelength gains the same Raman loss.

    Returns
    -------
    :class:`MonteCarloRamanLightField`, with both lists of layers in
    ``inputs``.
    """
    layers = _layer_list(layers, "layers")
    excitation_layers = _layer_list(excitation_layers, "excitation_layers")
    if len(layers) != len(excitation_layers):
        raise ValueError(f"layers ({len(layers)}) and excitation_layers "
                         f"({len(excitation_layers)}) must have as many "
                         "layers: one water at two wavelengths")
    for k, (x, e) in enumerate(zip(layers, excitation_layers)):
        if x.top_m != e.top_m:
            raise ValueError(f"layers[{k}] and excitation_layers[{k}] must "
                             "have the same top_m")
        if not _same_phase(x.phase_function, e.phase_function):
            raise ValueError(f"layers[{k}] and excitation_layers[{k}] must "
                             "have the same phase_function")
        if x.station_salinity_psu != e.station_salinity_psu:
            raise ValueError(f"layers[{k}] and excitation_layers[{k}] must "
                             "have the same station_salinity_psu")
        same_matrix = (x.polarisation is e.polarisation
                       or (x.polarisation is not None
                           and e.polarisation is not None
                           and bool(x.polarisation == e.polarisation)))
        if not same_matrix:
            raise ValueError(f"layers[{k}] and excitation_layers[{k}] must "
                             "have the same polarisation matrix (or None)")
    first, first_x = layers[0], excitation_layers[0]
    (_, _, wavelength_nm, _, salinity_psu, _, _, cut_deg, refractive_index,
     sun_zenith_deg, depth_m, bottom_albedo, depths, slab_m, steps, photons,
     batches, seed) = _checked(
        first.a, first.b, wavelength_nm, first.pure_water_b, salinity_psu,
        first.phase_function, first.station_salinity_psu, cut_deg,
        refractive_index, sun_zenith_deg, depth_m, bottom_albedo, depths_m,
        slab_m, zenith_step_deg, azimuth_step_deg, photons, batches, seed)
    tops = _checked_stack(layers, "layers", depth_m, cut_deg)
    wind, slope_variance = _checked_surface(wind, surface_facets)
    matrix = first.polarisation
    raman = dict(excitation_nm=excitation_nm,
                 excitation_ratio=excitation_ratio, raman_b=raman_b,
                 raman_depolarisation=raman_depolarisation,
                 raman_units=raman_units,
                 raman_in_absorption=raman_in_absorption)
    if len(layers) == 1:
        result = monte_carlo_raman_light_field(
            first.a, first.b, wavelength_nm, pure_water_b=first.pure_water_b,
            salinity_psu=salinity_psu, phase_function=first.phase_function,
            station_salinity_psu=first.station_salinity_psu, cut_deg=cut_deg,
            excitation_a=first_x.a, excitation_b=first_x.b,
            excitation_pure_water_b=first_x.pure_water_b, **raman,
            refractive_index=refractive_index, sun_zenith_deg=sun_zenith_deg,
            depth_m=depth_m, bottom_albedo=bottom_albedo, depths_m=depths_m,
            slab_m=slab_m, zenith_step_deg=steps[0],
            azimuth_step_deg=steps[1], photons=photons, batches=batches,
            seed=seed, wind=wind, surface_facets=surface_facets,
            polarisation=matrix)
        kind, kinds = _kinds_of(layers, cut_deg)
        layer_inputs = dict(
            layers=_layers_inputs(layers, kind, kinds),
            excitation_layers=_layers_inputs(excitation_layers, kind, kinds))
        inputs = dict(result.inputs, **layer_inputs)
        left_out = tuple(_LEFT_OUT_LAYERS if x == LEFT_OUT[4] else x
                         for x in result.left_out)
        return dataclasses.replace(result, inputs=inputs, left_out=left_out)

    excitation_nm = _number("excitation_nm", excitation_nm, low=0.0,
                            low_open=True)
    if excitation_nm >= wavelength_nm:
        raise ValueError(f"excitation_nm ({excitation_nm:g}) must be below "
                         f"wavelength_nm ({wavelength_nm:g}): Raman "
                         "scattering shifts light to longer wavelengths")
    excitation_ratio = _number("excitation_ratio", excitation_ratio,
                               low=0.0, low_open=True)
    raman_b = _number("raman_b", raman_b, low=0.0, low_open=True)
    raman_depolarisation = _number("raman_depolarisation",
                                   raman_depolarisation, low=0.0, high=0.75)
    if raman_units is None:
        raise MissingQuantityError("raman_units ('energy' or 'quanta') is "
                                   "required; there is no default")
    if raman_units not in ("energy", "quanta"):
        raise ValueError("raman_units must be 'energy' or 'quanta', not "
                         f"{raman_units!r}")
    if raman_in_absorption is ...:
        raise MissingQuantityError(
            "raman_in_absorption is required: True if each excitation "
            "layer's a already counts the Raman loss, False if not; there "
            "is no default")
    if not isinstance(raman_in_absorption, (bool, np.bool_)):
        raise TypeError("raman_in_absorption must be True or False, not "
                        f"{raman_in_absorption!r}")

    quanta_b = raman_b * wavelength_nm / excitation_nm
    emit_b = raman_b if raman_units == "energy" else quanta_b
    absorbed = [x.a if raman_in_absorption else x.a + quanta_b
                for x in excitation_layers]
    kind, kinds = _kinds_of(layers, cut_deg)
    emitted = _layered(tops, [x.a for x in layers], [x.b for x in layers],
                       [x.pure_water_b for x in layers], kind, kinds)
    exciting = _layered(tops, absorbed, [x.b for x in excitation_layers],
                        [x.pure_water_b for x in excitation_layers], kind,
                        kinds)
    water = _water_phase(wavelength_nm, salinity_psu)
    excitation_water = _water_phase(excitation_nm, salinity_psu)
    gamma = (1 - raman_depolarisation) / (1 + 3 * raman_depolarisation)

    def simulate_batch(k):
        return _raman_batch(
            seed + k, a=None, b=None, bw=None, particles=None, water=water,
            excitation_a=None, excitation_b=None, excitation_bw=None,
            excitation_water=excitation_water, ratio=excitation_ratio,
            emit_b=emit_b, gamma=gamma, sun_zenith=sun_zenith_deg,
            photons=photons, depths=depths, half_slab=slab_m / 2,
            n_water=refractive_index, d_zenith=steps[0], d_azimuth=steps[1],
            depth=depth_m, albedo=bottom_albedo, slope_variance=slope_variance,
            surface_facets=surface_facets or "one", matrix=matrix,
            delta=2 * raman_depolarisation / (1 + raman_depolarisation),
            stacks=(emitted, exciting))

    runs = list(_parallel.ordered(simulate_batch, range(batches)))

    ex_inputs = _layers_inputs(excitation_layers, kind, kinds)
    for row, used in zip(ex_inputs, absorbed):
        row["absorption_used"] = used
    source = None if matrix is None else matrix.source
    shared = dict(cut_deg=cut_deg, salinity_psu=salinity_psu,
                  refractive_index=refractive_index,
                  sun_zenith_deg=sun_zenith_deg, depth_m=depth_m,
                  bottom_albedo=bottom_albedo, slab_m=slab_m,
                  zenith_step_deg=steps[0], azimuth_step_deg=steps[1],
                  photons=photons, batches=batches, seed=seed, wind=wind,
                  surface_facets=surface_facets)
    em_inputs = _layers_inputs(layers, kind, kinds)
    inputs = dict(layers=em_inputs, excitation_layers=ex_inputs,
                  wavelength_nm=wavelength_nm, excitation_nm=excitation_nm,
                  excitation_ratio=excitation_ratio, raman_b=raman_b,
                  raman_depolarisation=raman_depolarisation,
                  raman_units=raman_units,
                  raman_in_absorption=bool(raman_in_absorption),
                  raman_b_emitted=emit_b, **shared)
    if matrix is not None:
        inputs["polarisation"] = source
    plain = _left_out(slope_variance, surface_facets, matrix, layered=True)
    return _raman_result(
        runs, depths, steps,
        dict(layers=em_inputs, wavelength_nm=wavelength_nm, **shared,
             polarisation=source),
        dict(layers=ex_inputs, wavelength_nm=excitation_nm, **shared,
             polarisation=source),
        inputs, plain, matrix)
