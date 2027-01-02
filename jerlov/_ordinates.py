"""Discrete ordinates with an adjoint, for the mean over azimuth: the method
behind :func:`jerlov.discrete_ordinates_light_field`. DECISIONS.md sections
222 to 236; ``tools/adjoint.py`` and ``tools/adjoint_waves.py`` are the
independent record it was made from and checked against.

The scalar equation of radiative transfer in homogeneous layers. The
directions are Gauss-Legendre in each of the two ranges of the cosine that
total reflection separates, down and up. Others stand beside them and are not
part of the quadrature: the sun's beam (or, with waves, the eight beams it is
spread into), which feeds the others, and straight up, which only receives.
With them a layer obeys dI/dz = M I with no source term, z downwards, and is
solved exactly by the eigenvectors of M; the layers by block elimination. A
beam's entry is its irradiance on a plane normal to it over 2 pi, so that it
feeds the others as a direction of weight 1.

The scattering enters by its Legendre moments 2 pi integral of
beta(psi) P_l(cos psi) sin psi dpsi. Of those kept the last is the share of the
forward peak that the directions cannot carry, taken as going straight on. A
beam scattered once straight up is taken from the function itself.

The surface with waves is that of the Monte Carlo (sections 139 to 143):
facets of Gaussian slopes, each met in proportion to the share of the light it
intercepts, those turned away in shadow. For one slope the light in one
direction comes from one other, so the radiance leaving in a direction of
cosine mu is

    1 / mu * integral of p * t / (N_z S) * F * I dz_x dz_y,

p the density of the slopes, N the facet's normal, t the cosine to it of the
light leaving, S the mean over the facets of what each takes, F the reflectance
or the transmittance times the square of the ratio of the indices, and I the
radiance in the direction the facet takes it from.

Everything is per unit planar irradiance just above the surface.
"""

from __future__ import annotations

import functools
import math

import numpy as np

#: The beams the sun's light is taken as once waves have spread it.
BEAMS = 8
#: Directions in the air for light that facets send down again.
AIR = 16
#: The slopes a side, in standard deviations.
REACH = 5.5
#: Orders of azimuth that the matrices of the waves are made for at a time,
#: and directions asked for that are solved for at a time.
TOGETHER = 12
#: When the sum over the orders of azimuth ends, and with waves, whose sums
#: over the slopes are not so fine; and the first order for which the waves
#: turn nothing down.
ENOUGH, ENOUGH_WAVES, SMOOTH = 1e-8, 1e-7, 36
#: Orders of azimuth of the sun's light that enters by a second facet.
FINE = 240
#: Cells of the cosine that light from the facets is sorted into.
CELLS = 8000


# -- the scattering ----------------------------------------------------------

def legendre(lmax, x, order=0):
    """P_0 to P_lmax at x: an array of lmax + 1 rows. With an ``order`` m the
    associated functions times sqrt((l - m)! / (l + m)!), so that P_l of the
    cosine between two directions is the sum over m of their products times
    cos(m phi), counted twice for m > 0."""
    x = np.asarray(x, dtype=float)
    if order:
        p = np.zeros((lmax + 1,) + x.shape)
        k = np.arange(1, order + 1)
        p[order] = (math.sqrt(np.prod((2 * k - 1) / (2 * k)))
                    * np.clip(1 - x ** 2, 0, None) ** (order / 2))
        for n in range(order + 1, lmax + 1):
            p[n] = ((2 * n - 1) * x * p[n - 1]
                    - math.sqrt((n - 1) ** 2 - order ** 2) * p[n - 2]) \
                / math.sqrt(n ** 2 - order ** 2)
        return p
    p = np.ones((lmax + 1,) + x.shape)
    if lmax:
        p[1] = x
    for n in range(2, lmax + 1):
        p[n] = ((2 * n - 1) * x * p[n - 1] - (n - 1) * p[n - 2]) / n
    return p


class Shape:
    """A phase function from a table of angles (radians) and values per
    steradian, linear between them and 0 below the first; its moments to
    ``lmax``."""

    def __init__(self, angles, per_sr, lmax, points=6):
        self.angles, self.per_sr = angles, per_sr
        # an interval no wider than a fraction of P_lmax's oscillation
        most = 1.5 / lmax
        parts = np.maximum(np.ceil(np.diff(angles) / most).astype(int), 1)
        edges = np.concatenate([
            np.linspace(angles[i], angles[i + 1], n, endpoint=False)
            for i, n in enumerate(parts)] + [angles[-1:]])
        t, w = np.polynomial.legendre.leggauss(points)
        half = np.diff(edges) / 2
        x = (edges[:-1] + half)[:, None] + half[:, None] * t
        f = np.interp(x, angles, per_sr) * np.sin(x) * half[:, None] * w
        self.moments = 2 * math.pi * np.tensordot(
            legendre(lmax, np.cos(x)), f, axes=2)

    def at(self, angle):
        return np.interp(angle, self.angles, self.per_sr, left=0.0)


def between(shape, low, high):
    """``shape`` from ``low`` up to ``high`` (radians) and 0 elsewhere, a
    :class:`Shape` of the same number of moments. At ``low`` it is the
    function and at ``high`` 0, but for the last angle, so that parts that
    meet add up to the whole."""
    first, last = shape.angles[0], shape.angles[-1]
    lmax = shape.moments.size - 1
    low = max(low, first)
    if high <= low:
        return Shape(shape.angles[:1].repeat(2), np.zeros(2), lmax)
    inside = (shape.angles > low) & (shape.angles < high)
    angles = np.r_[low, low, shape.angles[inside], high]
    values = np.r_[0.0, shape.at(low), shape.per_sr[inside], shape.at(high)]
    if high < last:
        angles, values = np.r_[angles, high, last], np.r_[values, 0.0, 0.0]
    return Shape(angles, values, lmax)


class Scattering:
    """A volume scattering function: a sum of b times a :class:`Shape`."""

    def __init__(self, *parts):
        self.parts = parts

    def moments(self, size):
        return sum(b * s.moments[:size] for b, s in self.parts)

    def at(self, angle):
        return sum(b * s.at(angle) for b, s in self.parts)


def fresnel(cos_in, n_in, n_out):
    """The reflectance of a flat surface for unpolarised light."""
    ci = np.asarray(cos_in, dtype=float)
    s2 = (n_in / n_out) ** 2 * (1 - ci ** 2)
    ct = np.sqrt(np.clip(1 - s2, 0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        rs = (n_in * ci - n_out * ct) / (n_in * ci + n_out * ct)
        rp = (n_out * ci - n_in * ct) / (n_out * ci + n_in * ct)
    return np.where(s2 >= 1, 1.0, (rs ** 2 + rp ** 2) / 2)


def into_water(mu_air, n_water):
    """The cosine in the water of light refracted by a flat surface."""
    return math.sqrt(1 - (1 - mu_air ** 2) / n_water ** 2)


def _nodes(directions, n_water):
    """The downward cosines and weights: a list of (cosines, weights, from,
    to), one for each range."""
    t, w = np.polynomial.legendre.leggauss(directions)
    edge = math.sqrt(max(1 - 1 / n_water ** 2, 0.0))
    ranges = [(0.0, edge), (edge, 1.0)] if edge > 1e-9 else [(0.0, 1.0)]
    return [((hi - lo) / 2 * t + (hi + lo) / 2, (hi - lo) / 2 * w, lo, hi)
            for lo, hi in ranges]


# -- the surface with waves --------------------------------------------------

class _Sorter:
    """Light at any cosine, sorted into fine cells, onto the Gauss-Legendre
    polynomials of a set of ranges."""

    def __init__(self, ranges):
        self.ranges = ranges
        # even in the angle whose cosine runs over the range, as the
        # polynomials vary
        turn = np.arange(CELLS + 1) * math.pi / CELLS
        self.basis = []
        for x, w, lo, hi in ranges:
            half, mid = (hi - lo) / 2, (hi + lo) / 2
            p = legendre(x.size - 1, (x - mid) / half)
            q = legendre(x.size - 1, -np.cos(turn))
            norm = (2 * np.arange(x.size) + 1) / 2
            self.basis.append((q * norm[:, None]).T @ p * (w / half))

    def rows(self, way, weights, steep):
        """The weight of each node, for light taken from the cosines ``way``:
        a row for each of ``weights``, an array for each order of azimuth
        from ``weights``' (order, array) pairs. A ``steep`` field goes as 1
        over the cosine near the horizon: its product with the cosine is what
        is interpolated; and one of an odd order as the sine near the
        vertical."""
        out = [[] for _ in weights]
        for (x, _, lo, hi), basis in zip(self.ranges, self.basis):
            here = (way > lo) & (way <= hi)
            y = way[here]
            place = np.arccos(np.clip(
                ((hi + lo) / 2 - y) / ((hi - lo) / 2), -1, 1)) \
                * (CELLS / math.pi)
            cell = np.minimum(place.astype(int), CELLS - 1)
            part = place - cell
            for (order, weight), got in zip(weights, out):
                v = weight[here] / y if steep else weight[here]
                if order % 2:
                    v = v * np.sqrt(np.clip(1 - y ** 2, 0, None))
                held = (np.bincount(cell, v * (1 - part), CELLS + 1)
                        + np.bincount(cell + 1, v * part, CELLS + 1))
                row = held @ basis
                if order % 2:
                    row = row / np.sqrt(1 - x ** 2)
                got.append(row * x if steep else row)
        return [np.concatenate(got) for got in out]


class Waves:
    """The surface for one mean square slope, water and set of directions:
    ``back``, from the upward directions to the downward, and what the sun
    and a uniform sky bring. ``facets`` "one": light that a facet sends to
    the surface again is gone; "all": it meets another."""

    def __init__(self, variance, facets, n_water, directions, slopes):
        self.variance, self.n = variance, n_water
        self.every, self.slopes = facets == "all", slopes
        self.suns: dict = {}
        self.orders: dict = {}
        self.last: tuple = (None, {})
        ranges = _nodes(directions, n_water)
        self.down = np.concatenate([x[0] for x in ranges])
        water = _Sorter(ranges)
        t, g = np.polynomial.legendre.leggauss(AIR)
        self.over = (t + 1) / 2
        self.water, self.air = water, _Sorter([(self.over, g / 2, 0.0, 1.0)])
        self.back = self.reflected(0)
        if self.every:
            self.enter = self.orders[0]["enter"]

    def reflected(self, order):
        """The matrix from the upward directions to the downward for the
        cos(m phi) part of the light."""
        if order not in self.orders:
            some = _block(order)
            for m, made in zip(some, self._surface(some)):
                self.orders[m] = made
        return self.orders[order]["back"]

    def _surface(self, orders):
        """For each order the light turned down once and again."""
        made = [{"back": m} for m in self._matrices(
            self.down, "ww", self.water, (False,), orders)[0]]
        if not self.every:
            return made
        own = self._matrices(-self.down, "ww", self.water, (True, False),
                             orders)
        inner = self._matrices(self.over, "aa", self.air, (True,), orders)[0]
        out = self._matrices(self.over, "wa", self.water, (False, True),
                             orders)
        for k, one in enumerate(made):
            one["again"] = np.linalg.solve(
                np.eye(self.down.size) - own[0][k], own[1][k])
            one["held"] = np.eye(AIR) - inner[k]
            one["aloft"] = out[0][k] + out[1][k] @ one["again"]
        for one, back, enter in zip(made, *self._down_again(
                self.down, orders, made)):
            one["back"], one["enter"] = one["back"] + back, enter
        return made

    def _down_again(self, outs, orders, made):
        """What the later facets add for the downward directions ``outs``,
        and the light into the water from what reaches the surface from the
        air."""
        steep = self._matrices(outs, "ww", self.water, (True,), orders)[0]
        enter = self._matrices(outs, "aw", self.air, (True,), orders)[0]
        enter = [np.linalg.solve(one["held"].T, e.T).T
                 for one, e in zip(made, enter)]
        return [k @ one["again"] + e @ one["aloft"]
                for k, e, one in zip(steep, enter, made)], enter

    def asked(self, outs, order):
        """:meth:`reflected`'s rows for other downward directions, and the
        light into them from the air. The last ``outs`` are kept."""
        key = tuple(outs)
        if self.last[0] != key:
            self.last = key, {}
        kept = self.last[1]
        if order not in kept:
            some = _block(order)
            kept.update(zip(some, zip(*self._towards(outs, some))))
        return kept[order]

    def _towards(self, outs, orders):
        """:meth:`reflected`'s rows for other downward directions, and the
        light into them from the air, for each order."""
        back = self._matrices(outs, "ww", self.water, (False,), orders)[0]
        if not self.every:
            return back, [None] * len(orders)
        for m in orders:
            self.reflected(m)
        more, enter = self._down_again(outs, orders,
                                       [self.orders[m] for m in orders])
        return [a + b for a, b in zip(back, more)], enter

    def _grid(self, points):
        """Facets' normals into the water, slopes along x and, one side only,
        along y; weights of sum 1."""
        s = math.sqrt(self.variance / 2)
        x = REACH * s * ((2 * np.arange(points) + 1) / points - 1)
        g = np.exp(-(x / s) ** 2 / 2)
        a, b = np.meshgrid(x, x[points // 2:], indexing="ij")
        w = np.outer(g, g[points // 2:])
        normal = np.array([a.ravel(), b.ravel(), np.ones(a.size)])
        return (normal / np.sqrt(np.sum(normal ** 2, axis=0)),
                (w / w.sum()).ravel())

    def _met(self, mu):
        """The mean over all facets of the share of the light each takes,
        those turned away taking none: section 143's closed form times the
        chance that a facet faces the light. It goes as 1 / mu at the horizon,
        which a table from the Monte Carlo's first cosine on would miss."""
        mu = np.asarray(mu, dtype=float)
        slope = mu / np.sqrt(np.clip(1 - mu ** 2, 1e-24, None))
        x, chance = _chance()
        at = slope / math.sqrt(self.variance)
        return (np.interp(at, x, chance) + math.sqrt(self.variance / math.pi)
                / 2 * np.exp(-np.minimum(at, 30.0) ** 2) / slope)

    def _facing(self, mu, kind, part=False):
        """For light leaving at a cosine ``mu``, positive down, at azimuth 0:
        the cosine (without sign) it comes from by each facet, the azimuth, as
        a function to call, and the facet's weight.
        ``kind`` is the medium it comes from and the one it goes to. For a
        ``part``, an order of azimuth above 0, half the slopes a side."""
        normal, p = self._saved_grids[part]
        d = np.array([math.sqrt(max(1 - mu * mu, 0.0)), 0.0, mu])
        into = kind[1] == "w"
        sign = 1.0 if into else -1.0
        ahead = sign * (d @ normal)
        ok = ahead > 0
        nz, p, out = normal[2, ok], p[ok], ahead[ok]
        n_in = self.n if kind[0] == "w" else 1.0
        n_out = self.n if into else 1.0
        if kind[0] == kind[1]:
            turn = -2 * sign * out
            back = mu + turn * nz
            other = 1.0 if kind[0] == "w" else self.n
            factor = fresnel(out, n_in, other)
        else:
            ratio = n_out / n_in
            inside = 1 - ratio ** 2 * (1 - out ** 2)
            cos_i = np.sqrt(np.clip(inside, 0, None))
            turn = sign * (cos_i - ratio * out)
            back = ratio * mu + turn * nz
            factor = np.where(inside > 0, ratio ** 2 * (1 - fresnel(
                np.maximum(cos_i, 1e-12), n_in, n_out)), 0.0)
        # from the water it was on its way up, from the air down
        way = -back if kind[0] == "w" else back
        ok = way > 1e-9
        way = np.minimum(way[ok], 1.0)

        def azimuth():
            x, y = normal[:2, ahead > 0]
            along = d[0] * (1.0 if kind[0] == kind[1] else ratio)
            return np.arctan2((turn * y)[ok], (along + turn * x)[ok])
        return (way, azimuth,
                (p * out / nz * factor)[ok] / abs(mu) / self._met(way))

    @functools.cached_property
    def _saved_grids(self):
        return self._grid(self.slopes), self._grid(self.slopes // 2)

    def _matrices(self, outs, kind, sorter, steeps, orders):
        """The matrices to ``outs`` from the sorter's nodes: for each of
        ``steeps`` a list with one for each order."""
        rows: list = [[] for _ in steeps]
        for mu in outs:
            way, azimuth, weight = self._facing(mu, kind, 0 not in orders)
            phi = None if 0 in orders else azimuth()
            weights = [(m, weight * np.cos(m * phi) if m else weight)
                       for m in orders]
            for steep, got in zip(steeps, rows):
                got.append(sorter.rows(way, weights, steep))
        return [[np.array([r[k] for r in got]) for k in range(len(orders))]
                for got in rows]

    def _taken(self, outs, kind, table, fields, orders=(0,)):
        """What the facets take from fields that go as 1 over the cosine near
        the horizon, one for each order: their products with the cosine at
        those of ``table``."""
        out = np.empty((len(orders), len(outs)))
        for i, mu in enumerate(outs):
            way, azimuth, weight = self._facing(mu, kind, 0 not in orders)
            phi, weight = None if 0 in orders else azimuth(), weight / way
            for k, m in enumerate(orders):
                got = weight @ (np.interp(way, table, fields[k], right=0.0)
                                * (np.cos(m * phi) if m else 1.0))
                out[k, i] = got
        return out

    @functools.cached_property
    def sky(self):
        """What a sky of uniform radiance brings to the downward
        directions."""
        return self.sky_towards(self.down, self.enter if self.every else None)

    def sky_towards(self, outs, enter):
        def taken(outs, kind):
            return np.array([self._facing(mu, kind)[2].sum() for mu in outs])
        got = taken(outs, "aw")
        if self.every:
            got = got + enter @ taken(self.over, "aa")
        return got / math.pi

    def sun(self, mu_air):
        """The sun's light let in by one facet: :class:`_Sunlight`."""
        if mu_air not in self.suns:
            if len(self.suns) >= 32:
                self.suns.clear()
            self.suns[mu_air] = _Sunlight(self, mu_air)
        return self.suns[mu_air]

    def sun_again(self, mu_air, outs, enter, orders=(0,)):
        """What the sun's light that facets send down in the air brings to
        the downward directions ``outs``: a row for each order. ``enter``
        None leaves out what comes by a third facet."""
        if not self.every:
            return np.zeros((len(orders), len(outs)))
        got = self._entering(mu_air, outs, orders)
        if enter is not None:
            over = self._taken(self.over, "aa",
                               *self._sun_aloft(mu_air, orders), orders)
            got = got + np.array([e @ v for e, v in zip(enter, over)])
        return got

    def _entering(self, mu_air, outs, orders):
        """What :meth:`_sun_aloft` brings into the water at a second facet,
        by the directions it comes from and not by the slopes: with the sun
        low these are a strip too narrow for a grid of slopes (DECISIONS.md
        section 235). The normal of the facet between two directions is along
        n times the one in the water less the one in the air, and D its
        length; dz_x dz_y is cos_i / (D^2 N_z^3) of the solid angle in the
        air."""
        t, w = np.polynomial.legendre.leggauss(self.slopes // 5)
        mu, w = mu_air * (t + 1) / 2, mu_air * w / 2
        points = 5 * self.slopes
        phi = (np.arange(points) + 0.5) * math.pi / points
        _, fields = self._sun_aloft(mu_air, orders, at=mu)
        light = w * fields / (mu * self._met(mu))
        sine = np.sqrt(1 - mu ** 2)[:, None]
        x, y = sine * np.cos(phi), sine * np.sin(phi)
        part = np.cos(np.outer(phi, orders))
        out = np.empty((len(orders), len(outs)))
        for i, m in enumerate(outs):
            held = self._through(m, x, y, mu[:, None])
            out[:, i] = np.sum(light.T * (held @ part), axis=0) / m
        return out * 2 * self.n ** 2 / self.variance / points

    def _through(self, out, x, y, z):
        """What a facet lets into the water in the direction of cosine
        ``out`` at azimuth 0, from the directions (x, y, z) in the air, but
        for the factors that :meth:`_entering` puts to it."""
        nx = self.n * math.sqrt(1 - out * out) - x
        nz = self.n * out - z
        steep = (nx ** 2 + y ** 2) / np.maximum(nz, 1e-9) ** 2
        near = (nz > 0) & (steep < 30 * self.variance)
        held = np.zeros(steep.shape)
        x, y, z, nx, nz = (np.broadcast_to(v, steep.shape)[near]
                           for v in (x, y, z, nx, nz))
        size = np.sqrt(nx ** 2 + y ** 2 + nz ** 2)
        cos_i = (nx * x - y ** 2 + nz * z) / size
        got = (np.exp(-steep[near] / self.variance) * cos_i
               * ((size + cos_i) / self.n) / size ** 2 / (nz / size) ** 4
               * (1 - fresnel(np.maximum(cos_i, 1e-12), 1.0, self.n)))
        held[near] = np.where(cos_i > 0, got, 0.0)
        return held

    def _sun_aloft(self, mu_air, orders=(0,), at=None, cosines=600,
                   points=720):
        """The radiance, times the cosine, of the beam's light that one facet
        sends on downwards in the air, the mean over azimuth or an order's
        part: (cosines, values, a row for each order)."""
        phi = (np.arange(points) + 0.5) * math.pi / points
        mu = (mu_air * (np.arange(cosines) + 0.5) / cosines if at is None
              else at)
        sine, own = np.sqrt(1 - mu ** 2), math.sqrt(1 - mu_air ** 2)
        normal = np.array([own - np.outer(sine, np.cos(phi)),
                           -np.outer(sine, np.sin(phi)),
                           np.outer(mu_air - mu, np.ones(points))])
        normal /= np.sqrt(np.sum(normal ** 2, axis=0))
        cos_i = own * normal[0] + mu_air * normal[2]
        steep = (1 - normal[2] ** 2) / normal[2] ** 2
        light = (np.exp(-steep / self.variance) / (math.pi * self.variance)
                 * fresnel(cos_i, 1.0, self.n)
                 / (4 * normal[2] ** 4 * mu_air * float(self._met(mu_air))))
        return mu, (light @ np.cos(np.outer(phi, orders))).T / points


class _Sunlight:
    """The sun's light in the water once waves have let it in: its cosines
    ``mu``, azimuths ``phi`` and irradiances ``light`` on a plane normal to
    each; and the beams it is taken as: their cosines ``at``, irradiances
    ``each``, and ``poly``, the polynomial that is 1 at one beam."""

    def __init__(self, waves, mu_air):
        normal, p = waves._grid(max(waves.slopes * 3 // 10, 32))
        n = waves.n
        d = np.array([math.sqrt(1 - mu_air ** 2), 0.0, mu_air])
        cos_i = d @ normal
        normal, p, cos_i = (v[..., cos_i > 0] for v in (normal, p, cos_i))
        cos_t = np.sqrt(1 - (1 - cos_i ** 2) / n ** 2)
        x, y, mu = d[:, None] / n + (cos_t - cos_i / n) * normal
        light = (p * cos_i / (normal[2] * mu_air) / float(waves._met(mu_air))
                 * (1 - fresnel(cos_i, 1.0, n)))
        ok = mu > 1e-6
        self.mu, self.light = mu[ok], light[ok] / mu[ok]
        self.phi = np.arctan2(y[ok], x[ok])
        self.at, self.each, self.poly = _gauss(self.mu, self.light, BEAMS)
        self.waves, self.mu_air = waves, mu_air
        self.extra: dict = {}

    def again(self, order):
        """What comes by a second facet to the surface's own directions."""
        if order not in self.extra:
            some, enter = _block(order), None
            if order < SMOOTH:
                self.waves.reflected(order)
                enter = [self.waves.orders[m].get("enter") for m in some]
            self.extra.update(zip(some, self.waves.sun_again(
                self.mu_air, self.waves.down, enter, some)))
        return self.extra[order]

    def straight(self, cosine, azimuth):
        """The radiance, before any scattering, of the sun's light that later
        facets let in, in downward directions: a sum over the orders of
        azimuth."""
        waves = self.waves
        if not waves.every:
            return np.zeros(cosine.size)
        size, which = np.unique(cosine, return_inverse=True)
        orders = np.arange(FINE)
        later = waves.sun_again(self.mu_air, size, None, orders)
        for low in range(0, SMOOTH, TOGETHER):
            for some in ((0,), range(1, TOGETHER)) if not low else (
                    range(low, low + TOGETHER),):
                over = waves._taken(waves.over, "aa", *waves._sun_aloft(
                    self.mu_air, some), some)
                for m, v in zip(some, over):
                    later[m] += waves.asked(size, m)[1] @ v
        turn = np.cos(np.outer(orders, azimuth)) * np.where(orders, 2, 1)[
            :, None]
        return np.sum(later[:, which] * turn, axis=0)

    def entry(self, order):
        if not order:
            return self.each / (2 * math.pi)
        return ((self.light * np.cos(order * self.phi)) @ self.poly
                / (2 * math.pi))

    def turns(self, cosine, azimuth):
        """The angles from the light to a direction, and the share of each in
        each beam."""
        share = self.light[:, None] * self.poly / self.each / 2
        side = math.sqrt(1 - cosine ** 2) * np.sqrt(1 - self.mu ** 2)
        return (np.concatenate([_angle(
            cosine * self.mu + side * np.cos(azimuth - s * self.phi))
            for s in (1, -1)]), np.concatenate([share, share]))

    def spread(self, flat):
        """The root mean square angle of the light from a beam of cosine
        ``flat``, radians."""
        angle = _angle(flat * self.mu + math.sqrt(1 - flat ** 2)
                       * np.sqrt(1 - self.mu ** 2) * np.cos(self.phi))
        return math.sqrt(self.light @ angle ** 2 / self.light.sum())


def _block(order):
    """The orders of azimuth made together with one: 0 is by itself."""
    first = order - order % TOGETHER
    return range(max(first, 1), first + TOGETHER) if order else range(1)


def _angle(cosine):
    return np.arccos(np.clip(cosine, -1, 1))


@functools.lru_cache(maxsize=1)
def _chance():
    """The chance that a facet's slope is below x sqrt(2) standard
    deviations."""
    x = np.linspace(0.0, 6.0, 6001)
    return x, np.array([1 - math.erfc(v) / 2 for v in x])


def _gauss(mu, light, count):
    """Gauss's quadrature for a distribution of light over the cosine, by its
    orthogonal polynomials: the nodes, their weights and, at each of ``mu``,
    the polynomials that are 1 at one node."""
    total = light.sum()
    mid = light @ mu / total
    wide = math.sqrt(light @ (mu - mid) ** 2 / total)
    x = (mu - mid) / wide
    q = [np.full(mu.size, 1 / math.sqrt(total))]
    jacobi = np.zeros((count, count))
    for j in range(count):
        v = x * q[-1]
        jacobi[j, j] = light @ (v * q[-1])
        for _ in range(2):
            for u in q:
                v = v - (light @ (v * u)) * u
        if j + 1 < count:
            size = math.sqrt(light @ v ** 2)
            jacobi[j, j + 1] = jacobi[j + 1, j] = size
            q.append(v / size)
    at, vec = np.linalg.eigh(jacobi)
    each = total * vec[0] ** 2
    return (mid + wide * at, each,
            (np.array(q).T @ vec) * np.sqrt(each) * np.sign(vec[0]))


@functools.lru_cache(maxsize=8)
def waves(variance, facets, n_water, directions, slopes):
    """:class:`Waves`, kept, since making one takes about a second."""
    return Waves(variance, facets, n_water, directions, slopes)


# -- the directions ----------------------------------------------------------

class _Grid:
    """The directions: downward, the beams last; upward, straight up after
    the others and then as many idle ones as there are beams but one.

    ``order`` is the m of the cos(m phi) part, 0 the mean over azimuth.
    ``asked`` are cosines of further directions of weight 0, each downward and
    upward, after the quadrature's; ``direct`` has for each two entries, down
    and up, on what the beams scattered once bring to it: None for nothing, or
    angles and the share of each in each beam. ``alone`` leaves out the
    quadrature's. ``mirrors`` says that the last of ``asked`` stand in for the
    quadrature's upward directions in what the surface sends down to the
    first. ``straight`` is the sun's light in the downward ones asked for."""

    def __init__(self, directions, n_water, mu_air, surface, order=0,
                 asked=(), direct=(), alone=False, mirrors=False,
                 straight=None):
        ranges = _nodes(directions, n_water)
        mu = np.concatenate([x[0] for x in ranges])
        wt = np.concatenate([x[1] for x in ranges])
        if alone:
            mu = wt = np.zeros(0)
        own = mu.size
        asked = np.asarray(asked, dtype=float)
        mu, wt = np.r_[mu, asked], np.r_[wt, np.zeros(asked.size)]
        self.n, self.order, self.alone = mu.size, order, alone
        # with no sun the beam is empty, and where it would be is no matter
        sun = 1.0 if mu_air is None else mu_air
        light = None
        if surface is None:
            beam = np.array([into_water(sun, n_water)])
            entry = (1 - fresnel(sun, 1.0, n_water)) / beam / (2 * math.pi)
        else:
            light = surface.sun(sun)
            beam, entry = light.at, light.entry(order)
        count = beam.size
        self.side = self.n + count
        self.beams = slice(self.n, self.side)
        self.nadir = self.side + self.n
        self.mu = np.r_[mu, beam, -mu, -np.ones(count)]
        self.weight = np.r_[wt, np.ones(count), wt, np.zeros(count)]
        down = self.mu > 0
        #: where the directions asked for are, and the others
        self.asked = np.r_[own:self.n, self.side + own:self.nadir]
        self.core = np.setdiff1d(np.arange(self.mu.size), self.asked)
        #: the rows that the beams' first scattering enters by the function
        #: itself and not by its truncated series, with its angles and the
        #: share of each in each beam
        self.direct: list = [] if order or alone else [
            (self.nadir, math.pi - np.arccos(np.minimum(beam, 1.0)),
             np.eye(count))]
        for i, sides in enumerate(direct):
            self.direct += [(row, *some) for row, some in zip(
                (own + i, self.side + own + i), sides) if some is not None]
        self.lmax = 2 * directions - 1
        self.p = legendre(self.lmax, self.mu, order)
        self.norm = (2 * np.arange(self.lmax + 1) + 1) / 2
        self.sunlight = np.zeros(2 * self.side)
        self.sunlight[self.beams] = entry
        self.back = np.zeros((self.side, self.side))
        first = asked[:asked.size - own] if mirrors else asked
        if straight is not None:
            self.sunlight[own:self.n] = straight
        if surface is None:
            self.back[np.arange(self.n), np.arange(self.n)] = fresnel(
                mu, n_water, 1.0)
        elif not alone:
            self.sunlight[:own] = light.again(order)
        if surface is not None and not alone and order < SMOOTH:
            here = slice(own, own + first.size)
            self.back[:own, :own] = surface.reflected(order)
            if first.size:
                mine = slice(self.n - own, self.n) if mirrors else slice(own)
                self.back[here, mine] = surface.asked(first, order)[0]
        self.first = first
        flux = 2 * math.pi * self.weight * (order == 0)
        self.rows = {"ed": flux * self.mu * down,
                     "eu": -flux * self.mu * ~down, "e0": flux,
                     "lu": np.eye(self.mu.size)[self.nadir]}
        for i in range(first.size):
            self.rows["down", i] = np.eye(self.mu.size)[own + i]
            self.rows["up", i] = np.eye(self.mu.size)[self.side + own + i]

    def skylight(self, n_water, surface):
        """What a uniform sky brings, which has no azimuth."""
        out = np.zeros(2 * self.side)
        if self.order or self.alone:
            return out
        if surface is None:
            mu = self.mu[:self.n]
            out[:self.n] = np.where(
                n_water ** 2 * (1 - mu ** 2) < 1,
                n_water ** 2 * (1 - fresnel(mu, n_water, 1.0)), 0.0) / math.pi
        else:
            own = surface.down.size
            out[:own] = surface.sky
            if self.first.size:
                out[own:own + self.first.size] = surface.sky_towards(
                    self.first, surface.asked(self.first, 0)[1])
        return out


# -- one layer ---------------------------------------------------------------

class _Layer:
    """dI/dz = M I over a thickness, by M's eigenvectors. ``gamma`` holds the
    rates of the modes that fall downwards (the first half) and of those that
    fall upwards, both positive."""

    def __init__(self, grid, a, scattering, thickness, like=None):
        self.grid, self.h = grid, thickness
        if like is None:
            self._modes(a, scattering)
        else:
            self.gamma, self.v, self.inv = like.gamma, like.v, like.inv
        self.half = half = grid.side
        self.e = np.exp(-self.gamma * thickness)
        # the modes' values: falling ones are 1 at the top, rising at the foot
        self.top = self.v * np.r_[np.ones(half), self.e[half:]]
        self.foot = self.v * np.r_[self.e[:half], np.ones(half)]

    def _modes(self, a, scattering):
        grid = self.grid
        half = grid.side
        b_l = scattering.moments(grid.lmax + 2)
        cut = b_l - b_l[-1]                         # the peak goes straight on
        c = a + cut[0]
        kernel = np.einsum("l,li,lj->ij", grid.norm * cut[:-1], grid.p,
                           grid.p) * grid.weight
        kernel[grid.beams] = 0.0
        kernel[grid.asked, grid.beams] = 0.0
        for row, angle, share in grid.direct:
            kernel[row, grid.beams] = 2 * math.pi * (
                scattering.at(angle) @ share)
        m = (kernel - c * np.eye(2 * half)) / grid.mu[:, None]
        core, asked = grid.core, grid.asked
        val, vec = np.linalg.eig(m[np.ix_(core, core)])
        if np.max(np.abs(np.imag(val))) > 1e-9 * np.max(np.abs(val)):
            raise RuntimeError("complex rates")
        val, vec = np.real(val), np.real(vec)
        inv = np.linalg.inv(vec)
        if asked.size:
            # they feed no other: each has a mode of its own, and its part in
            # the others' follows from their rates
            own = np.diag(m)[asked]
            apart = val - own[:, None]
            least = 1e-9 * np.abs(own)[:, None]
            reach = m[np.ix_(asked, core)] @ vec / np.where(
                np.abs(apart) < least, least, apart)
            whole, back = np.zeros_like(m), np.zeros_like(m)
            columns = np.arange(core.size)
            rest = np.arange(core.size, m.shape[0])
            whole[np.ix_(core, columns)] = vec
            whole[np.ix_(asked, columns)] = reach
            whole[asked, rest] = 1.0
            back[np.ix_(columns, core)] = inv
            back[np.ix_(rest, core)] = -reach @ inv
            back[rest, asked] = 1.0
            val, vec, inv = np.r_[val, own], whole, back
        order = np.argsort(val)
        val = val[order]
        if not val[half - 1] < 0 < val[half]:
            raise RuntimeError("the rates do not split")
        self.gamma, self.v, self.inv = np.abs(val), vec[:, order], inv[order]

    def sensitivity(self, w, eta):
        """The integral over the layer of adjoint times light, (i, j) for the
        change of M's element (i, j)."""
        g, n, h = self.gamma, self.half, self.h
        gi, gj = g[:, None], g[None, :]
        ei, ej = self.e[:, None], self.e[None, :]
        same = (1 - ei * ej) / (gi + gj)
        if math.isinf(h):
            cross = np.zeros_like(same)
        else:
            d = gi - gj
            near = np.abs(d) * h < 1e-6
            mean = np.exp(-(gi + gj) / 2 * h)
            cross = np.where(near, h * mean * (1 + (d * h) ** 2 / 24),
                             (ej - ei) / np.where(near, 1.0, d))
        falls = np.arange(g.size) < n
        # a falling mode i is fed towards the foot, exp(-g_i (h - s)); a
        # rising one towards the top, exp(-g_i s)
        q = np.where(falls[:, None] == falls[None, :], cross, same)
        q = q * eta[:, None] * w[None, :]
        return self.inv.T @ q @ self.v.T


def _block_solve(diag, below, above, rhs):
    """Block tridiagonal elimination."""
    d, r = [diag[0]], [rhs[0]]
    for k in range(1, len(diag)):
        f = np.linalg.solve(d[-1].T, below[k - 1].T).T
        d.append(diag[k] - f @ above[k - 1])
        r.append(rhs[k] - f @ r[-1])
    x = [np.linalg.solve(d[-1], r[-1])]
    for k in range(len(diag) - 2, -1, -1):
        x.append(np.linalg.solve(d[k], r[k] - above[k] @ x[-1]))
    return x[::-1]


# -- the layers together -----------------------------------------------------

class Solution:
    """The light in the layers. ``layers`` are (thickness, a,
    :class:`Scattering`) from the top down, the last one's thickness infinite
    where there is no bottom (``albedo`` None). ``depths`` are where the
    results are wanted, increasing. ``sky_share`` of the irradiance just above
    the surface comes from a uniform sky, the rest from the sun, of cosine
    ``mu_air`` in the air. ``surface`` is a :class:`Waves` or None. ``more``
    goes to :class:`_Grid`."""

    def __init__(self, layers, mu_air, sky_share, n_water, depths, albedo,
                 directions, surface=None, **more):
        self.n_water, self.surface = n_water, surface
        self.sky_share, self.albedo = sky_share, albedo
        self.grid = grid = _Grid(directions, n_water, mu_air, surface, **more)
        self.depths = np.asarray(depths, dtype=float)
        tops = np.r_[0.0, np.cumsum([h for h, _, _ in layers])]
        inner = [z for z in self.depths if 0 < z < tops[-1]]
        cuts = np.unique(np.r_[tops, inner])
        self.owner = np.searchsorted(tops, cuts[:-1], side="right") - 1
        self.cuts, self.count = cuts, len(layers)
        made, waters = {}, {}
        self.parts = []
        for k, own in enumerate(self.owner):
            key = (own, cuts[k + 1] - cuts[k])
            if key not in made:
                _, a, scattering = layers[own]
                made[key] = _Layer(grid, a, scattering, key[1],
                                   waters.get(own))
                waters[own] = made[key]
            self.parts.append(made[key])
        self._system()
        self.x = _block_solve(self.diag, self.below, self.above, self.rhs)

    @functools.cached_property
    def skylight(self):
        return self.grid.skylight(self.n_water, self.surface)

    def _system(self):
        """The unknowns are each part's modes; row block k holds what enters
        the part from above (downward directions at its top) and from below
        (upward directions at its foot)."""
        grid, parts, n = self.grid, self.parts, self.grid.side
        surface = np.hstack([np.eye(n), -grid.back])
        self.diag, self.below, self.above, self.rhs = [], [], [], []
        for k, part in enumerate(parts):
            d = np.empty((2 * n, 2 * n))
            d[:n] = surface @ part.top if k == 0 else part.top[:n]
            if k + 1 < len(parts):
                d[n:] = part.foot[n:]
            elif self.albedo is None:
                d[n:] = np.eye(2 * n)[n:]           # nothing rises from below
            else:
                d[n:] = (part.foot[n:] - self.albedo / math.pi * np.outer(
                    np.ones(n), grid.rows["ed"] @ part.foot))
            self.diag.append(d)
            self.rhs.append(np.zeros(2 * n))
            if k:
                b = np.zeros((2 * n, 2 * n))
                b[:n] = -parts[k - 1].foot[:n]
                self.below.append(b)
                u = np.zeros((2 * n, 2 * n))
                u[n:] = -part.top[n:]
                self.above.append(u)
        light = (1 - self.sky_share) * grid.sunlight
        if self.sky_share:
            light = light + self.sky_share * self.skylight
        self.rhs[0] = light

    def results(self):
        """Ed, Eu, E0 and Lu at the depths, and the light in the directions
        asked for."""
        out = {q: np.empty(self.depths.size) for q in self.grid.rows}
        for i, z in enumerate(self.depths):
            k = int(np.argmin(np.abs(self.cuts - z)))
            light = (self.parts[k].top @ self.x[k] if k < len(self.parts)
                     else self.parts[-1].foot @ self.x[-1])
            for q, row in self.grid.rows.items():
                out[q][i] = row @ light
        return out

    def gradient(self, slopes):
        """The derivatives of a result J, given ``slopes`` = {quantity: dJ by
        that quantity at each depth}: ``a`` and ``moments`` by layer, ``at``
        a list of angles and, by layer, the derivatives by the scattering at
        each, ``albedo`` and ``sky_share``."""
        grid, parts = self.grid, self.parts
        size = grid.mu.size
        g = [np.zeros(size) for _ in parts]
        direct = [np.zeros(size) for _ in range(len(parts) + 1)]
        for q, slope in slopes.items():
            for i, z in enumerate(self.depths):
                cut = int(np.argmin(np.abs(self.cuts - z)))
                direct[cut] += slope[i] * grid.rows[q]
        for cut, row in enumerate(direct):
            if cut < len(parts):
                g[cut] += parts[cut].top.T @ row
            else:
                g[-1] += parts[-1].foot.T @ row
        adj = _block_solve([d.T for d in self.diag],
                           [u.T for u in self.above],
                           [b.T for b in self.below], g)
        return self._contract(adj, direct)

    def _contract(self, adj, direct):
        """The adjoint light at each cut from the multipliers, then the
        integrals over the parts."""
        grid, n, m = self.grid, self.grid.side, self.count
        da, db = np.zeros(m), np.zeros((m, grid.lmax + 2))
        at = [np.zeros((m, angle.size)) for _, angle, _ in grid.direct]
        for k, (own, part) in enumerate(zip(self.owner, self.parts)):
            # M changed in this part alone, what enters it held: its falling
            # modes change at the foot, its rising ones at the top; eta is
            # what J makes of that
            foot, top = np.zeros(2 * n), np.zeros(2 * n)
            if k + 1 < len(self.parts):
                foot[n:] += adj[k][n:]
                foot[:n] -= adj[k + 1][:n]
            elif self.albedo is not None:
                foot[n:] += adj[k][n:]
                foot -= (self.albedo / math.pi * adj[k][n:].sum()
                         * grid.rows["ed"])
                foot -= direct[-1]
            top[:n] += adj[k][:n]
            top[n:] -= (adj[k - 1][n:] if k else grid.back.T @ adj[0][:n])
            top -= direct[k]
            eta = np.r_[-(foot @ part.v[:, :n]), top @ part.v[:, n:]]
            t = part.sensitivity(self.x[k], eta) / grid.mu[:, None]
            dc = -float(np.trace(t))
            t[grid.beams] = 0.0
            for by, (row, _, share) in zip(at, grid.direct):
                by[own] += 2 * math.pi * (share @ t[row, grid.beams])
                t[row, grid.beams] = 0.0
            t[grid.asked, grid.beams] = 0.0
            cut = np.einsum("li,ij,lj->l", grid.p, t * grid.weight, grid.p) \
                * grid.norm
            da[own] += dc
            db[own, 0] += dc
            db[own, :-1] += cut
            db[own, -1] -= dc + cut.sum()
        out = {"a": da, "moments": db, "at": [
            (angle, by) for (_, angle, _), by in zip(grid.direct, at)],
            "sky_share": float(
            adj[0] @ (self.skylight - grid.sunlight))}
        if self.albedo is not None:
            ed = grid.rows["ed"] @ self.parts[-1].foot @ self.x[-1]
            out["albedo"] = float(adj[-1][n:].sum() * ed / math.pi)
        return out


def by_shape(gradient, layer, shape):
    """dJ by the scattering coefficient of ``shape`` in a layer."""
    m = gradient["moments"][layer]
    return float(m @ shape.moments[:m.size] + sum(
        by[layer] @ shape.at(angle) for angle, by in gradient["at"]))


# -- the radiance by direction -----------------------------------------------

class Radiance:
    """The radiance at the depths in the directions of cosine ``cosine``,
    positive down, and azimuth ``azimuth`` (radians, 0 away from the sun):
    ``value``, (depths, directions). The arguments before them are
    :class:`Solution`'s. The sun's light that has met nothing since the surface
    let it in is left out, with waves too, as in the Monte Carlo.

    It is a sum over m of cos(m phi) parts, each a :class:`Solution`, and of
    the beams scattered once, by the function itself at the angle between the
    two. The sum ends when two parts in turn change no value by more than
    ``ENOUGH`` of itself, with waves ``ENOUGH_WAVES``. The parts are kept for
    :meth:`gradient` with ``keep``."""

    def __init__(self, layers, mu_air, sky_share, n_water, depths, albedo,
                 directions, surface, cosine, azimuth, keep=False):
        cosine, azimuth = np.asarray(cosine), np.asarray(azimuth)
        self.phi, self.depths = azimuth, np.asarray(depths, dtype=float)
        plain = np.concatenate([x[0] for x in _nodes(directions, n_water)])
        taken = plain
        self.light = 1 - sky_share if mu_air is not None else 0.0
        if self.light:
            flat = into_water(mu_air, n_water)
            taken = np.r_[taken, flat if surface is None
                          else surface.sun(mu_air).at]
        # each cosine once; and none of the solver's own, where two rates of a
        # layer could be equal and its modes not independent
        size, which = np.unique(np.round(np.abs(cosine), 13),
                                return_inverse=True)
        for i, mu in enumerate(size):
            while np.min(np.abs(taken - size[i])) < 1e-6:
                size[i] += -2e-6 if mu > 0.5 else 2e-6
        self.keys = [("down" if c > 0 else "up", int(j))
                     for c, j in zip(cosine, which)]
        self.value = np.zeros((self.depths.size, cosine.size))
        self.parts, self.once = [], []
        dark = None if albedo is None else 0.0
        given = (layers, mu_air)
        # what waves turn down has been scattered once by the function itself
        mirrors = (surface is not None and self.light > 0
                   and bool(np.any(cosine > 0)))
        asked = size
        if mirrors:
            asked = np.r_[size, plain * (1 - 3e-6)]
            around = (np.arange(4 * directions) + 0.5) * math.pi \
                / (4 * directions)
            beam = surface.sun(mu_air).at
            angles = [_angle(np.outer(
                np.cos(around), math.sqrt(1 - mu ** 2)
                * np.sqrt(1 - beam ** 2)) - mu * beam).ravel()
                for mu in plain]
        still, enough = 0, ENOUGH if surface is None else ENOUGH_WAVES
        for m in range(2 * directions if self.light else 1):
            more = {}
            if mirrors:
                share = np.kron(np.cos(m * around)[:, None] / around.size,
                                np.eye(beam.size))
                more = dict(mirrors=True, direct=[(None, None)] * size.size
                            + [(None, (angle, share)) for angle in angles])
            part = Solution(*given, sky_share, n_water, depths,
                            dark if m else albedo, directions, surface,
                            order=m, asked=asked, **more)
            if keep:
                self.parts.append(part)
            made = part.results()
            step = (2 if m else 1) * np.array([made[k] for k in self.keys]).T
            self.value += step * np.cos(m * azimuth)
            still = still + 1 if np.all(
                np.abs(step) <= enough * np.abs(self.value)) else 0
            if still == 2:
                break
        if not self.light:
            return
        straight = None
        if mirrors:
            straight, down = np.zeros(cosine.size), cosine > 0
            straight[down] = surface.sun(mu_air).straight(
                cosine[down], azimuth[down])
        for i in range(0, cosine.size, TOGETHER):
            some = slice(i, i + TOGETHER)
            direct = [self._angles(c, phi, flat, n_water, surface, mu_air)
                      for c, phi in zip(cosine[some], azimuth[some])]
            part = Solution(*given, 0.0, n_water, depths, dark, directions,
                            surface, asked=size[which[some]], direct=direct,
                            alone=True, straight=None if straight is None
                            else straight[some])
            made = part.results()
            if keep:
                self.once.append(part)
            for j, (side, _) in enumerate(self.keys[some]):
                self.value[:, i + j] += self.light * made[side, j]

    @staticmethod
    def _angles(cosine, azimuth, flat, n_water, surface, mu_air):
        """For :class:`_Grid`'s ``direct``: from the beams to a direction,
        and with a flat surface to its mirror image."""
        if surface is not None:
            turns = surface.sun(mu_air).turns(cosine, azimuth)
            return (turns, None) if cosine > 0 else (None, turns)
        side = math.sqrt((1 - cosine ** 2) * (1 - flat ** 2)) \
            * math.cos(azimuth)
        one = np.ones((1, 1))
        return tuple((_angle(np.array([sign * abs(cosine) * flat + side])),
                      one) for sign in (1, -1))

    def gradient(self, slopes, radiance):
        """:meth:`Solution.gradient` for a result J with ``radiance`` the
        slopes by ``value`` and ``slopes`` those by Ed, Eu, E0 and Lu."""
        out: dict = {}

        def add(g, albedo):
            for q, v in g.items():
                if q == "albedo" and not albedo:
                    continue
                out[q] = out[q] + v if q in out else v
        for m, part in enumerate(self.parts):
            mine = {} if m else dict(slopes)
            for i, (phi, key) in enumerate(zip(self.phi, self.keys)):
                mine[key] = (mine.get(key, 0.0) + (2 if m else 1)
                             * math.cos(m * phi) * radiance[:, i])
            add(part.gradient(mine), not m)
        for k, part in enumerate(self.once):
            made = part.results()
            mine = {(side, j): self.light * radiance[:, k * TOGETHER + j]
                    for j, (side, _) in enumerate(
                        self.keys[k * TOGETHER:(k + 1) * TOGETHER])}
            g = part.gradient(mine)
            # its share of the light is outside it
            g["sky_share"] = -sum(float(v @ made[key])
                                  for key, v in mine.items()) / self.light
            add(g, False)
        return out
