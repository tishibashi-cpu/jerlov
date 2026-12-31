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
#: Cells of the cosine that light from the facets is sorted into.
CELLS = 8000


# -- the scattering ----------------------------------------------------------

def legendre(lmax, x):
    """P_0 to P_lmax at x: an array of lmax + 1 rows."""
    x = np.asarray(x, dtype=float)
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

    def row(self, way, weight, steep):
        """The weight of each node, for light of ``weight`` taken from the
        cosines ``way``. A ``steep`` field goes as 1 over the cosine near the
        horizon: its product with the cosine is what is interpolated."""
        out = []
        for (x, _, lo, hi), basis in zip(self.ranges, self.basis):
            here = (way > lo) & (way <= hi)
            y = way[here]
            v = weight[here] / y if steep else weight[here]
            place = np.arccos(np.clip(
                ((hi + lo) / 2 - y) / ((hi - lo) / 2), -1, 1)) \
                * (CELLS / math.pi)
            cell = np.minimum(place.astype(int), CELLS - 1)
            part = place - cell
            held = (np.bincount(cell, v * (1 - part), CELLS + 1)
                    + np.bincount(cell + 1, v * part, CELLS + 1))
            got = held @ basis
            out.append(got * x if steep else got)
        return np.concatenate(out)


class Waves:
    """The surface for one mean square slope, water and set of directions:
    ``back``, from the upward directions to the downward, and what the sun
    and a uniform sky bring. ``facets`` "one": light that a facet sends to
    the surface again is gone; "all": it meets another."""

    def __init__(self, variance, facets, n_water, directions, slopes):
        self.variance, self.n = variance, n_water
        self.every, self.slopes = facets == "all", slopes
        self.suns: dict = {}
        ranges = _nodes(directions, n_water)
        self.down = np.concatenate([x[0] for x in ranges])
        water = _Sorter(ranges)
        t, g = np.polynomial.legendre.leggauss(AIR)
        self.over = (t + 1) / 2
        air = _Sorter([(self.over, g / 2, 0.0, 1.0)])
        self.back = self._matrix(self.down, "ww", water, False)
        if self.every:
            own = self._matrix(-self.down, "ww", water, True)
            again = np.linalg.solve(
                np.eye(own.shape[0]) - own,
                self._matrix(-self.down, "ww", water, False))
            held = np.eye(AIR) - self._matrix(self.over, "aa", air, True)
            #: into the water from what reaches the surface from the air
            self.enter = np.linalg.solve(
                held.T, self._matrix(self.down, "aw", air, True).T).T
            aloft = (self._matrix(self.over, "wa", water, False)
                     + self._matrix(self.over, "wa", water, True) @ again)
            self.back = (self.back + self._matrix(
                self.down, "ww", water, True) @ again + self.enter @ aloft)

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

    def _facing(self, mu, kind):
        """For light leaving at a cosine ``mu``, positive down: the cosine
        (without sign) it comes from by each facet and the facet's weight.
        ``kind`` is the medium it comes from and the one it goes to."""
        normal, p = self._saved_grid
        d = np.array([math.sqrt(max(1 - mu * mu, 0.0)), 0.0, mu])
        into = kind[1] == "w"
        sign = 1.0 if into else -1.0
        ahead = sign * (d @ normal)
        ok = ahead > 0
        nz, p, out = normal[2, ok], p[ok], ahead[ok]
        n_in = self.n if kind[0] == "w" else 1.0
        n_out = self.n if into else 1.0
        if kind[0] == kind[1]:
            back = mu - 2 * sign * out * nz
            other = 1.0 if kind[0] == "w" else self.n
            factor = fresnel(out, n_in, other)
        else:
            ratio = n_out / n_in
            inside = 1 - ratio ** 2 * (1 - out ** 2)
            cos_i = np.sqrt(np.clip(inside, 0, None))
            back = ratio * mu + sign * (cos_i - ratio * out) * nz
            factor = np.where(inside > 0, ratio ** 2 * (1 - fresnel(
                np.maximum(cos_i, 1e-12), n_in, n_out)), 0.0)
        # from the water it was on its way up, from the air down
        way = -back if kind[0] == "w" else back
        ok = way > 1e-9
        way = np.minimum(way[ok], 1.0)
        return way, (p * out / nz * factor)[ok] / abs(mu) / self._met(way)

    @functools.cached_property
    def _saved_grid(self):
        return self._grid(self.slopes)

    def _matrix(self, outs, kind, sorter, steep):
        return np.array([sorter.row(*self._facing(mu, kind), steep)
                         for mu in outs])

    def _taken(self, outs, kind, radiance):
        out = np.empty(len(outs))
        for i, mu in enumerate(outs):
            way, weight = self._facing(mu, kind)
            out[i] = weight @ radiance(way)
        return out

    @functools.cached_property
    def sky(self):
        """What a sky of uniform radiance brings to the downward
        directions."""
        def radiance(mu):
            return np.full(mu.size, 1 / math.pi)
        got = self._taken(self.down, "aw", radiance)
        if self.every:
            got = got + self.enter @ self._taken(self.over, "aa", radiance)
        return got

    def sun(self, mu_air):
        """The beams' cosines and entries, and what the sun's light that
        facets send down in the air brings to the downward directions."""
        if mu_air not in self.suns:
            if len(self.suns) >= 32:
                self.suns.clear()
            self.suns[mu_air] = self._sun(mu_air)
        return self.suns[mu_air]

    def _sun(self, mu_air):
        normal, p = self._grid(max(self.slopes * 3 // 10, 32))
        d = np.array([math.sqrt(1 - mu_air ** 2), 0.0, mu_air])
        cos_i = d @ normal
        normal, p, cos_i = (v[..., cos_i > 0] for v in (normal, p, cos_i))
        cos_t = np.sqrt(1 - (1 - cos_i ** 2) / self.n ** 2)
        mu = mu_air / self.n + (cos_t - cos_i / self.n) * normal[2]
        light = (p * cos_i / (normal[2] * mu_air) / float(self._met(mu_air))
                 * (1 - fresnel(cos_i, 1.0, self.n)))
        ok = mu > 1e-6
        mu, light = mu[ok], light[ok] / mu[ok]
        at, each = _gauss(mu, light, BEAMS)
        extra = np.zeros(self.down.size)
        if self.every:
            table, field = self._sun_aloft(mu_air)

            def radiance(way):
                return np.interp(way, table, field, right=0.0) / way
            extra = (self._entering(mu_air)
                     + self.enter @ self._taken(self.over, "aa", radiance))
        return at, each / (2 * math.pi), extra

    def _entering(self, mu_air):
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
        _, field = self._sun_aloft(mu_air, at=mu)
        light = (w * field / (mu * self._met(mu)))[:, None]
        sine = np.sqrt(1 - mu ** 2)[:, None]
        x, y = sine * np.cos(phi), sine * np.sin(phi)
        out = np.empty(self.down.size)
        for i, m in enumerate(self.down):
            nx = self.n * math.sqrt(1 - m * m) - x
            nz = self.n * m - mu[:, None]
            steep = (nx ** 2 + y ** 2) / np.maximum(nz, 1e-9) ** 2
            near = np.nonzero((nz > 0) & (steep < 30 * self.variance))
            nx, ny, z = nx[near], -y[near], nz[near[0], 0]
            size = np.sqrt(nx ** 2 + ny ** 2 + z ** 2)
            cos_i = (nx * x[near] - ny * ny + z * mu[near[0]]) / size
            cos_t = (size + cos_i) / self.n
            ok = cos_i > 0
            got = (np.exp(-steep[near] / self.variance) * cos_i * cos_t
                   / size ** 2 / (z / size) ** 4
                   * (1 - fresnel(np.maximum(cos_i, 1e-12), 1.0, self.n)))
            out[i] = np.sum((light[near[0], 0] * got)[ok]) / m
        return out * 2 * self.n ** 2 / self.variance / points

    def _sun_aloft(self, mu_air, at=None, cosines=600, points=720):
        """The radiance, times the cosine, of the beam's light that one facet
        sends on downwards in the air, the mean over azimuth: (cosines,
        values)."""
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
        return mu, light.mean(axis=1)


@functools.lru_cache(maxsize=1)
def _chance():
    """The chance that a facet's slope is below x sqrt(2) standard
    deviations."""
    x = np.linspace(0.0, 6.0, 6001)
    return x, np.array([1 - math.erfc(v) / 2 for v in x])


def _gauss(mu, light, count):
    """Gauss's quadrature for a distribution of light over the cosine, by its
    orthogonal polynomials."""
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
    return mid + wide * at, total * vec[0] ** 2


@functools.lru_cache(maxsize=8)
def waves(variance, facets, n_water, directions, slopes):
    """:class:`Waves`, kept, since making one takes about a second."""
    return Waves(variance, facets, n_water, directions, slopes)


# -- the directions ----------------------------------------------------------

class _Grid:
    """The directions: downward, the beams last; upward, straight up after
    the others and then as many idle ones as there are beams but one."""

    def __init__(self, directions, n_water, mu_air, surface):
        ranges = _nodes(directions, n_water)
        mu = np.concatenate([x[0] for x in ranges])
        wt = np.concatenate([x[1] for x in ranges])
        self.n = mu.size
        # with no sun the beam is empty, and where it would be is no matter
        sun = 1.0 if mu_air is None else mu_air
        if surface is None:
            flat = math.sqrt(1 - (1 - sun ** 2) / n_water ** 2)
            beam = np.array([flat])
            entry = (1 - fresnel(sun, 1.0, n_water)) / beam / (2 * math.pi)
            extra = np.zeros(self.n)
        else:
            beam, entry, extra = surface.sun(sun)
        count = beam.size
        self.side = self.n + count
        self.beams = slice(self.n, self.side)
        self.nadir = self.side + self.n
        self.mu = np.r_[mu, beam, -mu, -np.ones(count)]
        self.weight = np.r_[wt, np.ones(count), wt, np.zeros(count)]
        #: the angle from each beam to straight up
        self.single = math.pi - np.arccos(np.minimum(beam, 1.0))
        self.lmax = 2 * directions - 1
        self.p = legendre(self.lmax, self.mu)
        self.norm = (2 * np.arange(self.lmax + 1) + 1) / 2
        self.sunlight = np.zeros(2 * self.side)
        self.sunlight[self.beams] = entry
        self.sunlight[:self.n] = extra
        self.back = np.zeros((self.side, self.side))
        if surface is None:
            self.back[np.arange(self.n), np.arange(self.n)] = fresnel(
                mu, n_water, 1.0)
        else:
            self.back[:self.n, :self.n] = surface.back
        down = self.mu > 0
        flux = 2 * math.pi * self.weight
        self.rows = {"ed": flux * self.mu * down,
                     "eu": -flux * self.mu * ~down, "e0": flux,
                     "lu": np.eye(self.mu.size)[self.nadir]}

    def skylight(self, n_water, surface):
        out = np.zeros(2 * self.side)
        if surface is None:
            mu = self.mu[:self.n]
            out[:self.n] = np.where(
                n_water ** 2 * (1 - mu ** 2) < 1,
                n_water ** 2 * (1 - fresnel(mu, n_water, 1.0)), 0.0) / math.pi
        else:
            out[:self.n] = surface.sky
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
        # a beam scattered once straight up, by the function itself and not
        # by its truncated series
        kernel[grid.nadir, grid.beams] = 2 * math.pi * scattering.at(
            grid.single)
        m = (kernel - c * np.eye(2 * half)) / grid.mu[:, None]
        val, vec = np.linalg.eig(m)
        if np.max(np.abs(np.imag(val))) > 1e-9 * np.max(np.abs(val)):
            raise RuntimeError("complex rates")
        val, vec = np.real(val), np.real(vec)
        order = np.argsort(val)
        val, vec = val[order], vec[:, order]
        if not val[half - 1] < 0 < val[half]:
            raise RuntimeError("the rates do not split")
        self.gamma, self.v = np.abs(val), vec
        self.inv = np.linalg.inv(vec)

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
    ``mu_air`` in the air. ``surface`` is a :class:`Waves` or None."""

    def __init__(self, layers, mu_air, sky_share, n_water, depths, albedo,
                 directions, surface=None):
        self.n_water, self.surface = n_water, surface
        self.sky_share, self.albedo = sky_share, albedo
        self.grid = grid = _Grid(directions, n_water, mu_air, surface)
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
        """Ed, Eu, E0 and Lu at the depths."""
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
        by the scattering at the angles ``grid.single``, by layer, ``albedo``
        and ``sky_share``."""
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
        at = np.zeros((m, grid.single.size))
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
            at[own] += 2 * math.pi * t[grid.nadir, grid.beams]
            t[grid.nadir, grid.beams] = 0.0
            cut = np.einsum("li,ij,lj->l", grid.p, t * grid.weight, grid.p) \
                * grid.norm
            da[own] += dc
            db[own, 0] += dc
            db[own, :-1] += cut
            db[own, -1] -= dc + cut.sum()
        out = {"a": da, "moments": db, "at": at, "sky_share": float(
            adj[0] @ (self.skylight - grid.sunlight))}
        if self.albedo is not None:
            ed = grid.rows["ed"] @ self.parts[-1].foot @ self.x[-1]
            out["albedo"] = float(adj[-1][n:].sum() * ed / math.pi)
        return out

    def by_shape(self, gradient, layer, shape):
        """dJ by the scattering coefficient of ``shape`` in a layer."""
        m = gradient["moments"][layer]
        return float(m @ shape.moments[:m.size]
                     + gradient["at"][layer] @ shape.at(self.grid.single))
