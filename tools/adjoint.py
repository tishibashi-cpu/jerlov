"""The light field under water without noise, and what it answers to:
discrete ordinates with an adjoint. DECISIONS.md sections 222, 223 and 226
to 231.

The scalar equation of radiative transfer in plane homogeneous layers under a
flat surface, over a Lambertian bottom or without one, lit by the sun, by a sky
whose radiance depends on the zenith angle, or by both, for what needs only the mean over azimuth: Ed, Eu, Eo, Eou and the radiance
looking straight down, Lu.

A solution gives those at the depths asked for. ``Solution.gradient`` gives
the derivative of any differentiable result of them by a, by the bottom's
albedo and by the volume scattering function at every angle, in every layer,
for one more (transposed) solution.

The directions are Gauss-Legendre in each of the two ranges of the cosine that
total reflection separates. Two more are not part of the quadrature: the sun's
beam, which feeds the others, and straight up, which only receives. With them
a layer obeys dI/dz = M I with no source term, z downwards. The beam's entry is
its irradiance on a plane normal to it over 2 pi, so that it feeds the others as
a direction of weight 1.

The volume scattering function enters by its moments B_l = 2 pi integral of
beta(psi) P_l(cos psi) sin psi dpsi, so that B_0 = b. Of the L + 2 moments kept
the last is the share of the forward peak that the directions cannot carry,
taken as going straight on.

Everything is per unit planar irradiance just above the surface, as in
jerlov.monte_carlo_light_field.

    python tools/adjoint.py checks OUT_DIR
    python tools/adjoint_sky.py OUT_DIR          # sections 226 and 227
    python tools/adjoint_views.py OUT_DIR        # sections 228 and 229
    python tools/adjoint_waves.py OUT_DIR        # sections 230 and 231
    python tools/adjoint_error.py OUT_DIR        # sections 232 and 233

Radiance in other directions than straight up is in tools/adjoint_views.py,
and a surface with waves in tools/adjoint_waves.py.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import csv
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

STREAMS = 16            # directions in each range (section 223)
SKY_STREAMS = 32        # and with light from the sky (section 227)


# -- the scattering ------------------------------------------------------------

def legendre(lmax, x, order=0):
    """P_0 to P_lmax at x: an array of lmax + 1 rows. With an ``order`` m, the
    associated functions times sqrt((l - m)! / (l + m)!), those of l < m 0, so
    that P_l(cos of the angle between two directions) is the sum over m of
    their products times cos(m phi), counted twice for m > 0."""
    x = np.asarray(x, dtype=float)
    if order:
        p = np.zeros((lmax + 1,) + x.shape)
        if order > lmax:
            return p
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


def moments(angles_rad, per_sr, lmax, points=6):
    """The moments of a function of the angle given as a table, linear
    between its angles, by Gauss-Legendre within each interval; constant from
    0 to the first angle."""
    psi = np.asarray(angles_rad, dtype=float)
    val = np.asarray(per_sr, dtype=float)
    if psi[0] > 0:
        psi, val = np.r_[0.0, psi], np.r_[val[0], val]
    # an interval no wider than a fraction of P_lmax's oscillation
    most = 1.5 / max(lmax, 1)
    parts = np.maximum(np.ceil(np.diff(psi) / most).astype(int), 1)
    edges = np.concatenate([np.linspace(psi[i], psi[i + 1], n, endpoint=False)
                            for i, n in enumerate(parts)] + [psi[-1:]])
    t, w = np.polynomial.legendre.leggauss(points)
    half = np.diff(edges) / 2
    x = (edges[:-1] + half)[:, None] + half[:, None] * t
    f = np.interp(x, psi, val) * np.sin(x) * half[:, None] * w
    return 2 * math.pi * np.tensordot(legendre(lmax, np.cos(x)), f, axes=2)


class Vsf:
    """A volume scattering function, per metre and steradian, from a table of
    angles: its moments and its value at an angle. They add, and scale."""

    def __init__(self, angles_rad, per_m_sr, lmax=200, _parts=None):
        self.parts = _parts or [(1.0, np.asarray(angles_rad, dtype=float),
                                 np.asarray(per_m_sr, dtype=float),
                                 moments(angles_rad, per_m_sr, lmax))]
        size = min(p[3].size for p in self.parts)
        self.moments = sum(f * m[:size] for f, _, _, m in self.parts)

    def at(self, angle_rad):
        value = sum(f * np.interp(angle_rad, x, y) for f, x, y, _ in self.parts)
        return value if np.ndim(value) else float(value)

    def __mul__(self, factor):
        return Vsf(None, None, _parts=[(factor * f, x, y, m)
                                       for f, x, y, m in self.parts])

    __rmul__ = __mul__

    def __add__(self, other):
        return Vsf(None, None, _parts=self.parts + other.parts)


# -- the surface -----------------------------------------------------------------

def fresnel(cos_in, n_in, n_out):
    """The reflectance of a flat surface for unpolarised light."""
    ci = np.asarray(cos_in, dtype=float)
    s2 = (n_in / n_out) ** 2 * (1 - ci ** 2)
    ct = np.sqrt(np.clip(1 - s2, 0, None))
    rs = (n_in * ci - n_out * ct) / (n_in * ci + n_out * ct)
    rp = (n_out * ci - n_in * ct) / (n_out * ci + n_in * ct)
    return np.where(s2 >= 1, 1.0, (rs ** 2 + rp ** 2) / 2)


def uniform_sky(cosine):
    """The radiance of an overcast that is the same from everywhere."""
    return np.ones_like(np.asarray(cosine, dtype=float))


def sky_radiance(shape, cosine, points=400):
    """The radiance at a cosine in air of a sky of this shape that gives a
    planar irradiance of 1."""
    t, w = np.polynomial.legendre.leggauss(points)
    x = (t + 1) / 2
    return shape(np.asarray(cosine, dtype=float)) \
        / (math.pi * np.sum(w * x * shape(x)))


# -- one layer -------------------------------------------------------------------

class _Layer:
    """dI/dz = M I between two depths, by M's eigenvectors. ``gamma`` holds
    the rates of the modes that fall downwards (the first half) and of those
    that fall upwards, both positive."""

    def __init__(self, grid, a, vsf, thickness, like=None):
        """``like`` is a layer of the same water, whose modes are taken."""
        self.grid, self.h = grid, thickness
        if like is None:
            self._modes(a, vsf)
        else:
            self.m, self.gamma, self.v, self.inv = (like.m, like.gamma,
                                                    like.v, like.inv)
        self.half = half = grid.mu.size // 2
        self.e = np.exp(-self.gamma * thickness)
        # the modes' values: falling ones are 1 at the top, rising at the foot
        self.top = self.v * np.r_[np.ones(half), self.e[half:]]
        self.foot = self.v * np.r_[self.e[:half], np.ones(half)]

    def _modes(self, a, vsf):
        grid = self.grid
        size, half = grid.mu.size, grid.mu.size // 2
        if vsf.moments.size < grid.lmax + 2:
            raise ValueError(f"{grid.lmax + 2} moments are needed")
        b_l = vsf.moments[:grid.lmax + 2]
        cut = b_l - b_l[-1]                         # the peak goes straight on
        c = a + cut[0]
        kernel = np.einsum("l,li,lj->ij", grid.norm * cut[:-1], grid.p,
                           grid.p) * grid.weight
        kernel[grid.beams] = 0.0
        # the beam scattered once straight up, by the function itself and not
        # by its truncated series
        for row, angle, weight in grid.direct:
            if angle is None:
                kernel[row, grid.beams] = 0.0
            else:
                value = vsf.at(angle)
                kernel[row, grid.beams] = 2 * math.pi * (
                    value if weight is None else value @ weight)
        self.m = (kernel - c * np.eye(size)) / grid.mu[:, None]
        val, vec = np.linalg.eig(self.m)
        if np.max(np.abs(np.imag(val))) > 1e-9 * np.max(np.abs(val)):
            raise RuntimeError("complex rates: more directions are needed")
        val, vec = np.real(val), np.real(vec)
        order = np.argsort(val)
        val, vec = val[order], vec[:, order]
        if not (val[half - 1] < 0 < val[half]):
            raise RuntimeError("the rates do not split; is a zero?")
        self.gamma, self.v = np.abs(val), vec
        self.inv = np.linalg.inv(vec)

    def sensitivity(self, w, eta):
        """The integral over the layer of adjoint times light, (i, j) for
        the change of M's element (i, j)."""
        g, n, h = self.gamma, self.half, self.h
        with np.errstate(divide="ignore", invalid="ignore"):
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
        falls_i = np.arange(g.size)[:, None] < n
        falls_j = np.arange(g.size)[None, :] < n
        # a falling mode i is fed towards the foot, exp(-g_i (h - s)); a rising
        # one towards the top, exp(-g_i s)
        q = np.where(falls_i == falls_j, cross, same)
        q = q * eta[:, None] * w[None, :]
        return self.inv.T @ q @ self.v.T

    def scalar_integral(self, w):
        """The integral of the light in each direction over the layer."""
        return self.v @ (w * (1 - self.e) / self.gamma)


class _Grid:
    """The directions: downward, the sun last; upward, straight up last.

    ``order`` is the m of the cos(m phi) part, 0 the mean over azimuth.
    ``asked`` are cosines of directions of weight 0 beside the others, each
    downward and upward (section 228); ``angles`` the two angles from the beam
    to each, down and up, or None where the beam scattered once into it is left
    out. With ``alone`` there are no other directions.

    ``waves``, a ``adjoint_waves.Waves``, makes the sun's beam several, in the
    places of ``beams``, with as many idle directions after straight up; an
    entry of ``angles`` is then a list of (up, angles, weights), the last (of
    each angle, for each beam) a mean over where the beam's light goes.
    ``many`` says that other orders of the same will follow, ``stand_ins`` that
    the last of ``asked`` are ``Waves.stand_ins``."""

    def __init__(self, streams, n_water, sun_zenith_deg, order=0, asked=(),
                 angles=None, alone=False, waves=None, many=False,
                 stand_ins=False):
        t, w = np.polynomial.legendre.leggauss(streams)
        mu_c = math.sqrt(max(1 - 1 / n_water ** 2, 0.0))
        ranges = [(0.0, mu_c), (mu_c, 1.0)] if mu_c > 1e-9 else [(0.0, 1.0)]
        mu = np.concatenate([(hi - lo) / 2 * t + (hi + lo) / 2
                             for lo, hi in ranges])
        wt = np.concatenate([(hi - lo) / 2 * w for lo, hi in ranges])
        if alone:
            mu = wt = np.zeros(0)
        own = mu.size
        asked = np.asarray(asked, dtype=float)
        mu, wt = np.r_[mu, asked], np.r_[wt, np.zeros(asked.size)]
        self.n_water, self.order = n_water, order
        # with no sun the beam is empty, and where it would be is no matter
        mu_air = (1.0 if sun_zenith_deg is None
                  else math.cos(math.radians(sun_zenith_deg)))
        self.mu_air = mu_air
        mu_sun = math.sqrt(1 - (1 - mu_air ** 2) / n_water ** 2)
        self.n, self.own, self.asked = mu.size, own, asked
        self.waves, self.streams, self.many = waves, streams, many
        self.stand_ins = stand_ins
        if waves is None:
            beam, self.entry = mu_sun, (
                1 - float(fresnel(mu_air, 1.0, n_water))) \
                / mu_sun / (2 * math.pi)
            #: the angle from the beam to straight up
            self.single = math.pi - math.acos(mu_sun)
        else:
            beam, self.entry = waves.beams(mu_air, n_water, order)
            self.single = math.pi - np.arccos(beam)
        count = np.size(beam)
        #: the directions on each side
        self.side = self.n + count
        self.sun, self.nadir = self.n, self.side + self.n
        self.beams = slice(self.n, self.side)
        self.mu = np.r_[mu, beam, -mu, -np.ones(count)]
        self.weight = np.r_[wt, np.ones(count), wt, np.zeros(count)]
        self.lmax = 2 * streams - 1
        #: the directions the beam's single scattering enters by the function
        #: itself, and at what angle; None where it is left out
        each = None if waves is None else np.eye(count)
        self.direct = [(self.nadir, None if order or alone else self.single,
                        each)]
        for i in range(asked.size):
            rows = (own + i, self.side + own + i)
            if angles is None or angles[i] is None:
                self.direct += [(row, None, None) for row in rows]
            elif waves is None:
                self.direct += [(row, angle, None)
                                for row, angle in zip(rows, angles[i])]
            else:
                self.direct += [(row, *angles[i][1:])
                                if up == angles[i][0] else (row, None, None)
                                for up, row in enumerate(rows)]
        self.p = legendre(self.lmax, self.mu, order)
        self.norm = (2 * np.arange(self.lmax + 1) + 1) / 2
        self.back = np.r_[fresnel(mu, n_water, 1.0), np.zeros(count)]
        # the sky: a direction in the water gets sky_entry times the radiance
        # of the direction in air, of cosine sky_mu, it comes from
        s2 = n_water ** 2 * (1 - mu ** 2)
        self.sky_mu = np.sqrt(np.clip(1 - s2, 0, None))
        self.sky_entry = np.where(s2 < 1, n_water ** 2
                                  * (1 - fresnel(mu, n_water, 1.0)), 0.0)
        # the rows that give Ed, Eu, Eo, Eou and Lu from the directions
        down = self.mu > 0
        flux = 2 * math.pi * self.weight
        self.rows = {"ed": flux * self.mu * down, "eu": -flux * self.mu * ~down,
                     "eo": flux, "eou": flux * ~down,
                     "lu": np.eye(self.mu.size)[self.nadir]}
        for i in range(asked.size):
            self.rows["down", i] = np.eye(self.mu.size)[own + i]
            self.rows["up", i] = np.eye(self.mu.size)[self.side + own + i]


# -- the layers together ---------------------------------------------------------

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


class Solution:
    """The light in the layers. ``layers`` are (thickness in metres, a, a
    ``Vsf``), from the top down, the last one's thickness infinite where
    there is no bottom. ``depths`` are where the results are wanted.
    ``sky_share`` of the irradiance just above the surface comes from a sky of
    the shape ``sky``, a function of the cosine of the zenith angle, the rest
    from the sun; ``sun_zenith_deg`` None is an overcast, a share of 1.
    ``streams`` None takes STREAMS, or SKY_STREAMS with light from the sky.
    ``more`` goes to ``_Grid``; tools/adjoint_views.py uses it."""

    def __init__(self, layers, sun_zenith_deg, n_water, depths, albedo=None,
                 streams=None, sky_share=0.0, sky=uniform_sky, **more):
        if sun_zenith_deg is None:
            sky_share = 1.0
        if streams is None:
            streams = SKY_STREAMS if sky_share else STREAMS
        if not 0 <= sky_share <= 1:
            raise ValueError("sky_share lies from 0 to 1")
        self.sky_share, self.sky = sky_share, sky
        self.grid = grid = _Grid(streams, n_water, sun_zenith_deg, **more)
        self.sun_mu = (None if sun_zenith_deg is None
                       else math.cos(math.radians(sun_zenith_deg)))
        self.albedo = albedo
        self.depths = np.asarray(depths, dtype=float)
        tops = np.r_[0.0, np.cumsum([h for h, _, _ in layers])]
        if math.isinf(tops[-1]) != (albedo is None):
            raise ValueError("a bottom needs an albedo and a finite depth")
        inner = [z for z in self.depths if 0 < z < tops[-1]]
        cuts = np.unique(np.r_[tops, inner])
        self.owner = np.searchsorted(tops, cuts[:-1], side="right") - 1
        self.cuts = cuts
        self.layers = layers
        made, waters = {}, {}
        self.parts = []
        for k, own in enumerate(self.owner):
            key = (own, cuts[k + 1] - cuts[k])
            if key not in made:
                _, a, vsf = layers[own]
                made[key] = _Layer(grid, a, vsf, key[1], waters.get(own))
                waters[own] = made[key]
            self.parts.append(made[key])
        self._system()
        self.x = _block_solve(self.diag, self.below, self.above, self.rhs)

    def _system(self):
        """The unknowns are each part's modes; row block k holds what enters
        the part from above (downward directions at its top) and from below
        (upward directions at its foot)."""
        grid, parts = self.grid, self.parts
        n = grid.side
        # at the surface: down - back * up = the sun
        waves = None if grid.waves is None else grid.waves.at(
            grid, self.sun_mu, self.sky)
        self.back = np.diag(grid.back) if waves is None else waves[0]
        surface = np.hstack([np.eye(n), -self.back])
        self.diag, self.below, self.above, self.rhs = [], [], [], []
        for k, part in enumerate(parts):
            d = np.empty((2 * n, 2 * n))
            d[:n] = surface @ part.top if k == 0 else part.top[:n]
            if k + 1 < len(parts):
                d[n:] = part.foot[n:]
            elif self.albedo is None:
                d[n:] = np.eye(2 * n)[n:]           # nothing rises from the deep
            else:
                ed = grid.rows["ed"]
                d[n:] = (part.foot[n:] - self.albedo / math.pi
                         * np.outer(np.ones(n), ed @ part.foot))
            self.diag.append(d)
            self.rhs.append(np.zeros(2 * n))
            if k:
                b = np.zeros((2 * n, 2 * n))
                b[:n] = -parts[k - 1].foot[:n]
                self.below.append(b)
                u = np.zeros((2 * n, 2 * n))
                u[n:] = -part.top[n:]
                self.above.append(u)
        self.beam = np.zeros(2 * n)
        self.beam[grid.beams] = grid.entry
        self.diffuse = np.zeros(2 * n)
        if waves is not None:
            self.beam[:grid.n], self.diffuse[:grid.n] = waves[1:]
        elif not grid.order:                    # the sky has no azimuth
            self.diffuse[:grid.n] = grid.sky_entry * sky_radiance(
                self.sky, grid.sky_mu)
        self.rhs[0] = ((1 - self.sky_share) * self.beam
                       + self.sky_share * self.diffuse)

    def _at(self, depth):
        """The part and the matrix that give the light at a depth."""
        k = int(np.argmin(np.abs(self.cuts - depth)))
        if k < len(self.parts):
            return k, self.parts[k].top
        return k - 1, self.parts[-1].foot

    def results(self):
        """Ed, Eu, Eo, Eou and Lu at the depths."""
        out = {q: np.empty(self.depths.size) for q in self.grid.rows}
        for i, z in enumerate(self.depths):
            k, mat = self._at(z)
            light = mat @ self.x[k]
            for q, row in self.grid.rows.items():
                out[q][i] = row @ light
        return out

    def absorbed(self):
        """a times the integral of Eo over each part."""
        flux = self.grid.rows["eo"]
        return np.array([self.layers[own][1] * flux @ part.scalar_integral(x)
                         for own, part, x in zip(self.owner, self.parts,
                                                 self.x)])

    def gradient(self, slopes):
        """The derivatives of a result J, given ``slopes`` = {quantity: dJ by
        that quantity at each depth}. Returns ``a``: dJ/da in each layer;
        ``moments``: dJ/dB_l in each layer, whose sum with P_l(cos psi) is
        K(psi), dJ by the volume scattering function at psi per solid angle
        (``kernel``); ``single``: dJ by the function's value at the one angle
        from the beam to straight up, ``grid.single``, which K leaves out
        (``singles`` for each of ``grid.direct``, a row for each layer);
        ``albedo``; ``sky_share``; and ``sky``: dJ by the sky's radiance in the
        directions of ``grid.sky_mu``, each on its own (not with waves).
        ``at`` has for each of ``grid.direct`` its angles and dJ by the
        function's value at them, (layers, angles); ``by_vsf`` uses it."""
        size = self.grid.mu.size
        grid = self.grid
        g = [np.zeros(size) for _ in self.parts]
        # J is a sum over the light at the cuts
        direct = [np.zeros(size) for _ in range(len(self.parts) + 1)]
        for q, slope in slopes.items():
            for i, z in enumerate(self.depths):
                cut = int(np.argmin(np.abs(self.cuts - z)))
                direct[cut] += slope[i] * grid.rows[q]
        for cut, row in enumerate(direct):
            if cut < len(self.parts):
                g[cut] += self.parts[cut].top.T @ row
            else:
                g[-1] += self.parts[-1].foot.T @ row
        adj = _block_solve([d.T for d in self.diag],
                           [u.T for u in self.above],
                           [b.T for b in self.below], g)
        return self._contract(adj, direct)

    def _contract(self, adj, direct):
        """The adjoint light at each cut from the multipliers, then the
        integrals over the parts."""
        grid, n = self.grid, self.grid.side
        m = len(self.layers)
        da, db = np.zeros(m), np.zeros((m, grid.lmax + 2))
        at = [None if angle is None else np.zeros((m, np.size(angle)))
              for _, angle, _ in grid.direct]
        for k, (own, part) in enumerate(zip(self.owner, self.parts)):
            # M changed in this part alone, what enters it held: its falling
            # modes change at the foot, its rising ones at the top; eta is what
            # J makes of that
            eta = np.empty(2 * n)
            foot = np.zeros(2 * n)                 # weight on light at the foot
            if k + 1 < len(self.parts):
                foot[n:] += adj[k][n:]
                foot[:n] -= adj[k + 1][:n]
            elif self.albedo is not None:
                foot[n:] += adj[k][n:]
                foot -= (self.albedo / math.pi * adj[k][n:].sum()
                         * grid.rows["ed"])
                foot -= direct[-1]
            top = np.zeros(2 * n)                  # weight on light at the top
            if k:
                top[:n] += adj[k][:n]
                top[n:] -= adj[k - 1][n:]
            else:
                top[:n] += adj[0][:n]
                top[n:] -= (grid.back * adj[0][:n] if grid.waves is None
                            else self.back.T @ adj[0][:n])
            top -= direct[k]
            eta[:n] = -(foot @ part.v[:, :n])
            eta[n:] = (top @ part.v[:, n:])
            s = part.sensitivity(self.x[k], eta)
            t = s / grid.mu[:, None]
            dc = -float(np.trace(t))
            t[grid.beams] = 0.0
            for i, (row, angle, weight) in enumerate(grid.direct):
                if angle is not None:
                    by = t[row, grid.beams]
                    at[i][own] += 2 * math.pi * (by if weight is None
                                                 else weight @ by)
                t[row, grid.beams] = 0.0
            cut = np.einsum("li,ij,lj->l", grid.p, t * grid.weight, grid.p) \
                * grid.norm
            da[own] += dc
            db[own, 0] += dc
            db[own, :-1] += cut
            db[own, -1] -= dc + cut.sum()
        out = {"a": da, "moments": db,
               "sky_share": float(adj[0] @ (self.diffuse - self.beam)),
               "at": [(angle, by) for (_, angle, _), by
                      in zip(grid.direct, at) if angle is not None]}
        if grid.waves is None:
            singles = np.array([np.zeros(m) if by is None else by[:, 0]
                                for by in at]).T
            out.update(single=singles[:, 0], singles=singles,
                       sky=self.sky_share * adj[0][:grid.n] * grid.sky_entry)
        if self.albedo is not None:
            ed = grid.rows["ed"] @ self.parts[-1].foot @ self.x[-1]
            out["albedo"] = float(adj[-1][n:].sum() * ed / math.pi)
        return out


def by_vsf(gradient, layer, change):
    """dJ by adding ``change``, a Vsf, to a layer's function."""
    m = gradient["moments"][layer]
    return float(m @ change.moments[:m.size]
                 + sum(np.sum(by[layer] * change.at(angle))
                       for angle, by in gradient["at"]))


def kernel(gradient, layer, angles_deg):
    """K(psi) of a layer: the change of J is the integral of K times the
    change of the volume scattering function over solid angle."""
    b = gradient["moments"][layer]
    return np.tensordot(b, legendre(b.size - 1,
                                    np.cos(np.radians(angles_deg))), axes=1)


# -- the checks of section 222 ---------------------------------------------------

CHECK_STREAMS = (8, 16, 24, 32, 48)
ORDER = 200             # moments kept with each function


def isotropic():
    return Vsf([0.0, math.pi], [1 / (4 * math.pi)] * 2, ORDER)


def problem_functions():
    """Rayleigh's and Table 2's functions of Mobley et al. (1993)."""
    import mobley1993_benchmark as bench
    out = {}
    for name, table in (("rayleigh", bench.rayleigh()),
                        ("table2", bench.table2())):
        out[name] = Vsf(table["angles"], table["per_sr"], ORDER)
    return out


def decay(w):
    """The exact slowest decay of isotropic scattering, over c."""
    lo, hi = 1e-9, 1 - 1e-15
    for _ in range(200):
        k = (lo + hi) / 2
        if w / (2 * k) * math.log((1 + k) / (1 - k)) < 1:
            lo = k
        else:
            hi = k
    return k


def h_function(w, mu, points=400):
    """Chandrasekhar's H of isotropic scattering, by iteration of the form
    that converges for every albedo below 1."""
    t, g = np.polynomial.legendre.leggauss(points)
    x, g = (t + 1) / 2, g / 2
    h = np.ones(points)
    root = math.sqrt(1 - w)
    for _ in range(500):
        new = 1 / (root + w / 2 * (1 / (x[:, None] + x) * x * h) @ g)
        if np.max(np.abs(new - h)) < 1e-15:
            break
        h = new
    return 1 / (root + w / 2 * np.sum(g * x * h / (mu + x)))


def check_closed(path, streams=STREAMS):
    rows = []

    def add(check, case, got, want):
        rows.append({"check": check, "case": case, "got": f"{got:.12e}",
                     "want": f"{want:.12e}", "rel": f"{got / want - 1:.2e}"})
    iso = isotropic()
    for w in (0.5, 0.72, 0.9):
        k = decay(w)
        s = Solution([(math.inf, 1 - w, w * iso)], 0.0, 1.34, [30.0, 31.0],
                     streams=streams)
        r = s.results()
        add("decay", f"albedo {w:g}", math.log(r["ed"][0] / r["ed"][1])
            if w == 0.9 else float(np.min(s.parts[-1].gamma)), k)
        # the integrals of mu / (1 -+ k mu) over 0 to 1
        ed = -(1 / k + math.log(1 - k) / k ** 2)
        eu = 1 / k - math.log(1 + k) / k ** 2
        g, v = s.parts[-1].gamma, s.parts[-1].v
        mode = v[:, int(np.argmin(g[:s.parts[-1].half]))]
        add("Eu/Ed deep", f"albedo {w:g}", (s.grid.rows["eu"] @ mode)
            / (s.grid.rows["ed"] @ mode), eu / ed)
        for sun in (0.0, 30.0, 60.0):
            mu0 = math.cos(math.radians(sun))
            top = Solution([(math.inf, 1 - w, w * iso)], sun, 1.0, [0.0],
                           streams=streams).results()["lu"][0]
            want = (w / (4 * math.pi) / (1 + mu0) * h_function(w, 1.0)
                    * h_function(w, mu0))
            add("Lu without a surface", f"albedo {w:g} sun {sun:g}", top, want)
    s = Solution([(math.inf, 0.2, 1e-14 * iso)], 30.0, 1.34, [5.0],
                 streams=streams)
    mu = s.grid.mu[s.grid.sun]
    add("Beer", "a 0.2, 5 m", s.results()["ed"][0],
        (1 - float(fresnel(math.cos(math.radians(30.0)), 1.0, 1.34)))
        * math.exp(-0.2 * 5 / mu))
    s = Solution(three_layers()[0], 40.0, 1.34, [0.0, 0.5, 5.0, 6.0], 0.3,
                 streams=streams)
    r = s.results()
    net = r["ed"] - r["eu"]
    add("Gershun", "three layers", net[0] - net[-1], float(s.absorbed().sum()))
    _write(path, rows)
    return rows


def problem_rows(streams=STREAMS):
    """Problems 1, 2, 6 and 3 beside Table 5 and the package's Monte Carlo."""
    import mobley1993_benchmark as bench
    import mobley1993_stratified as strat
    f = problem_functions()
    data = HERE.parent / "examples" / "data" / "mobley1993"
    with open(data / "runs_all_facets.csv") as fh:
        mc = {(r["problem"], r["omega0"], float(r["tau"]), r["quantity"]): r
              for r in csv.DictReader(fh)}
    with open(data / "stratified.csv") as fh:
        for r in csv.DictReader(fh):
            if r["table5"]:
                mc["3", "", float(r["depth_m"]), r["quantity"]] = r
    cases = []
    for (number, w), spec in bench.PROBLEMS.items():
        if "slope_variance" in spec:
            continue
        cases.append((str(number), str(w), spec["sun"],
                      [(spec.get("depth", math.inf), 1 - w,
                        w * f[spec["phase"]])], sorted(bench.TABLE5[number, w]),
                      spec.get("albedo")))
    layers = []
    for z in np.arange(0.0, 60.0, 0.5):
        a, b = strat.iops(z + 0.25)
        layers.append((0.5, float(a), strat.B_W * f["rayleigh"]
                       + float(b - strat.B_W) * f["table2"]))
    a, b = strat.iops(1e3)
    layers.append((math.inf, float(a), strat.B_W * f["rayleigh"]
                   + float(b - strat.B_W) * f["table2"]))
    cases.append(("3", "", strat.SUN, layers, list(strat.DEPTHS), None))
    rows = []
    for number, w, sun, water, depths, albedo in cases:
        r = Solution(water, sun, bench.N_WATER, depths, albedo,
                     streams=streams).results()
        for i, z in enumerate(depths):
            for q, name in (("ed", "Ed"), ("eou", "Eou"), ("lu", "Lu")):
                m = mc[number, w, float(z), name]
                rows.append({
                    "problem": number, "omega0": w, "depth": f"{z:g}",
                    "quantity": name,
                    "adjoint_tool":
                    f"{r[q][i] * math.cos(math.radians(sun)):.6e}",
                    "table5": m["table5"], "table5_s_over_x":
                    m["table5_s_over_x"], "monte_carlo": m["jerlov"],
                    "monte_carlo_se": m["jerlov_se"]})
    return rows


def check_streams(path):
    """How far doubling the directions moves problems 1 and 2."""
    import mobley1993_benchmark as bench
    f = problem_functions()
    rows = []
    for n in CHECK_STREAMS:
        worst = dict.fromkeys(("ed", "eu", "eo", "lu"), 0.0)
        for (number, w), spec in bench.PROBLEMS.items():
            if number not in (1, 2):
                continue
            water = [(math.inf, 1 - w, w * f[spec["phase"]])]
            one, two = (Solution(water, spec["sun"], bench.N_WATER,
                                 [1.0, 5.0, 10.0], streams=k).results()
                        for k in (n, 2 * n))
            for q in worst:
                worst[q] = max(worst[q], float(np.max(np.abs(
                    one[q] / two[q] - 1))))
        rows.append({"streams": n, **{q: f"{v:.2e}"
                                      for q, v in worst.items()}})
    _write(path, rows)
    return rows


BUMPS = (10.0, 60.0, 90.0, 140.0)


def bump(angle_deg, width_deg=1.0):
    """A bell of height 1 about an angle, nothing beyond four widths."""
    x = np.linspace(angle_deg - 4 * width_deg, angle_deg + 4 * width_deg, 41)
    y = np.exp(-0.5 * ((x - angle_deg) / width_deg) ** 2)
    y[[0, -1]] = 0.0
    return Vsf(np.radians(np.r_[0.0, x, 180.0]), np.r_[0.0, y, 0.0], ORDER)


def three_layers(change=None):
    """Three waters over a bottom, one input changed: (what, layer, by)."""
    f = problem_functions()
    what, where, by = change or (None, None, 0.0)
    layers = []
    for i, (h, a, bw, bp) in enumerate(((1.0, 0.1, 0.01, 0.2),
                                        (2.0, 0.2, 0.02, 0.5),
                                        (3.0, 0.05, 0.005, 0.1))):
        vsf = bw * f["rayleigh"] + bp * f["table2"]
        if where == i:
            if what == "a":
                a += by
            elif what == "b":
                vsf = (1 + by / vsf.moments[0]) * vsf
            else:
                vsf = vsf + by * bump(what)
        layers.append((h, a, vsf))
    return layers, 0.3 + (by if what == "albedo" else 0.0)


def _three(change=None, streams=STREAMS, waves=None):
    layers, albedo = three_layers(change)
    return Solution(layers, 40.0, 1.34, [0.0, 0.5, 2.0, 5.0], albedo, streams,
                    waves=waves)


def _three_results(r):
    """rrs just below the surface, Kd from 0.5 to 2 m and Eu / Ed at 5 m,
    with their slopes."""
    e, u, lu = r["ed"], r["eu"], r["lu"]
    unit = np.eye(4)
    return (("rrs", lu[0] / e[0], {"lu": unit[0] / e[0],
                                   "ed": -unit[0] * lu[0] / e[0] ** 2}),
            ("Kd", math.log(e[1] / e[2]) / 1.5,
             {"ed": (unit[1] / e[1] - unit[2] / e[2]) / 1.5}),
            ("Eu/Ed", u[3] / e[3], {"eu": unit[3] / e[3],
                                    "ed": -unit[3] * u[3] / e[3] ** 2}))


def by_change(gradient, layers, what, where):
    """The derivative by one of ``three_layers``' changes."""
    if what == "albedo":
        return gradient["albedo"]
    if what == "a":
        return gradient["a"][where]
    vsf = layers[where][2]
    if what == "b":
        vsf = (1 / vsf.moments[0]) * vsf
    else:
        vsf = bump(what)
    return by_vsf(gradient, where, vsf)


def check_adjoint(path, streams=16):
    """The derivatives against central differences of fourth order."""
    s = _three(streams=streams)
    made = _three_results(s.results())
    grads = [(name, s.gradient(slope)) for name, _, slope in made]
    changes = [(k, i, 1e-3 if isinstance(k, str) else 1e-4)
               for i in range(3) for k in ("a", "b", *BUMPS)]
    rows = []
    for what, where, h in [*changes, ("albedo", None, 1e-3)]:
        at = {m: [v for _, v, _ in _three_results(
            _three((what, where, m * h), streams).results())]
            for m in (-2, -1, 1, 2)}
        for j, (name, grad) in enumerate(grads):
            diff = (8 * (at[1][j] - at[-1][j]) - (at[2][j] - at[-2][j])) \
                / (12 * h)
            got = by_change(grad, three_layers()[0], what, where)
            rows.append({"result": name, "input": what,
                         "layer": "" if where is None else where + 1,
                         "adjoint": f"{got:.10e}", "difference":
                         f"{diff:.10e}", "rel": f"{got / diff - 1:.2e}"})
    for name, grad in grads:
        k = [kernel(grad, i, np.arange(181.0)) for i in range(3)]
        rows.append({"result": name, "input": "K(0) over the largest K",
                     "layer": "", "adjoint": "", "difference": "",
                     "rel": f"{max(abs(v[0]) / np.max(np.abs(v)) for v in k):.2e}"})
    _write(path, rows)
    return rows


def _write(path, rows):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def timing(path):
    """Seconds a solution and a gradient take, the best of five."""
    f = problem_functions()
    rows = []
    for name, water, albedo in (
            ("one layer", [(math.inf, 0.1, 0.9 * f["table2"])], None),
            ("three layers", *three_layers())):
        solve, slope = [], []
        for _ in range(5):
            t0 = time.perf_counter()
            s = Solution(water, 40.0, 1.34, [0.0], albedo)
            r = s.results()
            t1 = time.perf_counter()
            s.gradient({"lu": [1 / r["ed"][0]],
                        "ed": [-r["lu"][0] / r["ed"][0] ** 2]})
            solve.append(t1 - t0)
            slope.append(time.perf_counter() - t1)
        rows.append({"case": name, "solution_s": f"{min(solve):.4f}",
                     "gradient_s": f"{min(slope):.4f}"})
    _write(path, rows)
    return rows


def main(argv):
    if argv[:1] != ["checks"] or len(argv) != 2:
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[1])
    for name, rows in (("closed", check_closed(out / "closed.csv")),
                       ("streams", check_streams(out / "streams.csv")),
                       ("adjoint", check_adjoint(out / "adjoint.csv")),
                       ("timing", timing(out / "timing.csv"))):
        print(name)
        for r in rows:
            print("  ", *r.values())
    rows = problem_rows()
    _write(out / "problems.csv", rows)
    for r in rows:
        x = float(r["table5"])
        v = float(r["adjoint_tool"])
        z = (v - float(r["monte_carlo"])) / float(r["monte_carlo_se"])
        print("  ", *r.values(), f"{v / x:.3f}", f"{z:.1f}", "" if abs(
            v - x) <= (2 * float(r["table5_s_over_x"]) + 0.005) * x else "off")


if __name__ == "__main__":
    main(sys.argv[1:])
