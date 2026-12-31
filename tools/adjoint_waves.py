"""A surface with waves for the solver with an adjoint, tools/adjoint.py and
tools/adjoint_views.py: DECISIONS.md sections 230 and 231.

    OPENBLAS_NUM_THREADS=1 python tools/adjoint_waves.py OUT_DIR [CHECK]

``Waves`` is the surface, given to ``adjoint.Solution`` or
``adjoint_views.Views`` as ``waves``; the rest are the checks and the reports.

The surface is that of jerlov.monte_carlo_light_field: facets with Gaussian
slopes, the same in every direction; a facet is met in proportion to the share
of the light it intercepts, those turned away from the light in shadow. For one
slope the light in one direction comes from one other. With N the facet's
normal, i and t the cosines to it of the light in and out, S the mean share of
section 143 times the chance that a facet faces the light, and p the density of the slopes, the radiance leaving in a
direction of cosine mu is

    1 / mu * integral of p * t / (N_z S) * F * I dz_x dz_y,

F the reflectance, or the transmittance times the square of the ratio of the
indices, I the radiance in the direction the facet takes it from.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import itertools
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import adjoint  # noqa: E402
import adjoint_sky as sky_tool  # noqa: E402
import adjoint_views as views  # noqa: E402

import jerlov  # noqa: E402
from jerlov import monte_carlo as engine  # noqa: E402

N_WATER = 1.34
BEAMS = 8               # the sun's, once through the surface
AIR = 16                # directions in the air, of light that comes down again
FACETS = 160            # slopes in each direction, half of them by symmetry
SUN_FACETS = 48
REACH = 5.5             # standard deviations of the slope


def slope_variance(wind_m_s):
    """Cox and Munk's (1954), as the package has it."""
    first, by_wind = jerlov.monte_carlo.COX_MUNK_MEAN_SQUARE_SLOPE
    return first + by_wind * wind_m_s


def _legendre_basis(nodes, weights, lo, hi, x):
    """The polynomials that are 1 at one of the Gauss-Legendre ``nodes`` on lo
    to hi and 0 at the others, at x: (x, nodes)."""
    half, mid = (hi - lo) / 2, (hi + lo) / 2
    size = nodes.size
    p = adjoint.legendre(size - 1, (nodes - mid) / half)
    q = adjoint.legendre(size - 1, (x - mid) / half)
    norm = (2 * np.arange(size) + 1) / 2
    return (q * norm[:, None]).T @ p * (weights / half)


class Waves:
    """A surface of facets of this mean square slope, both directions
    together. ``facets`` "one": light a facet sends to the surface again is
    gone; "all": it meets another."""

    def __init__(self, variance, facets="all"):
        if facets not in ("one", "all") or not variance > 0:
            raise ValueError("facets are 'one' or 'all', of a variance above 0")
        self.variance, self.facets = variance, facets
        self.saved = {}

    def _slopes(self, points):
        """Slopes along x and, one side only, along y; weights of sum 1."""
        s = math.sqrt(self.variance / 2)
        x = REACH * s * ((2 * np.arange(points) + 1) / points - 1)
        g = np.exp(-(x / s) ** 2 / 2)
        a, b = np.meshgrid(x, x[points // 2:], indexing="ij")
        w = np.outer(g, g[points // 2:])
        w = (w / w.sum()).ravel()
        normal = np.array([a.ravel(), b.ravel(), np.ones(a.size)])
        return normal / np.sqrt(np.sum(normal ** 2, axis=0)), w

    def _met(self, mu):
        """The mean over all facets of the share of the light each takes, those
        turned away taking none."""
        table, share = engine._front_share_table(self.variance)
        mu = np.asarray(mu, dtype=float)
        slope = mu / np.sqrt(np.clip(1 - mu ** 2, 1e-24, None))
        if "chance" not in self.saved:
            s = math.sqrt(self.variance)            # 1 / sqrt(2) is in erf
            x = np.linspace(0.0, 6.0, 6001)
            self.saved["chance"] = s, x, np.array(
                [1 - math.erfc(v) / 2 for v in x])
        s, x, chance = self.saved["chance"]
        return np.interp(mu, table, share) * np.interp(slope / s, x, chance)

    # -- the sun ------------------------------------------------------------------

    def _sun(self, mu_air, n):
        """The beam's light in the water: cosine, azimuth, irradiance on a plane
        normal to it; and its beams: their cosines, irradiances, and the
        polynomial of each at each part of the light."""
        key = ("sun", mu_air, n)
        if key in self.saved:
            return self.saved[key]
        normal, p = self._slopes(SUN_FACETS)
        d = np.array([math.sqrt(1 - mu_air ** 2), 0.0, mu_air])
        cos_i = d @ normal
        normal, p, cos_i = (v[..., cos_i > 0] for v in (normal, p, cos_i))
        cos_t = np.sqrt(1 - (1 - cos_i ** 2) / n ** 2)
        out = d[:, None] / n + (cos_t - cos_i / n) * normal
        light = (p * cos_i / (normal[2] * mu_air)
                 / float(self._met(mu_air))
                 * (1 - adjoint.fresnel(cos_i, 1.0, n)))
        ok = out[2] > 1e-6
        mu, light = out[2, ok], light[ok] / out[2, ok]
        phi = np.arctan2(out[1, ok], out[0, ok])
        # Gauss's quadrature for this light, by its orthogonal polynomials
        total = light.sum()
        mid = light @ mu / total
        wide = math.sqrt(light @ (mu - mid) ** 2 / total)
        x = (mu - mid) / wide
        q = [np.full(mu.size, 1 / math.sqrt(total))]
        jacobi = np.zeros((BEAMS, BEAMS))
        for j in range(BEAMS):
            v = x * q[-1]
            jacobi[j, j] = light @ (v * q[-1])
            for _ in range(2):
                for u in q:
                    v = v - (light @ (v * u)) * u
            size = math.sqrt(light @ v ** 2)
            if j + 1 < BEAMS:
                jacobi[j, j + 1] = jacobi[j + 1, j] = size
                q.append(v / size)
        at, vec = np.linalg.eigh(jacobi)
        each = total * vec[0] ** 2
        poly = (np.array(q).T @ vec) * np.sqrt(each) * np.sign(vec[0])
        self.saved[key] = (mu, phi, light, mid + wide * at, each, poly)
        return self.saved[key]

    def beams(self, mu_air, n, order):
        """The beams' cosines and what they bring to the cos(m phi) part."""
        _, phi, light, at, _, poly = self._sun(mu_air, n)
        return at, (light * np.cos(order * phi)) @ poly / (2 * math.pi)

    def turns(self, mu_air, n, zenith, azimuth):
        """The angles from the light in the water to a direction, and the share
        of each in each beam."""
        mu, phi, light, _, each, poly = self._sun(mu_air, n)
        share = light[:, None] * poly / each / 2
        side = math.sin(zenith) * np.sqrt(1 - mu ** 2)
        return (np.concatenate([np.arccos(np.clip(
            math.cos(zenith) * mu + side * np.cos(azimuth - s * phi), -1, 1))
            for s in (1, -1)]), np.r_[share, share])

    def stand_ins(self, grid, order):
        """Beside each upward direction of the solver, one that takes the
        beams' first scattering from the function itself: the cos(m phi) part of
        it, by azimuths. What the waves turn down into a direction asked for
        comes from these. Returns ``angles`` for ``_Grid``."""
        beam, _ = self.beams(grid.mu_air, grid.n_water, order)
        count = 4 * grid.streams
        phi = (np.arange(count) + 0.5) * math.pi / count
        share = np.kron(np.cos(order * phi)[:, None] / count,
                        np.eye(beam.size))
        out = []
        for mu in grid.mu[:grid.own]:
            side = math.sqrt(1 - mu * mu) * np.sqrt(1 - beam ** 2)
            out.append((True, np.arccos(np.clip(
                np.outer(np.cos(phi), side) - mu * beam, -1, 1)).ravel(),
                share))
        return out

    # -- light that is not a beam ---------------------------------------------------

    def _facing(self, mu, kind, n):
        """For light leaving at a cosine ``mu``, positive down, at azimuth 0:
        the cosine (without sign) and azimuth it comes from, and the weight of
        each facet. ``kind`` is where it comes from and goes to."""
        normal, p = self._slopes(FACETS)
        d = np.array([math.sqrt(max(1 - mu * mu, 0.0)), 0.0, mu])
        ahead = d @ normal                      # N points into the water
        into = kind[1] == "w"
        sign = 1.0 if into else -1.0
        ok = sign * ahead > 0
        normal, p, out = normal[:, ok], p[ok], sign * ahead[ok]
        n_in = n if kind[0] == "w" else 1.0
        n_out = n if into else 1.0
        if kind[0] == kind[1]:
            back = d[:, None] - 2 * sign * out * normal
            factor = adjoint.fresnel(out, n_in, n_in * n / n_in ** 2)
        else:
            ratio = n_out / n_in
            inside = 1 - ratio ** 2 * (1 - out ** 2)
            cos_i = np.sqrt(np.clip(inside, 0, None))
            back = ratio * d[:, None] + sign * (cos_i - ratio * out) * normal
            factor = np.where(inside > 0, ratio ** 2 * (
                1 - adjoint.fresnel(np.maximum(cos_i, 1e-12), n_in, n_out)), 0)
        # from the water it was on its way up, from the air down
        way = -back[2] if kind[0] == "w" else back[2]
        ok = way > 1e-9
        way = np.minimum(way[ok], 1.0)
        weight = (p * out / normal[2] * factor)[ok] / abs(mu)
        return way, np.arctan2(back[1, ok], back[0, ok]), \
            weight / self._met(way)

    def _matrix(self, outs, kind, n, nodes, orders, steep):
        """(orders, outs, nodes): the radiance leaving at ``outs`` from that
        arriving at ``nodes``, a list of (cosines, weights, from, to).
        ``steep`` fields go as 1 over the cosine near the horizon."""
        size = sum(x[0].size for x in nodes)
        out = np.zeros((orders, len(outs), size))
        m = np.arange(orders)
        for i, mu in enumerate(outs):
            way, phi, weight = self._facing(mu, kind, n)
            at = 0
            for x, w, lo, hi in nodes:
                here = (way > lo) & (way <= hi)
                y = way[here]
                basis = _legendre_basis(x, w, lo, hi, y)
                turn = weight[here][:, None] * np.cos(np.outer(phi[here], m))
                if steep:
                    turn, basis = turn / y[:, None], basis * x
                # an odd part goes as the sine near the vertical
                sine = np.sqrt(np.clip(1 - y ** 2, 1e-24, None))
                own = np.sqrt(1 - x ** 2)
                block = turn.T @ basis
                if orders > 1:
                    block[1::2] = ((turn[:, 1::2] * sine[:, None]).T @ basis
                                   / own)
                out[:, i, at:at + x.size] = block
                at += x.size
        return out

    def _parts(self, grid, orders):
        """The matrices for one set of directions."""
        n, own = grid.n_water, grid.own
        key = ("parts", n, grid.streams, orders, tuple(grid.asked))
        if key in self.saved:
            return self.saved[key]
        mu, w = grid.mu[:own], grid.weight[:own]
        edge = math.sqrt(1 - 1 / n ** 2) if n > 1 else 0.0
        split = int(np.sum(mu < edge))
        water = [x for x in ((mu[:split], w[:split], 0.0, edge),
                             (mu[split:], w[split:], edge, 1.0)) if x[0].size]
        t, g = np.polynomial.legendre.leggauss(AIR)
        air = [((t + 1) / 2, g / 2, 0.0, 1.0)]
        down = np.r_[mu, grid.asked]
        got = {"back": self._matrix(down, "ww", n, water, orders, False),
               "air": air[0][0]}
        if self.facets == "all":
            over = got["air"]

            def inverse(outs, kind, nodes):
                m = self._matrix(outs, kind, n, nodes, orders, True)
                return np.linalg.inv(np.eye(m.shape[1]) - m)

            again = inverse(-mu, "ww", water) @ self._matrix(
                -mu, "ww", n, water, orders, False)
            aloft = inverse(over, "aa", air) @ (
                self._matrix(over, "wa", n, water, orders, False)
                + self._matrix(over, "wa", n, water, orders, True) @ again)
            enter = self._matrix(down, "aw", n, air, orders, True)
            got["enter"] = enter @ inverse(over, "aa", air)
            got["back"] = (got["back"] + self._matrix(
                down, "ww", n, water, orders, True) @ again + enter @ aloft)
        self.saved[key] = got
        return got

    def _sun_aloft(self, mu_air, over, n, orders, points=720):
        """The beam's light that facets send on downwards in the air, in the
        directions ``over``."""
        phi = (np.arange(points) + 0.5) * math.pi / points
        out = np.zeros((orders, over.size))
        share = float(self._met(mu_air))
        for i, mu in enumerate(over):
            if mu >= mu_air:
                continue
            sine, own = math.sqrt(1 - mu * mu), math.sqrt(1 - mu_air ** 2)
            normal = np.array([own - sine * np.cos(phi), -sine * np.sin(phi),
                               np.full(points, mu_air - mu)])
            normal /= np.sqrt(np.sum(normal ** 2, axis=0))
            cos_i = own * normal[0] + mu_air * normal[2]
            steep = (1 - normal[2] ** 2) / normal[2] ** 2
            light = (np.exp(-steep / self.variance) / (math.pi * self.variance)
                     * adjoint.fresnel(cos_i, 1.0, n)
                     / (4 * normal[2] ** 4 * mu_air * mu * share))
            out[:, i] = np.cos(np.outer(np.arange(orders), phi)) @ light \
                / points
        return out

    def _sky(self, outs, kind, n, radiance):
        out = np.empty(len(outs))
        for i, mu in enumerate(outs):
            way, _, weight = self._facing(mu, kind, n)
            out[i] = weight @ radiance(way)
        return out

    def at(self, grid, mu_air, sky):
        """For ``adjoint.Solution``: the matrix from the upward directions to
        the downward ones, and what the sun, beside its beams, and the sky
        bring to the latter."""
        back = np.zeros((grid.side, grid.side))
        sun, diffuse = np.zeros(grid.n), np.zeros(grid.n)
        if not grid.own:
            return back, sun, diffuse
        # all the parts at once where there will be more than the mean
        orders = 2 * grid.streams if grid.order or grid.many else 1
        got = self._parts(grid, orders)
        back[:grid.n, :grid.own] = got["back"][grid.order]
        if grid.stand_ins:
            asked = slice(grid.own, grid.n)
            back[asked, grid.n - grid.own:grid.n] = back[asked, :grid.own]
            back[asked, :grid.own] = 0.0
        n = grid.n_water
        if self.facets == "all" and mu_air is not None:
            key = ("aloft", mu_air, n, orders)
            if key not in self.saved:
                self.saved[key] = self._sun_aloft(mu_air, got["air"], n, orders)
            sun = got["enter"][grid.order] @ self.saved[key][grid.order]
        if not grid.order:
            key = ("sky", grid.streams, n, tuple(grid.asked), sky)
            if key not in self.saved:
                down = np.r_[grid.mu[:grid.own], grid.asked]

                def radiance(mu):
                    return adjoint.sky_radiance(sky, mu)
                made = self._sky(down, "aw", n, radiance)
                if self.facets == "all":
                    made = made + got["enter"][0] @ self._sky(
                        got["air"], "aa", n, radiance)
                self.saved[key] = made
            diffuse = self.saved[key]
        return back, sun, diffuse


# -- the checks of section 230 ----------------------------------------------------

def _forwards(variance, cosine, n_in, n_out, radii=600, turns=360):
    """Of light arriving at a facetted surface, the share reflected back to the
    side it came from and the share refracted on, by the slopes in polar
    coordinates: (share that goes back, share that goes on)."""
    t, g = np.polynomial.legendre.leggauss(radii)
    edge = 6.5 * math.sqrt(variance / 2)
    steep = (t + 1) / 2 * edge
    ring = g / 2 * edge * steep * np.exp(-steep ** 2 / variance) * 2 / variance
    turn = (np.arange(turns) + 0.5) * math.pi / turns
    x = np.outer(steep, np.cos(turn)).ravel()
    p = np.repeat(ring / turns, turns)
    sine = math.sqrt(1 - cosine ** 2)
    size = np.sqrt(1 + np.repeat(steep, turns) ** 2)
    met = (cosine - sine * x)                   # cos_i / N_z
    facing = met > 0
    x, p, met, size = x[facing], p[facing], met[facing], size[facing]
    share = p * met / np.sum(p * met)
    cos_i = met / size
    r = adjoint.fresnel(cos_i, n_in, n_out)
    # the vertical part of the direction out: back if it is reversed
    back = cosine - 2 * cos_i / size < 0
    cos_t = np.sqrt(np.clip(1 - (n_in / n_out) ** 2 * (1 - cos_i ** 2), 0, None))
    on = n_in / n_out * cosine + (cos_t - n_in / n_out * cos_i) / size > 0
    return float(np.sum(share * r * back)), float(np.sum(share * (1 - r) * on))


CHECK_WINDS = (2.0, 5.0, 15.0)


def surface_alone():
    """Check 1. The flux arriving is 1 in each case. ``finer`` is ``got`` with
    the flux sent down summed over more directions than the solver's."""
    grid = adjoint._Grid(adjoint.STREAMS, N_WATER, 30.0)
    t, g = np.polynomial.legendre.leggauss(100)
    fine, g = (t + 1) / 2, g / 2
    mu, w = grid.mu[:grid.own], grid.weight[:grid.own]
    rows = []
    for wind in CHECK_WINDS:
        v = slope_variance(wind)
        waves = Waves(v, "one")
        back = waves._parts(grid, 1)["back"][0]
        sent = (w * mu) @ back / (w * mu)       # of each direction's own flux
        edge, half = math.sqrt(1 - 1 / N_WATER ** 2), grid.own // 2
        x = np.r_[fine * edge, edge + fine * (1 - edge)]
        flux = x * np.r_[g * edge, g * (1 - edge)]
        finer = flux @ waves._matrix(
            x, "ww", N_WATER, [(mu[:half], w[:half], 0.0, edge),
                               (mu[half:], w[half:], edge, 1.0)], 1, False
        )[0] / (w * mu)
        want = 2 * sum(x * y * _forwards(v, x, N_WATER, 1.0)[0]
                       for x, y in zip(fine, g))
        rows.append({"wind_m_s": wind, "case": "uniform from below",
                     "got": 2 * float((w * mu) @ sent), "want": want,
                     "finer": 2 * float((w * mu) @ finer)})
        for j in (4, 20, 28):
            rows.append({"wind_m_s": wind, "case": f"from cosine {mu[j]:.3f}",
                         "got": float(sent[j]),
                         "want": _forwards(v, mu[j], N_WATER, 1.0)[0],
                         "finer": float(finer[j])})
        for sun in (30.0, 60.0, 80.0):
            c = math.cos(math.radians(sun))
            at, light = waves.beams(c, N_WATER, 0)
            rows.append({"wind_m_s": wind, "case": f"sun at {sun:g} let in",
                         "got": 2 * math.pi * float(at @ light),
                         "want": _forwards(v, c, 1.0, N_WATER)[1]})
    return [{**r, "got": f"{r['got']:.8f}", "want": f"{r['want']:.8f}",
             "off": f"{r['got'] - r['want']:.2e}",
             "finer": f"{r['finer'] - r['want']:.2e}" if "finer" in r else ""}
            for r in rows]


def nearly_flat():
    """Check 2."""
    layers, albedo = adjoint.three_layers()
    depths = [0.5, 2.0, 5.0]
    zenith, phi = zip(*(t[:2] for t in views.TOWARDS))
    rows = []
    for facets in ("one", "all"):
        got, want = (views.Views(layers, 40.0, N_WATER, depths, zenith, phi,
                                 albedo, waves=w).results()
                     for w in (Waves(1e-6, facets), None))
        for q in (*sky_tool.QUANTITIES, "radiance"):
            for i, z in enumerate(depths):
                for j, (a, b) in enumerate(zip(np.atleast_1d(got[q][i]),
                                               np.atleast_1d(want[q][i]))):
                    rows.append({"facets": facets, "quantity":
                                 f"radiance {zenith[j]:g} {phi[j]:g}"
                                 if q == "radiance" else q, "depth_m": z,
                                 "waves": f"{a:.8e}", "flat": f"{b:.8e}",
                                 "rel": f"{a / b - 1:.2e}"})
    return rows


def problem_5():
    """Check 3."""
    import mobley1993_benchmark as bench
    spec = bench.PROBLEMS[5, 0.9]
    f = adjoint.problem_functions()[spec["phase"]]
    data = HERE.parent / "examples" / "data" / "mobley1993"
    with open(data / "runs_all_facets.csv", newline="") as fh:
        stored = [r for r in csv.DictReader(fh) if r["problem"] == "5"]
    depths = [1.0, 5.0, 10.0]
    r = adjoint.Solution([(math.inf, 0.1, 0.9 * f)], spec["sun"],
                         bench.N_WATER, depths,
                         waves=Waves(spec["slope_variance"])).results()
    scale = math.cos(math.radians(spec["sun"]))
    rows = []
    for s in stored:
        got = scale * r[s["quantity"].lower()][depths.index(float(s["tau"]))]
        mean = float(s["table5"])
        rows.append({
            "tau": s["tau"], "quantity": s["quantity"],
            "adjoint_tool": f"{got:.6e}", "table5": s["table5"],
            "table5_s_over_x": s["table5_s_over_x"],
            "monte_carlo": s["jerlov"], "monte_carlo_se": s["jerlov_se"],
            "agrees": int(abs(got - mean) <= (
                2 * float(s["table5_s_over_x"]) + 0.005) * mean),
            "z": f"{(got - float(s['jerlov'])) / float(s['jerlov_se']):.2f}"})
    return rows


#: Check 4: a, b, the sun (None an overcast), the wind.
CASES = (*((a, b, 40.0, 5.0) for a, b in sky_tool.WATERS),
         (*sky_tool.WATERS[1], 70.0, 10.0), (*sky_tool.WATERS[1], None, 10.0))
DEPTHS, BATCHES, SEED = (1.0, 4.0), 20, 2300


def _run(task):
    (a, b, sun, wind), batch = task
    r = jerlov.monte_carlo_light_field(
        a, b, sky_tool.WAVELENGTH_NM, pure_water_b=0.002, salinity_psu=35.0,
        phase_function=jerlov.mobley2002_fournier_forand(sky_tool.SHARE),
        cut_deg=sky_tool.CUT_DEG, refractive_index=N_WATER,
        sun_zenith_deg=sun, depth_m=math.inf, bottom_albedo=None,
        depths_m=list(DEPTHS), slab_m=0.1, zenith_step_deg=views.D_ZENITH,
        azimuth_step_deg=views.D_AZIMUTH, photons=500_000, batches=2,
        seed=SEED + 2 * batch, wind=wind, surface_facets="all",
        polarisation=None)
    return np.array([r.ed, r.eu, r.e0, r.lu]), r.radiance


def _case(task):
    """The tool's values for one case."""
    a, b, sun, wind = task
    pure, own = sky_tool.functions()
    layers = [(math.inf, a, 0.002 * pure + (b - 0.002) * own)]
    waves = Waves(slope_variance(wind))
    if sun is None:
        return adjoint.Solution(layers, None, N_WATER, DEPTHS,
                                waves=waves).results(), None, None
    zenith, phi, weight, least = views._cells(sun=sun)
    r = views.Views(layers, sun, N_WATER, DEPTHS, zenith, phi, waves=waves,
                    keep=False).results()
    return r, r["radiance"].reshape(len(DEPTHS), *least.shape, -1) @ weight, \
        least


def monte_carlo(pool, runs=None):
    """Check 4. ``runs`` are rows of a file made before, whose Monte Carlo is
    then taken."""
    solved = pool.map(_case, CASES)
    if runs is None:
        made = list(pool.map(_run, [(c, k) for c in CASES
                                    for k in range(BATCHES)]))
    rows = []
    for i, (case, (r, cells, least)) in enumerate(zip(CASES, solved)):
        found = [((q, k, "", "", ""), r[q][k])
                 for q, k in itertools.product(sky_tool.QUANTITIES, range(2))]
        if cells is not None:
            found += [(("radiance", k, views.D_ZENITH * j, views.D_AZIMUTH * m,
                        f"{least[j, m]:.1f}"), cells[k, j, m])
                      for k, j, m in np.ndindex(cells.shape)]
        if runs is None:
            some = made[i * BATCHES:(i + 1) * BATCHES]
            flat = np.array([np.concatenate([
                x.ravel(), [] if cells is None else y.ravel()])
                for x, y in some])
            mean = flat.mean(axis=0)
            error = flat.std(axis=0, ddof=1) / math.sqrt(BATCHES)
        for j, ((q, k, zenith, azimuth, beam), got) in enumerate(found):
            one = f"{got:.6e}"
            two, three = ((f"{mean[j]:.6e}", f"{error[j]:.2e}")
                          if runs is None else
                          (runs[len(rows)]["monte_carlo"],
                           runs[len(rows)]["standard_error"]))
            rows.append({
                "a": case[0], "b": case[1],
                "sun_deg": "sky" if case[2] is None else case[2],
                "wind_m_s": case[3], "quantity": q, "depth_m": DEPTHS[k],
                "zenith_from": zenith, "azimuth_from": azimuth,
                "from_beam_deg": beam, "adjoint_tool": one, "monte_carlo": two,
                "standard_error": three,
                "z": f"{(float(one) - float(two)) / float(three):.2f}"})
    return rows


def question_5():
    """Check 5, with the package's own tables of the particles and water."""
    import monte_carlo_check as stored
    petzold = jerlov.petzold_scattering("NUC 2240")
    p = engine._particle_phase(petzold, stored.CUT_DEG, stored.SALINITY_PSU)
    w = engine._water_phase(petzold.wavelength_nm, stored.SALINITY_PSU)
    edge = p["angles"][0]
    own = adjoint.Vsf(np.r_[0.0, edge * (1 - 1e-9), p["angles"]],
                      np.r_[0.0, 0.0, p["per_sr"]])
    pure = adjoint.Vsf(w["angles"], w["per_sr"])
    waves = Waves(slope_variance(stored.WAVES_WIND))
    data = HERE.parent / "examples" / "data" / "monte_carlo"
    rows = []
    with open(data / "waves_black_bottom.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            s = adjoint.Solution(
                [(float(r["depth_m"]), float(r["a"]),
                  float(r["bw"]) * pure + float(r["bp"]) * own)],
                float(r["sun_deg"]), N_WATER, [0.0], 0.0, waves=waves)
            made = s.results()
            got = float(made["lu"][0] / made["ed"][0])
            off = got - float(r["all_facets"])
            rows.append({**{k: r[k] for k in ("a", "bp", "bw", "depth_m",
                                              "sun_deg", "model")},
                         "adjoint_tool": f"{got:.6e}",
                         "monte_carlo": r["all_facets"],
                         "standard_error": r["all_facets_se"],
                         "z": f"{off / float(r['all_facets_se']):.2f}"})
    return rows


def _seed_task(seed):
    import monte_carlo_check as stored
    data = HERE.parent / "examples" / "data" / "monte_carlo"
    with open(data / "waves_black_bottom.csv", newline="") as fh:
        row = {**next(csv.DictReader(fh)), "albedo": 0.0}
    stored.SEED = seed                  # in this process alone
    return stored.run(row, jerlov.petzold_scattering("NUC 2240"),
                      stored.WAVES_WIND, "all")


def seeds(pool):
    """The first of question 5's runs again, with other seeds."""
    return [{"seed": k, "rrs": f"{v:.6e}", "standard_error": f"{e:.2e}"}
            for k, (v, e) in zip(range(1000, 1160, 10), pool.map(
                _seed_task, range(1000, 1160, 10)))]


def _stream_task(task):
    streams, sky, kind, w = task
    f = adjoint.problem_functions()[kind]
    return adjoint.Solution([(math.inf, 1 - w, w * f)], None if sky else 60.0,
                            N_WATER, [1.0, 5.0, 10.0], streams=streams,
                            waves=Waves(slope_variance(5.0))).results()


def directions(pool):
    """Check 6."""
    waters = list(itertools.product(("rayleigh", "table2"), (0.9, 0.2)))
    counts = (16, 24, 32, 48)
    tasks = [(n, sky, *w) for n in sorted({*counts, *(2 * n for n in counts)})
             for sky in (0, 1) for w in waters]
    made = dict(zip(tasks, pool.map(_stream_task, tasks)))
    rows = []
    for n, sky in itertools.product(counts, (0, 1)):
        rows.append({"streams": n, "light": "sky" if sky else "sun", **{
            q: "{:.2e}".format(max(float(np.max(np.abs(
                made[n, sky, *w][q] / made[2 * n, sky, *w][q] - 1)))
                for w in waters)) for q in sky_tool.QUANTITIES}})
    return rows


SHAKEN = Waves(slope_variance(5.0))


def _changed(change):
    made = adjoint._three_results(adjoint._three(change, waves=SHAKEN
                                                 ).results())
    return [v for _, v, _ in made] + views._over_ed(change, waves=SHAKEN)


def slopes(pool):
    """Check 7."""
    s = adjoint._three(waves=SHAKEN)
    made = adjoint._three_results(s.results())
    v, _, grads = views._over_ed(slopes=True, waves=SHAKEN)
    grads = [s.gradient(slope) for _, _, slope in made] + grads
    names = [name for name, _, _ in made] + [f"{t[0]:g} {t[1]:g}"
                                             for t in views.TOWARDS]
    steps = (-2, -1, 1, 2)
    tasks = [(what, where, m * h) for what, where, h in views.VIEW_CHANGES
             for m in steps]
    found = dict(zip(tasks, pool.map(_changed, tasks)))
    rows = []
    for what, where, h in views.VIEW_CHANGES:
        for j, name in enumerate(names):
            at = {m: found[what, where, m * h][j] for m in steps}
            diff = (8 * (at[1] - at[-1]) - (at[2] - at[-2])) / (12 * h)
            got = views._by_change(v, grads[j], what, where)
            rows.append({"result": name, "input": what,
                         "layer": "" if where is None else where + 1,
                         "adjoint": f"{got:.10e}", "difference":
                         f"{diff:.10e}", "rel": f"{got / diff - 1:.2e}"})
    return rows


# -- what the waves do -------------------------------------------------------------

WINDS = (0.0, 2.0, 5.0, 10.0, 15.0)         # 0 stands for a flat surface


def _deep(task):
    a, ratio, sun, wind = task
    function = views.phase.particles(views.mc.STATION, cut=False)
    layer = [(math.inf, a, views.mc.BW * views.phase.water()
              + ratio * a * function)]
    out = 180.0 - math.degrees(math.asin(
        math.sin(math.radians(views.SENSOR[0])) / N_WATER))
    r = views.Views(layer, sun, N_WATER, [0.0, 1.0 / a], [out],
                    [views.SENSOR[1]], keep=False, waves=Waves(
                        slope_variance(wind)) if wind else None).results()
    return {"a": a, "bp_over_a": ratio, "sun_deg": sun, "wind_m_s": wind,
            "kd_over_a": f"{math.log(r['ed'][0] / r['ed'][1]):.6f}",
            "rrs": f"{r['lu'][0] / r['ed'][0]:.6e}",
            "ratio_below": f"{r['radiance'][0, 0] / r['lu'][0]:.6f}"}


def deep_water(pool):
    return list(pool.map(_deep, itertools.product(
        (0.05, 0.2), (3.0, 30.0), (30.0, 60.0), WINDS)))


def timing():
    """Seconds, the best of three: the first time, which makes the surface's
    matrices, and after."""
    layers, albedo = adjoint.three_layers()
    rows = []
    for name in ("Ed, Eu, Eo and Lu", "one direction, upward"):
        first, after = [], []
        for _ in range(3):
            waves = Waves(slope_variance(5.0))
            for kept in (first, after):
                t0 = time.perf_counter()
                if name.startswith("Ed"):
                    adjoint.Solution(layers, 40.0, N_WATER, [0.0], albedo,
                                     waves=waves).results()
                else:
                    views.Views(layers, 40.0, N_WATER, [0.0], [140.0], [135.0],
                                albedo, waves=waves).results()
                kept.append(time.perf_counter() - t0)
        rows.append({"case": name, "first_s": f"{min(first):.3f}",
                     "after_s": f"{min(after):.3f}"})
    return rows


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"timing": lambda pool: timing(),
            "surface": lambda pool: surface_alone(),
            "flat": lambda pool: nearly_flat(),
            "problem5": lambda pool: problem_5(),
            "question5": lambda pool: question_5(), "seeds": seeds,
            "adjoint": slopes, "streams": directions, "deep": deep_water,
            "runs": monte_carlo}
    for name in argv[1:] or made:
        with cf.ProcessPoolExecutor(4) as pool:
            adjoint._write(out / f"waves_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
