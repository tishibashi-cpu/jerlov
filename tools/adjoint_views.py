"""Radiance in any direction from the solver with an adjoint,
tools/adjoint.py: DECISIONS.md sections 228 and 229.

    OPENBLAS_NUM_THREADS=1 python tools/adjoint_views.py OUT_DIR [CHECK]

``Views`` is the solver; the rest are the checks and the reports. The
radiance is a sum over m of cos(m phi) parts, each a ``adjoint.Solution``, plus
the beam scattered once, by the volume scattering function itself. A direction
is that of travel, as in jerlov.monte_carlo_light_field: the zenith angle is
below 90 degrees for light going down and above it for light going up, and
azimuth 0 is away from the sun.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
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
import adjoint_phase as phase  # noqa: E402
import adjoint_sky as sky_tool  # noqa: E402
import shallow_rrs_mc as mc  # noqa: E402

import jerlov  # noqa: E402

N_WATER = 1.34
TOGETHER = 12           # directions of single scattering in one system
NEAR_BEAM_DEG = 20.0    # left out of the checks: see section 228


class Views:
    """The light in the layers, as ``adjoint.Solution``, and its radiance in
    the directions ``zenith_deg``, ``azimuth_deg`` (one of each a direction).
    The sun's own beam is not in it. ``streams`` None is as there. Without ``keep`` the parts are let go,
    which saves memory, and there is no ``gradient``. ``waves`` is a
    ``adjoint_waves.Waves``, None a flat surface."""

    def __init__(self, layers, sun_zenith_deg, n_water, depths, zenith_deg,
                 azimuth_deg, albedo=None, streams=None, sky_share=0.0,
                 sky=adjoint.uniform_sky, keep=True, waves=None):
        zenith = np.radians(np.asarray(zenith_deg, dtype=float))
        phi = np.radians(np.asarray(azimuth_deg, dtype=float))
        if zenith.shape != phi.shape or zenith.ndim != 1:
            raise ValueError("a zenith angle and an azimuth for each direction")
        if not np.all((zenith >= 0) & (zenith <= math.pi)
                      & (np.abs(np.cos(zenith)) >= 1e-6)):
            raise ValueError("directions lie from 0 to 180 degrees, 90 not "
                             "among them")
        if sun_zenith_deg is None:
            sky_share = 1.0
        if streams is None:
            streams = adjoint.SKY_STREAMS if sky_share else adjoint.STREAMS
        self.depths = np.asarray(depths, dtype=float)
        self.up, self.phi = np.cos(zenith) < 0, phi
        plain = adjoint._Grid(streams, n_water, sun_zenith_deg)
        #: the beam's cosine in the water under a flat surface
        sun = plain.mu[plain.sun]
        # each cosine once; not one of the solver's own, where two rates of a
        # layer would be equal and its modes not independent
        size, self.which = np.unique(np.round(np.abs(np.cos(zenith)), 13),
                                     return_inverse=True)
        taken = plain.mu[:plain.side]
        if waves is not None:
            taken = np.r_[taken, waves.beams(plain.mu_air, n_water, 0)[0]]
        for i, mu in enumerate(size):
            while np.min(np.abs(taken - size[i])) < 1e-6:
                size[i] += -2e-6 if mu > 0.5 else 2e-6
        self.beam = sky_share < 1
        #: the angle from the beam to each direction, and to its mirror image
        #: in the surface
        side = np.sin(zenith) * math.sqrt(1 - sun ** 2) * np.cos(phi)
        self.angle = np.arccos(np.clip(np.cos(zenith) * sun + side, -1, 1))
        mirror = np.arccos(np.clip(-np.cos(zenith) * sun + side, -1, 1))
        kw = dict(streams=streams, sky_share=sky_share, sky=sky,
                  waves=waves)
        self.albedo = albedo
        dark = None if albedo is None else 0.0
        orders = 2 * streams if self.beam and sun < 1 else 1
        extra = {}
        # what the waves turn down has been scattered once by the function
        # itself too
        if waves is not None and self.beam and not np.all(self.up):
            asked = np.r_[size, plain.mu[:plain.n] * (1 - 3e-6)]
            extra = {"stand_ins": True}
        else:
            asked = size
        self.parts = []
        self.sum = np.zeros((self.depths.size, phi.size))
        for m in range(orders):
            if extra:
                extra["angles"] = ([None] * size.size
                                   + waves.stand_ins(plain, m))
            part = adjoint.Solution(
                layers, sun_zenith_deg, n_water, depths, dark if m else albedo,
                order=m, asked=asked, many=orders > 1, **extra, **kw)
            if keep or not m:
                self.parts.append(part)
            made = part.results()
            for i in range(phi.size):
                self.sum[:, i] += ((2 if m else 1) * math.cos(m * phi[i])
                                   * made[self._key(i, int(self.which[i]))])
        self.keep, self.mean = keep, self.parts[0]
        self.once = []
        if self.beam:
            self.angles = [(self.angle[i], mirror[i]) if not self.up[i]
                           else (mirror[i], self.angle[i])
                           for i in range(phi.size)]
            if waves is not None:
                # light turned down by the waves is with the parts
                self.angles = [(bool(up), *waves.turns(
                    plain.mu_air, n_water, z, p))
                    for up, z, p in zip(self.up, zenith, phi)]
            # without the sky, which the parts have
            kw["sky_share"], light = 0.0, 1 - sky_share
            # no direction feeds another here, so a few at a time
            for i in range(0, phi.size, TOGETHER):
                few = slice(i, i + TOGETHER)
                self.once.append(adjoint.Solution(
                    layers, sun_zenith_deg, n_water, depths, dark,
                    asked=size[self.which[few]], angles=self.angles[few],
                    alone=True, **kw))
            self.light = light

    def _key(self, i, index):
        return ("up" if self.up[i] else "down"), index

    def results(self):
        """``Solution.results`` and ``radiance``, (depths, directions)."""
        made = self.mean.results()
        out = {q: v for q, v in made.items() if isinstance(q, str)}
        out["radiance"] = self.sum + self._once()
        return out

    def _once(self):
        """What the beam scattered once adds to the radiance."""
        out = np.zeros((self.depths.size, self.phi.size))
        for k, part in enumerate(self.once):
            r = part.results()
            for i in range(k * TOGETHER, min((k + 1) * TOGETHER,
                                             self.phi.size)):
                out[:, i] = self.light * r[self._key(i, i % TOGETHER)]
        return out

    def gradient(self, slopes):
        """``Solution.gradient`` for a result J of ``results``, the slope by
        ``radiance`` an array of the same shape. ``once`` holds dJ by the
        volume scattering function's value at the angles ``self.angles`` of
        single scattering, (layers, directions, down and up); with waves it is
        only in ``at``, as ``Solution.gradient`` has it."""
        if not self.keep:
            raise ValueError("the parts were not kept")
        slopes = dict(slopes)
        wanted = np.asarray(slopes.pop("radiance", np.zeros(
            (self.depths.size, self.phi.size))), dtype=float)
        out = None
        for m, part in enumerate(self.parts):
            mine = {} if m else dict(slopes)
            for i, phi in enumerate(self.phi):
                key = self._key(i, int(self.which[i]))
                mine[key] = (mine.get(key, 0.0) + (2 if m else 1)
                             * math.cos(m * phi) * wanted[:, i])
            g = part.gradient(mine)
            if m == 0:
                out = g
            else:
                for q in ("a", "moments", "sky_share"):
                    out[q] = out[q] + g[q]
                out["at"] = out["at"] + g["at"]
        flat = out.pop("singles", None) is not None
        layers = out["a"].size
        out["once"] = np.zeros((layers, self.phi.size, 2))
        for k, part in enumerate(self.once):
            some = range(k * TOGETHER, min((k + 1) * TOGETHER, self.phi.size))
            g = part.gradient({self._key(i, i % TOGETHER):
                               self.light * wanted[:, i] for i in some})
            for q in ("a", "moments"):
                out[q] = out[q] + g[q]
            out["at"] = out["at"] + g["at"]
            if flat:
                out["once"][:, some] = g["singles"][:, 1:].reshape(
                    layers, -1, 2)
        if self.once:
            out["sky_share"] -= float(np.sum(wanted * self._once())
                                      / self.light)
        return out

    def by_vsf(self, gradient, layer, change):
        """dJ by adding ``change``, a Vsf, to a layer's."""
        return adjoint.by_vsf(gradient, layer, change)


# -- the checks of section 228 ---------------------------------------------------

def _row(check, case, got, want):
    return {"check": check, "case": case, "got": f"{got:.10e}",
            "want": f"{want:.10e}", "rel": f"{got / want - 1:.2e}"}


def h_function(psi, mu, points=400):
    """Chandrasekhar's H for a characteristic function ``psi`` of the cosine,
    at the cosines ``mu``, iterated as ``adjoint.h_function``."""
    t, g = np.polynomial.legendre.leggauss(points)
    x, g = (t + 1) / 2, g / 2
    f, h = g * psi(x) * x, np.ones(points)
    root = math.sqrt(1 - 2 * float(np.sum(g * psi(x))))
    for _ in range(500):
        h = 1 / (root + (1 / (x[:, None] + x)) @ (f * h))
    return np.array([1 / (root + np.sum(f * h / (m + x))) for m in mu])


def closed_forms():
    """Check 1. The radiance's cos(m phi) part has one Legendre function in
    each case, so that it is separable: 2.5 w B_2 times the associated
    function squared is twice what w is for isotropic scattering."""
    psi = np.linspace(0.0, math.pi, 4001)
    rayleigh = adjoint.Vsf(psi, 3 / (16 * math.pi) * (1 + np.cos(psi) ** 2),
                           adjoint.ORDER)
    around = np.arange(8) * 45.0
    rows = []
    for w, sun in itertools.product((0.5, 0.9), (30.0, 60.0)):
        mu0 = math.cos(math.radians(sun))
        for out in (0.0, 40.0, 70.0):
            mu = math.cos(math.radians(out))
            case = f"albedo {w:g} sun {sun:g} out {out:g}"
            made = {}
            for name, function in (("isotropic", adjoint.isotropic()),
                                   ("rayleigh", rayleigh)):
                made[name] = Views([(math.inf, 1 - w, w * function)], sun, 1.0,
                                   [0.0], np.full(8, 180.0 - out),
                                   around).results()["radiance"][0]
            h = h_function(lambda x: np.full_like(x, w / 2), (mu, mu0))
            want = w / (4 * math.pi) / (mu + mu0) * h[0] * h[1]
            for k in (1, 3):
                rows.append(_row("isotropic", f"{case} azimuth {45 * k}",
                                 made["isotropic"][k], want))
            if out == 0:
                continue
            for m in (1, 2):
                got = 2 * np.mean(made["rayleigh"]
                                  * np.cos(m * np.radians(around)))

                def part(x):
                    return adjoint.legendre(2, x, m)[2]

                k = 2.5 * w / 10                # B_2 = 1 / 10
                h = h_function(lambda x: k * part(x) ** 2, (mu, mu0))
                want = (2 * k * float(part(-mu) * part(mu0)) / (2 * math.pi)
                        / (mu + mu0) * h[0] * h[1])
                rows.append(_row(f"rayleigh cos({m} phi)", case, got, want))
    return rows


def _upward(points, azimuths):
    """Directions over the upward half: cosines by Gauss-Legendre on either
    side of total reflection, and their weights."""
    t, w = np.polynomial.legendre.leggauss(points)
    edge = math.sqrt(1 - 1 / N_WATER ** 2)
    x = np.r_[(t + 1) / 2 * edge, edge + (t + 1) / 2 * (1 - edge)]
    w = np.r_[w / 2 * edge, w / 2 * (1 - edge)]
    zenith = np.repeat(180 - np.degrees(np.arccos(x)), azimuths)
    return x, w, zenith, np.tile(np.arange(azimuths) * 360 / azimuths, x.size)


def within():
    """Check 2."""
    layers, albedo = adjoint.three_layers()
    depths = [0.0, 5.0]
    x, w, zenith, phi = _upward(12, 72)
    r = Views(layers, 40.0, N_WATER, depths, np.r_[180.0, zenith],
              np.r_[0.0, phi], albedo).results()
    rows = [_row("straight up", f"{z:g} m", r["radiance"][i, 0], r["lu"][i])
            for i, z in enumerate(depths)]
    mean = r["radiance"][:, 1:].reshape(2, x.size, -1).mean(axis=2)
    for q, factor in (("eu", x), ("eou", 1.0)):
        for i, z in enumerate(depths):
            rows.append(_row("over the upward half", f"{q} {z:g} m",
                             2 * math.pi * float(mean[i] @ (w * factor)),
                             r[q][i]))
    r = Views(layers, 0.0, N_WATER, depths, [140.0] * 3 + [30.0] * 3,
              [0.0, 70.0, 180.0] * 2, albedo).results()["radiance"]
    for i, z in enumerate(depths):
        for j in (1, 2, 4, 5):
            rows.append(_row("sun overhead", f"{z:g} m direction {j}",
                             r[i, j], r[i, j - j % 3]))
    return rows


def reciprocity():
    """Check 3."""
    f = adjoint.problem_functions()["table2"]
    rows = []
    for w, (one, two), phi in itertools.product(
            (0.2, 0.9), ((10.0, 70.0), (30.0, 50.0)), (0.0, 60.0, 180.0)):
        got, want = (Views([(math.inf, 1 - w, w * f)], sun, 1.0, [0.0],
                           [180.0 - out], [phi]).results()["radiance"][0, 0]
                     for sun, out in ((one, two), (two, one)))
        rows.append(_row("reciprocity", f"albedo {w:g} {one:g} and {two:g} "
                         f"azimuth {phi:g}", got, want))
    return rows


CHECK_STREAMS = (16, 24, 32, 48)
CHECK_DEPTHS = (1.0, 5.0)


def _stream_task(task):
    (number, w), streams = task
    import mobley1993_benchmark as bench
    spec = bench.PROBLEMS[number, w]
    f = adjoint.problem_functions()[spec["phase"]]
    zenith, phi = np.meshgrid([z for z in range(10, 180, 10) if z != 90],
                              [0.0, 90.0, 180.0], indexing="ij")
    v = Views([(math.inf, 1 - w, w * f)], spec["sun"], bench.N_WATER,
              CHECK_DEPTHS, zenith.ravel(), phi.ravel(), streams=streams, keep=False)
    return v.results()["radiance"], np.degrees(v.angle), zenith.ravel()


def directions(pool):
    """Check 5."""
    import mobley1993_benchmark as bench
    waters = [k for k in bench.PROBLEMS if k[0] in (1, 2)]
    counts = sorted({*CHECK_STREAMS, *(2 * n for n in CHECK_STREAMS)},
                    reverse=True)
    tasks = [(k, n) for n in counts for k in waters]
    made = dict(zip(tasks, pool.map(_stream_task, tasks)))
    rows = []
    for n, k in itertools.product(CHECK_STREAMS, waters):
        one, angle, zenith = made[k, n]
        off = np.max(np.abs(one / made[k, 2 * n][0] - 1), axis=0)
        far = angle > NEAR_BEAM_DEG
        rows.append({"streams": n, "problem": k[0], "omega0": k[1],
                     "up": f"{off[zenith > 90].max():.2e}",
                     "down": f"{off[far & (zenith < 90)].max():.2e}",
                     "near_beam": f"{off[~far].max():.2e}"})
    return rows


TOWARDS = ((140.0, 135.0, 0, 0), (50.0, 90.0, 2, 2))   # zenith, azimuth,
#                                               the depth's index, Ed's
VIEW_CHANGES = [(k, i, 1e-3 if isinstance(k, str) else 1e-4) for i in range(3)
                for k in ("a", "b", *adjoint.BUMPS)] + [("albedo", None, 1e-3)]


def _over_ed(change=None, streams=16, slopes=False, waves=None):
    layers, albedo = adjoint.three_layers(change)
    v = Views(layers, 40.0, N_WATER, [0.0, 0.5, 2.0, 5.0],
              [t[0] for t in TOWARDS], [t[1] for t in TOWARDS], albedo,
              streams=streams, waves=waves)
    r = v.results()
    made = [r["radiance"][i, j] / r["ed"][i]
            for j, (_, _, i, _) in enumerate(TOWARDS)]
    if not slopes:
        return made
    grads = []
    for j, (_, _, i, _) in enumerate(TOWARDS):
        by = np.zeros((4, len(TOWARDS)))
        by[i, j] = 1 / r["ed"][i]
        grads.append(v.gradient({"radiance": by, "ed": -np.eye(4)[i]
                                 * made[j] / r["ed"][i]}))
    return v, made, grads


def _by_change(v, grad, what, where):
    if what == "albedo":
        return grad["albedo"]
    if what == "a":
        return grad["a"][where]
    vsf = adjoint.three_layers()[0][where][2]
    return v.by_vsf(grad, where, (1 / vsf.moments[0]) * vsf if what == "b"
                    else adjoint.bump(what))


def slopes(pool):
    """Check 6."""
    v, _, grads = _over_ed(slopes=True)
    steps = (-2, -1, 1, 2)
    tasks = [(what, where, m * h) for what, where, h in VIEW_CHANGES
             for m in steps]
    made = dict(zip(tasks, pool.map(_over_ed, tasks)))
    rows = []
    for what, where, h in VIEW_CHANGES:
        for j, (zenith, azimuth, _, _) in enumerate(TOWARDS):
            at = {m: made[what, where, m * h][j] for m in steps}
            diff = (8 * (at[1] - at[-1]) - (at[2] - at[-2])) / (12 * h)
            got = _by_change(v, grads[j], what, where)
            rows.append({"direction": f"{zenith:g} {azimuth:g}", "input": what,
                         "layer": "" if where is None else where + 1,
                         "adjoint": f"{got:.10e}", "difference":
                         f"{diff:.10e}", "rel": f"{got / diff - 1:.2e}"})
    return rows


SKY_ZENITHS = (100.0, 120.0, 140.0, 160.0, 175.0)


def _one_sun(cosine, azimuths=24):
    layers, albedo = adjoint.three_layers()
    zenith = np.repeat(SKY_ZENITHS, azimuths)
    phi = np.tile(np.arange(azimuths) * 360 / azimuths, len(SKY_ZENITHS))
    r = Views(layers, math.degrees(math.acos(cosine)), N_WATER, [0.0, 2.0],
              zenith, phi, albedo).results()["radiance"]
    return r.reshape(2, len(SKY_ZENITHS), azimuths).mean(axis=2)


def many_suns(pool, points=60):
    """Check 7."""
    t, w = np.polynomial.legendre.leggauss(points)
    x, w = (t + 1) / 2, w / 2
    want = sum(2 * v * c * r for v, c, r in zip(w, x, pool.map(_one_sun, x)))
    layers, albedo = adjoint.three_layers()
    got = Views(layers, None, N_WATER, [0.0, 2.0], SKY_ZENITHS,
                [0.0] * len(SKY_ZENITHS), albedo).results()["radiance"]
    return [_row("many suns", f"{z:g} m zenith {a:g}", got[i, j], want[i, j])
            for i, z in enumerate((0.0, 2.0))
            for j, a in enumerate(SKY_ZENITHS)]


#: Check 4.
SUN, DEPTHS, BATCHES, SEED = 40.0, (1.0, 4.0), 20, 2280
D_ZENITH, D_AZIMUTH = 10.0, 30.0


def _cells_run(task):
    (a, b), batch = task
    r = jerlov.monte_carlo_light_field(
        a, b, sky_tool.WAVELENGTH_NM, pure_water_b=0.002, salinity_psu=35.0,
        phase_function=jerlov.mobley2002_fournier_forand(sky_tool.SHARE),
        cut_deg=sky_tool.CUT_DEG, refractive_index=N_WATER,
        sun_zenith_deg=SUN, depth_m=math.inf, bottom_albedo=None,
        depths_m=list(DEPTHS), slab_m=0.1, zenith_step_deg=D_ZENITH,
        azimuth_step_deg=D_AZIMUTH, photons=500_000, batches=2,
        seed=SEED + 2 * batch, wind="flat", polarisation=None)
    return r.radiance


def _cells(points=(6, 3), sun=SUN):
    """Directions within the cells, their weights in a cell, and the least
    angle from the beam to each cell."""
    t, w = np.polynomial.legendre.leggauss(points[0])
    s, u = np.polynomial.legendre.leggauss(points[1])
    edge = np.cos(np.radians(np.arange(0.0, 180.0 + D_ZENITH, D_ZENITH)))
    x = (edge[:-1, None] + edge[1:, None]) / 2 \
        + (edge[1:, None] - edge[:-1, None]) / 2 * t
    az = (np.arange(0.0, 180.0, D_AZIMUTH)[:, None]
          + D_AZIMUTH * (s + 1) / 2)
    n, m = x.shape[0], az.shape[0]
    zenith = np.degrees(np.arccos(x))
    zenith = np.broadcast_to(zenith[:, None, :, None],
                             (n, m, *points)).ravel()
    phi = np.broadcast_to(az[None, :, None, :], (n, m, *points)).ravel()
    mu = math.sqrt(1 - math.sin(math.radians(sun)) ** 2 / N_WATER ** 2)
    fine_z = np.radians(np.linspace(0, D_ZENITH, 11)
                        + np.arange(n)[:, None] * D_ZENITH)
    fine_a = np.radians(np.linspace(0, D_AZIMUTH, 31)
                        + np.arange(m)[:, None] * D_AZIMUTH)
    cosine = (np.cos(fine_z)[:, None, :, None] * mu
              + np.sin(fine_z)[:, None, :, None] * math.sqrt(1 - mu ** 2)
              * np.cos(fine_a)[None, :, None, :])
    least = np.degrees(np.arccos(np.clip(cosine, -1, 1))).min(axis=(2, 3))
    return zenith, phi, np.outer(w, u).ravel() / 4, least


def cells(pool, runs=None):
    """Check 4: each batch is two of the function's, half as large. ``runs``
    are rows of a file made before, whose Monte Carlo is then taken."""
    zenith, phi, weight, least = _cells()
    size = (len(sky_tool.WATERS), len(DEPTHS), *least.shape)
    if runs is None:
        tasks = [(w, k) for w in sky_tool.WATERS for k in range(BATCHES)]
        batch = np.array(list(pool.map(_cells_run, tasks))).reshape(
            size[0], BATCHES, *size[1:])
        mean = batch.mean(axis=1)
        se = batch.std(axis=1, ddof=1) / math.sqrt(BATCHES)
    else:
        mean, se = (np.array([float(r[k]) for r in runs]).reshape(size)
                    for k in ("monte_carlo", "standard_error"))
    pure, own = sky_tool.functions()
    rows = []
    for i, (a, b) in enumerate(sky_tool.WATERS):
        got = Views([(math.inf, a, 0.002 * pure + (b - 0.002) * own)], SUN,
                    N_WATER, DEPTHS, zenith, phi).results()["radiance"]
        got = got.reshape(len(DEPTHS), *least.shape, -1) @ weight
        for k, j, m in np.ndindex(got.shape):
            # z from the figures as they are written
            one, two, three = (f"{got[k, j, m]:.6e}", f"{mean[i, k, j, m]:.6e}",
                               f"{se[i, k, j, m]:.2e}")
            rows.append({
                "a": a, "b": b, "depth_m": DEPTHS[k],
                "zenith_from": D_ZENITH * j, "azimuth_from": D_AZIMUTH * m,
                "from_beam_deg": f"{least[j, m]:.1f}",
                "adjoint_tool": one, "monte_carlo": two,
                "standard_error": three,
                "z": f"{(float(one) - float(two)) / float(three):.2f}"})
    return rows


# -- what the direction does ------------------------------------------------------

SENSOR = (40.0, 135.0)          # in air, from straight down and from the sun
PARTS = ("to_10", "to_90", "to_180", "single")


def sensor():
    """The light leaving the sea towards the sensor over that straight up, in
    the deep waters of section 227, and how the logarithm of that ratio
    answers to that of the particles' function by angle, a held."""
    function = phase.particles(mc.STATION, cut=False)
    out = 180.0 - math.degrees(math.asin(math.sin(math.radians(SENSOR[0]))
                                         / N_WATER))
    through = [1 - float(adjoint.fresnel(math.cos(math.radians(z)), 1.0,
                                         N_WATER)) for z in (SENSOR[0], 0.0)]
    edges = np.radians([0.0, 10.0, 90.0, 180.0])
    t, w = np.polynomial.legendre.leggauss(300)
    rows = []
    for a, ratio, sun in itertools.product((0.05, 0.2), (3.0, 30.0),
                                           (30.0, 60.0)):
        bp = ratio * a * function
        v = Views([(math.inf, a, mc.BW * phase.water() + bp)], sun, N_WATER,
                  [0.0], [out], [SENSOR[1]])
        r = v.results()
        lu, up = r["radiance"][0, 0], r["lu"][0]
        g = v.gradient({"radiance": [[1 / lu]], "lu": [-1 / up]})
        parts = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            # even in the logarithm, for the peak
            x = np.exp((math.log(hi / max(lo, 1e-6)) * (t + 1) / 2)
                       + math.log(max(lo, 1e-6)))
            value = sum(f * np.interp(x, p, q) for f, p, q, _ in bp.parts)
            k = adjoint.kernel(g, 0, np.degrees(x))
            parts.append(float(np.sum(w / 2 * math.log(hi / max(lo, 1e-6)) * x
                                      * k * value * 2 * math.pi * np.sin(x))))
        parts.append(sum(g["once"][0, 0, j] * bp.at(angle)
                         for j, angle in enumerate(v.angles[0]))
                     + g["single"][0] * bp.at(v.mean.grid.single))
        rows.append({"a": a, "bp_over_a": ratio, "sun_deg": sun,
                     "ratio_below": f"{lu / up:.6f}",
                     "ratio_above": f"{lu / up * through[0] / through[1]:.6f}",
                     "single_deg": f"{math.degrees(v.angle[0]):.2f}",
                     "single_nadir_deg":
                     f"{math.degrees(v.mean.grid.single):.2f}",
                     **{q: f"{p:.6f}" for q, p in zip(PARTS, parts)}})
    return rows


def timing():
    """Seconds, the best of three, on one thread if the caller says so."""
    rows = []
    f = adjoint.problem_functions()
    for name, water, albedo in (
            ("one layer", [(math.inf, 0.1, 0.9 * f["table2"])], None),
            ("three layers", *adjoint.three_layers())):
        solve, slope = [], []
        for _ in range(3):
            t0 = time.perf_counter()
            v = Views(water, 40.0, N_WATER, [0.0], [140.0], [135.0], albedo)
            r = v.results()
            t1 = time.perf_counter()
            v.gradient({"radiance": 1 / r["radiance"]})
            solve.append(t1 - t0)
            slope.append(time.perf_counter() - t1)
        rows.append({"case": name, "solution_s": f"{min(solve):.3f}",
                     "gradient_s": f"{min(slope):.3f}"})
    return rows


def main(argv):
    if len(argv) not in (1, 2):
        raise SystemExit(__doc__)
    out = pathlib.Path(argv[0])
    made = {"timing": lambda pool: timing(),
            "closed": lambda pool: closed_forms() + within() + reciprocity(),
            "adjoint": slopes, "suns": many_suns,
            "sensor": lambda pool: sensor(),
            "streams": directions, "cells": cells}
    for name in argv[1:] or made:
        with cf.ProcessPoolExecutor(4) as pool:
            adjoint._write(out / f"views_{name}.csv", made[name](pool))


if __name__ == "__main__":
    main(sys.argv[1:])
