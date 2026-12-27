"""Large soft spheroids, every direction: the volume integral equation for
the field inside, solved on a grid by FFT. DECISIONS.md sections 196,
197, 200, 201, 218 and 220.

The field inside, E = E_inc + (I + grad div) g * ((m^2 - 1) E), holds the
light reflected inside the particle that tools/forward_wave.py leaves out.
The shape is put on the grid by its Fourier transform, cut at the grid's
highest frequency, so about five points a wavelength are enough. The
convolution takes the Green's function cut off beyond the particle's
diameter (the idea of Vico, Greengard and Ferrando 2016), its cut averaged
over a range of radii. The far field is the volume integral over the
solution. The jump of the normal field at the surface is smoothed over a
step, so the method is for indices not far from 1: checked to 1.2, and with a
step of 0.9375 in place of 1.25 to 1.53 + 0.008i (section 220).

The equation is solved by BiCGStab. Each step first undoes the scattering as
if the medium inside had no end, where the answer is known in closed form;
without that the products needed at an index of 1.2 grow until it does not
converge (section 200).

Lengths are in units of the wavelength in the medium divided by 2 pi
(k = 1), the time factor is exp(-i omega t), m = n + ik with k >= 0 for
absorption, and the aspect ratio eps = a / b is the semi-axis across the
axis of symmetry over the one along it, as in tools/tmatrix.py. Light goes
along z; the axis is tilted from z in the x-z plane.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import concurrent.futures as cf
import math
import pathlib

import numpy as np

import forward_wave
import pgoh
import tmatrix

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "large"

STEP = 1.25            # in units of 1/k: 5 points a wavelength;
                       # MINERAL needs 0.9375 (section 220)
SKIN = 2.5             # the unknowns reach this far outside the particle
MARGIN = 16.0          # the range of radii over which g is cut off
RESIDUAL = 1e-4
THREADS = 4
BANDS = forward_wave.BANDS


def _cuts(n, parts=4 * THREADS):
    c = np.unique(np.linspace(0, n, parts + 1).astype(int))
    return list(zip(c[:-1], c[1:], strict=True))


def _along(v, axis):
    """The vector v as an array that varies along one axis of three."""
    return v.reshape([-1 if i == axis else 1 for i in range(3)])


def shape(semi, tilt, n, step):
    """The spheroid on the grid, 1 inside and 0 outside, without the
    frequencies the grid cannot hold."""
    a, b = semi
    c, s = math.cos(tilt), math.sin(tilt)
    px, py, pz = (_along(2 * math.pi * np.fft.fftfreq(k, step), i)
                  for i, k in enumerate(n))
    # the transform of a ball, on the axes that make the spheroid one
    q2 = ((a * (px * c - pz * s)) ** 2 + (a * py) ** 2
          + (b * (px * s + pz * c)) ** 2)
    q = np.sqrt(q2)
    small = q < 0.05
    q[small] = 1.0
    f = (np.sin(q) - q * np.cos(q)) / q ** 3
    f[small] = 1 / 3 - q2[small] / 30
    del q, q2, small
    f = f * (4 * math.pi * a * a * b / step ** 3)
    for i, k in enumerate(n):                  # the centre at index k // 2
        f = f * _along(np.exp(-2j * math.pi * np.fft.fftfreq(k)
                              * (k // 2)), i)
    return np.fft.ifftn(f).real.astype(np.float32)


def cut_green(p, r0, r1, nodes=60, m=1.0):
    """The Fourier transform of exp(imr) / (4 pi r), cut off at a radius
    averaged from r0 to r1 with a smooth weight, at frequencies p."""
    t, w = (np.asarray(v) for v in tmatrix.gauss_legendre(nodes))
    w = w * (1 - t * t) ** 4
    w = w / w.sum()
    p = np.array(p, dtype=float)
    p[p < 1e-6] = 1e-6
    near = abs(p - m) < 1e-6                   # a removable singularity
    p[near] = complex(m).real + 1e-6
    total = np.zeros(p.shape, complex)
    for r, wr in zip((r0 + r1) / 2 + t * (r1 - r0) / 2, w, strict=True):
        total += wr * (1 - np.exp(1j * m * r)
                       * (np.cos(p * r) - 1j * m * np.sin(p * r) / p))
    return total / (p * p - m * m)


class Particle:
    """The grid, the shape and the convolution for one orientation."""

    def __init__(self, semi, m, tilt=0.0, step=STEP, skin=SKIN,
                 margin=MARGIN):
        a, b = semi
        c, s = math.cos(tilt), math.sin(tilt)
        self.m2 = complex(m) ** 2 - 1
        self.step = step
        half = (math.hypot(a * c, b * s), a, math.hypot(a * s, b * c))
        reach = 2 * max(a, b) + 2 * skin
        size = forward_wave._fft_size
        self.n = [size(math.ceil((2 * h + 2 * skin + 4) / step))
                  for h in half]
        self.pad = [size(math.ceil((2 * h + 2 * skin + reach + margin)
                                   / step)) for h in half]
        self.x = [(np.arange(k) - k // 2) * step for k in self.n]
        x, y, z = (_along(v, i) for i, v in enumerate(self.x))
        self.mask = (((x * c - z * s) / (a + skin)) ** 2
                     + (y / (a + skin)) ** 2
                     + ((x * s + z * c) / (b + skin)) ** 2) <= 1
        self.inside = shape(semi, tilt, self.n, step)[self.mask]
        self.start = np.concatenate(
            [[0], np.cumsum(self.mask.sum(axis=(1, 2)))])
        self.incident = np.broadcast_to(
            np.exp(1j * z).astype(np.complex64), self.n)[self.mask]
        self.p = [2 * math.pi * np.fft.fftfreq(k, step).astype(np.float32)
                  for k in self.pad]
        top = math.sqrt(3) * math.pi / step * 1.001
        p = np.linspace(0, top, int(top * reach / 0.01))
        self.table, self.inner = (
            cut_green(p, reach, reach + margin, m=v).astype(np.complex64)
            for v in (1.0, complex(m)))
        self.per = np.float32((len(self.table) - 1) / top)
        self.pool = cf.ThreadPoolExecutor(THREADS)

    def _each(self, fn, n, parts=4 * THREADS):
        list(self.pool.map(lambda c: fn(*c), _cuts(n, parts)))

    def undone(self, field):
        """What (I - scattered) would take to the given field in an endless
        medium of index m: an approximate inverse, wrong at the surface
        only (DECISIONS.md section 200)."""
        out = self.scattered(field, self.inner, 1 / (self.m2 + 1))
        out += field
        return out

    def scattered(self, field, table=None, share=1.0):
        """(I + share grad div) g * ((m^2 - 1) field), at the unknowns; g
        in free space unless its table is given."""
        table = self.table if table is None else table
        share = np.complex64(share)
        n, pad, p = self.n, self.pad, self.p
        # the transform along x first; y and z are padded slice by slice
        w = np.zeros((3, pad[0], n[1], n[2]), np.complex64)
        weight = (self.inside * self.m2).astype(np.complex64)

        def spread(i0, i1):
            for i in range(i0, i1):
                at = slice(self.start[i], self.start[i + 1])
                for q in range(3):
                    w[q, i][self.mask[i]] = weight[at] * field[q, at]

        def along_x(fft):
            def go(j0, j1):
                for q in range(3):
                    w[q, :, j0:j1] = fft(w[q, :, j0:j1], axis=0)
            return go

        def convolve(i0, i1):
            py, pz = p[1][:, None], p[2][None, :]
            for i in range(i0, i1):
                px = p[0][i]
                f = [np.fft.fft(np.fft.fft(w[q, i], n=pad[2], axis=1)
                                .astype(np.complex64), n=pad[1], axis=0)
                     .astype(np.complex64) for q in range(3)]
                at = np.sqrt(px * px + py * py + pz * pz) * self.per
                k = at.astype(np.int32)
                at -= k
                g = table[k] * (1 - at) + table[k + 1] * at
                div = (px * f[0] + py * f[1] + pz * f[2]) * share
                for q, pq in enumerate((px, py, pz)):
                    v = np.fft.ifft((f[q] - pq * div) * g, axis=0)[:n[1]]
                    w[q, i] = np.fft.ifft(v, axis=1)[:, :n[2]]

        out = np.empty_like(field)

        def gather(i0, i1):
            for i in range(i0, i1):
                at = slice(self.start[i], self.start[i + 1])
                for q in range(3):
                    out[q, at] = w[q, i][self.mask[i]]

        self._each(spread, n[0])
        self._each(along_x(np.fft.fft), n[1])
        self._each(convolve, pad[0], 8 * THREADS)
        self._each(along_x(np.fft.ifft), n[1])
        self._each(gather, n[0])
        return out

    def solve(self, pol=0, residual=RESIDUAL, most=600, log=None,
              plain=False):
        """The field inside for light polarised along x (pol 0) or y (1),
        by BiCGStab after undone (plain: without it), the products with
        either operator and the residual."""
        ahead = (lambda u: u) if plain else self.undone
        count = len(self.inside)

        def dot(u, v):
            return complex(sum(np.vdot(u[q, i:j], v[q, i:j])
                               for q in range(3) for i, j in _cuts(count, 64)))

        def add(u, factor, v):
            for q in range(3):
                for i, j in _cuts(count, 64):
                    u[q, i:j] += np.complex64(factor) * v[q, i:j]

        def left(u):
            out = self.scattered(u)
            np.subtract(u, out, out=out)
            return out

        r = np.zeros((3, count), np.complex64)
        r[pol] = self.incident
        r = self.scattered(r)                  # unknown: the scattered field
        first = math.sqrt(dot(r, r).real)
        field = np.zeros_like(r)
        shadow, p = r.copy(), r.copy()
        rho, products = dot(shadow, r), 0
        while products < most:
            q = ahead(p)
            v = left(q)
            alpha = rho / dot(shadow, v)
            add(field, alpha, q)
            add(r, -alpha, v)
            q = ahead(r)
            t = left(q)
            omega = dot(t, r) / dot(t, t).real
            add(field, omega, q)
            add(r, -omega, t)
            del t, q
            products += 2 if plain else 4
            rel = math.sqrt(dot(r, r).real) / first
            if log:
                log(f"{products} {rel:.2e}")
            if rel < residual:
                break
            rho, old = dot(shadow, r), rho
            add(p, -omega, v)
            del v
            p *= np.complex64(rho / old * alpha / omega)
            p += r
        else:
            raise RuntimeError(f"residual {rel:.1e} after {products}")
        field[pol] += self.incident
        return field, products, rel

    def amplitudes(self, field, finer=2):
        """The volume integral in every direction, a half space at a time:
        its axis and sign, the directions d (three arrays), the integral
        (three components, the radial one still in), the weight of each
        direction in an integral over the sphere, each direction being
        shared among the axes, and where the directions are real."""
        n, step = self.n, self.step
        source = np.zeros([3, *n], np.complex64)
        for q in range(3):
            source[q][self.mask] = field[q] * self.inside * self.m2
        for axis in range(3):
            o = [i for i in range(3) if i != axis]
            k = [forward_wave._fft_size(finer * n[i]) for i in o]
            qa, qb = (2 * math.pi * np.fft.fftfreq(j, step) for j in k)
            q2 = qa[:, None] ** 2 + qb[None, :] ** 2
            away = q2 < 1
            along = np.sqrt(np.where(away, 1 - q2, 0.0))

            def planes(i0, i1, axis=axis, k=k, along=along):
                acc = np.zeros((3, 2, *k), complex)
                for i in range(i0, i1):
                    turn = np.exp(-1j * along * self.x[axis][i])
                    for q in range(3):
                        f = np.fft.fft2(source[q].take(i, axis=axis), s=k)
                        acc[q, 0] += f * turn
                        acc[q, 1] += f * np.conj(turn)
                return acc

            amp = sum(self.pool.map(lambda c, f=planes: f(*c),
                                    _cuts(n[axis], THREADS)))
            amp *= step ** 3 / (4 * math.pi)
            for side, sign in enumerate((1, -1)):
                d = [along] * 3
                d[axis] = sign * along
                d[o[0]] = np.broadcast_to(qa[:, None], q2.shape)
                d[o[1]] = np.broadcast_to(qb[None, :], q2.shape)
                # this axis's share of the direction, smooth to the rim
                share = along ** 3 / np.maximum(sum(v ** 4 for v in d), 1e-30)
                yield (axis, sign, d, amp[:, side],
                       share * abs(qa[1] * qb[1]), away)

    def matrix(self, fields, mu, finer=4, nphi=None):
        """C_ext, C_abs and the scattering matrix (F11, F12, F22, F33, F34
        and F44, the mean of F11 over the sphere times 4 pi being C_sca,
        F34 in the package's sign) of one orientation turned about the
        light, at the cosines mu, from the fields for both polarisations.
        The integral is taken at each direction from the grid of directions
        by Lagrange's polynomial through six points a side, so that the
        strong forward light does not reach the weak backward."""
        mu = np.asarray(mu, dtype=float)
        if nphi is None:
            nphi = 4 * (int(max(self.n) * self.step / 2) // 2 + 4)
        phi = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
        sin = np.sqrt(1 - mu * mu)[:, None]
        cp, sp = np.cos(phi)[None, :], np.sin(phi)[None, :]
        d = np.stack([sin * cp, sin * sp,
                      np.broadcast_to(mu[:, None], (len(mu), nphi))])
        main = np.argmax(abs(d), axis=0)
        amp = np.zeros((2, 3, len(mu), nphi), complex)
        cext = 0.0
        for two in zip(*(self.amplitudes(f, finer) for f in fields),
                       strict=True):
            axis, sign = two[0][:2]
            if axis == 2 and sign == 1:
                cext = 2 * math.pi * float(
                    (two[0][3][0] + two[1][3][1])[0, 0].imag)
            here = np.nonzero((main == axis) & (d[axis] * sign > 0))
            across = [o for o in range(3) if o != axis]
            near = [_nodes(d[o][here], two[0][3].shape[1 + i], self.step)
                    for i, o in enumerate(across)]
            # phases from the particle's centre, not from the grid's corner
            turn = [np.exp(2j * math.pi * np.fft.fftfreq(two[0][3].shape[
                1 + i]) * (self.n[o] // 2)) for i, o in enumerate(across)]
            for pol, (_, _, _, f, _, _) in enumerate(two):
                f = f * turn[0][:, None] * turn[1]
                total = 0.0
                for ia, wa in zip(*near[0], strict=True):
                    row = 0.0
                    for ib, wb in zip(*near[1], strict=True):
                        row = row + wb * f[:, ia, ib]
                    total = total + wa * row
                amp[pol][:, here[0], here[1]] = total
        # the light in and out along the scattering plane and across it
        into = (cp * amp[0] + sp * amp[1], cp * amp[1] - sp * amp[0])
        pp, ps = (mu[:, None] * (cp * v[0] + sp * v[1]) - sin * v[2]
                  for v in into)
        xp, ss = (cp * v[1] - sp * v[0] for v in into)
        i_pp, i_ps, i_xp, i_ss = (abs(v) ** 2 for v in (pp, ps, xp, ss))
        c, x = pp * np.conj(ss), ps * np.conj(xp)
        elements = ((i_pp + i_ps + i_xp + i_ss) / 2,
                    (i_pp - i_ss) / 2,         # with F21, equal on average
                    (i_pp + i_ss - i_ps - i_xp) / 2,
                    c.real + x.real, -c.imag, c.real - x.real)
        cabs = self.m2.imag * self.step ** 3 * float(
            sum(np.sum(self.inside * abs(f[q]) ** 2, dtype=float)
                for f in fields for q in range(3))) / 2
        return {"cext": cext, "cabs": cabs, "matrix": 4 * math.pi * np.array(
            [v.mean(axis=1) for v in elements])}

    def far(self, field, pol=0, finer=2):
        """C_ext by the optical theorem, C_abs, and C_sca, C_sca g, the
        backscattered cross section and the light in each of BANDS from the
        amplitudes in every direction. finer: the grid of directions."""
        cabs = self.m2.imag * self.step ** 3 * float(
            sum(np.sum(self.inside * abs(field[q]) ** 2, dtype=float)
                for q in range(3)))
        out = np.zeros(3 + len(BANDS) - 1)
        edges = np.radians(BANDS)
        cext = 0.0
        for axis, sign, d, f, w, away in self.amplitudes(field, finer):
            radial = sum(d[i] * f[i] for i in range(3))
            light = sum(abs(f[i] - d[i] * radial) ** 2 for i in range(3))
            if axis == 2 and sign == 1:
                cext = 4 * math.pi * float(f[pol][0, 0].imag)
            w = (light * w)[away]
            mu = d[2][away]
            out[0] += w.sum()
            out[1] += (w * mu).sum()
            level = abs(mu) < 1e-9
            out[2] += w[(mu < 0) & ~level].sum() + w[level].sum() / 2
            out[3:] += np.histogram(np.arccos(np.clip(mu, -1, 1)),
                                    edges, weights=w)[0]
        return {"cext": cext, "cabs": cabs, "moments": out}


def _nodes(q, n, step, points=6):
    """The grid's points around the frequencies q and Lagrange's weights."""
    at = q * n * step / (2 * math.pi)
    first = np.floor(at).astype(int) - points // 2 + 1
    t = at - first
    w = [math.prod((t - j) / (i - j) for j in range(points) if j != i)
         for i in range(points)]
    return [(first + i) % n for i in range(points)], w


def one(semi, m, tilt=0.0, pols=(0, 1), residual=RESIDUAL, log=None,
        plain=False, **grid):
    """One orientation in unpolarised light (a sphere, or a spheroid along
    the light, needs only pols=(0,))."""
    particle = Particle(semi, m, tilt, **grid)
    total = {"cext": 0.0, "cabs": 0.0, "moments": 0.0}
    products = 0
    for pol in pols:
        field, count, _ = particle.solve(pol, residual, log=log,
                                          plain=plain)
        r = particle.far(field, pol)
        products += count
        for key in total:
            total[key] = total[key] + r[key] / len(pols)
    particle.pool.shutdown()
    return {**total, "products": products, "grid": particle.n}


def random_orientation(eps, x_v, m, ntilt, log=None, **grid):
    """The average over orientations, as in forward_wave."""
    x, w = tmatrix.gauss_legendre(ntilt)
    semi = pgoh.spheroid_semi(eps, x_v)
    total = {"cext": 0.0, "cabs": 0.0, "moments": 0.0}
    for ct, wk in zip((np.asarray(x) + 1) / 2, np.asarray(w) / 2,
                      strict=True):
        r = one(semi, m, math.acos(ct), **grid)
        for key in total:
            total[key] = total[key] + wk * r[key]
        if log:
            log(f"tilt {math.degrees(math.acos(ct)):.1f} {r['cext']:.6g} "
                f"back {r['moments'][2] / r['moments'][0]:.4e}")
    return total


def matrix_one(semi, m, mu, tilt=0.0, residual=RESIDUAL, log=None, **grid):
    """Particle.matrix for one orientation, with both polarisations."""
    particle = Particle(semi, m, tilt, **grid)
    fields, products = [], 0
    for pol in (0, 1):
        field, count, _ = particle.solve(pol, residual, log=log)
        fields.append(field)
        products += count
    r = particle.matrix(fields, mu)
    particle.pool.shutdown()
    return {**r, "products": products}


def random_matrix(eps, x_v, m, mu, ntilt, log=None, **grid):
    """The average over orientations of matrix_one."""
    x, w = tmatrix.gauss_legendre(ntilt)
    semi = pgoh.spheroid_semi(eps, x_v)
    total = {"cext": 0.0, "cabs": 0.0, "matrix": 0.0, "products": 0}
    for ct, wk in zip((np.asarray(x) + 1) / 2, np.asarray(w) / 2,
                      strict=True):
        r = matrix_one(semi, m, mu, math.acos(ct), **grid)
        for key in ("cext", "cabs", "matrix"):
            total[key] = total[key] + wk * r[key]
        total["products"] += r["products"]
        if log:
            log(f"tilt {math.degrees(math.acos(ct)):.1f} {r['cext']:.6g}")
    return total


# -- the checks of section 196 ------------------------------------------------

def lorenz_mie(x, m):
    """C_ext, C_sca twice, C_sca g, the backscattered cross section and the
    light in each of BANDS."""
    import mie
    m = complex(m).conjugate()
    mu, w = (np.asarray(v) for v in
             tmatrix.gauss_legendre(2 * int(1.25 * x + 50)))

    def light(mu):
        r = mie.sphere(x, m, mu)
        return r, (abs(r["s1"]) ** 2 + abs(r["s2"]) ** 2) / 2

    r, f = light(mu)
    c, g, back = pgoh.integrals(f, mu, w)
    area = math.pi * x * x
    edges, bands = np.radians(BANDS), []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        n = int(8 * x * (hi - lo)) + 9
        th = lo + (np.arange(n) + 0.5) * (hi - lo) / n
        bands.append(2 * math.pi * np.sum(light(np.cos(th))[1] * np.sin(th))
                     * (hi - lo) / n)
    return (np.array([r["qext"] * area, r["qsca"] * area, c, c * g,
                      c * back]), np.array(bands))


def _row(head, r, exact, bands):
    got = np.array([r["cext"], r["cext"] - r["cabs"], *r["moments"][:3]])
    return forward_wave._bands(pgoh._compared(head, got, exact),
                               r["moments"][3:], bands)


CHANGES = ((), (("step", 0.75 * STEP),), (("residual", RESIDUAL / 10),),
           (("skin", 2 * SKIN),), (("margin", 2 * MARGIN),), (("tilt", 0.7),))


def step_row(x, m, change):
    """Check 1: a sphere with one setting changed."""
    head = {"x": f"{x:g}", "m": pgoh._index_text(m),
            "change": " ".join(f"{k}={v:g}" for k, v in change) or "none"}
    return _row(head, one((x, x), m, pols=(0,), **dict(change)),
                *lorenz_mie(x, m))


def sphere_row(x, m, **grid):
    """Check 2: one sphere against Lorenz-Mie."""
    r = one((x, x), m, pols=(0,), **grid)
    head = {"x": f"{x:g}", "m": pgoh._index_text(m),
            "step": f"{grid.get('step', STEP):g}", "products": r["products"]}
    return _row(head, r, *lorenz_mie(x, m))


def spheroid_row(eps, x_v, m, ntilt, exact, **grid):
    """Check 3: random orientation against the T matrix."""
    r = random_orientation(eps, x_v, m, ntilt, log=print, **grid)
    c = exact["csca"]
    head = {"x_v": f"{x_v:g}", "a_over_b": f"{eps:g}",
            "m": pgoh._index_text(m), "tilts": ntilt, **grid}
    return _row(head, r, np.array([exact["cext"], c, c, c * exact["g"],
                                   c * exact["back"]]),
                c * np.array(exact["bands"]))


def adda_row(row):
    """Check 4: C_ext at a fixed orientation against ADDA, from a row of
    adda.csv."""
    eps, x_v, tilt = (float(row[k]) for k in ("a_over_b", "x_v", "tilt"))
    r = one(pgoh.spheroid_semi(eps, x_v), 1.05, math.radians(tilt))
    adda = (float(row["cext_adda_x"]) + float(row["cext_adda_y"])) / 2
    back = r["moments"][2] / r["moments"][0]
    return {"x_v": row["x_v"], "a_over_b": row["a_over_b"],
            "tilt": row["tilt"], "products": r["products"],
            "cext": f"{r['cext']:.10g}", "cext_adda": f"{adda:.10g}",
            "rel": f"{r['cext'] / adda - 1:.3e}",
            "csca_angles": f"{r['moments'][0]:.10g}", "back": f"{back:.6g}"}


HARD = 1.2 + 0.005j
MINERAL = 1.53 + 0.008j            # in air, section 218


def hard_reference(eps, x_v, m, nmax=0, ng=0):
    """Section 200's check 4: a random spheroid by the T matrix, the
    package's own (its convergence) or, with n_max and the points given,
    the tool's in double-double."""
    if nmax:
        b = tmatrix.t_matrix(eps, x_v, m, nmax, ng, "volume",
                             method="stable", precision="double-double")
        cext, csca = tmatrix.cross_sections(b)
        d = tmatrix.orientation_d(b, nmax)
    else:
        from jerlov import spheroid
        cext, csca, d, nmax = spheroid._particle(eps, x_v, complex(m))
    return forward_wave.reference_row(eps, x_v, m, nmax, ng, cext, csca,
                                      tmatrix.expansion(d, csca, nmax))


def rays_sphere_row(x, m):
    """Check 5: the rays' surface integral (tools/pgoh.py) at the sphere of
    sphere_row."""
    exact, bands = lorenz_mie(x, m)
    mu, w = (np.asarray(v) for v in
             tmatrix.gauss_legendre(2 * int(1.25 * x + 50)))
    th = np.arccos(mu)
    r = pgoh.fixed((x, x), m, 0.0, th, np.zeros_like(th), "surface")
    s2, _, _, s1 = r["s"]
    return _rays_row({"shape": "sphere", "x": f"{x:g}", "tilt": "",
                      "m": pgoh._index_text(m)}, r,
                     (abs(s1) ** 2 + abs(s2) ** 2) / 2, mu, w, exact, bands)


def _rays_row(head, r, f11, mu, w, exact, bands):
    c, g, back = pgoh.integrals(f11, mu, w)
    light = 2 * math.pi * np.histogram(np.arccos(mu), np.radians(BANDS),
                                       weights=w * f11)[0]
    return forward_wave._bands(pgoh._compared(head, np.array(
        [r["cext"], r["cext"] - r["cabs"], c, c * g, c * back]), exact),
        light, bands)


def rays_tilt_row(eps, x_v, m, tilt, nphi=0):
    """Check 5: the same at one tilt of a spheroid, against the volume
    integral equation in place of an exact result."""
    semi = pgoh.spheroid_semi(eps, x_v)
    v = one(semi, m, math.radians(tilt))
    n = int(2.5 * max(semi) + 80)
    mu, w = (np.asarray(u) for u in tmatrix.gauss_legendre(n))
    nphi = nphi or int(1.25 * max(semi) + 40)  # half a turn: a mirror plane
    phi = (np.arange(nphi) + 0.5) * math.pi / nphi
    th, ph = np.meshgrid(np.arccos(mu), phi, indexing="ij")
    r = pgoh.fixed(semi, m, math.radians(tilt), th.ravel(), ph.ravel(),
                   "surface")
    f = sum(abs(s.reshape(th.shape)) ** 2 for s in r["s"]).mean(axis=1) / 2
    exact = np.array([v["cext"], v["cext"] - v["cabs"], *v["moments"][:3]])
    return _rays_row({"shape": f"a/b {eps:g}", "x": f"{x_v:g}",
                      "tilt": f"{tilt:g}", "m": pgoh._index_text(m)},
                     r, f, mu, w, exact, v["moments"][3:])


def near_rows(x, m, width=0.2, n=17):
    """Lorenz-Mie at sizes within width of x, against that at x: what a
    sphere a little larger or smaller changes (section 201)."""
    exact, bands = lorenz_mie(x, m)
    rows = []
    for d in np.linspace(-width, width, n):
        got, light = lorenz_mie(x + d, m)
        rows.append(forward_wave._bands(pgoh._compared(
            {"x": f"{x:g}", "m": pgoh._index_text(m), "added": f"{d:.4f}"},
            got, exact), light, bands))
    return rows


def _timed(fn, *args, **kw):
    import time
    t0 = time.time()
    row = fn(*args, **kw)
    row["seconds"] = f"{time.time() - t0:.0f}"
    print(row, flush=True)
    return row


def _add(path, row):
    """Add a row to the file, in place of the one with the same case."""
    import csv
    keys = [k for k in ("shape", "x", "x_v", "a_over_b", "m", "change",
                        "step", "tilt", "added") if k in row]
    rows = []
    if path.exists():
        with open(path) as fh:
            rows = [r for r in csv.DictReader(fh)
                    if any(r[k] != row[k] for k in keys)]
    pgoh._write(path, [*rows, row])


def main(argv):
    """python tools/volume_wave.py steps
    python tools/volume_wave.py sphere X M [STEP]
    python tools/volume_wave.py spheroid A_OVER_B X_V TILTS
    python tools/volume_wave.py adda TILT
    python tools/volume_wave.py rays sphere X M
    python tools/volume_wave.py rays A_OVER_B X_V TILT
    python tools/volume_wave.py hard steps
    python tools/volume_wave.py hard sphere X M
    python tools/volume_wave.py hard reference A_OVER_B X_V [NMAX POINTS]
    python tools/volume_wave.py hard spheroid A_OVER_B X_V TILTS
    python tools/volume_wave.py hard look X M step|residual
    python tools/volume_wave.py hard near X M [WIDTH]
    python tools/volume_wave.py hard soft A_OVER_B X_V TILTS
    python tools/volume_wave.py mineral sphere X M STEP
    python tools/volume_wave.py mineral reference A_OVER_B X_V [NMAX POINTS]
    python tools/volume_wave.py mineral spheroid A_OVER_B X_V TILTS STEP"""
    import csv
    if argv[:1] == ["steps"]:
        for change in CHANGES:
            _add(DATA / "volume_steps.csv",
                 _timed(step_row, 60.0, 1.05, change))
    elif argv[:1] == ["sphere"]:
        grid = {"step": float(argv[3])} if len(argv) > 3 else {}
        _add(DATA / "volume_spheres.csv",
             _timed(sphere_row, float(argv[1]), complex(argv[2]), **grid))
    elif argv[:1] == ["spheroid"]:
        eps, x_v = float(argv[1]), float(argv[2])
        with open(DATA / "tmatrix.csv") as fh:
            exact = next(forward_wave.read_reference(r)
                         for r in csv.DictReader(fh)
                         if (float(r["a_over_b"]), float(r["x_v"]))
                         == (eps, x_v))
        _add(DATA / "volume_spheroids.csv",
             _timed(spheroid_row, eps, x_v, 1.05, int(argv[3]), exact))
    elif argv[:1] == ["adda"]:
        with open(DATA / "adda.csv") as fh:
            row = next(r for r in csv.DictReader(fh)
                       if r["a_over_b"] == "2" and r["tilt"] == argv[1])
        _add(DATA / "volume_adda.csv", _timed(adda_row, row))
    elif argv[:2] == ["rays", "sphere"]:
        _add(DATA / "volume_rays.csv",
             _timed(rays_sphere_row, float(argv[2]), complex(argv[3])))
    elif argv[:1] == ["rays"]:
        eps, x_v, tilt = (float(v) for v in argv[1:])
        _add(DATA / "volume_rays.csv",
             _timed(rays_tilt_row, eps, x_v, 1.05, tilt))
    elif argv[:2] == ["hard", "steps"]:
        for change in CHANGES:
            _add(DATA / "hard_steps.csv",
                 _timed(step_row, 60.0, HARD, change))
    elif argv[:2] == ["hard", "sphere"]:
        _add(DATA / "hard_spheres.csv",
             _timed(sphere_row, float(argv[2]), complex(argv[3])))
    elif argv[:2] == ["hard", "reference"]:
        _add(DATA / "hard_tmatrix.csv",
             _timed(hard_reference, float(argv[2]), float(argv[3]), HARD,
                    *(int(v) for v in argv[4:])))
    elif argv[:2] == ["hard", "spheroid"]:
        eps, x_v = float(argv[2]), float(argv[3])
        with open(DATA / "hard_tmatrix.csv") as fh:
            exact = next(forward_wave.read_reference(r)
                         for r in csv.DictReader(fh)
                         if (float(r["a_over_b"]), float(r["x_v"]))
                         == (eps, x_v))
        _add(DATA / "hard_spheroids.csv",
             _timed(spheroid_row, eps, x_v, HARD, int(argv[4]), exact))
    elif argv[:2] == ["hard", "look"]:         # a sphere that left a limit
        change = next(c for c in CHANGES if c and c[0][0] == argv[4])
        _add(DATA / "hard_look.csv",
             _timed(step_row, float(argv[2]), complex(argv[3]), change))
    elif argv[:2] == ["hard", "near"]:         # the exact result around it
        for row in near_rows(float(argv[2]), complex(argv[3]),
                             *(float(v) for v in argv[4:])):
            _add(DATA / "hard_near.csv", row)
    elif argv[:2] == ["hard", "soft"]:         # check 5: the time at m 1.05
        eps, x_v = float(argv[2]), float(argv[3])
        with open(DATA / "tmatrix.csv") as fh:
            exact = next(forward_wave.read_reference(r)
                         for r in csv.DictReader(fh)
                         if (float(r["a_over_b"]), float(r["x_v"]))
                         == (eps, x_v))
        _add(DATA / "hard_soft.csv",
             _timed(spheroid_row, eps, x_v, 1.05, int(argv[4]), exact))
    elif argv[:2] == ["mineral", "sphere"]:    # section 218
        _add(DATA / "mineral_spheres.csv",
             _timed(sphere_row, float(argv[2]), complex(argv[3]),
                    step=float(argv[4])))
    elif argv[:2] == ["mineral", "reference"]:
        _add(DATA / "mineral_tmatrix.csv",
             _timed(hard_reference, float(argv[2]), float(argv[3]), MINERAL,
                    *(int(v) for v in argv[4:])))
    elif argv[:2] == ["mineral", "spheroid"]:
        eps, x_v = float(argv[2]), float(argv[3])
        with open(DATA / "mineral_tmatrix.csv") as fh:
            exact = next(forward_wave.read_reference(r)
                         for r in csv.DictReader(fh)
                         if (float(r["a_over_b"]), float(r["x_v"]))
                         == (eps, x_v))
        _add(DATA / "mineral_spheroids.csv",
             _timed(spheroid_row, eps, x_v, MINERAL, int(argv[4]), exact,
                    step=float(argv[5])))
    else:
        raise SystemExit(main.__doc__)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
