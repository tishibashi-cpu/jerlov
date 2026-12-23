"""Spheroids larger than the T matrix reaches: geometric optics for
the field on or inside the particle, the far field by an exact integral
over it. DECISIONS.md section 193.

The surface integral is Eq. (22), and the volume integral Eq. (23), of P. Yang, J. Ding, R. L. Panetta, K.-N.
Liou, G. W. Kattawar and M. Mishchenko (2019), Progress In
Electromagnetics Research 164, 27-61 (open access), summed over the orders
of reflection as in their Eqs. (35) to (39). They treat particles with
flat facets; the rays through a spheroid, their amplitudes and phases, and
the quadratures are this project's own:

- a ray enters at r = A u, u on the unit sphere and A the stretch that
  makes the spheroid, so a chord of the spheroid is a chord of the sphere;
- the Fresnel coefficients act on the vector field at each meeting with
  the surface;
- the derivatives of the ray's position and direction with respect to its
  two entry coordinates are carried along, and give the ray tube's cross
  section, hence the amplitude, and the focal lines it crosses, each of
  which turns the phase by -pi/2.

Lengths are in units of the wavelength in the medium divided by 2 pi
(k = 1), the time factor is exp(-i omega t), and the relative index is
m = n + ik with k >= 0 for absorption, as in tools/tmatrix.py and
tools/mie.py. The incident light travels along +z. A spheroid's aspect
ratio eps = a / b is the semi-axis across the axis of symmetry over the
one along it, as in tools/tmatrix.py.

This is an approximation: the field near the edge of the shadow is not
geometric optics. Section 194 says how large the error is and where.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import math
import pathlib

import numpy as np

import tmatrix

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "large"


# -- vectors, stored as arrays of shape (3, ...) ------------------------------

def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1],
                     a[2] * b[0] - a[0] * b[2],
                     a[0] * b[1] - a[1] * b[0]])


# -- the rays -----------------------------------------------------------------

def _fresnel(n1, n2, cos1):
    """Amplitude coefficients (r_s, t_s, r_p, t_p) from index n1 to n2 and
    the cosine of the refracted ray (complex, decaying)."""
    sin2 = (n1 / n2) ** 2 * (1 - cos1 ** 2)
    cos2 = np.sqrt((1 - sin2).astype(complex))
    # The root with the wave leaving the surface; past the critical angle,
    # the one that decays away from it.
    cos2 = np.where((cos2.imag < 0) & (abs(cos2.imag) > abs(cos2.real)),
                    -cos2, cos2)
    ds, dp = n1 * cos1 + n2 * cos2, n2 * cos1 + n1 * cos2
    return ((n1 * cos1 - n2 * cos2) / ds, 2 * n1 * cos1 / ds,
            (n2 * cos1 - n1 * cos2) / dp, 2 * n1 * cos1 / dp, cos2)


def _split(field, normal, d):
    """The unit vector s across the plane of incidence, and the field's
    components along s and p = d x s."""
    s = _cross(d, normal)
    size = np.sqrt(_dot(s, s))
    # At normal incidence any s across d will do.
    other = np.where(abs(d[0]) < 0.9, 1.0, 0.0)
    alt = np.stack([other, 1 - other, np.zeros_like(other)])
    alt = alt - d * _dot(alt, d)
    alt = alt / np.sqrt(_dot(alt, alt))
    s = np.where(size > 1e-9, s / np.where(size > 1e-9, size, 1.0), alt)
    p = _cross(d, s)
    return s, p, [_dot(f, s) for f in field], [_dot(f, p) for f in field]


def sources(semi, m, tilt, nchi, npsi, orders, segments=None):
    """The tangential fields on the surface, times the element of area.

    semi = (a, b) are the semi-axes across and along the axis of symmetry,
    tilt the angle from the incident direction to that axis (radians, in
    the x-z plane), nchi x npsi the entry grid and orders the number of
    meetings with the surface that are followed after the entry.

    With segments a list, each chord inside is appended to it for the
    volume integral: (r, d, length, (c0, c1, c2) of the tube's cross
    section, the tube's start, weight, optical path, turns, field).

    Returns points (3, N), n x E and n x H (each (2, 3, N), for incident
    polarisation along x and along y), and the powers: entering, carried
    out by each order, absorbed, and left in the rays not followed."""
    a, b = semi
    ct, st = math.cos(tilt), math.sin(tilt)
    # particle frame (axis along Z) to laboratory
    rot = np.array([[ct, 0.0, st], [0.0, 1.0, 0.0], [-st, 0.0, ct]])
    shape = rot @ np.diag([a, a, b]) @ rot.T          # r = shape u
    inv = np.linalg.inv(shape)
    inv2 = inv @ inv
    zhat = np.array([0.0, 0.0, 1.0])
    pole = -inv @ zhat
    pole /= np.linalg.norm(pole)                      # centre of the lit half
    e1 = np.cross([0.0, 1.0, 0.0], pole)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(pole, e1)

    x, w = tmatrix.gauss_legendre(nchi)
    chi = (np.asarray(x) + 1) * math.pi / 4
    wchi = np.asarray(w) * math.pi / 4
    psi = (np.arange(npsi) + 0.5) * 2 * math.pi / npsi
    chi, psi = (g.ravel() for g in np.meshgrid(chi, psi, indexing="ij"))
    weight = np.repeat(wchi, npsi) * 2 * math.pi / npsi

    sc, cc, sp, cp = np.sin(chi), np.cos(chi), np.sin(psi), np.cos(psi)
    across = np.outer(e1, cp) + np.outer(e2, sp)
    u = np.outer(pole, cc) + across * sc
    # derivatives along chi and psi / sin(chi): sin(chi) goes to the weight
    du = [across * cc - np.outer(pole, sc),
          np.outer(e2, cp) - np.outer(e1, sp)]
    weight = weight * sc

    r = shape @ u
    dr = [shape @ v for v in du]

    def normal_of(r, dr):
        g = inv2 @ r
        size = np.sqrt(_dot(g, g))
        nrm = g / size
        dn = []
        for v in dr:
            h = inv2 @ v
            dn.append((h - nrm * _dot(nrm, h)) / size)
        return nrm, dn

    nrm, dn = normal_of(r, dr)
    area = np.sqrt(np.sum(_cross(dr[0], dr[1]) ** 2, axis=0))
    nr = m.real
    one = np.ones_like(chi)
    d = np.outer(zhat, one)
    dd = [np.zeros_like(d), np.zeros_like(d)]
    field = [np.outer([1.0, 0.0, 0.0], one).astype(complex),
             np.outer([0.0, 1.0, 0.0], one).astype(complex)]

    pts, n_e, n_h = [], [[], []], [[], []]
    power = {"in": 0.0, "out": [], "absorbed": 0.0, "left": 0.0}

    # -- entry: incident and reflected fields outside
    ci = -_dot(d, nrm)                                # cos of incidence > 0
    rs, ts, rp, tp, _ = _fresnel(1.0, m, ci)
    s, p, es, ep = _split(field, nrm, d)
    d_ref = d + 2 * ci * nrm
    p_ref = _cross(d_ref, s)
    phase = np.exp(1j * r[2])
    pts.append(r)
    for i in (0, 1):
        ref = rs * es[i] * s + rp * ep[i] * p_ref
        e_out = field[i] + ref
        h_out = _cross(d, field[i]) + _cross(d_ref, ref)
        amp = phase * area * weight
        n_e[i].append(_cross(nrm, e_out) * amp)
        n_h[i].append(_cross(nrm, h_out) * amp)
    tube = ci * area * weight
    power["in"] = float(tube.sum())
    refl = sum(abs(rs * es[i]) ** 2 + abs(rp * ep[i]) ** 2
               for i in (0, 1)) / 2
    power["out"].append(float(np.sum(refl * tube)))
    left = float(np.sum((1 - refl) * tube))

    # -- refraction, real ray
    q = 1 / nr
    cosr = np.sqrt(1 - q * q * (1 - ci ** 2))
    f = q * ci - cosr
    d_new = q * d + f * nrm
    dd_new = []
    for j in (0, 1):
        dci = -(_dot(dd[j], nrm) + _dot(d, dn[j]))
        df = q * dci - q * q * ci * dci / cosr
        dd_new.append(q * dd[j] + df * nrm + f * dn[j])
    p_in = _cross(d_new, s)
    field = [ts * es[i] * s + tp * ep[i] * p_in for i in (0, 1)]
    d, dd = d_new, dd_new
    path = r[2].astype(complex)                       # optical path so far
    # cross section of the tube per entry coordinate, signed
    c0 = _dot(d, _cross(dr[0], dr[1]))
    start = abs(c0)
    turns = np.zeros_like(chi)

    for order in range(1, orders + 1):
        # chord to the next meeting
        gd, gr = inv2 @ d, inv2 @ r
        dgd, rgd = _dot(d, gd), _dot(r, gd)
        t = -2 * rgd / dgd
        r_new = r + t * d
        # focal lines: roots in (0, t) of the tube's cross section, a
        # quadratic in the distance
        c0 = _dot(d, _cross(dr[0], dr[1]))
        c1 = _dot(d, _cross(dr[0], dd[1]) + _cross(dd[0], dr[1]))
        c2 = _dot(d, _cross(dd[0], dd[1]))
        if segments is not None:
            segments.append((r, d, t, (c0, c1, c2), start, weight, path,
                             turns, np.stack(field)))
        turns = turns + _roots_within(c0, c1, c2, t)
        dr_new = []
        for j in (0, 1):
            drgd = _dot(dr[j], gd) + _dot(gr, dd[j])
            ddgd = 2 * _dot(gd, dd[j])
            dt = -2 * drgd / dgd + 2 * rgd * ddgd / dgd ** 2
            dr_new.append(dr[j] + t * dd[j] + dt * d)
        lost = np.exp(-2 * m.imag * t)
        inside = sum(np.sum(abs(field[i]) ** 2, axis=0) for i in (0, 1)) / 2
        flux = nr * inside * start * weight
        power["absorbed"] += float(np.sum(flux * np.exp(-2 * path.imag)
                                          * (1 - lost)))
        path = path + m * t
        r, dr = r_new, dr_new
        nrm, dn = normal_of(r, dr)
        ci = _dot(d, nrm)
        end = abs(_dot(d, _cross(dr[0], dr[1])))      # tube across the ray
        rs, ts, rp, tp, _ = _fresnel(m, 1.0, ci)
        s, p, es, ep = _split(field, nrm, d)
        d_ref = d - 2 * ci * nrm
        p_ref = _cross(d_ref, s)
        # Amplitude at the exit sqrt(start / end), area of the surface met
        # end / cos: together finite at a caustic.
        amp = (np.sqrt(start * end) / ci * weight
               * np.exp(1j * path - 0.5j * math.pi * turns))
        pts.append(r)
        ref = []
        for i in (0, 1):
            back = rs * es[i] * s + rp * ep[i] * p_ref
            ref.append(back)
            e_tot = field[i] + back
            h_tot = m * (_cross(d, field[i]) + _cross(d_ref, back))
            n_e[i].append(_cross(nrm, e_tot) * amp)
            n_h[i].append(_cross(nrm, h_tot) * amp)
        back = sum(np.sum(abs(ref[i]) ** 2, axis=0) for i in (0, 1)) / 2
        flux = nr * start * weight * np.exp(-2 * path.imag)
        power["out"].append(float(np.sum((inside - back) * flux)))
        left = float(np.sum(back * flux))
        # reflection
        dd_new = []
        for j in (0, 1):
            dci = _dot(dd[j], nrm) + _dot(d, dn[j])
            dd_new.append(dd[j] - 2 * dci * nrm - 2 * ci * dn[j])
        d, dd, field = d_ref, dd_new, ref
    power["left"] = left
    return (np.concatenate(pts, axis=1),
            np.stack([np.concatenate(v, axis=1) for v in n_e]),
            np.stack([np.concatenate(v, axis=1) for v in n_h]), power)


def _roots_within(c0, c1, c2, t):
    """How many roots c0 + c1 s + c2 s^2 has in 0 < s < t (a double root
    counts twice)."""
    scale = abs(c0) + abs(c1 * t) + abs(c2 * t * t)
    disc = c1 * c1 - 4 * c0 * c2
    tiny = 1e-12 * scale ** 2 / np.where(t > 0, t * t, 1.0)
    root = np.sqrt(np.where(disc > 0, disc, 0.0))
    q = -0.5 * (c1 + np.where(c1 >= 0, root, -root))
    with np.errstate(divide="ignore", invalid="ignore"):
        s1 = np.where(abs(c2) * t * t > 1e-14 * scale, q / c2, np.inf)
        s2 = np.where(q != 0, c0 / q, np.inf)
    ok = disc > -tiny
    return (np.where(ok & (s1 > 0) & (s1 < t), 1, 0)
            + np.where(ok & (s2 > 0) & (s2 < t), 1, 0))


# -- the far field ------------------------------------------------------------

def _sum_direct(pts, c, dirs, block=2048):
    """sum_j c[:, j] exp(-i dirs . pts_j), in NumPy."""
    out = np.zeros((c.shape[0], dirs.shape[1]), dtype=complex)
    for k in range(0, dirs.shape[1], block):
        out[:, k:k + block] = _sum_block(pts, c, dirs[:, k:k + block])
    return out


def _sum_block(pts, c, dirs, block=4096):
    out = np.zeros((c.shape[0], dirs.shape[1]), dtype=complex)
    for j in range(0, pts.shape[1], block):
        out += c[:, j:j + block] @ np.exp(-1j * (pts[:, j:j + block].T
                                                 @ dirs))
    return out


def _sum_fast(pts, c, dirs, tol=1e-9):
    import finufft
    pts = [np.ascontiguousarray(v) for v in pts]
    dirs = [np.ascontiguousarray(v) for v in dirs]
    c = np.ascontiguousarray(c)
    if not np.any(dirs[1]):                # all in the x-z plane
        return finufft.nufft2d3(pts[0], pts[2], c, dirs[0], dirs[2],
                                isign=-1, eps=tol)
    return finufft.nufft3d3(*pts, c, *dirs, isign=-1, eps=tol)


def _has_finufft():
    try:
        import finufft                                          # noqa: F401
    except ImportError:
        return False
    return True


def volume_far(segments, m, rhat, nalong, method="auto", chunk=4_000_000,
               tol=1e-7):
    """The two far fields of Eq. (23) of Yang et al. (2019), before the
    part along rhat is taken out: the field inside, integrated along each
    chord by nalong Gauss-Legendre points."""
    if method == "auto":
        method = "finufft" if _has_finufft() else "direct"
    x, w = tmatrix.gauss_legendre(nalong)
    at, wt = (np.asarray(x) + 1) / 2, np.asarray(w) / 2
    far = np.zeros((6, rhat.shape[1]), dtype=complex)
    for r, d, t, (c0, c1, c2), start, weight, path, turns, field in segments:
        step = max(1, chunk // t.size)
        for k in range(0, nalong, step):
            dist = at[k:k + step, None] * t
            tube = c0 + dist * (c1 + dist * c2)
            turned = turns + _roots_within(c0, c1, c2, dist)
            # amplitude sqrt(start / tube) times the volume tube x length
            amp = (np.sqrt(start * abs(tube)) * weight * t
                   * wt[k:k + step, None]
                   * np.exp(1j * (path + m * dist)
                            - 0.5j * math.pi * turned))
            pts = (r[:, None] + dist * d[:, None]).reshape(3, -1)
            c = (field[:, :, None] * amp).reshape(6, -1)
            far += (_sum_fast(pts, c, rhat, tol) if method == "finufft"
                    else _sum_direct(pts, c, rhat))
    far *= 1j * (1 - m * m) / (4 * math.pi)
    return [far[:3], far[3:]]


def surface_far(pts, n_e, n_h, rhat, method="auto"):
    """The two far fields of Eq. (22) of Yang et al. (2019)."""
    if method == "auto":
        method = "finufft" if _has_finufft() else "direct"
    c = np.concatenate([n_e[0], n_e[1], n_h[0], n_h[1]])
    f = (_sum_fast if method == "finufft" else _sum_direct)(pts, c, rhat)
    return [(_cross(rhat, f[3 * i:3 * i + 3]
                    - _cross(rhat, f[6 + 3 * i:9 + 3 * i]))) / (4 * math.pi)
            for i in (0, 1)]


def directions(theta, phi):
    return np.stack([np.sin(theta) * np.cos(phi),
                     np.sin(theta) * np.sin(phi), np.cos(theta)])


def amplitudes(far, theta, phi):
    """From the far fields for light polarised along x and along y, the
    amplitude matrix (S2, S3, S4, S1) in the notation of Bohren and
    Huffman (E_par, E_perp of the scattering plane at azimuth phi), at
    directions theta, phi (radians, same length). For a sphere S3 = S4 =
    0 and S1, S2 are those of tools/mie.py."""
    ct, st, sp, cp = np.cos(theta), np.sin(theta), np.sin(phi), np.cos(phi)
    e_th = np.stack([ct * cp, ct * sp, -st])
    e_ph = np.stack([-sp, cp, np.zeros_like(st)])
    # Incident light along the scattering plane (e_par = x cos + y sin)
    # and across it (e_perp = e_par x z, minus the azimuthal unit vector).
    par = cp * far[0] + sp * far[1]
    per = sp * far[0] - cp * far[1]
    return (_dot(par, e_th), _dot(per, e_th),
            -_dot(par, e_ph), -_dot(per, e_ph))


def grid_size(semi, m, form="volume", points=1.0):
    """The entry grid (nchi, npsi) and the points along a chord. Around a
    ring of entries the phase against a wave leaving in any direction
    swings by at most the larger semi-axis (twice that when the ring is
    tilted), and equal steps are exact once their number passes that swing;
    along a chord it runs over up to (1 + n) times the chord, and
    Gauss-Legendre is exact once twice its points pass half of that. The
    surface integral has kinks (the critical angle) and needs more rays.
    points scales the margins and the rays, for the convergence check."""
    big = max(semi)
    third = big ** (1 / 3)
    tilted = 1 if semi[0] == semi[1] else 2
    rays = 2 if form == "surface" else 1
    nchi = int(points * rays * (0.8 * tilted ** 0.5 * big + 6 * third + 12))
    npsi = 2 * int((tilted * big + points * (8 * third + 12)) / 2 + 1)
    nalong = int((1 + max(m.real, 1.0)) / 2 * big
                 + points * (5 * third + 8))
    return nchi, npsi, nalong


def default_orders(m, form="surface"):
    """Chords followed after the entry: until what is left at normal
    incidence is under 1e-8 of the entering power (1e-5 for the volume
    integral, whose every chord costs as much as the first), at least four
    (two) and at most twelve (four)."""
    r2 = abs((m - 1) / (m + 1)) ** 2
    least, most, left = (2, 4, 1e-5) if form == "volume" else (4, 12, 1e-8)
    return int(min(most, max(least, math.ceil(math.log(left)
                                              / math.log(r2)))))


def fixed(semi, m, tilt, theta, phi, form="volume", orders=None, grid=None,
          method="auto"):
    """One orientation: the amplitudes at (theta, phi) (None for the
    forward direction only), C_ext by the optical theorem, C_abs from the
    rays and their power balance. form is the integral that maps the field
    to the far field, "surface" (Eq. 22) or "volume" (Eq. 23)."""
    m = complex(m)
    orders = orders or default_orders(m, form)
    nchi, npsi, nalong = grid or grid_size(semi, m, form)
    seg = [] if form == "volume" else None
    pts, n_e, n_h, power = sources(semi, m, tilt, nchi, npsi, orders, seg)
    theta = np.atleast_1d(np.asarray([] if theta is None else theta, float))
    phi = np.atleast_1d(np.asarray([] if phi is None else phi, float))
    # the forward direction goes in with the rest
    th, ph = np.append(theta, 0.0), np.append(phi, 0.0)
    rhat = directions(th, ph)
    if form == "volume":
        far = volume_far(seg, m, rhat, nalong, method)
    elif form == "surface":
        far = surface_far(pts, n_e, n_h, rhat, method)
    else:
        raise ValueError(form)
    s = amplitudes(far, th, ph)
    return {"s": tuple(v[:-1] for v in s),
            "cext_x": 4 * math.pi * float(s[0][-1].real),
            "cext_y": 4 * math.pi * float(s[3][-1].real),
            "cext": 2 * math.pi * float((s[0] + s[3])[-1].real),
            "cabs": power["absorbed"], "power": power,
            "grid": (nchi, npsi, nalong), "orders": orders}


def spheroid_semi(eps, x_v):
    """(a, b) for the aspect ratio eps = a / b and the equal-volume size
    parameter x_v."""
    return x_v * eps ** (1 / 3), x_v * eps ** (-2 / 3)


def random_orientation(eps, x_v, m, ntilt, nphi, mu, form="volume",
                       orders=None, grid=None, method="auto", log=None):
    """Random orientation: cross sections and the matrix elements (not
    normalised: dC_sca/dOmega at the cosines mu, a quadrature with weights
    is the caller's). The tilt is averaged by Gauss-Legendre in its cosine
    over the half range, the azimuth by equal steps over half a turn."""
    m = complex(m)
    semi = spheroid_semi(eps, x_v)
    x, w = tmatrix.gauss_legendre(ntilt)
    ct = (np.asarray(x) + 1) / 2
    wt = np.asarray(w) / 2
    phi = (np.arange(nphi) + 0.5) * math.pi / nphi
    th, ph = np.meshgrid(np.arccos(mu), phi, indexing="ij")
    total = {"cext": 0.0, "cabs": 0.0}
    f = {k: np.zeros(len(mu)) for k in ("f11", "f12", "f22", "f33", "f34",
                                        "f44")}
    for c, wk in zip(ct, wt, strict=True):
        one = fixed(semi, m, math.acos(c), th.ravel(), ph.ravel(), form,
                    orders, grid, method)
        total["cext"] += wk * one["cext"]
        total["cabs"] += wk * one["cabs"]
        s2, s3, s4, s1 = (v.reshape(th.shape) for v in one["s"])
        i1, i2, i3, i4 = (abs(v) ** 2 for v in (s1, s2, s3, s4))
        for key, v in (("f11", (i1 + i2 + i3 + i4) / 2),
                       ("f12", (i2 - i1 + i4 - i3) / 2),
                       ("f22", (i1 + i2 - i3 - i4) / 2),
                       ("f33", (s1 * np.conj(s2) + s3 * np.conj(s4)).real),
                       ("f34", (s2 * np.conj(s1) + s4 * np.conj(s3)).imag),
                       ("f44", (s1 * np.conj(s2) - s3 * np.conj(s4)).real)):
            f[key] += wk * v.mean(axis=1)
        if log:
            log(f"tilt {math.degrees(math.acos(c)):.1f}")
    total.update(f)
    return total


def integrals(f11, mu, w):
    """C_sca, g and the backscattered fraction from dC/dOmega at the
    points mu with weights w (over [-1, 1])."""
    c = 2 * math.pi * float(np.sum(w * f11))
    g = 2 * math.pi * float(np.sum(w * mu * f11)) / c
    back = 2 * math.pi * float(np.sum((w * f11)[mu < 0])) / c
    return c, g, back


# -- the checks of section 193 ------------------------------------------------

INDICES = (1.02 + 0j, 1.05 + 0j, 1.05 + 0.005j, 1.2 + 0.005j, 1.53 + 0.008j)
SPREAD = (-0.02, -0.01, 0.0, 0.01, 0.02)       # sizes about each x


def _write(path, rows):
    import csv
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        out = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def _index_text(m):
    m = complex(m)
    return f"{m.real:g}+{m.imag:g}i"


def sphere_row(x, m, form, spread=SPREAD, points=1.0):
    """Check 2: a sphere of size parameter x (the mean over the sizes
    x (1 + spread)) by the tool and by Lorenz-Mie."""
    import mie
    m = complex(m)
    nmu = int(1.2 * x * 1.02 + 40) * 2
    mu, w = (np.asarray(v) for v in tmatrix.gauss_legendre(nmu))
    # seen in the x-z plane: light along x gives S2 and along y S1
    th = np.arccos(mu)
    tool, exact = np.zeros(5), np.zeros(5)
    for dx in spread:
        y = x * (1 + dx)
        one = fixed((y, y), m, 0.0, th, np.zeros_like(th), form,
                    grid=grid_size((y, y), m, form, points))
        s2, _, _, s1 = one["s"]
        f = (abs(s1) ** 2 + abs(s2) ** 2) / 2
        c, g, b = integrals(f, mu, w)
        tool += [one["cext"], one["cext"] - one["cabs"], c, c * g, c * b]
        # tools/mie.py takes n - ik
        ref = mie.sphere(y, m.conjugate(), mu)
        f = (abs(ref["s1"]) ** 2 + abs(ref["s2"]) ** 2) / 2
        c, g, b = integrals(f, mu, w)
        area = math.pi * y * y
        exact += [ref["qext"] * area, ref["qsca"] * area, c, c * g, c * b]
    return _compared({"x": f"{x:g}", "m": _index_text(m), "form": form,
                      "sizes": len(spread)}, tool, exact)


def _compared(row, tool, exact):
    """tool and exact: C_ext, C_sca (C_ext - C_abs), C_sca by angles,
    times g, times the backscattered fraction."""
    n = len(tool)
    g, g0 = tool[3] / tool[2], exact[3] / exact[2]
    b, b0 = tool[4] / tool[2], exact[4] / exact[2]
    assert n == 5
    row.update(rel_cext=f"{tool[0] / exact[0] - 1:.3e}",
               rel_csca=f"{tool[1] / exact[1] - 1:.3e}",
               rel_csca_angles=f"{tool[2] / exact[1] - 1:.3e}",
               g_tool=f"{g:.6f}", g_exact=f"{g0:.6f}",
               rel_one_minus_g=f"{(1 - g) / (1 - g0) - 1:.3e}",
               back_tool=f"{b:.4e}", back_exact=f"{b0:.4e}",
               rel_back=f"{b / b0 - 1:.3e}")
    return row


SPHERE_SIZES = {"surface": (60.0, 100.0, 150.0, 300.0, 600.0, 1000.0),
                "volume": (60.0, 100.0, 150.0, 300.0)}


def _call(job):
    import time
    fn, args = job
    t0 = time.time()
    row = globals()[fn](*args)
    row["seconds"] = f"{time.time() - t0:.0f}"
    return row


def _run(jobs, path, workers, log=print):
    """Run the jobs in separate processes, writing the rows in the order
    of the jobs as they come."""
    import concurrent.futures as cf
    rows = [None] * len(jobs)
    with cf.ProcessPoolExecutor(workers) as pool:
        todo = {pool.submit(_call, job): i for i, job in enumerate(jobs)}
        for done in cf.as_completed(todo):
            rows[todo[done]] = done.result()
            log(done.result())
            _write(path, [r for r in rows if r])
    return rows


def check_spheres(path, workers=2, log=print):
    """Check 2. Above x = 300 the volume integral is not run (its points
    grow as x^3)."""
    jobs = [("sphere_row", (x, m, form)) for form, xs in SPHERE_SIZES.items()
            for x in xs for m in INDICES]
    jobs.sort(key=lambda j: j[1][0])
    return _run(jobs, path, workers, log)


if __name__ == "__main__":
    import sys
    # python tools/pgoh.py [OUT_DIR]: section 193's check 2
    check_spheres((pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DATA)
                  / "rays_spheres.csv")
