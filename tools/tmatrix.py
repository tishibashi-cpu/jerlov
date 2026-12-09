"""Randomly oriented spheroids by the T-matrix method, DECISIONS.md
section 170.

Written from the formulas of M. I. Mishchenko, L. D. Travis and A. A.
Lacis (2002), *Scattering, Absorption, and Emission of Light by Small
Particles*, Cambridge University Press (free to read at
www.giss.nasa.gov/staff/mmishchenko/books/), not from any code:

- the T matrix of a rotationally symmetric particle in its own frame by
  the extended boundary condition method, block by block in m: the
  surface integrals of their Eqs. (5.196) to (5.199) (the third line of
  (5.199) as in the book's errata), the matrices Q and RgQ of Eqs.
  (5.180) to (5.189), T = -RgQ Q^-1 (Eq. 5.265), the zeros of Eqs.
  (5.200), (5.201), (5.208) and (5.209), and the half-range quadrature
  for a particle with a plane of symmetry (Eqs. 5.203 to 5.207); the
  spheroid's surface by Eq. (5.270);
- the spherical Bessel functions as in their section 5.11.1 (Eqs. 5.254
  to 5.264), and the Wigner d-functions by the recurrence (B.22) from the
  initial values (B.23) and (B.24), with their derivative by (B.26);
- the convergence procedure of Eqs. (5.266) to (5.269);
- random orientation by the analytical average: C_ext and C_sca by Eqs.
  (5.107) and (5.141), and the expansion coefficients by Eqs. (5.122) to
  (5.137) and (4.109) to (4.114), with the Clebsch-Gordan coefficients
  by the two-way recursion of Eqs. (D.12) to (D.26);
- the normalised scattering matrix by Eqs. (4.75) to (4.80);
- averaging over sizes by Eqs. (5.272) to (5.275), and the power law of
  Hansen and Travis (Eqs. 5.244, 5.248 to 5.250).

The relative refractive index is m = n + ik with k >= 0 for absorption
(the book's sign). Sizes are in units of the wavelength in the medium
divided by 2 pi unless a wavelength is given.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import functools
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "examples" / "data" / "tmatrix"


# -- the spheroid -------------------------------------------------------------

def spheroid_axes(eps: float, r: float, equal: str) -> tuple[float, float]:
    """The semi-axes (a, b) of a spheroid of axis ratio eps = a / b whose
    equal-volume (equal='volume') or equal-surface (equal='surface')
    sphere has radius r."""
    a_v = r * eps ** (1 / 3)          # a^2 b = r^3 with b = a / eps
    if equal == "volume":
        return a_v, a_v / eps
    if equal != "surface":
        raise ValueError(equal)
    return r / _surface_radius(eps, 1.0) * eps ** (1 / 3) * 1.0, \
        r / _surface_radius(eps, 1.0) * eps ** (1 / 3) / eps


def _surface_radius(eps: float, rv: float) -> float:
    """The radius of the sphere of equal surface for the spheroid of
    axis ratio eps whose equal-volume sphere has radius rv."""
    a = rv * eps ** (1 / 3)
    b = a / eps
    if abs(eps - 1.0) < 1e-12:
        s = 4 * math.pi * a * a
    elif eps > 1.0:          # oblate: a > b
        e = math.sqrt(1 - (b / a) ** 2)
        s = 2 * math.pi * a * a * (1 + (1 - e * e) / e * math.atanh(e))
    else:                    # prolate: b > a
        e = math.sqrt(1 - (a / b) ** 2)
        s = 2 * math.pi * a * a * (1 + b / (a * e) * math.asin(e))
    return math.sqrt(s / (4 * math.pi))


def surface(eps: float, a: float, x: np.ndarray):
    """r(theta) and r_theta / r of the spheroid (Eq. 5.270) at cos theta
    = x."""
    c2 = x * x
    s2 = 1 - c2
    e2 = eps * eps
    q = s2 + e2 * c2
    r = a / np.sqrt(q)
    # dr/dtheta = a sin cos (e^2 - 1) q^(-3/2)
    rt_over_r = np.sqrt(s2) * x * (e2 - 1) / q
    return r, rt_over_r


# -- special functions --------------------------------------------------------

def wigner_d(x: np.ndarray, m: int, n: int, smax: int) -> np.ndarray:
    """d^s_{mn}(theta) for s = 0 .. smax at cos theta = x, rows by s
    (zero below s_min), by the recurrence (B.22) from (B.23), (B.24)."""
    x = np.asarray(x, dtype=float)
    out = np.zeros((smax + 1,) + x.shape)
    smin = max(abs(m), abs(n))
    if smin > smax:
        return out
    xi = 1.0 if n >= m else (-1.0) ** (m - n)
    am, ap = abs(m - n), abs(m + n)
    lf = math.lgamma
    c = xi * 2.0 ** (-smin) * math.exp(0.5 * (lf(2 * smin + 1) - lf(am + 1)
                                               - lf(ap + 1)))
    out[smin] = c * (1 - x) ** (am / 2) * (1 + x) ** (ap / 2)
    for s in range(smin, smax):
        if s == 0:                      # m = n = 0: Legendre
            out[1] = x
            continue
        t1 = (2 * s + 1) * (s * (s + 1) * x - m * n) * out[s]
        t2 = (s + 1) * math.sqrt(s * s - m * m) * math.sqrt(s * s - n * n) \
            * out[s - 1]
        out[s + 1] = (t1 - t2) / (s * math.sqrt((s + 1) ** 2 - m * m)
                                  * math.sqrt((s + 1) ** 2 - n * n))
    return out


def pi_tau_d(x: np.ndarray, m: int, nmax: int):
    """pi_mn, tau_mn (Eqs. 5.16, 5.17) and d^n_{0m} for n = 0 .. nmax,
    rows by n, at cos theta = x (inside (-1, 1))."""
    d = wigner_d(x, 0, m, nmax + 1)
    sin = np.sqrt(1 - x * x)
    pi = m * d[:nmax + 1] / sin
    tau = np.zeros_like(d[:nmax + 1])
    for s in range(max(1, m), nmax + 1):
        # (B.26) with the first index 0
        lo = (s + 1) * math.sqrt((s * s) * (s * s - m * m)) / (s * (2 * s + 1))
        hi = s * math.sqrt((s + 1) ** 2 * ((s + 1) ** 2 - m * m)) \
            / ((s + 1) * (2 * s + 1))
        tau[s] = (-lo * d[s - 1] + hi * d[s + 1]) / sin
    return pi, tau, d[:nmax + 1]


def bessel_j(z: np.ndarray, nmax: int, extra: int) -> np.ndarray:
    """j_n(z) for n = 0 .. nmax, rows by n, by the downward ratio (Eqs.
    5.255 to 5.259) started at nmax + extra."""
    z = np.asarray(z)
    top = nmax + extra
    rr = z / (2 * top + 1)
    ratios = np.empty((top + 1,) + z.shape, dtype=complex)
    ratios[top] = rr
    for n in range(top - 1, -1, -1):
        rr = 1.0 / ((2 * n + 1) / z - rr)
        ratios[n] = rr
    out = np.empty((nmax + 1,) + z.shape, dtype=complex)
    out[0] = ratios[0] * np.cos(z) / z
    for n in range(1, nmax + 1):
        out[n] = ratios[n] * out[n - 1]
    return out


def bessel_y(z: np.ndarray, nmax: int) -> np.ndarray:
    """y_n(z) for real z, n = 0 .. nmax, upward (Eqs. 5.262, 5.263)."""
    z = np.asarray(z, dtype=float)
    out = np.empty((nmax + 1,) + z.shape)
    ym1 = np.sin(z) / z
    out[0] = -np.cos(z) / z
    if nmax >= 1:
        out[1] = (1 / z) * out[0] - ym1
    for n in range(1, nmax):
        out[n + 1] = (2 * n + 1) / z * out[n] - out[n - 1]
    return out


def riccati_derivative(f: np.ndarray, z: np.ndarray, fm1: np.ndarray):
    """(1/z) d/dz [z f_n(z)] = f_{n-1} - n f_n / z (Eqs. 5.260, 5.264)
    for n = 1 .. nmax; f_{-1} = fm1. Rows by n from 0 (row 0 unused)."""
    n = np.arange(f.shape[0]).reshape((-1,) + (1,) * (f.ndim - 1))
    prev = np.concatenate([fm1[None], f[:-1]], axis=0)
    return prev - n * f / z


# -- the T matrix -------------------------------------------------------------

def gauss_legendre(n: int):
    """Gauss-Legendre points and weights on [-1, 1] by Newton's method on
    the three-term recurrence of P_n, in float64 (DECISIONS.md section
    171). NumPy's leggauss returns weights accurate only to about 1e-11
    relative at 150 points and 6e-10 at 400; the EBCM's Hankel terms
    cancel so strongly that this decided C_sca of the large, flat
    spheroids of section 170 to percents. These are within 1e-13 at 150
    points and 2e-12 at 400."""
    k = np.arange(1, n + 1)
    x = np.cos(np.pi * (k - 0.25) / (n + 0.5))
    for _ in range(100):
        p0, p1 = np.ones_like(x), x.copy()
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        dp = n * (x * p1 - p0) / (x * x - 1)
        dx = p1 / dp
        x = x - dx
        if np.max(np.abs(dx)) < 1e-16:
            break
    p0, p1 = np.ones_like(x), x.copy()
    for j in range(2, n + 1):
        p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
    dp = n * (x * p1 - p0) / (x * x - 1)
    w = 2 / ((1 - x * x) * dp * dp)
    order = np.argsort(x)
    return x[order], w[order]


def _gauss(ng: int):
    return gauss_legendre(ng)


@functools.lru_cache(maxsize=None)
def _gauss_cached(ng: int):
    return _gauss(ng)


def t_matrix(eps: float, x_eq: float, mr: complex, nmax: int, ng: int,
             equal: str = "surface", mmax: int | None = None):
    """The T matrix in the particle's frame, a list of blocks by m = 0 ..
    mmax, each a dict of the four (nmax - max(1, m) + 1)-square
    sub-blocks 'T11', 'T12', 'T21', 'T22' indexed from n = max(1, m).
    eps = a / b; x_eq = k1 r of the equal-surface or equal-volume
    sphere; k1 = 1; ng Gauss points on [-1, 1]."""
    if mmax is None:
        mmax = nmax
    if equal == "surface":
        rv = x_eq / _surface_radius(eps, 1.0)
    else:
        rv = x_eq
    a = rv * eps ** (1 / 3)
    xg, wg = _gauss_cached(ng)
    half = xg < 0                      # restrict to cos theta in [-1, 0)
    xh, wh = xg[half], 2 * wg[half]
    r, rt = surface(eps, a, xh)
    kr1 = r
    kr2 = mr * r
    zmax = float(np.max(np.abs(kr2)))
    extra = int(zmax) + 40
    jn1 = bessel_j(kr1.astype(complex), nmax, extra).real
    yn1 = bessel_y(kr1, nmax)
    hn1 = jn1 + 1j * yn1
    jm1_1 = np.cos(kr1) / kr1                # j_{-1}
    ym1_1 = np.sin(kr1) / kr1                # y_{-1}
    dj1 = riccati_derivative(jn1, kr1, jm1_1)
    dh1 = dj1 + 1j * riccati_derivative(yn1, kr1, ym1_1)
    jn2 = bessel_j(kr2, nmax, extra)
    dj2 = riccati_derivative(jn2, kr2, np.cos(kr2) / kr2)
    r2w = r * r * wh
    blocks = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn = np.arange(n0, nmax + 1)
        if len(nn) == 0:
            break
        pi, tau, d = pi_tau_d(xh, m, nmax)
        pi, tau, d = pi[n0:], tau[n0:], d[n0:]
        cn = np.sqrt((2 * nn + 1) / (nn * (nn + 1.0)))
        cnn = np.outer(cn, cn)
        nfac = nn * (nn + 1.0)
        par = (nn[:, None] + nn[None, :]) % 2       # 0 even, 1 odd
        h, dh = hn1[n0:], dh1[n0:]
        jr, djr = jn1[n0:], dj1[n0:]
        j2, dj2b = jn2[n0:], dj2[n0:]
        pt = pi[:, None, :] * tau[None, :, :] + tau[:, None, :] * pi[None, :, :]
        pp = pi[:, None, :] * pi[None, :, :] + tau[:, None, :] * tau[None, :, :]
        out = {}
        for rg, hh, dhh in ((False, h, dh), (True, jr.astype(complex), djr)):
            # J11, J12, J21, J22 of (5.196)-(5.199); n first index (h),
            # n' second index (j of k2 r).
            j11 = -0.5j * np.einsum("ap,bp,abp,p->ab", hh, j2, pt, r2w)
            j12 = 0.5 * (np.einsum("bp,ap,abp,p->ab", j2, dhh, pp, r2w)
                         + np.einsum("bp,a,ap,ap,bp,p->ab", j2, nfac, hh / kr1,
                                     d, tau, rt * r2w))
            j21 = -0.5 * (np.einsum("ap,bp,abp,p->ab", hh, dj2b, pp, r2w)
                          + np.einsum("ap,b,bp,ap,bp,p->ab", hh, nfac, j2 / kr2,
                                      tau, d, rt * r2w))
            j22 = -0.5j * (np.einsum("ap,bp,abp,p->ab", dhh, dj2b, pt, r2w)
                           + np.einsum("a,ap,bp,ap,bp,p->ab", nfac, hh / kr1,
                                       dj2b, pi, d, rt * r2w)
                           + np.einsum("ap,b,bp,ap,bp,p->ab", dhh, nfac,
                                       j2 / kr2, pi, d, rt * r2w))
            j11, j12, j21, j22 = (cnn * j for j in (j11, j12, j21, j22))
            # parity zeros (5.208), (5.209)
            j11[par == 0] = 0
            j22[par == 0] = 0
            j12[par == 1] = 0
            j21[par == 1] = 0
            if m == 0:                      # (5.200), (5.201)
                j11[:] = 0
                j22[:] = 0
            k2 = mr
            q11 = -1j * k2 * j21 - 1j * j12
            q12 = -1j * k2 * j11 - 1j * j22
            q21 = -1j * k2 * j22 - 1j * j11
            q22 = -1j * k2 * j12 - 1j * j21
            out["rg" if rg else "q"] = np.block([[q11, q12], [q21, q22]])
        q, rgq = out["q"], out["rg"]
        # T = -RgQ Q^-1, i.e. T Q = -RgQ: solve Q^T T^T = -RgQ^T
        t = -np.linalg.solve(q.T, rgq.T).T
        k = len(nn)
        blocks.append({"m": m, "n0": n0, "T11": t[:k, :k], "T12": t[:k, k:],
                       "T21": t[k:, :k], "T22": t[k:, k:]})
    return blocks


def cross_sections(blocks):
    """C_ext and C_sca in units of 1 / k1^2 (Eqs. 5.107, 5.141)."""
    ext = sca = 0.0
    for b in blocks:
        f = 1.0 if b["m"] == 0 else 2.0
        ext += f * float(np.real(np.trace(b["T11"]) + np.trace(b["T22"])))
        sca += f * sum(float(np.sum(np.abs(b[k]) ** 2))
                       for k in ("T11", "T12", "T21", "T22"))
    return -2 * math.pi * ext, 2 * math.pi * sca


def _c12(t, nmax):
    """C1 and C2 of Eqs. (5.267), (5.268) from the m = 0 block, as
    arrays over n_max (cumulative)."""
    b = t[0]
    n = np.arange(1, nmax + 1)
    d11 = np.diag(b["T11"])[:nmax]
    d22 = np.diag(b["T22"])[:nmax]
    c1 = -2 * math.pi * np.cumsum((2 * n + 1) * (d11 + d22).real)
    c2 = 2 * math.pi * np.cumsum((2 * n + 1) * (abs(d11) ** 2 + abs(d22) ** 2))
    return c1, c2


def converge(eps, x_eq, mr, ddelt=1e-3, ndgs=2, equal="surface",
             nstart=None, nlimit=200, nglimit=1000):
    """The convergence procedure of Eqs. (5.266) to (5.269): n_max is
    raised one at a time, from x + 4.05 x^(1/3) of the largest semi-axis
    and for at most 40 steps, until C1 and C2 of the m = 0 block change
    by at most 0.1 ddelt; n~_max is the smallest n with C1, C2 within 0.1
    ddelt of their values at n_max; then the number of Gauss points,
    started at ndgs n_max, is raised in steps of 4 until C1 and C2 at
    n_max move by at most 0.1 ddelt. Returns (nmax, ntilde, ng)."""
    if equal == "surface":
        xmax = x_eq / _surface_radius(eps, 1.0) * max(eps ** (1 / 3),
                                                     eps ** (-2 / 3))
    else:
        xmax = x_eq * max(eps ** (1 / 3), eps ** (-2 / 3))
    n = nstart or max(4, int(xmax + 4.05 * xmax ** (1 / 3)))
    nlimit = min(nlimit, n + 40)
    tol = 0.1 * ddelt
    prev = None
    while True:
        ng = ndgs * n
        if ng % 2:
            ng += 1
        t = t_matrix(eps, x_eq, mr, n, ng, equal, mmax=0)
        c1, c2 = _c12(t, n)
        cur = (c1[-1], c2[-1])
        if prev is not None:
            e = max(abs(cur[0] - prev[0]) / abs(cur[0]),
                    abs(cur[1] - prev[1]) / abs(cur[1]))
            if e <= tol:
                break
        prev = cur
        n += 1
        if n > nlimit:
            raise RuntimeError("n_max did not converge")
    nmax = n
    # recompute at nmax for n~ and the Gauss points
    ng = ndgs * nmax + (ndgs * nmax) % 2
    t = t_matrix(eps, x_eq, mr, nmax, ng, equal, mmax=0)
    c1, c2 = _c12(t, nmax)
    ntilde = nmax
    for k in range(1, nmax + 1):
        if max(abs(c1[k - 1] - c1[-1]) / abs(c1[-1]),
               abs(c2[k - 1] - c2[-1]) / abs(c2[-1])) <= tol:
            ntilde = k
            break
    base = (c1[-1], c2[-1])
    while True:
        ng2 = ng + 4
        t = t_matrix(eps, x_eq, mr, nmax, ng2, equal, mmax=0)
        c1, c2 = _c12(t, nmax)
        e = max(abs(c1[-1] - base[0]) / abs(c1[-1]),
                abs(c2[-1] - base[1]) / abs(c2[-1]))
        if e <= tol:
            break
        ng, base = ng2, (c1[-1], c2[-1])
        if ng > nglimit:
            raise RuntimeError("the Gauss points did not converge")
    return nmax, ntilde, ng


# -- Clebsch-Gordan coefficients ----------------------------------------------

_LF = np.array([math.lgamma(k + 1) for k in range(2000)])


def _lf(k):
    """log k! for integer arrays (k >= 0 where used)."""
    return _LF[np.clip(k, 0, None)]


def cg_exact(n1, m1, n2, m2, n, m):
    """C^{nm}_{n1 m1 n2 m2} by the algebraic sum (D.1), in exact integers
    then a float; for the tests."""
    from fractions import Fraction
    if m != m1 + m2 or abs(m1) > n1 or abs(m2) > n2 or abs(m) > n:
        return 0.0
    if not abs(n1 - n2) <= n <= n1 + n2:
        return 0.0
    f = math.factorial
    pre = Fraction(f(n1 + n2 - n) * f(n1 - n2 + n) * f(-n1 + n2 + n),
                   f(n1 + n2 + n + 1))
    pre *= f(n1 + m1) * f(n1 - m1) * f(n2 + m2) * f(n2 - m2) * f(n + m) \
        * f(n - m) * (2 * n + 1)
    tot = Fraction(0)
    for p in range(0, n1 + n2 - n + 1):
        args = (n1 + n2 - n - p, n1 - m1 - p, n2 + m2 - p,
                n - n2 + m1 + p, n - n1 - m2 + p)
        if min(args) < 0:
            continue
        den = f(p)
        for a in args:
            den *= f(a)
        tot += Fraction((-1) ** p, den)
    if not tot:
        return 0.0
    return math.copysign(math.sqrt(float(tot * tot * pre)), tot)


def cg_vec(n, m, n1, mp, length):
    """C^{n' mp}_{n m, n1, mp - m} for n' = 0 .. length - 1 (last axis),
    for broadcast integer arrays n, m, n1, mp, by the two-way recursion
    of Eqs. (D.12) to (D.26)."""
    n, m, n1, mp = np.broadcast_arrays(*(np.asarray(v, dtype=np.int64)
                                         for v in (n, m, n1, mp)))
    m2 = mp - m
    shape = n.shape
    want = length
    length = max(length, int(np.max(n + n1)) + 1)
    out = np.zeros(shape + (length,))
    valid = (np.abs(m) <= n) & (np.abs(m2) <= n1)
    nmin = np.maximum(np.abs(n - n1), np.abs(mp))
    nmax = n + n1
    valid &= nmin <= nmax
    if not valid.any():
        return out[..., :want]
    nmid = (nmin + nmax) // 2
    fl = lambda v: v.astype(float)  # noqa: E731
    # initial values at Nmin
    a = np.abs(n - n1)
    case1 = (a >= np.abs(mp)) & (n >= n1)
    case2 = (a >= np.abs(mp)) & (n < n1)
    case3 = (a < np.abs(mp)) & (mp >= 0)
    lg1 = 0.5 * (_lf(n + m) + _lf(n - m) + _lf(2 * n1) + _lf(2 * n - 2 * n1 + 1)
                 - _lf(2 * n + 1) - _lf(n1 + mp - m) - _lf(n1 - mp + m)
                 - _lf(n - n1 + mp) - _lf(n - n1 - mp))
    s1 = np.where((n1 + mp + m) % 2 == 0, 1.0, -1.0)
    lg2 = 0.5 * (_lf(n1 + m2) + _lf(n1 - m2) + _lf(2 * n) + _lf(2 * n1 - 2 * n + 1)
                 - _lf(2 * n1 + 1) - _lf(n + mp - m2) - _lf(n - mp + m2)
                 - _lf(n1 - n + mp) - _lf(n1 - n - mp))
    s2 = np.where((n + mp + m2) % 2 == 0, 1.0, -1.0)
    amp = np.abs(mp)
    # case 3 for mp >= 0; case 4 maps (m, mp) to (-m, -mp)
    mm = np.where(mp >= 0, m, -m)
    lg3 = 0.5 * (_lf(2 * amp + 1) + _lf(n + n1 - amp) + _lf(n + mm)
                 + _lf(n1 + amp - mm) - _lf(n + n1 + amp + 1)
                 - _lf(n - n1 + amp) - _lf(n1 - n + amp) - _lf(n - mm)
                 - _lf(n1 - amp + mm))
    s3 = np.where((n + mm) % 2 == 0, 1.0, -1.0)
    s4 = np.where((n + n1 + mp) % 2 == 0, 1.0, -1.0)
    s34 = np.where(mp >= 0, s3, s3 * s4)
    init_up = np.where(case1, s1 * np.exp(lg1),
                       np.where(case2, s2 * np.exp(lg2), s34 * np.exp(lg3)))
    del case3
    init_dn = np.exp(0.5 * (_lf(2 * n) + _lf(2 * n1) + _lf(n + n1 + mp)
                            + _lf(n + n1 - mp) - _lf(2 * n + 2 * n1) - _lf(n + m)
                            - _lf(n - m) - _lf(n1 + mp - m) - _lf(n1 - mp + m)))
    fn, fm, fn1, fmp = fl(n), fl(m), fl(n1), fl(mp)
    # upward to Nmid
    prev2 = np.zeros(shape)
    prev = np.zeros(shape)
    for k in range(length):
        at = valid & (k == nmin)
        up = valid & (k > nmin) & (k <= nmid)
        cur = np.zeros(shape)
        cur = np.where(at, init_up, cur)
        if up.any():
            kk = float(k)
            with np.errstate(divide="ignore", invalid="ignore"):
                aa = np.sqrt(4 * kk * kk * (2 * kk + 1) * (2 * kk - 1)
                             / ((kk + fmp) * (kk - fmp) * (fn1 - fn + kk)
                                * (fn - fn1 + kk) * (fn + fn1 - kk + 1)
                                * (fn + fn1 + kk + 1)))
                bb = (2 * fm - fmp) / 2
                if k > 1:
                    bb = bb + fmp * (fn1 * (fn1 + 1) - fn * (fn + 1)) \
                        / (2 * kk * (kk - 1))
                cc = np.sqrt((kk - fmp - 1) * (kk + fmp - 1) * (fn1 - fn + kk - 1)
                             * (fn - fn1 + kk - 1) * (fn + fn1 - kk + 2)
                             * (fn + fn1 + kk)
                             / (4 * (kk - 1) ** 2 * (2 * kk - 3) * (2 * kk - 1)))
                two = np.where(k - 2 >= nmin, cc * prev2, 0.0)
                val = aa * (bb * prev - two)
            cur = np.where(up, val, cur)
        out[..., k] = cur
        prev2, prev = prev, cur
    # downward from Nmax to Nmid + 1
    nxt2 = np.zeros(shape)
    nxt = np.zeros(shape)
    for k in range(length - 1, -1, -1):
        at = valid & (k == nmax) & (k > nmid)
        dn = valid & (k < nmax) & (k > nmid)
        cur = out[..., k]
        cur = np.where(at, init_dn, cur)
        if dn.any():
            kk = float(k)
            with np.errstate(divide="ignore", invalid="ignore"):
                dd = np.sqrt(4 * (kk + 1) ** 2 * (2 * kk + 1) * (2 * kk + 3)
                             / ((kk + fmp + 1) * (kk - fmp + 1)
                                * (fn1 - fn + kk + 1) * (fn - fn1 + kk + 1)
                                * (fn + fn1 - kk) * (fn + fn1 + kk + 2)))
                ee = ((2 * fm - fmp) * (kk + 2) * (kk + 1) - fmp * fn * (fn + 1)
                      + fmp * fn1 * (fn1 + 1)) / (2 * (kk + 2) * (kk + 1))
                ff = np.sqrt(np.clip((kk - fmp + 2) * (kk + fmp + 2)
                                     * (fn1 - fn + kk + 2) * (fn - fn1 + kk + 2)
                                     * (fn + fn1 - kk - 1) * (fn + fn1 + kk + 3),
                                     0, None)
                             / (4 * (kk + 2) ** 2 * (2 * kk + 5) * (2 * kk + 3)))
                two = np.where(k + 2 <= nmax, ff * nxt2, 0.0)
                val = dd * (ee * nxt - two)
            cur = np.where(dn, val, cur)
        out[..., k] = cur
        nxt2, nxt = nxt, cur
    return out[..., :want]


# -- random orientation -------------------------------------------------------

def _tj(blocks, nt):
    """T^1 and T^2 of Eqs. (5.124), (5.125) as arrays [m + nt, n, n'],
    for |m|, n, n' <= nt, from the blocks m >= 0 and Eq. (5.37)."""
    t1 = np.zeros((2 * nt + 1, nt + 1, nt + 1), dtype=complex)
    t2 = np.zeros_like(t1)
    for b in blocks:
        m, n0 = b["m"], b["n0"]
        if m > nt:
            break
        k = nt - n0 + 1
        if k <= 0:
            continue
        sl = slice(n0, nt + 1)
        t11, t12 = b["T11"][:k, :k], b["T12"][:k, :k]
        t21, t22 = b["T21"][:k, :k], b["T22"][:k, :k]
        t1[nt + m, sl, sl] = t11 + t12 + t21 + t22
        t2[nt + m, sl, sl] = t11 + t12 - t21 - t22
        if m > 0:      # T^{kl}_{-m} = (-1)^{k+l} T^{kl}_{m}
            t1[nt - m, sl, sl] = t11 - t12 - t21 + t22
            t2[nt - m, sl, sl] = t11 - t12 + t21 - t22
    return t1, t2


def orientation_d(blocks, nt):
    """The sums D^{pq}_{mni} of Eqs. (5.132) to (5.136) for one particle
    (k1 = 1), arrays [m + nt, n, i], through A (Eq. 5.123) and B (Eq.
    5.122)."""
    t1, t2 = _tj(blocks, nt)
    nn = np.arange(nt + 1)
    ms = np.arange(-nt, nt + 1)
    n1max = 2 * nt
    phase = (1j) ** (nn[None, :] - nn[:, None]) / np.sqrt(2 * nn[None, :] + 1)
    b1 = np.zeros((2 * nt + 1, nt + 1, n1max + 1), dtype=complex)
    b2 = np.zeros_like(b1)
    for n1 in range(n1max + 1):
        # C^{n' m1}_{n m1 n1 0}, axes [n, m1, n']
        ca = cg_vec(nn[:, None], ms[None, :], n1, ms[None, :], nt + 1)
        a1 = phase * np.einsum("amb,mab->ab", ca, t1)
        a2 = phase * np.einsum("amb,mab->ab", ca, t2)
        # C^{n' 1}_{n m n1, 1-m}, axes [m, n, n']
        cb = cg_vec(nn[None, :], ms[:, None], n1, 1, nt + 1)
        b1[:, :, n1] = np.einsum("mab,ab->ma", cb, a1)
        b2[:, :, n1] = np.einsum("mab,ab->ma", cb, a2)
    w = 2 * np.arange(n1max + 1) + 1.0
    # B_{2-m}: index m + nt -> (2 - m) + nt
    sh1 = np.zeros_like(b1)
    sh2 = np.zeros_like(b2)
    for i, m in enumerate(ms):
        j = 2 - m + nt
        if 0 <= j <= 2 * nt:
            sh1[i], sh2[i] = b1[j], b2[j]
    d = {
        "00": np.einsum("mak,mbk,k->mab", b1, b1.conj(), w),
        "0-0": np.einsum("mak,mbk,k->mab", b2, b2.conj(), w),
        "22": np.einsum("mak,mbk,k->mab", b1, sh1.conj(), w),
        "2-2": np.einsum("mak,mbk,k->mab", b2, sh2.conj(), w),
        "02": np.einsum("mak,mbk,k->mab", b2, sh1.conj(), w),
    }
    return d


def pad_d(d, nt, ntot):
    """D arrays of order nt placed in arrays of order ntot >= nt."""
    out = {}
    for k, v in d.items():
        a = np.zeros((2 * ntot + 1, ntot + 1, ntot + 1), dtype=complex)
        a[ntot - nt:ntot + nt + 1, :nt + 1, :nt + 1] = v
        out[k] = a
    return out


def expansion(d, csca, nt):
    """The Stokes expansion coefficients alpha_1..4 and beta_1, 2 (Eqs.
    4.109 to 4.114) from the circular ones (Eqs. 5.126 to 5.131), given
    the D sums and C_sca in the same units (k1 = 1), for s = 0 .. 2 nt."""
    nn = np.arange(nt + 1)
    ms = np.arange(-nt, nt + 1)
    smax = 2 * nt
    res = {k: np.zeros(smax + 1) for k in
           ("alpha1", "alpha2", "alpha3", "alpha4", "beta1", "beta2")}
    ii = np.arange(nt + 1)
    for s in range(smax + 1):
        h = (2 * s + 1) * math.pi / csca * np.sqrt(
            (2 * nn[:, None] + 1) / (2 * ii[None, :] + 1.0))
        h[0, :] = 0
        h[:, 0] = 0
        sign = np.where((nn[:, None] + ii[None, :] + s) % 2 == 0, 1.0, -1.0)
        c1 = cg_vec(nn, 1, s, 1, nt + 1)            # C^{i1}_{n1 s0}
        c1b = cg_vec(nn, -1, s, 1, nt + 1)          # C^{i1}_{n,-1 s2}
        ca = cg_vec(nn[:, None], ms[None, :], s, ms[None, :], nt + 1)
        cb = cg_vec(nn[:, None], -ms[None, :], s, 2 - ms[None, :], nt + 1)
        in00 = np.einsum("nmi,mni->ni", ca, d["00"])
        in0m0 = np.einsum("nmi,mni->ni", ca, d["0-0"])
        in22 = np.einsum("nmi,mni->ni", cb, d["22"])
        in2m2 = np.einsum("nmi,mni->ni", cb, d["2-2"])
        in02 = np.einsum("nmi,mni->ni", cb, d["02"])
        g00 = np.sum(h * c1 * in00)
        g0m0 = np.sum(h * sign * c1 * in0m0)
        g22 = np.sum(h * c1b * in22)
        g2m2 = np.sum(h * sign * c1b * in2m2)
        g02 = -np.sum(h * c1 * in02)
        res["alpha1"][s] = (g00 + g0m0).real
        res["alpha2"][s] = (g22 + g2m2).real
        res["alpha3"][s] = (g22 - g2m2).real
        res["alpha4"][s] = (g00 - g0m0).real
        res["beta1"][s] = 2 * g02.real
        res["beta2"][s] = 2 * g02.imag
    return res


def scattering_matrix_elements(coef, angles_deg):
    """F11, F22, F33, F44, F12, F34 by Eqs. (4.75) to (4.80)."""
    x = np.cos(np.radians(np.asarray(angles_deg, dtype=float)))
    smax = len(coef["alpha1"]) - 1
    d00 = wigner_d(x, 0, 0, smax)
    d22 = wigner_d(x, 2, 2, smax)
    d2m2 = wigner_d(x, 2, -2, smax)
    d02 = wigner_d(x, 0, 2, smax)
    a1 = coef["alpha1"] @ d00
    a4 = coef["alpha4"] @ d00
    p = (coef["alpha2"] + coef["alpha3"]) @ d22
    q = (coef["alpha2"] - coef["alpha3"]) @ d2m2
    return {"f11": a1, "f22": (p + q) / 2, "f33": (p - q) / 2, "f44": a4,
            "f12": -(coef["beta1"] @ d02), "f34": -(coef["beta2"] @ d02)}


def particle(eps, x_eq, mr, equal="surface", ddelt=1e-3, ndgs=2,
             nmax=None, ng=None, ntilde=None):
    """One particle in random orientation: C_ext, C_sca (k1 = 1), the D
    sums, and the orders used. With nmax and ng given, no convergence
    procedure is run (ntilde defaults to nmax)."""
    if nmax is None:
        nmax, nt, ng = converge(eps, x_eq, mr, ddelt, ndgs, equal)
    else:
        nt = ntilde or nmax
    blocks = t_matrix(eps, x_eq, mr, nmax, ng, equal)
    # C_ext by Eq. (5.107) over n <= n_max and m <= n~_max; C_sca by
    # Eq. (5.141) over the n, n', m <= n~_max the averaging uses, so
    # that alpha_1 at s = 0 is one (the built code does the same).
    cext, _ = cross_sections([b for b in blocks if b["m"] <= nt])
    trunc = [{"m": b["m"], "n0": b["n0"],
              **{k: b[k][:nt - b["n0"] + 1, :nt - b["n0"] + 1]
                 for k in ("T11", "T12", "T21", "T22")}}
             for b in blocks if b["m"] <= nt]
    _, csca = cross_sections(trunc)
    d = orientation_d(blocks, nt)
    return {"cext": cext, "csca": csca, "d": d, "nmax": nmax, "nt": nt,
            "ng": ng}


# -- sizes --------------------------------------------------------------------

def power_law_limits(reff: float, veff: float) -> tuple[float, float]:
    """r1 and r2 of the power law n(r) ~ r^-3 (Eq. 5.244) with the given
    effective radius and variance (Eqs. 5.248 to 5.250)."""
    def ratio(t):           # (t + 1) ln t / (2 (t - 1)) = 1 + veff
        return (t + 1) * math.log(t) / (2 * (t - 1)) - (1 + veff)
    lo, hi = 1 + 1e-9, 1e6
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if ratio(mid) > 0:
            hi = mid
        else:
            lo = mid
    t = math.sqrt(lo * hi)
    r1 = reff * math.log(t) / (t - 1)
    return r1, r1 * t


def ensemble(eps, radii, weights, wavelength, mr, equal="surface",
             ddelt=1e-3, ndgs=2, orders=None, log=None, all_orders=False):
    """Sum over particles of equivalent-sphere radii with number weights
    (Eqs. 5.272 to 5.275): C_ext and C_sca per particle (the weights
    normalised to sum to one; units of the wavelength squared), the
    albedo, the mean cosine and the expansion coefficients. orders, if
    given, is a list of (nmax, ng, ntilde) per radius."""
    k1 = 2 * math.pi / wavelength
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    parts = []
    for i, r in enumerate(radii):
        if orders is not None:
            o = orders[i]
        elif all_orders:
            nm, _, ng = converge(eps, k1 * r, mr, ddelt, ndgs, equal)
            o = (nm, ng, nm)
        else:
            o = (None, None, None)
        p = particle(eps, k1 * r, mr, equal, ddelt, ndgs, *o)
        parts.append(p)
        if log:
            log(f"r={r:.6f} nmax={p['nmax']} nt={p['nt']} ng={p['ng']}")
    ntot = max(p["nt"] for p in parts)
    dsum = None
    cext = csca = 0.0
    for wi, p in zip(w, parts):
        dd = pad_d(p["d"], p["nt"], ntot)
        if dsum is None:
            dsum = {k: wi * v for k, v in dd.items()}
        else:
            for k in dsum:
                dsum[k] += wi * dd[k]
        cext += wi * p["cext"]
        csca += wi * p["csca"]
    coef = expansion(dsum, csca, ntot)
    return {"cext": cext / k1 ** 2, "csca": csca / k1 ** 2,
            "albedo": csca / cext, "g": coef["alpha1"][1] / 3,
            "coef": coef, "orders": [(p["nmax"], p["ng"], p["nt"]) for p in parts]}


def power_law(eps, reff, veff, npts, wavelength, mr, **kw):
    """The power law on npts Gauss points between r1 and r2."""
    r1, r2 = power_law_limits(reff, veff)
    x, wq = np.polynomial.legendre.leggauss(npts)
    r = r1 + (r2 - r1) * (x + 1) / 2
    w = wq * (r2 - r1) / 2 * r ** -3.0
    out = ensemble(eps, r, w, wavelength, mr, **kw)
    out["r1"], out["r2"] = r1, r2
    return out


# -- the reference code, built for the checks ---------------------------------

_INPUTS = ("RAT", "NDISTR", "AXMAX", "NPNAX", "B", "GAM", "NKMAX", "EPS",
           "NP", "LAM", "MRR", "MRI", "DDELT", "NPNA", "NDGS")


def patch_reference(src: str, params: dict, mono: bool = False,
                    quad: bool = False) -> str:
    """Mishchenko's tmd.lp.f (www.giss.nasa.gov/staff/mmishchenko/tmatrix/,
    not shipped) with its input lines set to params, its printed
    numbers widened to 16 digits, and its commented trace of the orders
    used per size (PRINT 6070) turned on. With mono, R1 and R2 are set
    for one size as the book's section 5.11.6 says. Nothing else of the
    code is changed."""
    lines = src.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("C   New release"))
    lines = lines[start:]
    out = []
    for line in lines:
        s = line.strip()
        name = s.split("=")[0].strip() if "=" in s else ""
        if (line.startswith("      ") and name in _INPUTS and name in params
                and s.count("=") == 1 and not s.startswith(("IF", "DO"))
                and out and any(o.startswith("C  INPUT DATA") for o in out[-30:])):
            v = params[name]
            if isinstance(v, int):
                line = f"      {name}={v}"
            else:
                # REAL*16 codes take Q constants, else a double rounds them
                e = "Q" if quad else "D"
                t = repr(float(v))
                line = f"      {name}={t.replace('e', e)}" + ("" if "e" in t else e + "0")
        elif mono and s == "R1=0.89031D0*AXI":
            line = "         R1=0.9999999D0*AXI"
        elif mono and s == "R2=1.56538D0*AXI":
            line = "         R2=1.0000001D0*AXI"
        elif s.startswith("C           PRINT 6070"):
            line = "            PRINT 6070, I,NMAX,NMAX1,NGAUSS"
        elif s.startswith("9100") and "FORMAT" in s:
            line = line.replace("D12.6", "D24.16")
        elif s.startswith("&") and "'CSCA=',D12.6" in s:
            line = line.replace("D12.6", "D24.16")
        elif s.startswith("&          2X,'W=',D12.6"):
            line = line.replace("D12.6", "D24.16")
        elif s.startswith("575") and "FORMAT(6D14.7)" in s:
            line = line.replace("6D14.7", "6D25.16")
        elif s.startswith("1004 FORMAT"):
            line = line.replace("6F11.4", "6D25.16")
        out.append(line)
    return "\n".join(out) + "\n"


def run_reference(code_dir, params, mono=False, workdir=None, code="tmd"):
    """Build the patched reference code with gfortran and run it in a
    fresh directory; returns its parsed output. code "tmd" is the
    double-precision tmd.lp.f with lpd.f, "tmq" the extended-precision
    (REAL*16) tmq.lp.f with lpq.f."""
    import subprocess
    import tempfile
    code_dir = pathlib.Path(code_dir)
    work = pathlib.Path(workdir or tempfile.mkdtemp(prefix=code + "_"))
    work.mkdir(parents=True, exist_ok=True)
    lp = "lpd.f" if code == "tmd" else "lpq.f"
    src = (code_dir / f"{code}.lp.f").read_text(errors="replace")
    text = patch_reference(src, params, mono, quad=code == "tmq")
    lptext = (code_dir / lp).read_text(errors="replace")
    if code == "tmq":
        text, lptext = quad_for_gfortran(text), quad_for_gfortran(lptext)
    (work / f"{code}.f").write_text(text)
    (work / lp).write_text(lptext)
    (work / f"{code}.par.f").write_text(
        (code_dir / f"{code}.par.f").read_text(errors="replace"))
    subprocess.run(["gfortran", "-O2", "-std=legacy", "-w", "-o", code,
                    f"{code}.f", lp], cwd=work, check=True)
    subprocess.run([f"./{code}"], cwd=work, check=True, capture_output=True)
    runs = parse_reference((work / "test").read_text())
    _wide_coefficients(runs, (work / "tmatr.write").read_text())
    return runs


def _wide_coefficients(runs, text):
    """The expansion coefficients at 16 digits from the code's unit 10
    (tmatr.write): per run, the albedo and the count, then the rows."""
    rows = [ln.split() for ln in text.splitlines() if ln.strip()]
    i = 0
    for run in runs:
        count = int(rows[i][1])
        run["coef_wide"] = [[_num(v) for v in r] for r in rows[i + 1:i + 1 + count]]
        i += 1 + count


def _num(s):
    return float(s.replace("D", "E"))


def parse_reference(text):
    """The runs (one per size distribution) of the code's output file:
    the orders per size, C_ext, C_sca, the albedo, the mean cosine, the
    expansion coefficients and F."""
    runs = []
    cur = None
    mode = None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("R1="):
            cur = {"orders": [], "coef": [], "f": []}
            runs.append(cur)
            p = s.replace("=", " ").split()
            cur["r1"], cur["r2"] = float(p[1]), float(p[3])
            mode = "orders"
        elif cur is None:
            continue
        elif s.startswith("CEXT="):
            p = s.replace("=", " ").split()
            cur["cext"], cur["csca"] = _num(p[1]), _num(p[3])
            cur["albedo"], cur["g"] = _num(p[5]), _num(p[7])
            mode = None
        elif s.startswith("S ") and "ALPHA1" in s:
            mode = "coef"
        elif s.startswith("<") and "F11" in s:
            mode = "f"
        elif s.startswith("TEST OF VAN DER MEE"):
            cur["hovenier"] = "IS SATISFIED" in s
        elif not s:
            continue
        elif mode == "orders" and len(s.split()) == 4 and s.split()[0].isdigit():
            cur["orders"].append(tuple(int(v) for v in s.split()))
        elif mode == "coef" and s.split()[0].isdigit():
            cur["coef"].append([_num(v) for v in s.split()[1:]])
        elif mode == "f":
            try:
                cur["f"].append([_num(v) for v in s.split()])
            except ValueError:
                mode = None
    return runs


# -- the printed numbers ------------------------------------------------------

def _decimals(text: str) -> int:
    """Digits after the point of a printed number (mantissa for D/E)."""
    t = text.replace("D", "E").split("E")[0]
    return len(t.split(".")[1]) if "." in t else 0


def _unit(text: str) -> float:
    """One unit of the last printed digit of a printed number."""
    t = text.replace("D", "E")
    exp = int(t.split("E")[1]) if "E" in t else 0
    return 10.0 ** (exp - _decimals(text))


def read_header(path):
    """The two cases printed at the head of tmd.lp.f, as strings."""
    runs, cur, mode = [], None, None
    for line in pathlib.Path(path).read_text(errors="replace").splitlines():
        s = line.strip()
        if line.startswith("C   New release"):
            break
        if s.startswith("R1="):
            cur = {"coef": [], "f": []}
            runs.append(cur)
        elif cur is None:
            continue
        elif s.startswith("CEXT="):
            p = s.replace("=", " ").split()
            cur.update(cext=p[1], csca=p[3], albedo=p[5], g=p[7])
        elif s.startswith("S ") and "ALPHA1" in s:
            mode = "coef"
        elif s.startswith("<") and "F11" in s:
            mode = "f"
        elif not s or s.startswith("time"):
            mode = None if s.startswith("time") else mode
        elif mode == "coef" and s.split()[0].isdigit():
            cur["coef"].append(s.split())
        elif mode == "f" and s[0].isdigit() or (mode == "f" and s[0] == "."):
            cur["f"].append(s.split())
    return runs


def read_book_table(text: str):
    """Rows of a table from pdftotext -layout of the book's page: the
    first field a row label, the rest numbers ('- 0.1' read as -0.1)."""
    rows = []
    for line in text.splitlines():
        s = line.replace("– ", "-").replace("–", "-").strip()
        p = s.split()
        if len(p) < 2:
            continue
        try:
            [float(v) for v in p]
        except ValueError:
            continue
        rows.append(p)
    return rows


ELEMENTS = ("alpha1", "alpha2", "alpha3", "alpha4", "beta1", "beta2")
F_ELEMENTS = ("f11", "f22", "f33", "f44", "f12", "f34")


def coef_from_f(f, mu, w, smax):
    """Expansion coefficients from F at Gauss points mu with weights w
    over [-1, 1] by the orthogonality (B.17), as Eq. (4.81)."""
    d00 = wigner_d(mu, 0, 0, smax)
    d22 = wigner_d(mu, 2, 2, smax)
    d2m2 = wigner_d(mu, 2, -2, smax)
    d02 = wigner_d(mu, 0, 2, smax)
    s = np.arange(smax + 1)[:, None] + 0.5
    a1 = (s * d00 * w) @ f["f11"]
    a4 = (s * d00 * w) @ f["f44"]
    p = (s * d22 * w) @ (f["f22"] + f["f33"])
    q = (s * d2m2 * w) @ (f["f22"] - f["f33"])
    return {"alpha1": a1, "alpha2": (p + q) / 2, "alpha3": (p - q) / 2,
            "alpha4": a4, "beta1": -(s * d02 * w) @ f["f12"],
            "beta2": -(s * d02 * w) @ f["f34"]}


def mie_power_law(reff, veff, npts, wavelength, mr, nang=2000):
    """Spheres on the power law by tools/mie.py, in the book's
    convention (b2 = -Im(S2 S1*)): C_ext, C_sca per particle, the albedo,
    the mean cosine and the expansion coefficients."""
    import mie
    r1, r2 = power_law_limits(reff, veff)
    x, wq = np.polynomial.legendre.leggauss(npts)
    r = r1 + (r2 - r1) * (x + 1) / 2
    w = wq * (r2 - r1) / 2 * r ** -3.0
    w = w / w.sum()
    mu, wmu = np.polynomial.legendre.leggauss(nang)
    k1 = 2 * math.pi / wavelength
    cext = csca = 0.0
    f = {k: np.zeros(nang) for k in F_ELEMENTS}
    for ri, wi in zip(r, w):
        xx = k1 * ri
        s = mie.sphere(xx, complex(mr.real, -mr.imag), mu)
        mm = mie.mueller(s["s1"], s["s2"])
        cs = s["qsca"] * math.pi * ri * ri
        cext += wi * s["qext"] * math.pi * ri * ri
        csca += wi * cs
        # F in units where (1/2) int F11 dmu = 1 per particle times C_sca
        norm = wi * 4 * math.pi / (k1 * k1)
        f["f11"] += norm * mm["f11"]
        f["f22"] += norm * mm["f11"]
        f["f33"] += norm * mm["f33"]
        f["f44"] += norm * mm["f33"]
        f["f12"] += norm * mm["f12"]
        f["f34"] -= norm * mm["f34"]
    f = {k: v / csca for k, v in f.items()}
    coef = coef_from_f(f, mu, wmu, 2 * int(k1 * r2 + 4 * (k1 * r2) ** (1 / 3)) + 20)
    return {"cext": cext, "csca": csca, "albedo": csca / cext,
            "g": coef["alpha1"][1] / 3, "coef": coef, "r1": r1, "r2": r2}


# -- the checks ---------------------------------------------------------------

def _orders_from(run):
    """The code's (n_max, points over [-1, 1], n~_max) per size, in the
    order of increasing radius."""
    od = {i: (nm, 2 * ng, n1) for i, nm, n1, ng in run["orders"]}
    return [od[i + 1] for i in range(len(od))]


def _gauss_power_law(reff, veff, npts):
    r1, r2 = power_law_limits(reff, veff)
    x, wq = np.polynomial.legendre.leggauss(npts)
    r = r1 + (r2 - r1) * (x + 1) / 2
    return r, wq * (r2 - r1) / 2 * r ** -3.0


def _rows_printed(case, printed, tool, code=None):
    """Rows comparing printed strings with the tool (and the code)."""
    rows = []
    for (kind, key, element), text in printed.items():
        v = float(text.replace("D", "E"))
        t = tool[(kind, key, element)]
        row = {"case": case, "kind": kind, "key": key, "element": element,
               "printed": text, "unit": f"{_unit(text):.0e}",
               "tool": f"{t:.12g}",
               "units_off": f"{abs(t - v) / _unit(text):.3f}"}
        if code is not None:
            c = code[(kind, key, element)]
            row["code"] = f"{c:.12g}"
            row["code_units_off"] = f"{abs(c - v) / _unit(text):.3f}"
        rows.append(row)
    return rows


def _flatten(res, angles):
    out = {("cross", "", "cext"): res["cext"], ("cross", "", "csca"): res["csca"],
           ("cross", "", "albedo"): res["albedo"], ("cross", "", "g"): res["g"]}
    c = res["coef"]
    for s in range(len(c["alpha1"])):
        for e in ELEMENTS:
            out[("coef", str(s), e)] = c[e][s]
    f = scattering_matrix_elements(c, angles)
    for i, a in enumerate(angles):
        for e in F_ELEMENTS:
            out[("f", f"{a:g}", e)] = f[e][i]
    return out


def check_header(code_dir, path_out):
    """Check 1: the two cases at the head of tmd.lp.f, the tool with the
    code's orders, beside the built code's own 16-digit output."""
    printed = read_header(pathlib.Path(code_dir) / "tmd.lp.f")
    runs = run_reference(code_dir, {})
    rows, orows = [], []
    for reff, pr, run in zip((1.0, 0.5), printed, runs):
        r, w = _gauss_power_law(reff, 0.1, len(run["orders"]))
        res = ensemble(2.0, r, w, 0.5, 1.53 + 0.008j, orders=_orders_from(run))
        angles = [float(f[0]) for f in pr["f"]]
        tool = _flatten(res, angles)
        code = {("cross", "", "cext"): run["cext"], ("cross", "", "csca"): run["csca"],
                ("cross", "", "albedo"): run["albedo"], ("cross", "", "g"): run["g"]}
        for s, vals in enumerate(run["coef_wide"]):
            for e, v in zip(ELEMENTS, vals):
                code[("coef", str(s), e)] = v
        for vals in run["f"]:
            for e, v in zip(F_ELEMENTS, vals[1:]):
                code[("f", f"{vals[0]:g}", e)] = v
        p = {("cross", "", k): pr[k] for k in ("cext", "csca", "albedo", "g")}
        for vals in pr["coef"]:
            for e, v in zip(ELEMENTS, vals[1:]):
                p[("coef", vals[0], e)] = v
        for vals in pr["f"]:
            for e, v in zip(F_ELEMENTS, vals[1:]):
                p[("f", f"{float(vals[0]):g}", e)] = v
        rows += _rows_printed(f"reff={reff:g}", p, tool, code)
        for i, (nm, ng, nt) in enumerate(_orders_from(run)):
            orows.append({"case": f"{reff:g}", "radius": f"{r[i]:.15g}",
                          "nmax": nm, "ng": ng, "ntilde": nt})
    _write(path_out, rows)
    _write(pathlib.Path(path_out).with_name("header_orders.csv"), orows)
    return rows


BOOK_PAGES = {"5.1": 186, "5.2": 187, "5.8": 201, "5.9": 202}
BOOK_TEXT = {
    "spheres": {"cext": "1.92604", "csca": "1.78033", "albedo": "0.924351",
                "g": "0.703689", "r1": "0.245830", "r2": "1.19417"},
    "spheroids": {"cext": "1.87101", "csca": "1.73760", "albedo": "0.928698",
                  "g": "0.702091", "r1": "0.245830", "r2": "1.194170"},
}


def read_book(pdf):
    """Tables 5.1, 5.2, 5.8 and 5.9 from the book's text layer."""
    import subprocess
    tables = {}
    for name, page in BOOK_PAGES.items():
        text = subprocess.run(["pdftotext", "-layout", "-f", str(page), "-l",
                               str(page), str(pdf), "-"], check=True,
                              capture_output=True, text=True).stdout
        tables[name] = read_book_table(text)
    return tables


def check_book(pdf, code_dir, path_out, npts=500, ddelt=1e-6):
    """Check 2: Tables 5.8, 5.9 (spheroids; the tool with the built
    code's orders for the book's inputs) and 5.1, 5.2 (spheres;
    tools/mie.py and the tool at a/b = 1.000001 with its own
    convergence). The book's spheroid numbers need DDELT of 1e-5 or
    less (at 1e-3 the code and the tool, agreeing with each other, are
    up to 23 units off), so the code runs at ddelt and the tool's own
    convergence for spheres at ddelt / 10."""
    t = read_book(pdf)
    rows = []
    # spheroids
    params = {"RAT": 0.5, "NDISTR": 3, "AXMAX": 0.6, "NPNAX": 1, "B": 0.2,
              "NKMAX": npts - 2, "EPS": 1.8, "NP": -1, "LAM": 0.63,
              "MRR": 1.53, "MRI": 0.008, "DDELT": ddelt, "NPNA": 19, "NDGS": 2}
    run = run_reference(code_dir, params)[0]
    r, w = _gauss_power_law(0.6, 0.2, npts)
    res = ensemble(1.8, r, w, 0.63, 1.53 + 0.008j, orders=_orders_from(run))
    res["r1"], res["r2"] = power_law_limits(0.6, 0.2)
    rows += _book_rows("spheroids", t["5.8"], t["5.9"], res, run)
    # spheres
    mres = mie_power_law(0.6, 0.2, npts, 0.63, 1.53 + 0.008j)
    rows += _book_rows("spheres, tools/mie.py", t["5.1"], t["5.2"], mres, None,
                       spheres=True)
    tres = ensemble(1.000001, r, w, 0.63, 1.53 + 0.008j, ddelt=ddelt / 10,
                    all_orders=True)
    tres["r1"], tres["r2"] = power_law_limits(0.6, 0.2)
    rows += _book_rows("spheres, tool a/b=1.000001", t["5.1"], t["5.2"], tres,
                       None, spheres=True)
    _write(path_out, rows)
    return rows


def _book_rows(case, coef_rows, f_rows, res, run, spheres=False):
    text = BOOK_TEXT["spheres" if spheres else "spheroids"]
    printed = {("cross", "", k): v for k, v in text.items()}
    for vals in coef_rows:
        for e, v in zip(ELEMENTS, vals[1:]):
            printed[("coef", vals[0], e)] = v
    fel = ("f11", "f33", "f12", "f34") if spheres else F_ELEMENTS
    for vals in f_rows:
        for e, v in zip(fel, vals[1:]):
            printed[("f", f"{float(vals[0]):g}", e)] = v
    angles = [float(v[0]) for v in f_rows]
    tool = _flatten(res, angles)
    tool[("cross", "", "r1")], tool[("cross", "", "r2")] = res["r1"], res["r2"]
    code = None
    if run is not None:
        code = {("cross", "", k): run[k] for k in ("cext", "csca", "albedo", "g")}
        code[("cross", "", "r1")], code[("cross", "", "r2")] = run["r1"], run["r2"]
        for s, vals in enumerate(run["coef_wide"]):
            for e, v in zip(ELEMENTS, vals):
                code[("coef", str(s), e)] = v
        for vals in run["f"]:
            for e, v in zip(F_ELEMENTS, vals[1:]):
                code[("f", f"{vals[0]:g}", e)] = v
        for k in printed:
            code.setdefault(k, float("nan"))
    for k in printed:
        tool.setdefault(k, 0.0 if k[0] == "coef" else float("nan"))
    return _rows_printed(case, printed, tool, code)


GRID_M = (1.05 + 0j, 1.10 + 0j, 1.20 + 0.01j, 1.53 + 0.008j)
GRID_EPS = (0.5, 0.67, 1.5, 2.0, 3.0)
GRID_X = (0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0)


def check_grid(code_dir, path_out, path_coef, log=print):
    """Check 3: one spheroid in random orientation, the built code and the
    tool with the code's orders, and the tool with its own convergence."""
    import subprocess
    rows, crow = [], []
    angles_all = np.arange(0, 181, 1.0)
    for mr in GRID_M:
        for eps in GRID_EPS:
            for x in GRID_X:
                params = {"RAT": 0.5, "NDISTR": 4, "AXMAX": x, "NPNAX": 1,
                          "B": 0.1, "NKMAX": -1, "EPS": eps, "NP": -1,
                          "LAM": 2 * math.pi, "MRR": mr.real, "MRI": mr.imag,
                          "DDELT": 0.001, "NPNA": 181, "NDGS": 2}
                base = {"m": f"{mr.real:g}{mr.imag:+g}i", "eps": eps, "x": x}
                try:
                    run = run_reference(code_dir, params, mono=True)[0]
                except (subprocess.CalledProcessError, IndexError, KeyError) as e:
                    rows.append({**base, "status": f"code failed: {type(e).__name__}"})
                    log(f"{base} code failed")
                    continue
                if not run.get("orders") or "cext" not in run:
                    rows.append({**base, "status": "code did not converge"})
                    log(f"{base} code did not converge")
                    continue
                nm, ng, nt = _orders_from(run)[0]
                p = particle(eps, x, mr, nmax=nm, ng=ng, ntilde=nt)
                coef = expansion(p["d"], p["csca"], p["nt"])
                f = scattering_matrix_elements(coef, angles_all)
                code_f = np.array(run["f"])
                f0 = code_f[0, 1]
                dev_f = max(np.max(np.abs(f[e] - code_f[:, 1 + i]))
                            for i, e in enumerate(F_ELEMENTS)) / f0
                cw = np.array(run["coef_wide"])
                n = max(len(cw), len(coef["alpha1"]))
                mine = np.zeros((n, 6))
                theirs = np.zeros((n, 6))
                mine[:len(coef["alpha1"])] = np.array([coef[e] for e in ELEMENTS]).T
                theirs[:len(cw)] = cw
                dev_c = float(np.max(np.abs(mine - theirs))) / f0
                g = coef["alpha1"][1] / 3
                row = {**base, "status": "ok", "nmax": nm, "ng": ng, "ntilde": nt,
                       "cext_code": f"{run['cext'] / (2 * math.pi) ** 2 * (2 * math.pi) ** 2:.12g}",
                       "cext_tool": f"{p['cext']:.12g}",
                       "csca_code": f"{run['csca']:.12g}",
                       "csca_tool": f"{p['csca']:.12g}",
                       "g_code": f"{run['g']:.12g}", "g_tool": f"{g:.12g}",
                       "f11_0_code": f"{f0:.12g}",
                       "coef_dev_over_f11_0": f"{dev_c:.3e}",
                       "f_dev_over_f11_0": f"{dev_f:.3e}"}
                # the tool's own convergence, reported
                try:
                    om, ot, og = converge(eps, x, mr)
                    q = particle(eps, x, mr, nmax=om, ng=og, ntilde=ot)
                    qc = expansion(q["d"], q["csca"], q["nt"])
                    row.update(own_nmax=om, own_ng=og, own_ntilde=ot,
                               own_cext=f"{q['cext']:.12g}",
                               own_csca=f"{q['csca']:.12g}",
                               own_g=f"{qc['alpha1'][1] / 3:.12g}")
                except RuntimeError as e:
                    row.update(own_nmax=f"{e}")
                rows.append(row)
                for s in range(n):
                    crow.append({**base, "s": s,
                                 **{f"code_{e}": f"{theirs[s, i]:.10g}" for i, e in enumerate(ELEMENTS)},
                                 **{f"tool_{e}": f"{mine[s, i]:.10g}" for i, e in enumerate(ELEMENTS)}})
                log(f"{base} nmax={nm} nt={nt} ng={ng} coef {dev_c:.2e} f {dev_f:.2e}")
                _write(path_out, _uniform(rows))
                _write(path_coef, crow)
    return rows


def _uniform(rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    return [{k: r.get(k, "") for k in keys} for r in rows]


def _write(path, rows):
    import csv
    rows = _uniform(rows)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


SPHERE_M = (1.05 + 0j, 1.20 + 0.01j, 1.53 + 0.008j)


def check_spheres(path_out, ddelt=1e-7):
    """Check 4: a/b = 1.000001 against tools/mie.py, one sphere at a
    time; the tool's own convergence at the given accuracy."""
    import mie
    rows = []
    mu, wmu = np.polynomial.legendre.leggauss(400)
    angles = np.degrees(np.arccos(mu))
    for mr in SPHERE_M:
        for x in GRID_X:
            nm, nt, ng = converge(1.000001, x, mr, ddelt=ddelt)
            # all orders: the n~ of Eq. (5.269) leaves F of the m = 1.05
            # spheres off by up to 1.4e-4 of its maximum (section 170)
            nt = nm
            p = particle(1.000001, x, mr, nmax=nm, ng=ng, ntilde=nt)
            c = expansion(p["d"], p["csca"], p["nt"])
            f = scattering_matrix_elements(c, angles)
            s = mie.sphere(x, complex(mr.real, -mr.imag), mu)
            mm = mie.mueller(s["s1"], s["s2"])
            norm = 4 * math.pi / (s["qsca"] * math.pi * x * x)
            ref = {"f11": mm["f11"] * norm, "f22": mm["f11"] * norm,
                   "f33": mm["f33"] * norm, "f44": mm["f33"] * norm,
                   "f12": mm["f12"] * norm, "f34": -mm["f34"] * norm}
            f0 = float(np.max(ref["f11"]))
            dev = max(float(np.max(np.abs(f[e] - ref[e]))) for e in F_ELEMENTS) / f0
            ce, cs = s["qext"] * math.pi * x * x, s["qsca"] * math.pi * x * x
            rows.append({"m": f"{mr.real:g}{mr.imag:+g}i", "x": x, "nmax": nm,
                         "ng": ng, "ntilde": nt, "ddelt": ddelt,
                         "cext_rel": f"{p['cext'] / ce - 1:.3e}",
                         "csca_rel": f"{p['csca'] / cs - 1:.3e}",
                         "g_rel": f"{c['alpha1'][1] / 3 / s['g'] - 1:.3e}",
                         "f_dev_over_f11_max": f"{dev:.3e}"})
    _write(path_out, rows)
    return rows


def check_identities(path_out):
    """Check 5: C_ext = C_sca without absorption (sums over all orders),
    the normalisation and mean cosine of F11, F at 0 and 180 degrees,
    and the inequalities (4.89), (4.90)."""
    rows = []
    mu, wmu = np.polynomial.legendre.leggauss(600)
    angles = np.degrees(np.arccos(mu))
    for mr in GRID_M:
        for eps in GRID_EPS:
            for x in (1.0, 5.0, 10.0, 20.0):
                try:
                    nm, nt, ng = converge(eps, x, mr)
                except RuntimeError as e:
                    rows.append({"m": f"{mr.real:g}{mr.imag:+g}i", "eps": eps,
                                 "x": x, "status": str(e)})
                    continue
                blocks = t_matrix(eps, x, mr, nm, ng)
                cext_all, csca_all = cross_sections(blocks)
                p = particle(eps, x, mr, nmax=nm, ng=ng, ntilde=nt)
                c = expansion(p["d"], p["csca"], p["nt"])
                f = scattering_matrix_elements(c, angles)
                fe = scattering_matrix_elements(c, [0.0, 180.0])
                norm = 0.5 * float(np.sum(wmu * f["f11"]))
                mean = 0.5 * float(np.sum(wmu * mu * f["f11"]))
                s = np.arange(len(c["alpha1"]))
                ineq_a = max(float(np.max(np.abs(c[e]) - (2 * s + 1)))
                             for e in ELEMENTS[:4])
                ineq_b = max(float(np.max(np.abs(c[e]) - (2 * s + 1) / math.sqrt(2)))
                             for e in ELEMENTS[4:])
                f0, f180 = fe["f11"][0], fe["f11"][1]
                rows.append({
                    "m": f"{mr.real:g}{mr.imag:+g}i", "eps": eps, "x": x,
                    "status": "ok", "nmax": nm, "ntilde": nt, "ng": ng,
                    "cext_minus_csca_rel_all_orders": f"{(cext_all - csca_all) / cext_all:.3e}",
                    "cext_minus_csca_rel_as_summed": f"{(p['cext'] - p['csca']) / p['cext']:.3e}",
                    "alpha1_0": f"{c['alpha1'][0]:.15f}",
                    "normalisation_minus_1": f"{norm - 1:.3e}",
                    "mean_cosine_minus_alpha1_1_over_3": f"{mean - c['alpha1'][1] / 3:.3e}",
                    "at_0": f"{max(abs(fe['f12'][0]), abs(fe['f34'][0]), abs(fe['f22'][0] - fe['f33'][0])) / f0:.3e}",
                    "at_180": f"{max(abs(fe['f12'][1]), abs(fe['f34'][1]), abs(fe['f33'][1] + fe['f22'][1])) / f180:.3e}",
                    "ineq_4_89_margin": f"{ineq_a:.3e}",
                    "ineq_4_90_margin": f"{ineq_b:.3e}"})
    _write(path_out, rows)
    return rows


def scattering_matrix(coef, angles_deg, source):
    """A jerlov.ScatteringMatrix from expansion coefficients, F34 in the
    convention of the package's Mie functions (F34 = -b2; DECISIONS.md
    section 170, addendum)."""
    import jerlov
    f = scattering_matrix_elements(coef, angles_deg)
    a1 = f["f11"]
    return jerlov.ScatteringMatrix(
        angles_deg=np.asarray(angles_deg, dtype=float), f12=f["f12"] / a1,
        f22=f["f22"] / a1, f33=f["f33"] / a1, f34=-f["f34"] / a1,
        f44=f["f44"] / a1, source=source)


def backscatter_ratio(coef, npts=2000):
    """The share of F11 scattered into 90 to 180 degrees."""
    mu, w = np.polynomial.legendre.leggauss(npts)
    mu = (mu - 1) / 2            # [-1, 0]
    w = w / 2
    f = scattering_matrix_elements(coef, np.degrees(np.arccos(mu)))
    return 0.5 * float(np.sum(w * f["f11"]))


REPORT_X = (1.0, 2.0, 5.0, 10.0, 15.0, 20.0)
REPORT_EPS = (1.0, 0.5, 0.67, 1.5, 2.0, 3.0)


def report_backscatter(path_out, mr=1.05 + 0j, ddelt=1e-6, log=print):
    """The backscattering ratio of randomly oriented spheroids and of the
    sphere of the same volume, one size at a time (volume-equivalent
    size parameters) and over the power law (r_eff in units of 1/k,
    v_eff 0.2, 100 Gauss points); the tool's own convergence at ddelt
    (the share backwards is about 1e-3 of the whole, below what
    DDELT = 0.001 settles)."""
    rows = []
    for x in REPORT_X:
        for eps in REPORT_EPS:
            e = 1.000001 if eps == 1.0 else eps
            try:
                nm, nt, ng = converge(e, x, mr, ddelt=ddelt, equal="volume")
            except RuntimeError as err:
                rows.append({"law": "one size", "x_v": x, "eps": eps,
                             "status": str(err)})
                continue
            nt = nm                       # all orders, as check 4
            p = particle(e, x, mr, equal="volume", nmax=nm, ng=ng, ntilde=nt)
            c = expansion(p["d"], p["csca"], p["nt"])
            rows.append({"law": "one size", "x_v": x, "eps": eps, "status": "ok",
                         "nmax": nm, "ntilde": nt, "ng": ng,
                         "qsca": f"{p['csca'] / (math.pi * x * x):.8f}",
                         "g": f"{c['alpha1'][1] / 3:.8f}",
                         "bb_over_b": f"{backscatter_ratio(c):.8f}"})
            log(rows[-1])
    for reff in (3.0, 6.0):
        for eps in REPORT_EPS:
            e = 1.000001 if eps == 1.0 else eps
            r, w = _gauss_power_law(reff, 0.2, 100)
            try:
                res = ensemble(e, r, w, 2 * math.pi, mr, equal="volume",
                               ddelt=ddelt, all_orders=True)
            except RuntimeError as err:
                rows.append({"law": f"power law r_eff {reff:g}", "eps": eps,
                             "status": str(err)})
                continue
            rows.append({"law": f"power law r_eff {reff:g}", "x_v": "",
                         "eps": eps, "status": "ok",
                         "qsca": "", "g": f"{res['g']:.8f}",
                         "bb_over_b": f"{backscatter_ratio(res['coef']):.8f}"})
            log(rows[-1])
    _write(path_out, rows)
    return rows




def stability(eps, x_eq, mr, nmax, ng, equal="surface"):
    """The largest relative change of C_ext and C_sca (all orders) when
    the surface points are raised by 2 and 4 or n_max by 1 and 2: a
    probe of how far rounding in an ill-conditioned Q can move the
    result (DECISIONS.md section 170, result). Not a convergence test."""
    ce0, cs0 = cross_sections(t_matrix(eps, x_eq, mr, nmax, ng, equal))
    worst = 0.0
    for dn, dg in ((0, 2), (0, 4), (1, 0), (2, 0)):
        ce, cs = cross_sections(t_matrix(eps, x_eq, mr, nmax + dn, ng + dg, equal))
        worst = max(worst, abs(ce / ce0 - 1), abs(cs / cs0 - 1))
    return worst


def grid_stability(path_grid, log=print):
    """Adds the probe to each case of check 3, at the code's orders, and
    the cases the code did not run."""
    import csv
    with open(path_grid, newline="") as fh:
        rows = list(csv.DictReader(fh))
    have = {(r["m"], float(r["eps"]), float(r["x"])) for r in rows}
    for mr in GRID_M:
        for eps in GRID_EPS:
            for x in GRID_X:
                key = (f"{mr.real:g}{mr.imag:+g}i", eps, x)
                if key not in have:
                    rows.append({"m": key[0], "eps": eps, "x": x,
                                 "status": "code failed: IndexError"})
    for r in rows:
        if r["status"] != "ok":
            r["stability"] = ""
            continue
        mr = complex(r["m"].replace("i", "j"))
        r["stability"] = f"{stability(float(r['eps']), float(r['x']), mr, int(r['nmax']), int(r['ng'])):.3e}"
        log(r["m"], r["eps"], r["x"], r["stability"])
    _write(path_grid, rows)
    return rows


# The extended-precision code calls IBM XL Fortran's specific REAL*16 and
# COMPLEX*32 intrinsics, which gfortran does not have; these are their
# generic equivalents of the same kind (the only other change to it).
_QUAD_INTRINSICS = (
    (r"\bQCONJG\b", "CONJG"), (r"\bQSQRT\b", "SQRT"), (r"\bQCOSH\b", "COSH"),
    (r"\bQSINH\b", "SINH"), (r"\bQCOS\b", "COS"), (r"\bQSIN\b", "SIN"),
    (r"\bQATAN\b", "ATAN"), (r"\bQARCOS\b", "ACOS"), (r"\bQABS\b", "ABS"),
    (r"\bQIMAG\b", "AIMAG"), (r"\bQFLOAT\(([^()]*)\)", r"REAL(\1,16)"),
    (r"\bQMAX1\b", "MAX"),
    (r"Q10\.3\)", "E10.3)"),
)


def _qcmplx(line: str) -> str:
    """QCMPLX(a, b) -> CMPLX(a, b, 16), arguments with parentheses."""
    i = line.upper().find("QCMPLX(")
    while i >= 0:
        depth, j = 0, i + 6
        while True:
            depth += {"(": 1, ")": -1}.get(line[j], 0)
            if depth == 0:
                break
            j += 1
        line = line[:i] + "CMPLX(" + line[i + 7:j] + ",16)" + line[j + 1:]
        i = line.upper().find("QCMPLX(")
    return line


def quad_for_gfortran(src: str) -> str:
    """tmq.lp.f or lpq.f with the XL Fortran REAL*16 intrinsics renamed."""
    import re
    out = []
    for line in src.splitlines():
        if line[:1] in ("C", "c", "*", "!"):
            out.append(line)
            continue
        for pat, rep in _QUAD_INTRINSICS:
            line = re.sub(pat, rep, line, flags=re.IGNORECASE)
        line = _qcmplx(line)
        out.append(line)
    return "\n".join(out) + "\n"


QUAD_CASES = (("1.53+0.008i", 0.5, 25.0), ("1.2+0.01i", 2.0, 30.0),
              ("1.53+0.008i", 2.0, 25.0), ("1.1+0i", 3.0, 20.0),
              ("1.53+0.008i", 2.0, 30.0), ("1.53+0.008i", 0.5, 30.0),
              ("1.2+0.01i", 3.0, 20.0), ("1.53+0.008i", 3.0, 15.0),
              ("1.05+0i", 2.0, 20.0), ("1.53+0.008i", 3.0, 10.0))


def check_quad(quad_dir, double_dir, path_out, log=print):
    """Section 171: the eight cases of section 170's check 3 that missed
    and two that agreed, by the extended-precision code (its own orders,
    DDELT 0.001), by the double-precision code and by the tool at the
    extended-precision code's orders."""
    rows = []
    for m, eps, x in QUAD_CASES:
        mr = complex(m.replace("i", "j"))
        params = {"RAT": 0.5, "NDISTR": 4, "AXMAX": x, "NPNAX": 1, "B": 0.1,
                  "NKMAX": -1, "EPS": eps, "NP": -1, "LAM": 2 * math.pi,
                  "MRR": mr.real, "MRI": mr.imag, "DDELT": 0.001,
                  "NPNA": 19, "NDGS": 2}
        q = run_reference(quad_dir, params, mono=True, code="tmq")[0]
        nm, ng, nt = _orders_from(q)[0]
        row = {"m": m, "eps": eps, "x": x, "nmax": nm, "ng": ng, "ntilde": nt,
               "quad_cext": f"{q['cext']:.12g}", "quad_csca": f"{q['csca']:.12g}",
               "quad_g": f"{q['g']:.12g}"}
        try:
            d = run_reference(double_dir, params, mono=True)[0]
            dn, dg, dt = _orders_from(d)[0]
            row.update(double_nmax=dn, double_ng=dg, double_ntilde=dt,
                       double_cext=f"{d['cext']:.12g}",
                       double_csca=f"{d['csca']:.12g}", double_g=f"{d['g']:.12g}")
        except Exception as e:     # the code may stop without converging
            row.update(double_nmax=f"failed: {type(e).__name__}")
        p = particle(eps, x, mr, nmax=nm, ng=ng, ntilde=nt)
        c = expansion(p["d"], p["csca"], p["nt"])
        row.update(tool_cext=f"{p['cext']:.12g}", tool_csca=f"{p['csca']:.12g}",
                   tool_g=f"{c['alpha1'][1] / 3:.12g}")
        for k in ("cext", "csca", "g"):
            row[f"tool_rel_{k}"] = f"{float(row['tool_' + k]) / float(row['quad_' + k]) - 1:.3e}"
        rows.append(row)
        log(row)
    _write(path_out, rows)
    return rows

if __name__ == "__main__":
    import sys
    part = sys.argv[1]
    out = pathlib.Path(sys.argv[-1])
    if part == "header":          # tmatrix.py header CODE_DIR OUT_DIR
        check_header(sys.argv[2], out / "header.csv")
    elif part == "book":          # tmatrix.py book BOOK_PDF CODE_DIR OUT_DIR
        check_book(sys.argv[2], sys.argv[3], out / "book.csv")
    elif part == "grid":          # tmatrix.py grid CODE_DIR OUT_DIR
        check_grid(sys.argv[2], out / "grid.csv", out / "grid_coef.csv")
    elif part == "spheres":       # tmatrix.py spheres OUT_DIR
        check_spheres(out / "spheres.csv")
    elif part == "identities":    # tmatrix.py identities OUT_DIR
        check_identities(out / "identities.csv")
    elif part == "quad":          # tmatrix.py quad TMQ_DIR TMD_DIR OUT_DIR
        check_quad(sys.argv[2], sys.argv[3], out / "quad.csv")
    elif part == "backscatter":   # tmatrix.py backscatter OUT_DIR
        report_backscatter(out / "backscatter.csv")
    else:
        raise SystemExit(f"unknown part {part}")
