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

With method="stable" (DECISIONS.md sections 172 and 173) the T matrix of
a spheroid is built instead by the cancellation-free EBCM of W. R. C.
Somerville, B. Auguie and E. C. Le Ru (2013), J. Quant. Spectrosc.
Radiat. Transfer 123, 153-168, doi:10.1016/j.jqsrt.2013.01.023, written
from its equations with two misprints corrected (DATA.md section 60).

t_matrix_iitm (DECISIONS.md sections 176 to 178) gives the same blocks
by the invariant imbedding T-matrix method: the matrix Riccati equation
of A. Doicu, T. Wriedt and N. Khebbache (2019), J. Quant. Spectrosc.
Radiat. Transfer 224, 289-302, doi:10.1016/j.jqsrt.2018.11.029 (their
Eq. 66), with the U matrix of L. Bi, P. Yang, G. W. Kattawar and M. I.
Mishchenko (2013), ibid. 116, 169-183, doi:10.1016/j.jqsrt.2012.11.014
(their Eqs. 30, 31 and 38), integrated by the fourth-order Runge-Kutta
method from the inscribed sphere to the circumscribed one.

The relative refractive index is m = n + ik with k >= 0 for absorption
(the book's sign). Sizes are in units of the wavelength in the medium
divided by 2 pi unless a wavelength is given.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import csv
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
             equal: str = "surface", mmax: int | None = None,
             method: str = "classic", precision: str = "double"):
    """The T matrix in the particle's frame, a list of blocks by m = 0 ..
    mmax, each a dict of the four (nmax - max(1, m) + 1)-square
    sub-blocks 'T11', 'T12', 'T21', 'T22' indexed from n = max(1, m).
    eps = a / b; x_eq = k1 r of the equal-surface or equal-volume
    sphere; k1 = 1; ng Gauss points on [-1, 1]. method='stable' computes
    the same blocks by the cancellation-free EBCM (t_matrix_stable,
    DECISIONS.md sections 172 and 173), with precision='double-double' its
    stages in double-double (section 174)."""
    if method == "stable":
        return t_matrix_stable(eps, x_eq, mr, nmax, ng, equal, mmax,
                               precision=precision)
    if precision != "double":
        raise ValueError("double-double is for method='stable'")
    if method != "classic":
        raise ValueError(method)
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
             nstart=None, nlimit=200, nglimit=1000, method="classic",
             precision="double"):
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
        t = t_matrix(eps, x_eq, mr, n, ng, equal, mmax=0,
                     method=method, precision=precision)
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
    t = t_matrix(eps, x_eq, mr, nmax, ng, equal, mmax=0,
                     method=method, precision=precision)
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
        t = t_matrix(eps, x_eq, mr, nmax, ng2, equal, mmax=0,
                     method=method, precision=precision)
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
             nmax=None, ng=None, ntilde=None, method="classic",
             precision="double"):
    """One particle in random orientation: C_ext, C_sca (k1 = 1), the D
    sums, and the orders used. With nmax and ng given, no convergence
    procedure is run. The averaging uses every order up to n_max unless
    ntilde says otherwise: an order, or "book" (with nmax not given) for
    the n~_max of Eq. (5.269), which leaves the matrix off by up to 4
    percent of F11 at some angles (DECISIONS.md section 186)."""
    if nmax is None:
        nmax, nt_book, ng = converge(eps, x_eq, mr, ddelt, ndgs, equal,
                                     method=method, precision=precision)
        nt = nt_book if ntilde == "book" else (ntilde or nmax)
    elif ntilde == "book":
        raise ValueError('ntilde="book" needs the convergence procedure (nmax=None)')
    else:
        nt = ntilde or nmax
    blocks = t_matrix(eps, x_eq, mr, nmax, ng, equal, method=method, precision=precision)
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
             ddelt=1e-3, ndgs=2, orders=None, log=None, all_orders=True,
             method="classic", precision="double"):
    """Sum over particles of equivalent-sphere radii with number weights
    (Eqs. 5.272 to 5.275): C_ext and C_sca per particle (the weights
    normalised to sum to one; units of the wavelength squared), the
    albedo, the mean cosine and the expansion coefficients. orders, if
    given, is a list of (nmax, ng, ntilde) per radius; otherwise every
    order up to n_max is averaged, or with all_orders=False the n~_max of
    Eq. (5.269) (DECISIONS.md section 186)."""
    k1 = 2 * math.pi / wavelength
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    parts = []
    for i, r in enumerate(radii):
        if orders is not None:
            o = orders[i]
        elif all_orders:
            nm, _, ng = converge(eps, k1 * r, mr, ddelt, ndgs, equal,
                                 method=method, precision=precision)
            o = (nm, ng, nm)
        else:
            o = (None, None, "book")
        p = particle(eps, k1 * r, mr, equal, ddelt, ndgs, *o,
                     method=method, precision=precision)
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

# -- the cancellation-free EBCM for spheroids (DECISIONS.md section 172) ------
#
# Somerville, Auguie and Le Ru (2013), J. Quant. Spectrosc. Radiat. Transfer
# 123, 153-168 ("SAL"). F+_nk(x) is the part of F_nk(x) = x chi_n(x)
# psi_k(sx) with non-negative powers of x (their Eqs. 42 to 46), with
# psi_n(x) = x j_n(x) and chi_n(x) = x y_n(x) (their Eq. A.1).

def _riccati(z, nmax):
    """psi_n(z) = z j_n(z) for n = 0 .. nmax (rows), z real or complex."""
    z = np.asarray(z)
    extra = int(np.max(np.abs(z))) + 40
    return z * bessel_j(z.astype(complex), nmax, extra)


def _riccati_chi(x, nmax):
    """chi_n(x) = x y_n(x) for n = 0 .. nmax, x real."""
    return x * bessel_y(np.asarray(x, dtype=float), nmax)


def fplus_last_row(n, s, x, kmax=None, loss=None):
    """F+_nk(x) for one row n and k = n - 4, n - 6, ... >= 0 by the
    series of SAL's Appendix B (Eqs. B.1 to B.24): gamma_qnk by B.13 to
    B.16 for q_min <= q <= n - k - 1 and by B.17 to B.19 for q >= n - k,
    alpha_qnk by B.21 to B.24. Returns {k: array over x}. If loss is a
    list, the largest ratio of a term to the sum, over k and x, is
    appended to it: about the factor by which rounding grows."""
    x = np.asarray(x, dtype=float)
    s = complex(s)
    s2 = s * s
    s2m1 = s2 - 1
    out = {}
    # u_rb for 0 <= b <= n/2, 0 <= r <= b (B.16), each column b kept
    # scaled by 2^-uexp[b] so that large n cannot overflow
    bmax = n // 2 + 1
    u = np.zeros((bmax + 2, bmax + 2))
    uexp = np.zeros(bmax + 2, dtype=int)
    u[0, 0] = 1.0
    for b in range(bmax):
        for r in range(0, b + 2):
            up = u[r + 1, b] if r + 1 <= bmax else 0.0
            um = u[r - 1, b] if r >= 1 else 0.0
            u[r, b + 1] = ((2 * n - 1 - 4 * r) * u[r, b]
                           - (2 * n - 1 - 2 * r) * up + 2 * r * um)
        e = math.frexp(float(np.max(np.abs(u[:, b + 1]))))[1]
        u[:, b + 1] = np.ldexp(u[:, b + 1], -e)
        uexp[b + 1] = uexp[b] + e
    # alpha (B.21 to B.24), alpha-bar and the coefficients of B.2 are
    # carried as a mantissa and a power of two: at large x alpha alone,
    # and at large n alpha-bar and c_qq, leave the range of double
    # precision while the terms stay near the result's scale. Scaling by
    # powers of two is exact.
    abar, abexp = 1.0, 0            # alpha-bar at k = n - 2 (B.23)
    for k in range(n - 2, -1, -2):
        if k < n - 2:
            abar, e = math.frexp(abar * -1.0 / (n - k - 2))  # (B.24)
            abexp += e
        if k > n - 4:
            continue
        if kmax is not None and k > kmax:
            continue
        qmin = (n - k) // 2 - 1
        qint = n - k
        total = np.zeros(x.shape, dtype=complex)
        biggest = np.zeros(x.shape)
        alpha = np.full(x.shape, abar)              # x^0 at q = qmin
        aexp = np.full(x.shape, abexp, dtype=int)
        small = 0
        q = qmin
        cqq = None
        while True:
            if q > qmin:                                 # (B.22)
                alpha, e = np.frexp(alpha * (-x * x / (2 * q)))
                aexp = aexp + e
            if q <= qint - 1:                            # B.1: (B.13)
                gam = 0j
                beta = 1.0 + 0j                          # beta_{0,q}
                betas = [beta]
                for j in range(1, q + 1):                # (B.15)
                    beta = beta * (q - j + 1) / j * s2m1
                    betas.append(beta)
                b = n - k - q - 1
                for j in range(max(0, 2 * (q - qmin) - 1), q + 1):
                    r = q - j
                    if r <= b and b <= bmax:
                        gam += betas[j] * u[r, b]
                gexp = int(uexp[b])
            else:                                        # B.2
                if cqq is None:
                    cqq, cexp = 1.0 / (2 * k + 1), 0     # (B.19) at q = n - k
                    qq = qint
                while qq < q:
                    cqq, e = math.frexp(cqq / (2 * qq + 1 - 2 * n))  # (B.18)
                    cexp += e
                    qq += 1
                # (B.17), downward: the products P_j of the first j
                # ratios, each rescaled by an exact power of two
                i = np.arange(q - 1, -1, -1)
                ratio = s2 * (i + 1) * (2 * i + 1 - 2 * n) / (
                    (q - i) * (2 * k + 2 * q - 2 * i + 1))
                ej = np.floor(np.cumsum(np.log2(np.abs(ratio)))).astype(int)
                de = np.diff(np.concatenate([[0], ej]))
                pj = np.cumprod(ratio.real * np.ldexp(1.0, -de)
                                + 1j * ratio.imag * np.ldexp(1.0, -de))
                emax = max(0, int(np.max(ej)))
                ssum = np.ldexp(1.0, -emax) + np.sum(
                    np.ldexp(pj.real, ej - emax) + 1j * np.ldexp(pj.imag, ej - emax))
                gam = cqq * ssum
                gexp = cexp + emax
            prod = gam * alpha
            ex = aexp + gexp
            term = np.ldexp(prod.real, ex) + 1j * np.ldexp(prod.imag, ex)
            biggest = np.maximum(biggest, np.abs(term))
            new = total + term
            if q >= qint:
                if np.all(new == total):
                    small += 1
                else:
                    small = 0
                if small >= 3:
                    total = new
                    break
            total = new
            q += 1
            if q > qint + 4000 or not np.all(np.isfinite(total)):
                raise RuntimeError("the series for F+ did not converge")
        out[k] = -(s ** (k + 1)) * total
        if loss is not None:
            loss.append(float(np.max(biggest / np.maximum(np.abs(total),
                                                          1e-300))))
    return out


def fplus_matrix(nf, s, x, loss=None):
    """F+_nk(x) for 0 <= n, k <= nf + 1 and n + k even (other entries 0),
    array (len(x), nf + 2, nf + 2): F_nk itself where n <= k + 2, the
    last row n = nf + 1 by the series (fplus_last_row), and the rest by
    the recursion of SAL's Eq. (51) solved for F+_{n,k-1} (their
    direction (c), Fig. 3), column by column from the right. loss as in
    fplus_last_row."""
    x = np.asarray(x, dtype=float)
    s = complex(s)
    top = nf + 1
    chi = _riccati_chi(x, top)                    # (top + 1, len(x))
    psi = _riccati(s * x, top)
    f = np.zeros((len(x), top + 1, top + 1), dtype=complex)
    n_idx, k_idx = np.meshgrid(np.arange(top + 1), np.arange(top + 1),
                               indexing="ij")
    direct = (n_idx <= k_idx + 2) & ((n_idx + k_idx) % 2 == 0)
    full = x[:, None, None] * chi.T[:, :, None] * psi.T[:, None, :]
    f[:, direct] = full[:, direct]
    for k, v in fplus_last_row(top, s, x, loss=loss).items():
        f[:, top, k] = v
    for k in range(top - 3, 0, -1):               # centre column k
        for n in range(k + 3, top):               # target (n, k - 1)
            if (n + k) % 2 == 0:
                continue
            f[:, n, k - 1] = ((2 * k + 1) / (s * (2 * n + 1))
                              * (f[:, n + 1, k] + f[:, n - 1, k])
                              - f[:, n, k + 1])
    return f


def fplus_auto(nmax, s, x, nf=None):
    """fplus_matrix(nf, s, x) and nf. With nf None: the last row's series
    needs n well above |s| x (SAL Fig. 4), so nf starts at the larger of
    nmax and |s| x_max + 4.05 (|s| x_max)^(1/3) + 10 and is raised by 10
    until the series loses at most a factor 100 to rounding (DECISIONS.md
    section 173)."""
    x = np.asarray(x, dtype=float)
    auto = nf is None
    if auto:
        sx = abs(complex(s)) * float(np.max(x))
        nf = math.ceil(sx + 4.05 * sx ** (1 / 3)) + 10
    nf = max(nf, nmax)
    while True:
        loss: list[float] = []
        try:
            fp = fplus_matrix(nf, s, x, loss)
        except RuntimeError:
            if not auto:
                raise
            loss = [math.inf]
        if not auto or max(loss, default=0.0) <= 100:
            return fp, nf
        nf += 10


def _integrate(ang, r, g):
    """sum_p ang[a, b, p] r[a, b, p] g[p] and its rounding bound sum_p
    |ang r g|."""
    return (np.einsum("abp,abp,p->ab", ang, r, g),
            np.einsum("abp,abp,p->ab", np.abs(ang), np.abs(r), np.abs(g)))


def _mrdivide(a, b):
    """a b^-1 by LU with partial pivoting (SAL's '/', Section 4.5)."""
    return np.linalg.solve(b.T, a.T).T


def _invert_group(p, q):
    """T = P Q^-1 for one parity group, the group's P and Q assembled
    from their four sub-blocks and solved by one LU factorisation with
    partial pivoting (SAL Section 4.5). The block steps of SAL's Eq.
    (70) lost precision for m = 1 to 3 at x = 35 (DECISIONS.md section
    173)."""
    k1 = q["11"].shape[0]
    pm = np.block([[p["11"], p["12"]], [p["21"], p["22"]]])
    qm = np.block([[q["11"], q["12"]], [q["21"], q["22"]]])
    t = _mrdivide(pm, qm)
    return t[:k1, :k1], t[:k1, k1:], t[k1:, :k1], t[k1:, k1:]


def sal_matrices(eps, x_eq, mr, nmax, ng, equal="surface", mmax=None,
                 nf=None, precision="double"):
    """P and U of SAL's Eqs. (11) to (28) for m = 0 .. mmax, n, k = max(1,
    m) .. nmax: P with psi_n(x) in place of xi_n(x), U with chi_n(x),
    the products in U that cancel on integration replaced by the
    cancellation-free forms of Eqs. (52) and (59) to (62) built from
    F+_nk (fplus_matrix, computed up to nf + 1 >= nmax + 1; by default
    nf from |s| x_max), and the
    diagonal of P11 by Eq. (65). Gauss points on cos theta in (0, 1),
    twice the half-range integral (Eq. 66). Returns a list of dicts
    {'m', 'n0', 'P': {...}, 'U': {...}} with sub-blocks '11', '12',
    '21', '22'."""
    if mmax is None:
        mmax = nmax
    s = complex(mr)
    if equal == "surface":
        rv = x_eq / _surface_radius(eps, 1.0)
    else:
        rv = x_eq
    a = rv * eps ** (1 / 3)
    xg, wg = _gauss_cached(ng)
    half = xg > 0
    mu, w = xg[half], 2 * wg[half]
    x, rt = surface(eps, a, mu)
    xth = x * rt                                  # dx / dtheta
    top = nmax + 1
    psi = _riccati(x.astype(complex), top).real   # psi_n(x)
    chi = _riccati_chi(x, top)                    # chi_n(x)
    psis = _riccati(s * x, top)                   # psi_k(sx)
    nn_all = np.arange(top + 1)[:, None]

    def deriv(f, z, fm1):                         # f'_n(z), n >= 1
        out = np.zeros_like(f)
        out[1:] = f[:-1] - nn_all[1:] * f[1:] / z
        out[0] = fm1
        return out
    dpsi = deriv(psi, x, np.cos(x))               # psi_0' = cos x
    dchi = deriv(chi, x, np.sin(x))               # chi_0 = -cos x
    dpsis = deriv(psis, s * x, np.cos(s * x))
    if precision == "double":
        fp, nf = fplus_auto(nmax, s, x, nf)
    elif precision == "double-double":
        return sal_matrices_dd(eps, x_eq, mr, nmax, ng, equal, mmax, nf)
    else:
        raise ValueError(precision)
    fp = fp[:, :nmax + 2, :nmax + 2]
    fpt = np.transpose(fp, (1, 2, 0))             # (n, k, pts)
    out: list[dict] = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn = np.arange(n0, nmax + 1)
        if len(nn) == 0:
            break
        pi, tau, d = pi_tau_d(mu, m, nmax)
        pi, tau, d = pi[n0:], tau[n0:], d[n0:]
        an = np.sqrt((2 * nn + 1) / (2 * nn * (nn + 1.0)))
        aa = np.outer(an, an)
        nf1 = nn * (nn + 1.0)
        dn = nf1[:, None] - nf1[None, :]
        np.fill_diagonal(dn, 1.0)
        par = (nn[:, None] + nn[None, :]) % 2
        sel = slice(n0, nmax + 1)
        res = {"m": m, "n0": n0}
        ii = nn[:, None]
        kk = nn[None, :]
        for kind in ("P", "U"):
            xi, dxi = (psi[sel], dpsi[sel]) if kind == "P" \
                else (chi[sel], dchi[sel])
            r_xi_dpsi = x * xi[:, None, :] * dpsis[None, sel, :]
            r_dxi_psi = x * dxi[:, None, :] * psis[None, sel, :]
            r_xi_psi = x * xi[:, None, :] * psis[None, sel, :]
            r_7 = x * (dxi[:, None, :] * dpsis[None, sel, :]
                       + nf1[:, None, None] * xi[:, None, :]
                       * psis[None, sel, :] / (s * x * x))
            r_8 = x * (dxi[:, None, :] * dpsis[None, sel, :]
                       + nf1[None, :, None] * xi[:, None, :]
                       * psis[None, sel, :] / (s * x * x))
            lt2 = s * dxi * psis[sel] - xi * dpsis[sel]
            lt3 = xi * psis[sel] / (s * x * x)
            if kind == "P":
                lt1 = (s * psi[sel] * psis[n0 + 1:nmax + 2]
                       - psi[n0 + 1:nmax + 2] * psis[sel])       # (65)
            else:
                lt1 = dxi * psis[sel] - s * xi * dpsis[sel]
                # the cancellation-free forms, available where
                # cancellations occur (SAL Section 4.3): n >= k + 4 for
                # L5, n >= k + 3 for K1 and K2, n >= k + 2 for L7 and L8
                fnk = fpt                                       # F+[n, k]
                lo4, lo3, lo2 = ii >= kk + 4, ii >= kk + 3, ii >= kk + 2
                f52 = fnk[ii, kk]                               # (52)
                f59 = ((kk + 1)[..., None] * fnk[ii, kk - 1]
                       - kk[..., None] * fnk[ii, kk + 1]) \
                    / (2 * kk + 1)[..., None]                   # (59)
                f60 = ((ii + 1)[..., None] * fnk[ii - 1, kk]
                       - ii[..., None] * fnk[ii + 1, kk]) \
                    / (2 * ii + 1)[..., None]                   # (60)
                c = 1.0 / ((2 * ii + 1) * (2 * kk + 1))[..., None]
                npk = (ii + kk + 1)[..., None]
                f61 = c * (npk * ((kk + 1)[..., None] * fnk[ii - 1, kk - 1]
                                  + kk[..., None] * fnk[ii + 1, kk + 1])
                           + (kk - ii)[..., None]
                           * ((kk + 1)[..., None] * fnk[ii + 1, kk - 1]
                              + kk[..., None] * fnk[ii - 1, kk + 1]))  # (61)
                f62 = c * (npk * ((ii + 1)[..., None] * fnk[ii - 1, kk - 1]
                                  + ii[..., None] * fnk[ii + 1, kk + 1])
                           + (ii - kk)[..., None]
                           * ((ii + 1)[..., None] * fnk[ii - 1, kk + 1]
                              + ii[..., None] * fnk[ii + 1, kk - 1]))  # (62)
            g = xth / x * w                         # x_theta / x, weights
            pd = pi[:, None, :] * d[None, :, :]
            ang5 = (nf1[:, None, None] * d[:, None, :] * tau[None, :, :]
                    - nf1[None, :, None] * tau[:, None, :] * d[None, :, :])
            ang7 = tau[:, None, :] * d[None, :, :]
            ang8 = d[:, None, :] * tau[None, :, :]
            # L6 = n(n+1) L8 - k(k+1) L7 (Eqs. 20 to 22) as one integral
            a6 = np.concatenate([nf1[:, None, None] * ang8,
                                 -nf1[None, :, None] * ang7], axis=2)
            g6 = np.concatenate([g, g])
            pairs = ((pd, r_xi_dpsi), (pd, r_dxi_psi), (ang5, r_xi_psi),
                     (a6, np.concatenate([r_8, r_7], axis=2)))
            k1, k2, l5, l6 = (_integrate(ang, r, g_)[0] for (ang, r), g_
                              in zip(pairs, (g, g, g, g6)))
            if kind == "U":
                # Of the two integrands of the same integral, the direct
                # product and the cancellation-free form, each element
                # takes the one whose rounding bound sum |f| w is the
                # smaller: at large x F+ itself outgrows the integral
                # (DECISIONS.md section 173). L7 and L8 are not split:
                # only their combination L6 loses the negative powers.
                alts = ((f59, lo3), (f60, lo3), (f52, lo4),
                        (np.concatenate([f61, f62], axis=2), lo2))
                vals = []
                for (ang, r), (alt, mask), val, g_ in zip(
                        pairs, alts, (k1, k2, l5, l6), (g, g, g, g6)):
                    _, bd = _integrate(ang, r, g_)
                    va, ba = _integrate(ang, alt, g_)
                    vals.append(np.where(mask & (ba < bd), va, val))
                k1, k2, l5, l6 = vals
            ppt = pi * pi + tau * tau
            lt1 = np.sum(ppt * lt1 * w, axis=1)                     # (25)
            lt2 = np.sum(ppt * lt2 * w, axis=1)                     # (26)
            lt3 = np.sum(tau * d * xth * lt3 * w, axis=1)           # (27)
            q12 = aa * (s * s - 1) / s * k1                         # (15)
            q21 = aa * (1 - s * s) / s * k2                         # (16)
            q11 = 1j * aa * (s * s - 1) / s / dn * l5               # (17)
            q22 = 1j * aa * (s * s - 1) / s / dn * l6               # (19)
            diag = np.arange(len(nn))
            q11[diag, diag] = -1j / s * an ** 2 * lt1               # (23)
            q22[diag, diag] = -1j / s * an ** 2 * (
                lt2 + (s * s - 1) * nf1 * lt3)                      # (24)
            q11[par == 1] = 0                                       # (30)
            q22[par == 1] = 0
            q12[par == 0] = 0
            q21[par == 0] = 0
            res[kind] = {"11": q11, "12": q12, "21": q21, "22": q22}
        out.append(res)
    return out


def t_matrix_sal(eps, x_eq, mr, nmax, ng, equal="surface", mmax=None,
                 nf=None, precision="double"):
    """T = P Q^-1 with Q = P + iU (SAL's Eqs. 7, 28), each parity group
    inverted by _invert_group; SAL's sub-blocks, n, k from max(1, m)."""
    blocks = []
    for res in sal_matrices(eps, x_eq, mr, nmax, ng, equal, mmax, nf,
                            precision):
        p, u = res["P"], res["U"]
        q = {key: p[key] + 1j * u[key] for key in p}
        k = p["11"].shape[0]
        nn = np.arange(res["n0"], res["n0"] + k)
        t = {key: np.zeros((k, k), dtype=complex) for key in p}
        for even in (0, 1):
            r1 = np.where(nn % 2 == even)[0]      # block-1 indices
            r2 = np.where(nn % 2 != even)[0]      # block-2 indices
            sub = {}
            for name, mat in (("p", p), ("q", q)):
                sub[name] = {"11": mat["11"][np.ix_(r1, r1)],
                             "12": mat["12"][np.ix_(r1, r2)],
                             "21": mat["21"][np.ix_(r2, r1)],
                             "22": mat["22"][np.ix_(r2, r2)]}
            if len(r1) + len(r2) == 0:
                continue
            t11, t12, t21, t22 = _invert_group(sub["p"], sub["q"])
            t["11"][np.ix_(r1, r1)] = t11
            t["12"][np.ix_(r1, r2)] = t12
            t["21"][np.ix_(r2, r1)] = t21
            t["22"][np.ix_(r2, r2)] = t22
        blocks.append({"m": res["m"], "n0": res["n0"], "T": t})
    return blocks


def t_matrix_stable(eps, x_eq, mr, nmax, ng, equal="surface", mmax=None,
                    nf=None, precision="double"):
    """t_matrix's blocks by the cancellation-free EBCM (t_matrix_sal);
    SAL's T = P Q^-1 is minus the T = -RgQ Q^-1 of Mishchenko et al.
    (Eq. 5.115), with the same sub-block layout."""
    out = []
    for b in t_matrix_sal(eps, x_eq, mr, nmax, ng, equal, mmax, nf,
                          precision):
        t = b["T"]
        out.append({"m": b["m"], "n0": b["n0"], "T11": -t["11"],
                    "T12": -t["12"], "T21": -t["21"], "T22": -t["22"]})
    return out


# -- double-double precision (DECISIONS.md section 174) ------------------------
#
# The same functions in the arithmetic of tools/ddfloat.py (Dekker 1971):
# arrays carried as DD (real) and CDD (complex), rounded to float64 where
# a later stage stays in double.

def _dd():
    import ddfloat
    return ddfloat


def gauss_legendre_dd(n: int):
    """gauss_legendre in double-double: points (DD) by two Newton steps on
    the three-term recurrence of P_n from the float64 points, weights
    2 / ((1 - x^2) P_n'(x)^2)."""
    dd = _dd()
    x0, _ = gauss_legendre(n)
    X = dd.DD(x0)
    for _ in range(2):
        p0, p1 = dd.DD(np.ones_like(x0)), X
        for j in range(2, n + 1):
            p0, p1 = p1, (X * p1 * float(2 * j - 1) - p0 * float(j - 1)) / float(j)
        dp = (X * p1 - p0) * float(n) / (X * X - 1.0)
        X = X - p1 / dp
    p0, p1 = dd.DD(np.ones_like(x0)), X
    for j in range(2, n + 1):
        p0, p1 = p1, (X * p1 * float(2 * j - 1) - p0 * float(j - 1)) / float(j)
    dp = (X * p1 - p0) * float(n) / (X * X - 1.0)
    W = dd.DD(2.0) / ((dd.DD(1.0) - X * X) * dp * dp)
    return X, W


def pi_tau_d_dd(mu, sin, m: int, nmax: int):
    """pi_tau_d in double-double, mu = cos theta and sin = sin theta as DD:
    d^n_{0m} by the recurrence (B.22) from (B.23) and (B.24), whose start
    for the first index 0 is sqrt((2m)!) / (2^m m!) sin^m theta, and tau
    by (B.26). Rows by n = 0 .. nmax."""
    dd = _dd()
    shape = mu.shape
    d = dd.zeros((nmax + 2,) + shape)
    smin = m
    if smin <= nmax + 1:
        c = (dd.from_int(math.comb(2 * m, m))).sqrt().ldexp(-m)
        sm = dd.DD(np.ones(shape))
        for _ in range(m):
            sm = sm * sin
        d[smin] = sm * c
        for s_ in range(smin, nmax + 1):
            if s_ == 0:
                d[1] = mu
                continue
            t1 = mu * d[s_] * float((2 * s_ + 1) * s_ * (s_ + 1))
            t2 = d[s_ - 1] * (dd.from_int(s_ * s_ - m * m).sqrt() * float((s_ + 1) * s_))
            den = dd.from_int((s_ + 1) ** 2 - m * m).sqrt() * float(s_ * (s_ + 1))
            d[s_ + 1] = (t1 - t2) / den
    pi = dd.zeros((nmax + 1,) + shape)
    tau = dd.zeros((nmax + 1,) + shape)
    for s_ in range(max(1, m), nmax + 1):
        pi[s_] = d[s_] * float(m) / sin
        lo = dd.from_int(s_ * s_ - m * m).sqrt() * float(s_ + 1) / float(2 * s_ + 1)
        hi = dd.from_int((s_ + 1) ** 2 - m * m).sqrt() * float(s_) / float(2 * s_ + 1)
        tau[s_] = (d[s_ + 1] * hi - d[s_ - 1] * lo) / sin
    return pi, tau, d[:nmax + 1]


def surface_dd(eps: float, a: float, mu):
    """surface in double-double: x = r(theta) and r_theta / r at cos theta
    = mu (DD), for the spheroid of axis ratio eps and semi-axis a (float64,
    as the particle is defined)."""
    dd = _dd()
    c2 = mu * mu
    s2 = dd.DD(1.0) - c2
    e2 = dd.DD(eps) * dd.DD(eps)
    q = s2 + e2 * c2
    r = dd.DD(a) / q.sqrt()
    rt_over_r = s2.sqrt() * mu * (e2 - 1.0) / q
    return r, rt_over_r, s2.sqrt()


def _deriv_dd(f, z, f0, nmax):
    """f'_n(z) = f_{n-1}(z) - n f_n(z) / z (Eqs. 5.260, 5.264) for n >= 1
    and f'_0 = f0, rows by n; f DD or CDD, z of the same kind as f's
    argument."""
    out = f.copy()
    out[0] = f0
    for n in range(1, nmax + 1):
        out[n] = f[n - 1] - f[n] * float(n) / z
    return out


def sal_matrices_dd(eps, x_eq, mr, nmax, ng, equal="surface", mmax=None,
                    nf=None, ratio=1e2):
    """sal_matrices in double-double (DECISIONS.md section 174): the Gauss
    points and weights, the surface, the angular and radial functions and
    F+ in double-double at the same points; every integral first in
    float64 from them, and recomputed in double-double where it cancels,
    its rounding bound sum |f| w above ratio times its value, the
    diagonal terms always. U's integrand per element is chosen as in
    sal_matrices. Returns sal_matrices' list with complex128 blocks."""
    dd = _dd()
    if mmax is None:
        mmax = nmax
    s = complex(mr)
    S = dd.CDD(dd.DD(s.real), dd.DD(s.imag))
    if equal == "surface":
        rv = x_eq / _surface_radius(eps, 1.0)
    else:
        rv = x_eq
    a = rv * eps ** (1 / 3)
    X, W = gauss_legendre_dd(ng)
    half = X.hi > 0
    mu, w = X[half], W[half] * 2.0
    x, rt, sin = surface_dd(eps, a, mu)
    xth = x * rt
    top = nmax + 1
    zr = dd.CDD(x)
    psi = riccati_psi_dd(zr, top).re                 # psi_n(x)
    chi = riccati_chi_dd(x, top)                     # chi_n(x)
    sx = S * x
    psis = riccati_psi_dd(sx, top)                   # psi_k(sx)
    sn, cs = dd.sin_cos(x)
    _, csz = dd.csin_ccos(sx)
    dpsi = _deriv_dd(psi, x, cs, top)
    dchi = _deriv_dd(chi, x, sn, top)
    dpsis = _deriv_dd(psis, sx, csz, top)
    orders: list = []
    forms, _, nf = fplus_auto_dd(nmax, s, x, nf, keep_dd=True, report=orders)
    g = xth / x * w
    gf = g.float()
    inv_sx2 = dd.CDD(dd.DD(1.0)) / (S * x * x)
    xf = x.float()
    out: list[dict] = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn = np.arange(n0, nmax + 1)
        if len(nn) == 0:
            break
        pi, tau, d = pi_tau_d_dd(mu, sin, m, nmax)
        pi, tau, d = pi[n0:], tau[n0:], d[n0:]
        pif, tauf, df = pi.float(), tau.float(), d.float()
        an = np.sqrt((2 * nn + 1) / (2 * nn * (nn + 1.0)))
        aa = np.outer(an, an)
        nf1 = nn * (nn + 1.0)
        dn = nf1[:, None] - nf1[None, :]
        np.fill_diagonal(dn, 1.0)
        ii = nn[:, None]
        kk = nn[None, :]
        par = (ii + kk) % 2
        off = ii != kk
        lo4, lo3, lo2 = ii >= kk + 4, ii >= kk + 3, ii >= kk + 2
        sel = slice(n0, nmax + 1)
        fsel = slice(n0 - 1, nmax)
        res = {"m": m, "n0": n0, "fplus_orders": orders}
        # angular factors in float64, for the first pass
        pd = pif[:, None, :] * df[None, :, :]
        ang5 = (nf1[:, None, None] * df[:, None, :] * tauf[None, :, :]
                - nf1[None, :, None] * tauf[:, None, :] * df[None, :, :])
        a6 = np.concatenate([nf1[:, None, None] * df[:, None, :] * tauf[None, :, :],
                             -nf1[None, :, None] * tauf[:, None, :] * df[None, :, :]],
                            axis=2)
        g6 = np.concatenate([gf, gf])
        for kind in ("P", "U"):
            xi, dxi = (psi[sel], dpsi[sel]) if kind == "P" else (chi[sel], dchi[sel])
            ps, dps = psis[sel], dpsis[sel]

            # radial factors for element subsets (ia, ib index nn), DD/CDD
            def rad(name, ia, ib):
                if name == "xi_dpsi":
                    return dps[ib] * (xi[ia] * x)
                if name == "dxi_psi":
                    return ps[ib] * (dxi[ia] * x)
                if name == "r8":
                    return (dps[ib] * dxi[ia] + ps[ib] * xi[ia] * inv_sx2
                            * dd.DD(nf1[ib][:, None])) * x
                if name == "r7":
                    return (dps[ib] * dxi[ia] + ps[ib] * xi[ia] * inv_sx2
                            * dd.DD(nf1[ia][:, None])) * x
                return ps[ib] * (xi[ia] * x)                  # xi_psi

            def alt(name, ia, ib):
                key = {"xi_dpsi": "59", "dxi_psi": "60", "xi_psi": "52",
                       "r8": "61", "r7": "62"}[name]
                return forms[key][nn[ia] - 1, nn[ib] - 1]

            def ang(name, ia, ib):
                if name in ("xi_dpsi", "dxi_psi"):
                    return pi[ia] * d[ib]
                if name == "xi_psi":
                    return (d[ia] * tau[ib] * dd.DD(nf1[ia][:, None])
                            - tau[ia] * d[ib] * dd.DD(nf1[ib][:, None]))
                if name == "r8":
                    return d[ia] * tau[ib] * dd.DD(nf1[ia][:, None])
                return -(tau[ia] * d[ib] * dd.DD(nf1[ib][:, None]))   # r7

            # float64 radial arrays from the double-double ones
            xif, dxif = xi.float(), dxi.float()
            psf, dpsf = ps.complex(), dps.complex()
            isx2 = inv_sx2.complex()
            r_xi_dpsi = xf * xif[:, None, :] * dpsf[None, :, :]
            r_dxi_psi = xf * dxif[:, None, :] * psf[None, :, :]
            r_xi_psi = xf * xif[:, None, :] * psf[None, :, :]
            r_7 = xf * (dxif[:, None, :] * dpsf[None, :, :] + nf1[:, None, None]
                        * xif[:, None, :] * psf[None, :, :] * isx2)
            r_8 = xf * (dxif[:, None, :] * dpsf[None, :, :] + nf1[None, :, None]
                        * xif[:, None, :] * psf[None, :, :] * isx2)
            specs = (("K1", pd, r_xi_dpsi, gf, ("xi_dpsi",), par == 1, lo3),
                     ("K2", pd, r_dxi_psi, gf, ("dxi_psi",), par == 1, lo3),
                     ("L5", ang5, r_xi_psi, gf, ("xi_psi",), (par == 0) & off, lo4),
                     ("L6", a6, np.concatenate([r_8, r_7], axis=2), g6,
                      ("r8", "r7"), (par == 0) & off, lo2))
            vals = {}
            for name, angf, radf, gg, parts, need, lo in specs:
                v, bnd = _integrate(angf, radf, gg)
                use_alt = np.zeros(v.shape, dtype=bool)
                if kind == "U":
                    fa = {"xi_dpsi": "59", "dxi_psi": "60", "xi_psi": "52"}
                    if name == "L6":
                        altf = np.concatenate([forms["61"][fsel, fsel].complex(),
                                               forms["62"][fsel, fsel].complex()], axis=2)
                    else:
                        altf = forms[fa[parts[0]]][fsel, fsel].complex()
                    va, ba = _integrate(angf, altf, gg)
                    use_alt = lo & (ba < bnd)
                    v = np.where(use_alt, va, v)
                    bnd = np.where(use_alt, ba, bnd)
                redo = need & (bnd > ratio * np.abs(v))
                ia, ib = np.nonzero(redo)
                if len(ia):
                    tot = dd.czeros(len(ia))
                    for part in parts:
                        an_ = ang(part, ia, ib)
                        ra = rad(part, ia, ib)
                        if kind == "U":
                            ua = use_alt[ia, ib]
                            if np.any(ua):
                                al = alt(part, ia, ib)
                                ra = dd.CDD(dd.DD(np.where(ua[:, None], al.re.hi, ra.re.hi),
                                                  np.where(ua[:, None], al.re.lo, ra.re.lo)),
                                            dd.DD(np.where(ua[:, None], al.im.hi, ra.im.hi),
                                                  np.where(ua[:, None], al.im.lo, ra.im.lo)))
                        tot = tot + (ra * (an_ * g)).sum(axis=-1)
                    v = v.copy()
                    v[ia, ib] = tot.complex()
                vals[name] = np.where(need, v, 0)
            k1, k2, l5, l6 = vals["K1"], vals["K2"], vals["L5"], vals["L6"]
            # diagonal terms (Eqs. 25 to 27, and 65 for P) in double-double
            ppt = pi * pi + tau * tau
            if kind == "P":
                lt1 = (psis[n0 + 1:nmax + 2] * psi[sel] * S
                       - psis[sel] * psi[n0 + 1:nmax + 2])
            else:
                lt1 = psis[sel] * dxi - dpsis[sel] * xi * S
            lt2 = psis[sel] * dxi * S - dpsis[sel] * xi
            lt3 = psis[sel] * xi * inv_sx2
            lt1 = (lt1 * (ppt * w)).sum(axis=-1).complex()
            lt2 = (lt2 * (ppt * w)).sum(axis=-1).complex()
            lt3 = (lt3 * (tau * d * xth * w)).sum(axis=-1).complex()
            q12 = aa * (s * s - 1) / s * k1
            q21 = aa * (1 - s * s) / s * k2
            q11 = 1j * aa * (s * s - 1) / s / dn * l5
            q22 = 1j * aa * (s * s - 1) / s / dn * l6
            diag = np.arange(len(nn))
            q11[diag, diag] = -1j / s * an ** 2 * lt1
            q22[diag, diag] = -1j / s * an ** 2 * (lt2 + (s * s - 1) * nf1 * lt3)
            res[kind] = {"11": q11, "12": q12, "21": q21, "22": q22}
        out.append(res)
    return out


def riccati_chi_dd(x, nmax):
    """chi_n(x) = x y_n(x), n = 0 .. nmax, rows by n, x a float64 array:
    chi_0 = -cos x, chi_1 = -cos x / x - sin x, then upward (Eq. 5.262)."""
    dd = _dd()
    X = x if isinstance(x, dd.DD) else dd.DD(np.asarray(x, dtype=float))
    s, c = dd.sin_cos(X)
    out = dd.zeros((nmax + 1,) + X.shape)
    out[0] = -c
    if nmax >= 1:
        out[1] = -(c / X) - s
    for n in range(1, nmax):
        out[n + 1] = out[n] * float(2 * n + 1) / X - out[n - 1]
    return out


def riccati_psi_dd(z, nmax):
    """psi_n(z) = z j_n(z), n = 0 .. nmax, rows by n, z a complex128 or CDD
    array,
    by the downward ratio of Eqs. (5.255) to (5.259) started at nmax +
    |z| + 60, and psi_0 = sin z."""
    dd = _dd()
    if isinstance(z, dd.CDD):
        Z = z
        z = z.complex()
    else:
        Z = dd.CDD(dd.DD(np.real(z).astype(float)),
                   dd.DD(np.imag(z).astype(float)))
    top = nmax + int(np.max(np.abs(z))) + 60
    ratio = [None] * (top + 1)
    rr = Z / float(2 * top + 1)
    for n in range(top, 0, -1):
        ratio[n] = rr
        rr = dd.CDD(dd.DD(1.0)) / (dd.CDD(dd.DD(float(2 * n - 1))) / Z - rr)
    sz, _ = dd.csin_ccos(Z)
    out = dd.czeros((nmax + 1,) + Z.shape)
    out[0] = sz
    for n in range(1, nmax + 1):
        # psi_n / psi_{n-1} = j_n / j_{n-1}
        out[n] = out[n - 1] * ratio[n]
    return out


def fplus_last_row_dd(n, s, x, loss=None):
    """fplus_last_row in double-double: the same series (SAL Appendix B),
    with gamma by B.13 to B.16 for q < n - k and, for q >= n - k, the
    vector c_{i,q} (0 <= i <= q) of Eq. (B.17) started at q = n - k by
    B.17 and B.19 and carried upward in q by c_{i,q+1} = c_{i,q} (q + 1)
    s^2 / ((q + 1 - i) (2k + 2q - 2i + 3)) and c_{q+1,q+1} = c_{q,q} /
    (2q + 1 - 2n) (B.18), which follow from their definition by Eqs.
    (B.3), (B.4), (A.5) and (A.6). Every array is carried as a mantissa
    and a power of two. Returns {k: CDD over x}."""
    dd = _dd()
    X = x if isinstance(x, dd.DD) else dd.DD(np.asarray(x, dtype=float))
    x = X.hi
    S = dd.CDD(dd.DD(complex(s).real), dd.DD(complex(s).imag))
    S2 = S * S
    S2m1 = S2 - dd.CDD(dd.DD(1.0))
    X2 = X * X
    one = dd.CDD(dd.DD(1.0))
    # u_rb (B.16 with the factor 2, DATA.md section 60), columns scaled
    bmax = n // 2 + 1
    rr = np.arange(bmax + 2, dtype=float)
    ucol = dd.zeros(bmax + 2)
    ucol[0] = dd.DD(1.0)
    ucols, uexps = [ucol], [0]
    e_acc = 0
    for b in range(bmax):
        prev = ucols[-1]
        up = dd.zeros(bmax + 2)
        up[:-1] = prev[1:]
        um = dd.zeros(bmax + 2)
        um[1:] = prev[:-1]
        nxt = (prev * (2 * n - 1 - 4 * rr) - up * (2 * n - 1 - 2 * rr)
               + um * (2 * rr))
        nxt, e = dd.normalise(nxt)
        e_acc += e
        ucols.append(nxt)
        uexps.append(e_acc)
    # powers of s^2 - 1 for beta (B.14)
    pw = [one]
    for j in range(1, n + 1):
        pw.append(pw[-1] * S2m1)
    pwv = dd.CDD(dd.DD(np.array([v.re.hi for v in pw]), np.array([v.re.lo for v in pw])),
                 dd.DD(np.array([v.im.hi for v in pw]), np.array([v.im.lo for v in pw])))
    out = {}
    abar, abexp = dd.DD(1.0), 0          # alpha-bar at k = n - 2 (B.23)
    for k in range(n - 2, -1, -2):
        if k < n - 2:
            abar, e = dd.normalise(abar / float(-(n - k - 2)))   # (B.24)
            abexp += e
        if k > n - 4:
            continue
        qmin = (n - k) // 2 - 1
        qint = n - k
        total = dd.czeros(x.shape)
        biggest = np.zeros(x.shape)
        alpha = dd.DD(np.full(x.shape, abar.hi), np.full(x.shape, abar.lo))
        aexp = np.full(x.shape, abexp, dtype=int)
        small = 0
        q = qmin
        cvec = None
        while True:
            if q > qmin:                                  # (B.22)
                alpha, e = dd.normalise(alpha * X2 / float(-2 * q), axis="each")
                aexp = aexp + e
            if q <= qint - 1:                             # B.1: (B.13)
                b = n - k - q - 1
                js = np.arange(max(0, 2 * (q - qmin) - 1, q - b), q + 1)
                if len(js) and b <= bmax:
                    binom = [math.comb(q, int(j)) for j in js]
                    bh = np.array([float(v) for v in binom])
                    bl = np.array([float(v - int(h)) for v, h in zip(binom, bh)])
                    gam = (pwv[js] * (dd.DD(bh, bl) * ucols[b][q - js])).sum()
                else:
                    gam = dd.CDD(dd.DD(0.0))
                gexp = uexps[b]
            else:                                         # B.2
                if cvec is None:
                    # c_{i,qint} for i = qint .. 0 by B.17 from B.19
                    c = dd.CDD(dd.DD(1.0) / float(2 * k + 1))
                    vals = [c]
                    for i in range(qint - 1, -1, -1):
                        c = c * S2 * float((i + 1) * (2 * i + 1 - 2 * n)) \
                            / float((qint - i) * (2 * k + 2 * qint - 2 * i + 1))
                        vals.append(c)
                    vals.reverse()
                    cvec = dd.CDD(dd.DD(np.array([v.re.hi for v in vals]),
                                        np.array([v.re.lo for v in vals])),
                                  dd.DD(np.array([v.im.hi for v in vals]),
                                        np.array([v.im.lo for v in vals])))
                    cvec, cexp = dd.normalise(cvec)
                    cq = q
                while cq < q:
                    i = np.arange(cq + 1, dtype=float)
                    fac = dd.DD(np.full(i.shape, float(cq + 1))) / dd.DD(
                        (cq + 1 - i) * (2 * k + 2 * cq - 2 * i + 3))
                    new = cvec * fac
                    new = new * S2
                    last = cvec[cq] / float(2 * cq + 1 - 2 * n)
                    grown = dd.czeros(cq + 2)
                    grown[:cq + 1] = new
                    grown[cq + 1] = last
                    cvec, e = dd.normalise(grown)
                    cexp += e
                    cq += 1
                gam = cvec.sum()
                gexp = cexp
            term = (gam * alpha).ldexp(aexp + gexp)
            biggest = np.maximum(biggest, np.abs(term.re.hi) + np.abs(term.im.hi))
            new = total + term
            if q >= qint:
                same = (np.all(new.re.hi == total.re.hi) and np.all(new.re.lo == total.re.lo)
                        and np.all(new.im.hi == total.im.hi) and np.all(new.im.lo == total.im.lo))
                small = small + 1 if same else 0
                if small >= 3:
                    total = new
                    break
            total = new
            q += 1
            if q > qint + 4000 or not np.all(np.isfinite(total.re.hi)):
                raise RuntimeError("the series for F+ did not converge")
        spow = one
        for _ in range(k + 1):
            spow = spow * S
        out[k] = -(spow * total)
        if loss is not None:
            mag = np.abs(out[k].re.hi) + np.abs(out[k].im.hi)
            loss.append(float(np.max(biggest * abs(complex(s)) ** (k + 1)
                                     / np.maximum(mag, 1e-300))))
    return out


def fplus_forms_dd(f, nmax):
    """The cancellation-free radial forms of SAL's Eqs. (52) and (59) to
    (62), formed in double-double from F+ (a CDD [n, k, point]): CDD
    arrays [n - 1, k - 1, point] for n, k = 1 .. nmax, keyed '52', '59',
    '60', '61', '62'."""
    dd = _dd()
    nn = np.arange(1, nmax + 1)
    ii = nn[:, None]
    kk = nn[None, :]

    def F(a, b):
        return f[a, b]

    def w(v):                              # integer weights, broadcast
        return dd.DD(np.asarray(v, dtype=float)[..., None])
    out = {"52": F(ii, kk)}
    out["59"] = ((F(ii, kk - 1) * w(kk + 1 + 0 * ii) - F(ii, kk + 1) * w(kk + 0 * ii))
                 / w(2 * kk + 1 + 0 * ii))
    out["60"] = ((F(ii - 1, kk) * w(ii + 1 + 0 * kk) - F(ii + 1, kk) * w(ii + 0 * kk))
                 / w(2 * ii + 1 + 0 * kk))
    den = w((2 * ii + 1) * (2 * kk + 1))
    npk = w(ii + kk + 1)
    out["61"] = ((npk * (F(ii - 1, kk - 1) * w(kk + 1 + 0 * ii)
                         + F(ii + 1, kk + 1) * w(kk + 0 * ii))
                  + w(kk - ii) * (F(ii + 1, kk - 1) * w(kk + 1 + 0 * ii)
                                  + F(ii - 1, kk + 1) * w(kk + 0 * ii))) / den)
    out["62"] = ((npk * (F(ii - 1, kk - 1) * w(ii + 1 + 0 * kk)
                         + F(ii + 1, kk + 1) * w(ii + 0 * kk))
                  + w(ii - kk) * (F(ii - 1, kk + 1) * w(ii + 1 + 0 * kk)
                                  + F(ii + 1, kk - 1) * w(ii + 0 * kk))) / den)
    return out


def fplus_auto_dd(nmax, s, x, nf=None, tol=1e-15, step=40, chunk=48,
                  keep_dd=False, report=None):
    """F+ in double-double and its forms (fplus_forms_dd). With nf None,
    for each chunk of points (ordered by x), the order starts at the
    larger of nmax and 2 |s| x_max of the chunk and rises by step until
    F+ for n, k <= nmax + 1 changes by at most tol relative from one
    order to the next: the recursion of Eq. (51) carries the last row's
    error into the rows used by a factor that only a higher order reduces
    (DECISIONS.md section 174), which the series' own loss does not show.
    It stops short of an order whose chi_n would leave the range of
    float64 at the chunk's smallest x; report, a list, then gets (x_min,
    x_max, order, last relative change) per chunk. Returns (forms, F+ as complex128 [point, n, k]
    up to nmax + 1, nf); the forms are CDD with keep_dd, else complex128.
    x is float64 or DD."""
    dd = _dd()
    X = x if isinstance(x, dd.DD) else dd.DD(np.asarray(x, dtype=float))
    x = X.hi
    auto = nf is None
    if not auto:
        nf = max(nf, nmax)
    forms: dict = {}
    fp = np.zeros((len(x), nmax + 2, nmax + 2), dtype=complex)
    order = None if auto else nf
    for c0 in range(0, len(x), chunk):
        xc = X[c0:c0 + chunk]
        if auto:
            nfc = max(nmax, math.ceil(2 * abs(complex(s)) * float(np.max(xc.hi))))
        else:
            nfc = nf
        f = fplus_matrix_dd(nfc, s, xc)
        rel = float("nan")
        if auto:
            while True:
                with np.errstate(over="ignore"):
                    top = bessel_y(np.array([float(np.min(xc.hi))]),
                                   nfc + step + 1)[-1, 0]
                if not np.isfinite(top) or abs(top) > 1e290:
                    break                       # would leave float64's range
                g = fplus_matrix_dd(nfc + step, s, xc)
                a = f[:nmax + 2, :nmax + 2].complex()
                b = g[:nmax + 2, :nmax + 2].complex()
                big = np.abs(b) > 0
                # relative change, in double-double where it is small
                diff = (f[:nmax + 2, :nmax + 2] - g[:nmax + 2, :nmax + 2]).complex()
                rel = float(np.max(np.abs(diff[big]) / np.abs(b[big]))) if np.any(big) else 0.0
                del a
                f, nfc = g, nfc + step
                if rel <= tol:
                    break
        if report is not None:
            report.append((float(np.min(xc.hi)), float(np.max(xc.hi)), nfc, rel))
        order = max(order or 0, nfc)
        part = fplus_forms_dd(f, nmax)
        for key, v in part.items():
            forms.setdefault(key, []).append(v)
        fp[c0:c0 + chunk] = np.transpose(f[:nmax + 2, :nmax + 2].complex(), (2, 0, 1))
    if keep_dd:
        forms = {key: dd.CDD(dd.DD(np.concatenate([v.re.hi for v in vs], axis=2),
                                   np.concatenate([v.re.lo for v in vs], axis=2)),
                             dd.DD(np.concatenate([v.im.hi for v in vs], axis=2),
                                   np.concatenate([v.im.lo for v in vs], axis=2)))
                 for key, vs in forms.items()}
    else:
        forms = {key: np.concatenate([v.complex() for v in vs], axis=2)
                 for key, vs in forms.items()}
    return forms, fp, order


def fplus_matrix_dd(nf, s, x, loss=None):
    """fplus_matrix in double-double: CDD of shape (nf + 2, nf + 2, len(x))
    indexed [n, k, point], the recursion of Eq. (51) solved for F+_{n,k-1}
    one column at a time, all n at once."""
    dd = _dd()
    X = x if isinstance(x, dd.DD) else dd.DD(np.asarray(x, dtype=float))
    x = X.hi
    top = nf + 1
    chi = riccati_chi_dd(X, top)                     # (n, p)
    S = dd.CDD(dd.DD(complex(s).real), dd.DD(complex(s).imag))
    psi = riccati_psi_dd(S * X, top)                 # (k, p), s x exact
    xchi = chi * X                                   # broadcast over p
    f = dd.czeros((top + 1, top + 1, len(x)))
    for n in range(top + 1):
        ks = np.arange(top + 1)
        ok = (n <= ks + 2) & ((n + ks) % 2 == 0)
        if np.any(ok):
            kk = ks[ok]
            f[n, kk] = psi[kk] * xchi[n][None, :]
    for k, v in fplus_last_row_dd(top, s, X, loss).items():
        f[top, k] = v
    for k in range(top - 3, 0, -1):                  # centre column k
        n = np.arange(k + 3, top)
        n = n[(n + k) % 2 == 1]
        if len(n) == 0:
            continue
        coef = dd.CDD(dd.DD(float(2 * k + 1))) / (S * dd.DD((2.0 * n + 1)[:, None]))
        f[n, k - 1] = coef * (f[n + 1, k] + f[n - 1, k]) - f[n, k + 1]
    return f


# -- the invariant imbedding T-matrix method (DECISIONS.md section 176) -----
#
# L. Bi, P. Yang, G. W. Kattawar and M. I. Mishchenko (2013), J. Quant.
# Spectrosc. Radiat. Transfer 116, 169-183 ("BYKM"): the recurrence of
# their Eq. (17), separated in m by Eq. (38), with Eqs. (18) to (25) and
# the U matrix of Eqs. (30) and (31) for a particle with an axis and a
# plane of symmetry. Units: k = 1 in the surrounding medium. Supermatrix
# layout: 2-vectors by (component, n), component 0 for M and 1 for N, so
# that T = [[T11, T12], [T21, T22]] as the tool's blocks; 3-vectors by
# (component, n), components as the rows of Eq. (6).

def _iitm_radial(r, nn):
    """J_n and H_n of Eqs. (6a) and (6b) at radius r (k = 1) for the
    orders nn: arrays (3, len(nn)) of the column-0 and column-1 entries,
    returned as (j0, j1, j2), (h0, h1, h2) with column 0 = (j_n, 0, 0) and
    column 1 = (0, (1/kr) d/dr[r j_n], sqrt(n(n+1)) j_n / kr)."""
    nmax = int(nn[-1])
    z = np.array([float(r)])
    jn = bessel_j(z.astype(complex), nmax, int(r) + 40).real[:, 0]
    yn = bessel_y(z, nmax)[:, 0]
    jm1 = np.cos(z[0]) / z[0]
    ym1 = np.sin(z[0]) / z[0]
    hn = jn + 1j * yn
    dj = np.empty(nmax + 1)
    dh = np.empty(nmax + 1, dtype=complex)
    dj[0] = jm1 - 0.0
    dh[0] = jm1 + 1j * ym1
    for n in range(1, nmax + 1):
        dj[n] = jn[n - 1] - n * jn[n] / z[0]
        dh[n] = hn[n - 1] - n * hn[n] / z[0]
    root = np.sqrt(nn * (nn + 1.0))
    J = (jn[nn], dj[nn], root * jn[nn] / z[0])
    H = (hn[nn], dh[nn], root * hn[nn] / z[0])
    return J, H


def _iitm_JH(J, H, N):
    """The supermatrices J (3N x 2N) and H (3N x 2N), block-diagonal in n."""
    Jm = np.zeros((3 * N, 2 * N), dtype=complex)
    Hm = np.zeros((3 * N, 2 * N), dtype=complex)
    idx = np.arange(N)
    Jm[idx, idx] = J[0]                      # row comp 0, col comp 0 (M)
    Jm[N + idx, N + idx] = J[1]              # row comp 1, col comp 1 (N)
    Jm[2 * N + idx, N + idx] = J[2]          # row comp 2, col comp 1
    Hm[idx, idx] = H[0]
    Hm[N + idx, N + idx] = H[1]
    Hm[2 * N + idx, N + idx] = H[2]
    return Jm, Hm


def _iitm_U(r, m, nn, mr, theta_in, ntheta):
    """U of BYKM Eq. (30) at radius r for order m (3N x 3N): the integrand
    is nonzero only where the point (r, theta) lies inside the particle,
    theta_in(r) giving that set as one interval of theta in [0, pi/2] (or
    None); Gauss-Legendre with ntheta points on it."""
    N = len(nn)
    U = np.zeros((3 * N, 3 * N), dtype=complex)
    iv = theta_in(r)
    if iv is None:
        return U
    t0, t1 = iv
    xg, wg = _gauss_cached(ntheta)
    th = 0.5 * (t1 - t0) * xg + 0.5 * (t1 + t0)
    w = 0.5 * (t1 - t0) * wg * np.sin(th)
    mu = np.cos(th)
    pi, tau, d = pi_tau_d(mu, m, int(nn[-1]))
    pi, tau, d = pi[nn], tau[nn], d[nn]
    A = np.einsum("ap,bp,p->ab", pi, pi, w) + np.einsum("ap,bp,p->ab", tau, tau, w)
    B = np.einsum("ap,bp,p->ab", pi, tau, w) + np.einsum("ap,bp,p->ab", tau, pi, w)
    C = np.einsum("ap,bp,p->ab", d, d, w)
    par = (nn[:, None] + nn[None, :]) % 2
    c = np.where(par == 0, 2.0, 0.0)
    ct = 2.0 - c
    fac = np.sqrt((2 * nn + 1) / (nn * (nn + 1.0)))
    pref = r * r * 0.5 * np.outer(fac, fac) * (mr * mr - 1)
    root = np.sqrt(nn * (nn + 1.0))
    U[:N, :N] = pref * c * A
    U[:N, N:2 * N] = pref * (-1j) * ct * B
    U[N:2 * N, :N] = pref * 1j * ct * B
    U[N:2 * N, N:2 * N] = pref * c * A
    U[2 * N:, 2 * N:] = pref * c * np.outer(root, root) * C / (mr * mr)
    return U


def iitm_axisymmetric(nmax, mr, radii, weights, theta_in, ntheta, t_start=None,
                      mmax=None, n_of_r=None):
    """The T matrix in the tool's blocks by BYKM's recurrence, Eq. (38):
    for each m, T(r_p) = Q11 + [I + Q12][I - T(r_{p-1}) Q22]^-1 T(r_{p-1})
    [I + Q21] over the radii (increasing) with weights w_p, from t_start
    (a function m -> 2N x 2N matrix, or zero). n_of_r(r), if given, caps
    the orders used at radius r (higher rows and columns of T stay as
    they are), against overflow of h_n at small r."""
    if mmax is None:
        mmax = nmax
    blocks = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn_all = np.arange(n0, nmax + 1)
        N = len(nn_all)
        if N == 0:
            break
        T = np.zeros((2 * N, 2 * N), dtype=complex) if t_start is None \
            else np.array(t_start(m, nn_all), dtype=complex)
        for r, w in zip(radii, weights):
            ncap = nmax if n_of_r is None else min(nmax, int(n_of_r(r)))
            if ncap < n0:
                continue
            k = ncap - n0 + 1
            nn = nn_all[:k]
            sel = np.concatenate([np.arange(k), N + np.arange(k)])
            Tk = T[np.ix_(sel, sel)]
            J, H = _iitm_radial(r, nn)
            Jm, Hm = _iitm_JH(J, H, k)
            U = _iitm_U(r, m, nn, mr, theta_in, ntheta)
            # g(r, r) of Eq. (25): (ik/2)[H J^T + J H^T], block-diagonal in n
            g = 0.5j * (Hm @ Jm.T + Jm @ Hm.T)
            Q = w * np.linalg.solve(np.eye(3 * k) - w * U @ g, U)       # (22)
            Q11 = 1j * Jm.T @ Q @ Jm                                    # (18)
            Q12 = 1j * Jm.T @ Q @ Hm                                    # (19)
            Q21 = 1j * Hm.T @ Q @ Jm                                    # (20)
            Q22 = 1j * Hm.T @ Q @ Hm                                    # (21)
            eye = np.eye(2 * k)
            inner = np.linalg.solve(eye - Tk @ Q22, Tk @ (eye + Q21))
            Tk = Q11 + (eye + Q12) @ inner                              # (17)
            T[np.ix_(sel, sel)] = Tk
        blocks.append({"m": m, "n0": n0, "T11": T[:N, :N], "T12": T[:N, N:],
                       "T21": T[N:, :N], "T22": T[N:, N:]})
    return blocks


def iitm_riccati(nmax, mr, r0, r1, nsteps, theta_in, ntheta, t_start=None,
                 mmax=None, n_of_r=None):
    """The T matrix in the tool's blocks by the matrix Riccati equation for
    T (Doicu, Wriedt and Khebbache 2019, Eq. 66; in BYKM's notation and k
    = 1, dT/dr = i (J^T + T H^T) U (J + H T), the limit of BYKM's Eq. 17
    as the layers thin), integrated from r0 to r1 by the classical
    fourth-order Runge-Kutta method in nsteps equal steps, per m, from
    t_start (or zero). n_of_r(r) caps the orders used in each step (at the
    step's end), as in iitm_axisymmetric."""
    if mmax is None:
        mmax = nmax
    h = (r1 - r0) / nsteps
    blocks = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn_all = np.arange(n0, nmax + 1)
        N = len(nn_all)
        if N == 0:
            break
        T = np.zeros((2 * N, 2 * N), dtype=complex) if t_start is None \
            else np.array(t_start(m, nn_all), dtype=complex)
        cache: dict = {}
        for step in range(nsteps):
            ra = r0 + step * h
            ncap = nmax if n_of_r is None else min(nmax, int(n_of_r(ra + h)))
            if ncap < n0:
                continue
            k = ncap - n0 + 1
            nn = nn_all[:k]
            sel = np.concatenate([np.arange(k), N + np.arange(k)])

            def parts(r):
                key = (round(r, 14), k)
                if key not in cache:
                    J, H = _iitm_radial(r, nn)
                    Jm, Hm = _iitm_JH(J, H, k)
                    cache.clear()
                    cache[key] = (Jm, Hm, _iitm_U(r, m, nn, mr, theta_in, ntheta))
                return cache[key]

            def f(r, Tk):
                Jm, Hm, U = parts(r)
                return 1j * (Jm.T + Tk @ Hm.T) @ U @ (Jm + Hm @ Tk)
            Tk = T[np.ix_(sel, sel)]
            k1 = f(ra, Tk)
            k2 = f(ra + h / 2, Tk + h / 2 * k1)
            k3 = f(ra + h / 2, Tk + h / 2 * k2)
            k4 = f(ra + h, Tk + h * k3)
            T[np.ix_(sel, sel)] = Tk + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        blocks.append({"m": m, "n0": n0, "T11": T[:N, :N], "T12": T[:N, N:],
                       "T21": T[N:, :N], "T22": T[N:, N:]})
    return blocks


def _spheroid_theta_in(eps, a):
    """For the spheroid of axis ratio eps = a / b and horizontal semi-axis
    a, the interval of theta in [0, pi/2] inside it at radius r (or None):
    r(theta) = a / sqrt(sin^2 + eps^2 cos^2) (Eq. 5.270), so cos^2
    theta_c = (a^2 / r^2 - 1) / (eps^2 - 1) where the sphere of radius r
    crosses the surface."""
    b = a / eps
    lo, hi = min(a, b), max(a, b)

    def inside(r):
        if r <= lo:
            return (0.0, math.pi / 2)
        if r >= hi:
            return None
        c2 = (a * a / (r * r) - 1) / (eps * eps - 1)
        tc = math.acos(math.sqrt(min(max(c2, 0.0), 1.0)))
        return (tc, math.pi / 2) if eps > 1 else (0.0, tc)
    return inside


def t_matrix_iitm(eps, x_eq, mr, nmax, nsteps, ntheta=None, equal="surface",
                  mmax=None):
    """t_matrix's blocks for a spheroid by the matrix Riccati equation
    (iitm_riccati) from the T matrix of the inscribed sphere (by t_matrix
    at an axis ratio of 1, i.e. the Lorenz-Mie solution, BYKM Fig. 1b) to
    the circumscribed one. The radius is r = r_in + (r_out - r_in)(3 s^2 -
    2 s^3), s from 0 to 1 in nsteps equal steps: the set of theta inside
    the particle changes like a square root of r - r_in and of r_out - r
    at the two ends, which this substitution makes smooth in s, so that
    the fourth-order method keeps its order (DECISIONS.md section 177)."""
    if mmax is None:
        mmax = nmax
    if ntheta is None:
        ntheta = 2 * nmax
    if equal == "surface":
        rv = x_eq / _surface_radius(eps, 1.0)
    else:
        rv = x_eq
    a = rv * eps ** (1 / 3)
    b = a / eps
    r_in, r_out = min(a, b), max(a, b)
    start = t_matrix(1.0, r_in, mr, nmax, 4 * nmax, "volume", mmax=mmax)
    starts = {blk["m"]: np.block([[blk["T11"], blk["T12"]], [blk["T21"], blk["T22"]]])
              for blk in start}
    inside = _spheroid_theta_in(eps, a)
    dr = r_out - r_in

    def r_of(s_):
        return r_in + dr * (3 * s_ * s_ - 2 * s_ ** 3)

    def dr_ds(s_):
        return dr * (6 * s_ - 6 * s_ * s_)
    return _riccati_mapped(nmax, mr, r_of, dr_ds, nsteps, inside, ntheta,
                           lambda m, nn: starts[m], mmax)


def _riccati_mapped(nmax, mr, r_of, dr_ds, nsteps, theta_in, ntheta, t_start,
                    mmax):
    """dT/ds = (dr/ds) i (J^T + T H^T) U (J + H T) at r(s), by the classical
    fourth-order Runge-Kutta method in nsteps equal steps of s in [0, 1]."""
    h = 1.0 / nsteps
    blocks = []
    for m in range(0, mmax + 1):
        n0 = max(1, m)
        nn = np.arange(n0, nmax + 1)
        N = len(nn)
        if N == 0:
            break
        T = np.array(t_start(m, nn), dtype=complex)
        memo: dict = {}

        def f(s_, Tk):
            key = round(s_, 15)
            if key not in memo:
                r = r_of(s_)
                J, H = _iitm_radial(r, nn)
                Jm, Hm = _iitm_JH(J, H, N)
                U = _iitm_U(r, m, nn, mr, theta_in, ntheta) * dr_ds(s_)
                memo.clear()
                memo[key] = (Jm, Hm, U)
            Jm, Hm, U = memo[key]
            return 1j * (Jm.T + Tk @ Hm.T) @ U @ (Jm + Hm @ Tk)
        for step in range(nsteps):
            sa = step * h
            k1 = f(sa, T)
            k2 = f(sa + h / 2, T + h / 2 * k1)
            k3 = f(sa + h / 2, T + h / 2 * k2)
            k4 = f(sa + h, T + h * k3)
            T = T + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        blocks.append({"m": m, "n0": n0, "T11": T[:N, :N], "T12": T[:N, N:],
                       "T21": T[N:, :N], "T22": T[N:, N:]})
    return blocks


# -- the IITM without an axis of symmetry (DECISIONS.md section 179) -----------

def full_index(nmax):
    """The orders (n, m) of the full T matrix, n = 1 .. nmax and m = -n ..
    n within each n: arrays nn and mm of length nmax (nmax + 2)."""
    nn = np.concatenate([np.full(2 * n + 1, n) for n in range(1, nmax + 1)])
    mm = np.concatenate([np.arange(-n, n + 1) for n in range(1, nmax + 1)])
    return nn, mm


def full_from_blocks(blocks, nmax):
    """The full T matrix (2K x 2K, K = nmax (nmax + 2), the four blocks
    T11, T12, T21, T22 in that order, each on full_index) of a particle
    with an axis of symmetry along z, from t_matrix's blocks for m >= 0,
    by Eqs. (5.36) and (5.37): T^kl_{-m n, -m n'} = (-1)^(k+l) T^kl_{mn mn'}."""
    nn, mm = full_index(nmax)
    K = len(nn)
    T = np.zeros((2 * K, 2 * K), dtype=complex)
    pos = {(int(n), int(m)): i for i, (n, m) in enumerate(zip(nn, mm))}
    for b in blocks:
        m, n0 = b["m"], b["n0"]
        size = b["T11"].shape[0]
        for sgn in ((1,) if m == 0 else (1, -1)):
            rows = [pos[(n0 + i, sgn * m)] for i in range(size)]
            ix = np.ix_(rows, rows)
            for (k, j), key in (((1, 1), "T11"), ((1, 2), "T12"),
                                ((2, 1), "T21"), ((2, 2), "T22")):
                f = 1.0 if sgn == 1 else (-1.0) ** (k + j)
                sub = T[(k - 1) * K:k * K, (j - 1) * K:j * K]
                sub[ix] = f * b[key][:size, :size]
    return T


def rotation_matrix(alpha, beta, gamma, nmax):
    """D^n_{m m'}(alpha, beta, gamma) = exp(-i m alpha) d^n_{m m'}(beta)
    exp(-i m' gamma) (Eq. B.38), block-diagonal in n on full_index."""
    nn, mm = full_index(nmax)
    K = len(nn)
    D = np.zeros((K, K), dtype=complex)
    x = np.array([math.cos(beta)])
    start = 0
    for n in range(1, nmax + 1):
        ms = np.arange(-n, n + 1)
        blk = np.empty((2 * n + 1, 2 * n + 1))
        for i, m in enumerate(ms):
            for j, mp in enumerate(ms):
                # wigner_d takes cos beta; d(-beta) = (-1)^(m - m') d(beta) (B.6)
                sgn = (-1.0) ** (m - mp) if beta < 0 else 1.0
                blk[i, j] = sgn * wigner_d(x, int(m), int(mp), n)[n, 0]
        ph = np.exp(-1j * ms[:, None] * alpha) * np.exp(-1j * ms[None, :] * gamma)
        D[start:start + 2 * n + 1, start:start + 2 * n + 1] = ph * blk
        start += 2 * n + 1
    return D


def rotate_full(T, nmax, alpha, beta, gamma):
    """Eq. (5.29): T(L) = D(alpha, beta, gamma) T(P) D(-gamma, -beta,
    -alpha), applied to each of the four blocks."""
    K = T.shape[0] // 2
    D1 = rotation_matrix(alpha, beta, gamma, nmax)
    D2 = rotation_matrix(-gamma, -beta, -alpha, nmax)
    out = np.empty_like(T)
    for k in range(2):
        for j in range(2):
            out[k * K:(k + 1) * K, j * K:(j + 1) * K] = \
                D1 @ T[k * K:(k + 1) * K, j * K:(j + 1) * K] @ D2
    return out


def full_cross_sections(T):
    """C_ext and C_sca in random orientation (k = 1) of a full T matrix,
    Eqs. (5.102) and (5.140)."""
    K = T.shape[0] // 2
    ext = -2 * math.pi * float(np.real(np.trace(T[:K, :K]) + np.trace(T[K:, K:])))
    sca = 2 * math.pi * float(np.sum(np.abs(T) ** 2))
    return ext, sca


def euler_matrix(alpha, beta, gamma):
    """The rotation taking the particle frame to the laboratory frame for
    the Euler angles of the book's Section 2.4 (alpha about z, beta about
    the new y, gamma about the new z): columns are the particle axes."""
    def rz(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

    def ry(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])
    return rz(alpha) @ ry(beta) @ rz(gamma)


def _smooth_gauss(a, b, npts):
    """Points and weights on [a, b] after t = a + (b - a)(3 s^2 - 2 s^3),
    Gauss-Legendre in s: a square-root behaviour at either end becomes
    smooth in s."""
    xg, wg = _gauss_cached(npts)
    s = 0.5 * (xg + 1)
    t = a + (b - a) * (3 * s * s - 2 * s ** 3)
    w = 0.5 * wg * (b - a) * (6 * s - 6 * s * s)
    return t, w


def _ellipsoid_points(Minv2, r, ntheta, nphi):
    """Quadrature points (theta, phi) and weights (sin theta dtheta dphi
    included) on the part of the sphere of radius r inside the ellipsoid
    u^T M u <= 1 (M = Minv2, symmetric positive definite), or None.
    For each phi, u^T M u = P + rho cos(2 theta - delta) in theta, so the
    part inside is one arc of 2 theta in closed form; phi is cut where
    that arc appears, disappears or covers everything (P +- rho = 1/r^2,
    found by bisection), each piece mapped as in _smooth_gauss and cut
    into panels where the part inside changes fast (see below)."""
    q = 1.0 / (r * r)
    M = Minv2

    def coef(phi):
        e = np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)])
        A = np.einsum("in,ij,jn->n", e, M, e)
        B = np.einsum("in,i->n", e, M[:, 2])
        C = M[2, 2]
        P = 0.5 * (A + C)
        rc, bs = 0.5 * (C - A), B
        return P, np.hypot(rc, bs), np.arctan2(bs, rc)

    def g(phi, sign):
        P, rho, _ = coef(np.atleast_1d(phi))
        return float(P[0] + sign * rho[0] - q)
    grid = np.linspace(0.0, 2 * math.pi, 721)
    cuts = []
    for sign in (1, -1):
        vals = np.array([g(p, sign) for p in grid])
        for i in range(len(grid) - 1):
            if vals[i] == 0.0:
                cuts.append(grid[i])
            elif vals[i] * vals[i + 1] < 0:
                lo_, hi_ = grid[i], grid[i + 1]
                flo = vals[i]
                for _ in range(80):
                    mid = 0.5 * (lo_ + hi_)
                    fm = g(mid, sign)
                    if fm * flo <= 0:
                        hi_ = mid
                    else:
                        lo_, flo = mid, fm
                cuts.append(0.5 * (lo_ + hi_))
    cuts = sorted(set(round(c, 14) for c in cuts))
    if cuts:
        pieces = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1)]
        pieces.append((cuts[-1], cuts[0] + 2 * math.pi))
    else:
        pieces = None
    xg, wg = _gauss_cached(ntheta)
    th_all, ph_all, w_all = [], [], []

    def add(phis, wphi):
        P, rho, delta = coef(phis)
        with np.errstate(divide="ignore", invalid="ignore"):
            c = np.where(rho > 0, (q - P) / np.where(rho > 0, rho, 1.0),
                         np.where(q >= P, 2.0, -2.0))
        for phi, wp, cc, dl in zip(phis, wphi, c, delta):
            if cc <= -1:
                continue
            if cc >= 1:
                ivs = [(0.0, math.pi)]
            else:
                a0 = math.acos(cc)
                lo = ((dl + a0) / 2) % math.pi
                length = math.pi - a0
                if lo + length <= math.pi:
                    ivs = [(lo, lo + length)]
                else:
                    ivs = [(lo, math.pi), (0.0, lo + length - math.pi)]
            for t0, t1 in ivs:
                th = 0.5 * (t1 - t0) * xg + 0.5 * (t1 + t0)
                th_all.append(th)
                ph_all.append(np.full(ntheta, phi % (2 * math.pi)))
                w_all.append(wp * 0.5 * (t1 - t0) * wg * np.sin(th))
    def area(phis):
        """The measure of the theta inside, int sin theta dtheta, per phi."""
        P, rho, delta = coef(phis)
        with np.errstate(divide="ignore", invalid="ignore"):
            c = np.where(rho > 0, (q - P) / np.where(rho > 0, rho, 1.0),
                         np.where(q >= P, 2.0, -2.0))
        cc = np.clip(c, -1.0, 1.0)
        a0 = np.arccos(cc)
        lo = ((delta + a0) / 2) % math.pi
        hi = lo + math.pi - a0
        one = np.cos(lo) - np.cos(np.minimum(hi, math.pi))
        two = np.where(hi > math.pi, 1.0 - np.cos(hi - math.pi), 0.0)
        return np.where(c >= 1, 2.0, np.where(c <= -1, 0.0, one + two))

    # Panels in phi: where the part inside nearly closes or nearly opens
    # without doing so (near a semi-axis), the measure inside changes on a
    # scale of the square root of the distance; the panels are halved
    # until the measure is integrated to 1e-13 by 16 Gauss points, and
    # each panel then gets 8 points and nphi more per 2 pi.
    if pieces is None:
        # periodic: the trapezoidal rule, unless the measure inside needs
        # panels (it changes fast somewhere)
        ph_t = 2 * math.pi * np.arange(nphi) / nphi
        ph_2 = 2 * math.pi * np.arange(2 * nphi) / (2 * nphi)
        if abs(np.mean(area(ph_t)) - np.mean(area(ph_2))) * 2 * math.pi < 1e-13:
            add(ph_t, np.full(nphi, 2 * math.pi / nphi))
            pieces_m = []
        else:
            pieces_m = [(0.0, 2 * math.pi, False)]
    else:
        pieces_m = [(a, b, True) for a, b in pieces]
    x8, w8 = _gauss_cached(8)
    x16, w16 = _gauss_cached(16)
    for a, b, smooth in pieces_m:
        def phi_of(s_, a=a, b=b, smooth=smooth):
            if smooth:
                return a + (b - a) * (3 * s_ * s_ - 2 * s_ ** 3), \
                    (b - a) * (6 * s_ - 6 * s_ * s_)
            return a + (b - a) * s_, np.full_like(s_, b - a)

        def quad(s0, s1, xg, wg):
            s_ = 0.5 * (s1 - s0) * xg + 0.5 * (s1 + s0)
            ph_, jac = phi_of(s_)
            return 0.5 * (s1 - s0) * float(np.sum(wg * area(ph_) * jac))
        stack = [(0.0, 1.0, 0)]
        panels = []
        while stack:
            s0, s1, depth = stack.pop()
            if depth < 24 and abs(quad(s0, s1, x16, w16) - quad(s0, s1, x8, w8)) > 1e-13:
                mid = 0.5 * (s0 + s1)
                stack += [(s0, mid, depth + 1), (mid, s1, depth + 1)]
            else:
                panels.append((s0, s1))
        for s0, s1 in panels:
            f0, _ = phi_of(np.array([s0]))
            f1, _ = phi_of(np.array([s1]))
            npts = 8 + math.ceil(nphi * abs(f1[0] - f0[0]) / (2 * math.pi))
            xg_, wg_ = _gauss_cached(npts)
            s_ = 0.5 * (s1 - s0) * xg_ + 0.5 * (s1 + s0)
            ph_, jac = phi_of(s_)
            add(ph_, 0.5 * (s1 - s0) * wg_ * jac)
    if not th_all:
        return None
    return np.concatenate(th_all), np.concatenate(ph_all), np.concatenate(w_all)


def _full_angular(nmax, theta):
    """pi_mn, tau_mn and d^n_{0m} on full_index at the angles theta
    (arrays K x len(theta)), m < 0 from m > 0 by d^n_{0,-m} = (-1)^m
    d^n_{0m} (Eq. B.5)."""
    nn, mm = full_index(nmax)
    x = np.cos(theta)
    K = len(nn)
    P = np.empty((K, len(x)))
    Ta = np.empty_like(P)
    Dd = np.empty_like(P)
    pos = {(int(n), int(m)): i for i, (n, m) in enumerate(zip(nn, mm))}
    for m in range(0, nmax + 1):
        pi, tau, d = pi_tau_d(x, m, nmax)
        for n in range(max(1, m), nmax + 1):
            i = pos[(n, m)]
            P[i], Ta[i], Dd[i] = pi[n], tau[n], d[n]
            if m > 0:
                j = pos[(n, -m)]
                s = (-1.0) ** m
                P[j], Ta[j], Dd[j] = -s * pi[n], s * tau[n], s * d[n]
    return P, Ta, Dd


def _iitm_U_full(r, nmax, mr, pts):
    """U of BYKM Eq. (27) (k = 1) for a homogeneous particle of relative
    index mr, 3K x 3K on full_index, from the quadrature points pts of
    the part of the sphere of radius r inside the particle."""
    nn, mm = full_index(nmax)
    K = len(nn)
    U = np.zeros((3 * K, 3 * K), dtype=complex)
    if pts is None:
        return U
    UA = np.zeros((K, K), dtype=complex)
    UB = np.zeros_like(UA)
    UD = np.zeros_like(UA)
    chunk = 4096
    for i0 in range(0, len(pts[0]), chunk):
        th, ph, w = (v[i0:i0 + chunk] for v in pts)
        P, Ta, Dd = _full_angular(nmax, th)
        # (-1)^m exp(-i m phi) for m = -nmax .. nmax, then on full_index
        em = np.exp(-1j * np.arange(-nmax, nmax + 1)[:, None] * ph[None, :])
        em *= ((-1.0) ** np.arange(-nmax, nmax + 1))[:, None]
        eb = em[mm + nmax]
        ea = eb * w
        eb = eb.conj()
        Pa, Ta_a = P * ea, Ta * ea
        Pb, Tb = P * eb, Ta * eb
        UA += Pa @ Pb.T + Ta_a @ Tb.T
        UB += Pa @ Tb.T + Ta_a @ Pb.T
        UD += (Dd * ea) @ (Dd * eb).T
    f = np.sqrt((2 * nn + 1) / (4 * math.pi * nn * (nn + 1.0)))
    pref = r * r * np.outer(f, f) * (mr * mr - 1)
    root = np.sqrt(nn * (nn + 1.0))
    U[:K, :K] = pref * UA
    U[:K, K:2 * K] = pref * (-1j) * UB
    U[K:2 * K, :K] = pref * 1j * UB
    U[K:2 * K, K:2 * K] = pref * UA
    U[2 * K:, 2 * K:] = pref * np.outer(root, root) * UD / (mr * mr)
    return U


def t_matrix_iitm_general(semi_axes, mr, nmax, nsteps, ntheta=None,
                          nphi=None, euler=(0.0, 0.0, 0.0)):
    """The full T matrix (full_index, blocks T11, T12, T21, T22) of a
    homogeneous ellipsoid with semi-axes (a, b, c) along its own x, y, z
    (in units of 1 / k), turned by the Euler angles euler (euler_matrix),
    by the matrix Riccati equation (Doicu, Wriedt and Khebbache 2019, Eq.
    66) with the U matrix of BYKM Eq. (27), from the T matrix of the
    inscribed sphere. The radius runs from one distinct semi-axis to the
    next, each stretch in nsteps steps of s with r = r_i + (r_(i+1) -
    r_i)(3 s^2 - 2 s^3), since the set of angles inside changes like a
    square root of r at each semi-axis."""
    if ntheta is None:
        ntheta = 3 * nmax
    if nphi is None:
        nphi = 6 * nmax
    R = euler_matrix(*euler)
    M = R @ np.diag([1.0 / s ** 2 for s in semi_axes]) @ R.T
    radii = sorted(set(float(s) for s in semi_axes))
    nn, mm = full_index(nmax)
    K = len(nn)
    start = t_matrix(1.0, radii[0], mr, nmax, 4 * nmax, "volume", mmax=1)
    T = np.zeros((2 * K, 2 * K), dtype=complex)
    d11 = np.diag(start[1]["T11"])
    d22 = np.diag(start[1]["T22"])
    T[np.arange(K), np.arange(K)] = d11[nn - 1]
    T[K + np.arange(K), K + np.arange(K)] = d22[nn - 1]
    h = 1.0 / nsteps
    for r0, r1 in zip(radii[:-1], radii[1:]):
        memo: dict = {}

        def f(s_, Tk, r0=r0, r1=r1, memo=memo):
            key = round(s_, 15)
            if key not in memo:
                r = r0 + (r1 - r0) * (3 * s_ * s_ - 2 * s_ ** 3)
                drds = (r1 - r0) * (6 * s_ - 6 * s_ * s_)
                J, H = _iitm_radial(r, nn)
                Jm, Hm = _iitm_JH(J, H, K)
                if drds == 0.0:         # the ends of a stretch: no contribution
                    U = np.zeros((3 * K, 3 * K), dtype=complex)
                else:
                    pts = _ellipsoid_points(M, r, ntheta, nphi)
                    U = _iitm_U_full(r, nmax, mr, pts) * drds
                memo.clear()
                memo[key] = (Jm, Hm, U)
            Jm, Hm, U = memo[key]
            return 1j * (Jm.T + Tk @ Hm.T) @ U @ (Jm + Hm @ Tk)
        for step in range(nsteps):
            sa = step * h
            k1 = f(sa, T)
            k2 = f(sa + h / 2, T + h / 2 * k1)
            k3 = f(sa + h / 2, T + h / 2 * k2)
            k4 = f(sa + h, T + h * k3)
            T = T + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return T


# -- the orientation-averaged scattering matrix of any T matrix (DECISIONS.md
#    section 182): Mackowski and Mishchenko (1996), J. Opt. Soc. Am. A 13,
#    2266, section 2C and Appendix A ("MM96" below)

def _f(v, w):
    """MM96 Eq. (23): f_vw = (w + v)! / (w - v)!, for |v| <= w (else 0)."""
    v, w = np.broadcast_arrays(np.asarray(v), np.asarray(w))
    ok = np.abs(v) <= w
    return np.where(ok, np.exp(_lf(w + v) - _lf(np.where(ok, w - v, 0))), 0.0)


def chat(m, n, k, ll, length):
    """MM96 Appendix A: C-hat^w_{mn,kl} = (f_mn f_kl / f_{m+k,w})^(1/2)
    C^{m+k,w}_{mn,kl} for w = 0 .. length - 1 (last axis), the
    Clebsch-Gordan coefficients by cg_vec."""
    m, n, k, ll = np.broadcast_arrays(*(np.asarray(a, dtype=np.int64)
                                       for a in (m, n, k, ll)))
    ok = (np.abs(m) <= n) & (np.abs(k) <= ll)
    c = cg_vec(np.where(ok, n, 0), np.where(ok, m, 0), np.where(ok, ll, 0),
               np.where(ok, m + k, 0), length)
    w = np.arange(c.shape[-1])
    mk = (m + k)[..., None]
    lg = 0.5 * (_lf(n + m) - _lf(np.where(ok, n - m, 0))
                + _lf(ll + k) - _lf(np.where(ok, ll - k, 0)))[..., None] \
        - 0.5 * (_lf(np.clip(w + mk, 0, None)) - _lf(np.clip(w - mk, 0, None)))
    good = ok[..., None] & (np.abs(mk) <= w)
    return np.where(good, c * np.exp(np.where(good, lg, 0.0)), 0.0)[..., :length]


def chat_recurrence(m, n, k, ll, w):
    """C-hat^w_{mn,kl} by MM96 Eqs. (A9) to (A14) (the downward recurrence
    in w, with the sign of c_w corrected), in exact rational arithmetic
    but for the root of Eq. (A10): a check of chat for small orders."""
    from fractions import Fraction
    fa = math.factorial
    if abs(m) > n or abs(k) > ll or w < max(abs(n - ll), abs(m + k)) or w > n + ll:
        return 0.0
    s = {n + ll + 1: Fraction(0),
         n + ll: Fraction(1, fa(n - m) * fa(ll + k) * fa(n + m) * fa(ll - k))}
    for x in range(n + ll, w, -1):
        bw = Fraction((2 * x + 1) * ((m - k) * x * (x + 1)
                                     - (m + k) * (n * (n + 1) - ll * (ll + 1))),
                      (x + 1) * (n + ll - x + 1) * (n + ll + x + 1))
        cw = Fraction(x * (x + n - ll + 1) * (x + ll - n + 1) * (x + m + k + 1)
                      * (x - m - k + 1),
                      (x + 1) * (n + ll - x + 1) * (n + ll + x + 1))
        # Eq. (A11) prints + c_w; with + the values differ from the
        # Clebsch-Gordan relation the paper also gives, with - they agree
        # (section 183)
        s[x - 1] = bw * s[x] - cw * s[x + 1]
    g2 = Fraction((2 * w + 1) * fa(n + ll - w) * fa(w + n - ll) * fa(w + ll - n),
                  fa(n + ll + w + 1))
    val = s[w] * fa(n + m) * fa(ll + k) * fa(w - m - k)
    return float(val) * math.sqrt(float(g2))


def mm96_t(T, nmax):
    """The full T matrix of the book (Eq. 5.8; blocks T11 to T22 on
    full_index) in MM96's form, an array [p, n, m + nmax, q, l, k + nmax]
    for the modes p, q = 1 (TM), 2 (TE) at indices 0, 1. MM96's harmonics
    (their Eqs. 6, 7, 9, 10) are the book's N_mn (mode 1) and M_mn (mode
    2) divided by gamma_mn (the book's Eq. C.22), so a_mn1 = gamma_mn
    q_mn, a_mn2 = gamma_mn p_mn and likewise for the incident
    coefficients; their T matrix has the opposite sign (their Eq. 57)."""
    K = T.shape[0] // 2
    nn, mm = full_index(nmax)
    lgam = 0.5 * (np.log((2 * nn + 1) / (4 * math.pi * nn * (nn + 1)))
                  - _lf(nn + mm) + _lf(nn - mm))
    ratio = np.exp(lgam[:, None] - lgam[None, :])
    half = {0: 1, 1: 0}          # mode index -> block (TM: N, TE: M)
    out = np.zeros((2, nmax + 1, 2 * nmax + 1, 2, nmax + 1, 2 * nmax + 1),
                   dtype=complex)
    for p in range(2):
        for q in range(2):
            blk = T[half[p] * K:(half[p] + 1) * K, half[q] * K:(half[q] + 1) * K]
            out[p, nn[:, None], mm[:, None] + nmax, q, nn[None, :],
                mm[None, :] + nmax] = -ratio * blk
    return out


def mm96_incident(nmax):
    """MM96 Eq. (14): p'_{klq} for k = -1, 1 (indices 0, 1), l, q."""
    out = np.zeros((2, nmax + 1, 2), dtype=complex)
    for n in range(1, nmax + 1):
        p1 = 1j ** (n + 1) / 2 * (2 * n + 1) / (n * (n + 1))
        pm1 = -(1j ** (n + 1)) / 2 * (2 * n + 1)
        out[1, n] = (p1, p1)
        out[0, n] = (pm1, -pm1)
    return out


def mm96_coefficients(T, nmax):
    """The expansion coefficients a, b, c of MM96 Eqs. (46) to (53), through
    Eqs. (27) to (29) and (54), for a full T matrix of order nmax (k = 1).
    Returns a dict of arrays over w = 0 .. 2 nmax: 'a0' and 'b0' [k, w]
    and 'a2', 'b2' [k, w] (k = -1, 1 at 0, 1), 'a20', 'b20', 'c20', 'cm20'
    [w], and C_ext by Eq. (57)."""
    N = nmax
    W = 2 * N
    Tm = mm96_t(T, N)
    pp = mm96_incident(N)
    ks = np.array([-1, 1])
    ns = np.arange(1, N + 1)
    ts = np.arange(-N, N + 1)
    us = np.arange(-N - 1, N + 2)                  # |u + k| <= n
    vs = np.arange(-W, W + 1)
    # X[kk, p, n, t, l, s] = sum_q T_{t n p, s l q} p'_{k l q}
    X = np.einsum("pntqls,klq->kpntls", Tm, pp)
    nU, nV = len(us), len(vs)
    B = np.zeros((nU, nV, W + 1, 2, N, 2), dtype=complex)   # [u, v, w, kk, n, p]
    l_idx = np.arange(1, N + 1)
    for n in ns:
        # Eq. (29): C-hat^w_{t n, (v - t) l}, axes [t, v, l, w]
        c1 = chat(ts[:, None, None], n, vs[None, :, None] - ts[:, None, None],
                  l_idx[None, None, :], W + 1)
        s_of = ts[:, None] - vs[None, :]                  # column degree t - v
        okts = (np.abs(s_of) <= N)
        sidx = np.clip(s_of + N, 0, 2 * N)
        sign_t = np.where(ts % 2 == 0, 1.0, -1.0)
        # Xtv[kk, p, t, v, l] = X[kk, p, n, t, l, t - v]
        Xtv = X[:, :, n][:, :, (ts + N)[:, None], :, sidx].transpose(2, 3, 0, 1, 4)
        Xtv = Xtv * okts[None, None, :, :, None]
        A = (1j ** (-n)) * np.einsum("t,tvlw,kptvl->kplvw", sign_t, c1, Xtv[..., 1:])
        # Eq. (28): B = sum_l (-1)^(n+l) A C-hat^w_{(-u-k) n, k l}
        c2 = chat(-us[:, None, None] - ks[None, :, None], n, ks[None, :, None],
                  l_idx[None, None, :], W + 1)            # [u, kk, l, w]
        sl = np.where((n + l_idx) % 2 == 0, 1.0, -1.0)
        B[:, :, :, :, n - 1, :] = np.einsum("l,kplvw,uklw->uvwkp", sl, A, c2)
    # Eq. (27)
    K2 = 2 * N * 2
    Bf = B.reshape(nU, nV, W + 1, K2)
    Dm = np.zeros((nU, K2, K2), dtype=complex)
    # The sum runs over every w at which B is not zero; the limits printed
    # with Eq. (27), |n - n'| <= w <= n + n', change C_sca and S11 (section
    # 183).
    for w in range(W + 1):
        fw = _f(vs[None, :], w) * _f(-us[:, None], w)           # [u, v]
        Dm += np.einsum("uv,uvi,uvj->uij", fw, Bf[:, :, w], Bf[:, :, w].conj()) \
            / (2 * w + 1)
    D6 = Dm.reshape(nU, 2, N, 2, 2, N, 2)                  # [u, kk, n, p, kk', n', p']
    # Eq. (54): F^w = 2 sum_u (-1)^u f_{u+k', n'} C-hat^w_{(u+k) n, (-u-k') n'} D^u
    U = us[:, None, None, None, None]
    KK = ks[None, :, None, None, None]
    NN = ns[None, None, :, None, None]
    KP = ks[None, None, None, :, None]
    NP = ns[None, None, None, None, :]
    c3 = chat(U + KK, NN, -U - KP, NP, W + 1)               # [u, kk, n, kk', n', w]
    fu = _f(U + KP, NP) * np.where(us % 2 == 0, 1.0, -1.0)[:, None, None, None, None]
    fu = np.broadcast_to(fu, c3.shape[:-1])
    F = 2 * np.einsum("uknjm,uknjmw,uknpjmq->wknpjmq", fu, c3, D6)
    # F[w, kk, n, p, kk', n', p'], n and n' from 1 at index 0
    c1n = chat(1, ns[:, None], -1, ns[None, :], W + 1)      # C-hat^w_{1n, -1n'}
    c11 = chat(1, ns[:, None], 1, ns[None, :], W + 1)       # C-hat^w_{1n, 1n'}
    f1n = _f(1, ns).astype(float)                          # f_{1 n'}
    w_ = np.arange(W + 1)
    par = (ns[:, None, None] + ns[None, :, None] + w_[None, None, :]) % 2   # n + n' + w
    out = {k: np.zeros((2, W + 1), dtype=complex) for k in ("a0", "b0", "a2", "b2")}
    a20 = np.zeros(W + 1, dtype=complex)
    b20 = np.zeros_like(a20)
    c20 = np.zeros_like(a20)
    cm20 = np.zeros_like(a20)
    for w in range(W + 1):
        for p in range(2):
            pp_ = np.where(par[:, :, w] == 0, p, 1 - p)      # p' by n + n' + w
            for kk in range(2):
                Fk = F[w, kk, :, p, kk]                       # [n, n', p']
                Fa = np.take_along_axis(Fk, pp_[:, :, None], axis=2)[..., 0]
                Fb = np.take_along_axis(Fk, (1 - pp_)[:, :, None], axis=2)[..., 0]
                sg = np.where(pp_ == 0, -1.0, 1.0)            # (-1)^{p'}, p' = 1, 2
                out["a0"][kk, w] += np.sum(f1n[None, :] * c1n[:, :, w] * Fa)
                out["b0"][kk, w] += np.sum(f1n[None, :] * c1n[:, :, w] * Fb)
                out["a2"][kk, w] += np.sum(sg * c11[:, :, w] * Fa)
                out["b2"][kk, w] += np.sum(-sg * c11[:, :, w] * Fb)
            F10 = F[w, 1, :, p, 0]                            # [n, n', p'] k = 1, k' = -1
            Fa = np.take_along_axis(F10, pp_[:, :, None], axis=2)[..., 0]
            Fb = np.take_along_axis(F10, (1 - pp_)[:, :, None], axis=2)[..., 0]
            a20[w] += np.sum(f1n[None, :] * c1n[:, :, w] * Fa)
            b20[w] += np.sum(f1n[None, :] * c1n[:, :, w] * Fb)
            for q in range(2):                                # p' summed freely
                sgq = -1.0 if q == 0 else 1.0
                c20[w] += sgq * np.sum(c11[:, :, w] * F10[:, :, q])
                sgn = np.where((p + 1 + ns[:, None] + ns[None, :] + w) % 2 == 0, 1.0, -1.0)
                cm20[w] += np.sum(sgn * c11[:, :, w] * F10[:, :, q])
    c20 *= _f(2, w_)
    out.update(a20=a20, b20=b20, c20=c20, cm20=cm20)
    out["cext"] = 2 * math.pi * float(np.real(np.einsum("pnmpnm->", Tm)))
    return out


def full_scattering_matrix(T, nmax, angles_deg):
    """The sixteen elements S_ij of the scattering matrix in random
    orientation by MM96 Eqs. (32) to (45), divided by Re(a_{0,1,0} +
    a_{0,-1,0}) (so that S11 averages to 1 over directions, as the tool's
    F11), and C_sca by Eq. (55) and C_ext by Eq. (57) (k = 1). S21 and S43
    are not in MM96's list; they are returned as S12 and -S34, which holds
    for a reciprocal T matrix (Eq. 5.34). The elements are converted to
    the book's convention, that of F11 to F44 here (see the comment
    below)."""
    co = mm96_coefficients(T, nmax)
    W = 2 * nmax
    x = np.cos(np.radians(np.asarray(angles_deg, dtype=float)))
    w = np.arange(W + 1)
    d00 = wigner_d(x, 0, 0, W)                              # D^0_{0w}
    d02 = np.sqrt(_f(2, w))[:, None] * wigner_d(x, 0, 2, W)  # D^2_{0w}
    d22 = wigner_d(x, 2, 2, W)                              # D^2_{2w}
    dm22 = _f(2, w)[:, None] * wigner_d(x, -2, 2, W)        # D^2_{-2w}
    a0, b0, a2, b2 = co["a0"], co["b0"], co["a2"], co["b2"]
    norm = float(np.real(a0[0, 0] + a0[1, 0]))
    S = {}
    S["11"] = np.real((a0[1] + a0[0]) @ d00)
    S["14"] = np.real((a0[1] - a0[0]) @ d00)
    S["44"] = np.real((b0[1] - b0[0]) @ d00)
    S["42"] = np.real((b0[1] + b0[0]) @ d00)
    S["12"] = np.real((a2[1] + a2[0]) @ d02)
    S["24"] = np.real((a2[1] - a2[0]) @ d02)
    S["34"] = -np.imag((b2[1] - b2[0]) @ d02)
    S["31"] = -np.imag((b2[1] + b2[0]) @ d02)
    S["13"] = 2 * np.imag(co["a20"] @ d02)
    S["41"] = 2 * np.real(co["b20"] @ d02)
    plus = co["c20"] @ d22 + co["cm20"] @ dm22
    minus = co["c20"] @ d22 - co["cm20"] @ dm22
    S["22"] = np.real(plus)
    S["23"] = np.imag(plus)
    S["33"] = np.real(minus)
    S["32"] = -np.imag(minus)
    S["21"] = S["12"]
    S["43"] = -S["34"]
    # Against the book's Stokes convention (average_numerical, section
    # 183): MM96's elements with one index in (1, 2) and the other in
    # (3, 4) have the opposite sign (their Stokes parameters U and V,
    # after Bohren and Huffman, are those of the book with the sign of
    # both changed), and the series printed as S42 (Eq. 35) and S41 (Eq.
    # 41) are each the other element.
    S["41"], S["42"] = S["42"], S["41"]
    for k in ("13", "14", "23", "24", "31", "32", "41", "42"):
        S[k] = -S[k]
    S = {k: v / norm for k, v in S.items()}
    csca = 2 * math.pi * norm
    return S, csca, co["cext"]


def _d_matrix(beta, nmax):
    """d^n_{m m'}(beta) block-diagonal on full_index (Eq. B.38 without the
    phases)."""
    nn, mm = full_index(nmax)
    K = len(nn)
    d = np.zeros((K, K))
    x = np.array([math.cos(beta)])
    for m in range(-nmax, nmax + 1):
        for mp in range(-nmax, nmax + 1):
            col = wigner_d(x, m, mp, nmax)[:, 0]
            ii = np.where(mm == m)[0]
            jj = np.where(mm == mp)[0]
            nset = nn[ii]
            ok = np.isin(nset, nn[jj])
            for i in ii[ok]:
                j = jj[nn[jj] == nn[i]][0]
                d[i, j] = col[nn[i]]
    return d


def average_numerical(T, nmax, angles_deg, na, nb, ng):
    """The scattering matrix in random orientation by quadrature over the
    Euler angles (na and ng equal steps in alpha and gamma, nb Gauss points
    in cos beta) of the Stokes phase matrix of the book's Eqs. (2.106) to
    (2.121), from the amplitude matrix of Eqs. (5.11) to (5.17) for
    incidence along z and scattering in the xz plane, with the T matrix
    rotated by Eq. (5.29): Z_ij averaged times 4 pi / C_sca (k = 1, C_sca
    by Eq. 5.140), as a dict 'ij' -> array over the angles (inside (0,
    180) degrees)."""
    K = T.shape[0] // 2
    nn, mm = full_index(nmax)
    th = np.radians(np.asarray(angles_deg, dtype=float))
    P, Ta, _ = _full_angular(nmax, th)                   # [K, angles]
    cn = np.sqrt((2 * nn + 1) / (nn * (nn + 1.0)))
    rho = (1j) ** (-nn - 1) * np.where(mm % 2 == 0, 1.0, -1.0) * cn
    cols = np.where(np.abs(mm) == 1)[0]
    nc, mc = nn[cols], mm[cols]
    kap = (1j) ** nc * np.where(mc % 2 == 0, 1.0, -1.0) * cn[cols]
    pi0 = np.sqrt(nc * (nc + 1.0)) / 2                    # pi at theta = 0
    tau0 = mc * pi0
    rp = rho[:, None] * P                                 # [K, angles]
    rt = rho[:, None] * Ta
    blocks = {(a, b): T[a * K:(a + 1) * K, b * K:(b + 1) * K]
              for a in range(2) for b in range(2)}
    xb, wb = gauss_legendre(nb)
    alphas = 2 * math.pi * np.arange(na) / na
    gammas = 2 * math.pi * np.arange(ng) / ng
    Ea = np.exp(-1j * np.outer(alphas, mm))               # [na, K]
    Eac = np.exp(1j * np.outer(alphas, mc))               # [na, Nc]
    acc = np.zeros((4, 4, len(th)))
    sgn = np.where((mm[:, None] - mm[None, :]) % 2 == 0, 1.0, -1.0)
    for xbeta, wbeta in zip(xb, wb):
        dmat = _d_matrix(math.acos(xbeta), nmax)
        dneg = (sgn * dmat)[:, cols]                      # d(-beta), columns m' = +-1
        for g in gammas:
            eg = np.exp(-1j * mm * g)
            rhs = np.exp(1j * mm * g)[:, None] * dneg
            G = {key: dmat @ (eg[:, None] * (X @ rhs)) for key, X in blocks.items()}
            # H[alpha, angle, c] = sum_m r[m, angle] e^{-i m alpha} G[m, c] e^{i m_c alpha}
            def h(r, Gx):
                return np.einsum("am,mt,mc,ac->atc", Ea, r, Gx, Eac)
            pT11, tT11 = h(rp, G[0, 0]), h(rt, G[0, 0])
            pT12, tT12 = h(rp, G[0, 1]), h(rt, G[0, 1])
            pT21, tT21 = h(rp, G[1, 0]), h(rt, G[1, 0])
            pT22, tT22 = h(rp, G[1, 1]), h(rt, G[1, 1])
            def sm(x, v):
                return np.einsum("atc,c->at", x, kap * v)
            S11 = sm(pT11, pi0) + sm(tT21, pi0) + sm(pT12, tau0) + sm(tT22, tau0)
            S12 = -1j * (sm(pT11, tau0) + sm(tT21, tau0) + sm(pT12, pi0) + sm(tT22, pi0))
            S21 = 1j * (sm(tT11, pi0) + sm(pT21, pi0) + sm(tT12, tau0) + sm(pT22, tau0))
            S22 = sm(tT11, tau0) + sm(pT21, tau0) + sm(tT12, pi0) + sm(pT22, pi0)
            a11, a12, a21, a22 = (np.abs(v) ** 2 for v in (S11, S12, S21, S22))
            Z = np.empty((4, 4) + S11.shape)
            Z[0, 0] = 0.5 * (a11 + a12 + a21 + a22)
            Z[0, 1] = 0.5 * (a11 - a12 + a21 - a22)
            Z[0, 2] = -np.real(S11 * S12.conj() + S22 * S21.conj())
            Z[0, 3] = -np.imag(S11 * S12.conj() - S22 * S21.conj())
            Z[1, 0] = 0.5 * (a11 + a12 - a21 - a22)
            Z[1, 1] = 0.5 * (a11 - a12 - a21 + a22)
            Z[1, 2] = -np.real(S11 * S12.conj() - S22 * S21.conj())
            Z[1, 3] = -np.imag(S11 * S12.conj() + S22 * S21.conj())
            Z[2, 0] = -np.real(S11 * S21.conj() + S22 * S12.conj())
            Z[2, 1] = -np.real(S11 * S21.conj() - S22 * S12.conj())
            Z[2, 2] = np.real(S11 * S22.conj() + S12 * S21.conj())
            Z[2, 3] = np.imag(S11 * S22.conj() + S21 * S12.conj())
            Z[3, 0] = -np.imag(S21 * S11.conj() + S22 * S12.conj())
            Z[3, 1] = -np.imag(S21 * S11.conj() - S22 * S12.conj())
            Z[3, 2] = np.imag(S22 * S11.conj() - S12 * S21.conj())
            Z[3, 3] = np.real(S22 * S11.conj() - S12 * S21.conj())
            acc += wbeta / 2 * Z.mean(axis=2) / ng
    _, csca = full_cross_sections(T)
    return {f"{i + 1}{j + 1}": 4 * math.pi * acc[i, j] / csca
            for i in range(4) for j in range(4)}


# -- the checks of section 172 -------------------------------------------------

def _fplus_mp(n, k, s, x, dps=500):
    """F+_nk(s, x) = F - F- at dps digits (mpmath): F from the Bessel
    functions, F- the finite sum of the series terms with negative powers
    of x (SAL Eqs. A.3 to A.6, 39, 40), so that F- is exact."""
    import mpmath as mp
    with mp.workdps(dps):
        x = mp.mpf(x)
        s = mp.mpc(s.real, s.imag)
        chi = x * mp.sqrt(mp.pi / (2 * x)) * mp.bessely(n + mp.mpf(1) / 2, x)
        z = s * x
        psi = z * mp.sqrt(mp.pi / (2 * z)) * mp.besselj(k + mp.mpf(1) / 2, z)
        fm = 0
        for q in range(0, n):
            if 2 * q + k - n + 2 >= 0:
                break
            g = sum(mp.binomial(q, i) * (-1) ** i * mp.fac2(2 * n - 2 * i - 1)
                    * s ** (2 * (q - i)) / mp.fac2(2 * k + 2 * (q - i) + 1)
                    for i in range(q + 1))
            fm += -(s ** (k + 1)) * g * (-1) ** q / (2 ** q * mp.factorial(q)) \
                * x ** (2 * q + k - n + 2)
        return complex(x * chi * psi - fm)


STABLE_S = (1.05 + 0j, 1.1 + 0j, 1.2 + 0.01j, 1.5 + 0.02j)
STABLE_X = (0.1, 1.0, 10.0, 35.0)


def _fplus_rows(s, nmax=60):
    rows = []
    for x in STABLE_X:
        f, nf = fplus_auto(nmax, s, np.array([x]))
        f = f[0]
        rel = []
        for n in range(4, nmax + 2):
            for k in range(n % 2, n - 3, 2):
                e = _fplus_mp(n, k, s, x)
                rel.append(abs(f[n, k] - e) / abs(e))
        r = np.array(rel)
        rows.append({"s": f"{s.real:g}{s.imag:+g}i", "x": x, "nf": nf,
                     "entries": len(r), "max_rel": f"{r.max():.3e}",
                     "within_1e-10": int((r <= 1e-10).sum()),
                     "within_1e-8": int((r <= 1e-8).sum())})
    return rows


def check_stable_fplus(path_out, nmax=60, log=print):
    """Check 1: F+_nk for n <= nmax + 1, n >= k + 4, n + k even (the
    entries where F+ differs from F), from fplus_auto(nmax), against
    500-digit values."""
    from multiprocessing import Pool
    with Pool(len(STABLE_S)) as pool:
        parts = pool.starmap(_fplus_rows, [(s, nmax) for s in STABLE_S])
    rows = [r for part in parts for r in part]
    for r in rows:
        log(r)
    _write(path_out, rows)
    return rows


def _q_random(eps, xmax, mr, nmax, ng, nf=None):
    """Q_sca, Q_ext of SAL's tables: random orientation, all m, cross
    sections over the mean projected area (a quarter of the surface,
    the equal-surface sphere's pi r^2); xmax = k1 times the semi-axis of
    symmetry."""
    rv = xmax * eps ** (2 / 3)                    # c = a / eps
    rs = _surface_radius(eps, rv)
    blocks = t_matrix_stable(eps, rv, mr, nmax, ng, "volume", nf=nf)
    ext, sca = cross_sections(blocks)
    area = math.pi * rs * rs
    return sca / area, ext / area


# SAL's Tables 1 B and 2: (label, eps, x_max, s, N, Q_sca, Q_ext, albedo)
SAL_TABLES = (
    ("Table 2, new DP", 0.25, 10.079368, 1.55 + 0.01j, 31,
     3.21290554203156, 3.36721292620922, 0.954173559094947),
    ("Table 1 B, AP", 0.25, 35.0, 1.5 + 0.02j, 81,
     1.68179883363743, 2.3411277033233, 0.718371249381958),
)


def check_stable_paper(path_out, log=print):
    """Check 2: SAL's Tables 2 and 1 B at their N, ng = 4 N."""
    rows = []
    for label, eps, xmax, mr, nmax, qs, qe, alb in SAL_TABLES:
        sca, ext = _q_random(eps, xmax, mr, nmax, 4 * nmax)
        row = {"table": label, "eps": eps, "x_max": xmax,
               "s": f"{mr.real:g}{mr.imag:+g}i", "n": nmax, "ng": 4 * nmax,
               "qsca_paper": f"{qs:.15g}", "qsca_tool": f"{sca:.15g}",
               "qext_paper": f"{qe:.15g}", "qext_tool": f"{ext:.15g}",
               "albedo_paper": f"{alb:.15g}", "albedo_tool": f"{sca / ext:.15g}",
               "rel_qsca": f"{sca / qs - 1:.3e}", "rel_qext": f"{ext / qe - 1:.3e}",
               "rel_albedo": f"{sca / ext / alb - 1:.3e}"}
        rows.append(row)
        log(row)
    _write(path_out, rows)
    return rows


def check_stable_quad(path_quad, path_out, log=print):
    """Check 3: the ten cases of section 171 (quad.csv), the stable method
    at the extended-precision code's orders."""
    rows = []
    with open(path_quad) as fh:
        for r in csv.DictReader(fh):
            mr = complex(r["m"].replace("i", "j"))
            p = particle(float(r["eps"]), float(r["x"]), mr, nmax=int(r["nmax"]),
                         ng=int(r["ng"]), ntilde=int(r["ntilde"]), method="stable")
            g = expansion(p["d"], p["csca"], p["nt"])["alpha1"][1] / 3
            row = {"m": r["m"], "eps": r["eps"], "x": r["x"], "nmax": r["nmax"],
                   "ng": r["ng"], "ntilde": r["ntilde"],
                   "stable_cext": f"{p['cext']:.12g}",
                   "stable_csca": f"{p['csca']:.12g}", "stable_g": f"{g:.12g}"}
            for k, v in (("cext", p["cext"]), ("csca", p["csca"]), ("g", g)):
                row[f"stable_rel_{k}"] = f"{v / float(r['quad_' + k]) - 1:.3e}"
                row[f"classic_rel_{k}"] = r[f"tool_rel_{k}"]
            rows.append(row)
            log(row)
    _write(path_out, rows)
    return rows


# m = 1.05, a/b = 2, equal-volume x_v: TransitionMatrices.jl 0.7.0
# (commit e4eedb7), stable EBCM, run here on 2026-12-09 (Double64 for
# x_v = 60 and 100, Float64 for 30); its C_ext and C_sca (k1 = 1).
BEYOND = ((30.0, "Float64", 7603.177789433472, 7603.177789432774),
          (60.0, "Double64", 32381.058721862217, 32381.058724895927),
          (100.0, "Double64", 68616.54677716608, 68616.54677720382))


def check_stable_beyond(path_out, orders=((30.0, 55), (60.0, 105),
                                          (100.0, 145)), log=print):
    """Check 4: the stable method at n_max given per x_v, ng = 4 n_max,
    against the references in BEYOND."""
    rows = []
    nmaxs = dict(orders)
    for xv, prec, ce, cs in BEYOND:
        nm = nmaxs[xv]
        ext, sca = cross_sections(t_matrix(2.0, xv, 1.05, nm, 4 * nm,
                                           "volume", method="stable"))
        row = {"x_v": xv, "nmax": nm, "ng": 4 * nm, "reference": prec,
               "cext_ref": f"{ce:.15g}", "csca_ref": f"{cs:.15g}",
               "ref_identity": f"{cs / ce - 1:.3e}",
               "cext_tool": f"{ext:.15g}", "csca_tool": f"{sca:.15g}",
               "rel_cext": f"{ext / ce - 1:.3e}", "rel_csca": f"{sca / cs - 1:.3e}"}
        rows.append(row)
        log(row)
    _write(path_out, rows)
    return rows


def check_stable_grid(path_grid, path_out, log=print):
    """Check 5: the rows of grid.csv where the classic tool and the
    double-precision code agree within 1e-6 (cross sections, g, the
    coefficients and F), the stable method at the same orders; where it
    differs by more than 1e-6, both methods again at four times the
    Gauss points."""
    rows = []
    with open(path_grid) as fh:
        grid = [r for r in csv.DictReader(fh) if r["status"] == "ok"]
    for r in grid:
        cross = max(abs(float(r[q + "_tool"]) / float(r[q + "_code"]) - 1)
                    for q in ("cext", "csca", "g"))
        dev = max(cross, float(r["coef_dev_over_f11_0"]),
                  float(r["f_dev_over_f11_0"]))
        if dev > 1e-6:
            continue
        mr = complex(r["m"].replace("i", "j"))
        p = particle(float(r["eps"]), float(r["x"]), mr, nmax=int(r["nmax"]),
                     ng=int(r["ng"]), ntilde=int(r["ntilde"]), method="stable")
        g = expansion(p["d"], p["csca"], p["nt"])["alpha1"][1] / 3
        vals = {"cext": p["cext"], "csca": p["csca"], "g": g}
        row = {"m": r["m"], "eps": r["eps"], "x": r["x"], "ng": r["ng"]}
        worst = 0.0
        for who in ("tool", "code"):
            dev = max(abs(v / float(r[k + '_' + who]) - 1) for k, v in vals.items())
            row[f"vs_{who}"] = f"{dev:.3e}"
            worst = max(worst, dev)
        if worst > 1e-6:
            # both methods again with four times the points
            ng4 = 4 * int(r["ng"])
            both = []
            for method in ("classic", "stable"):
                q = particle(float(r["eps"]), float(r["x"]), mr,
                             nmax=int(r["nmax"]), ng=ng4,
                             ntilde=int(r["ntilde"]), method=method)
                both.append({"cext": q["cext"], "csca": q["csca"],
                             "g": expansion(q["d"], q["csca"],
                                            q["nt"])["alpha1"][1] / 3})
            row["classic_vs_stable_at_4ng"] = f"{max(abs(both[1][k] / both[0][k] - 1) for k in both[0]):.3e}"
        rows.append(row)
        log(row)
    _write(path_out, rows)
    return rows


# -- the checks of section 174 ------------------------------------------------

def check_dd_arithmetic(path_out, n=20000, seed=174, log=print):
    """Check 1: the double-double sum, product, quotient and square root
    on n random pairs with exponents from -150 to 150 (so that products
    and quotients stay in float64's range), against mpmath at 60 digits;
    the sum's error relative to |x| + |y| (Dekker's bound 7.6), the
    others relative to the result. Results below 1e-270 are counted apart:
    there the tail falls below float64's normal range (2^-1022) and loses
    bits, a limit of the format, not of the operations."""
    import mpmath as mp
    dd = _dd()
    mp.mp.dps = 60
    rng = np.random.default_rng(seed)

    def rnd():
        e = rng.uniform(-150, 150, n)
        hi = rng.uniform(1, 10, n) * rng.choice([-1, 1], n) * 10.0 ** e
        lo = hi * rng.uniform(-1, 1, n) * 2.0 ** -53
        t = hi + lo
        return dd.DD(t, lo - (t - hi))
    a, b = rnd(), rnd()
    ops = {"sum": (a + b, lambda u, v: u + v),
           "product": (a * b, lambda u, v: u * v),
           "quotient": (a / b, lambda u, v: u / v),
           "square root": (b.abs().sqrt(), lambda u, v: mp.sqrt(abs(v)))}
    rows = []
    for name, (got, ref) in ops.items():
        worst = worst_tiny = 0.0
        tiny = 0
        for i in range(n):
            u = mp.mpf(float(a.hi[i])) + mp.mpf(float(a.lo[i]))
            v = mp.mpf(float(b.hi[i])) + mp.mpf(float(b.lo[i]))
            e = ref(u, v)
            g = mp.mpf(float(got.hi[i])) + mp.mpf(float(got.lo[i]))
            den = abs(u) + abs(v) if name == "sum" else abs(e)
            r = float(abs(g - e) / den)
            if abs(e) < mp.mpf("1e-270"):
                tiny += 1
                worst_tiny = max(worst_tiny, r)
            else:
                worst = max(worst, r)
        rows.append({"operation": name, "pairs": n, "max_rel": f"{worst:.3e}",
                     "below_1e-270": tiny, "max_rel_below": f"{worst_tiny:.3e}"})
        log(rows[-1])
    _write(path_out, rows)
    return rows


# SAL's arbitrary-precision rows: (label, eps, x_max, s, N, Q_sca, Q_ext, albedo)
SAL_AP = (
    ("Table 2, AP", 0.25, 10.079368, 1.55 + 0.01j, 31,
     3.21290554203154, 3.36721292620919, 0.954173559094946),
    ("Table 1 B, AP", 0.25, 35.0, 1.5 + 0.02j, 81,
     1.68179883363743, 2.3411277033233, 0.718371249381958),
)


def check_dd_paper(path_out, log=print):
    """Check 2: SAL's arbitrary-precision rows by the stable method in
    double-double, at the paper's N, ng = 4 N."""
    rows = []
    for label, eps, xmax, mr, nmax, qs, qe, alb in SAL_AP:
        rv = xmax * eps ** (2 / 3)
        rs = _surface_radius(eps, rv)
        b = t_matrix_stable(eps, rv, mr, nmax, 4 * nmax, "volume",
                            precision="double-double")
        ext, sca = cross_sections(b)
        area = math.pi * rs * rs
        sca, ext = sca / area, ext / area
        row = {"table": label, "n": nmax, "ng": 4 * nmax,
               "qsca_paper": f"{qs:.15g}", "qsca_tool": f"{sca:.15g}",
               "qext_paper": f"{qe:.15g}", "qext_tool": f"{ext:.15g}",
               "rel_qsca": f"{sca / qs - 1:.3e}", "rel_qext": f"{ext / qe - 1:.3e}",
               "rel_albedo": f"{sca / ext / alb - 1:.3e}"}
        rows.append(row)
        log(row)
    _write(path_out, rows)
    return rows


# The same spheroids by TransitionMatrices.jl 0.7.0 (commit e4eedb7) in
# Double64 at a fixed order, EBCM(n_max, ng; stable = true), run here on
# 2026-12-10: (x_v, n_max, ng, C_ext, C_sca). BEYOND's x_v = 60 value
# came from its iterative order and is 6.9e-8 off these (DECISIONS.md
# section 175).
BEYOND_FIXED = (
    (30.0, 55, 220, 7603.1777894340852489802867766965228,
     7603.1777894340855324702635384124754),
    (60.0, 125, 500, 32381.05649804769840118458720540233,
     32381.056498047698401184587204944715),
    (60.0, 145, 580, 32381.056498047698401184587205629522,
     32381.056498047698401184587205147572),
    (100.0, 175, 700, 68616.546780301672592602830697889136,
     68616.546780301672592602830695645893),
)


def check_dd_beyond(path_out, log=print):
    """Check 3 (and 5 at x_v = 30): the stable method in double-double at
    the orders of BEYOND_FIXED, against it, with the time; at x_v = 30
    also against the double result at the same orders."""
    import time
    rows = []
    for xv, nm, ng, ce, cs in BEYOND_FIXED:
        t0 = time.time()
        b = t_matrix(2.0, xv, 1.05, nm, ng, "volume", method="stable",
                     precision="double-double")
        secs = time.time() - t0
        ext, sca = cross_sections(b)
        row = {"x_v": xv, "nmax": nm, "ng": ng,
               "cext_tool": f"{ext:.15g}", "csca_tool": f"{sca:.15g}",
               "rel_cext": f"{ext / ce - 1:.3e}", "rel_csca": f"{sca / cs - 1:.3e}",
               "identity": f"{sca / ext - 1:.3e}", "seconds": f"{secs:.0f}"}
        if xv == 30.0:
            e2, s2 = cross_sections(t_matrix(2.0, xv, 1.05, nm, ng, "volume",
                                             method="stable"))
            row["vs_double"] = f"{max(abs(ext / e2 - 1), abs(sca / s2 - 1)):.3e}"
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


def check_dd_quad(path_quad, path_out, log=print):
    """Check 4: the ten cases of section 171, the stable method in
    double-double at the extended-precision code's orders."""
    rows = []
    with open(path_quad) as fh:
        for r in csv.DictReader(fh):
            mr = complex(r["m"].replace("i", "j"))
            p = particle(float(r["eps"]), float(r["x"]), mr, nmax=int(r["nmax"]),
                         ng=int(r["ng"]), ntilde=int(r["ntilde"]),
                         method="stable", precision="double-double")
            g = expansion(p["d"], p["csca"], p["nt"])["alpha1"][1] / 3
            row = {"m": r["m"], "eps": r["eps"], "x": r["x"]}
            for k, v in (("cext", p["cext"]), ("csca", p["csca"]), ("g", g)):
                row[f"dd_rel_{k}"] = f"{v / float(r['quad_' + k]) - 1:.3e}"
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


# -- the checks of section 177 ------------------------------------------------

def _sphere_cs_from_block(b):
    """C_ext and C_sca of a sphere (k = 1) from its m = 1 block."""
    n = np.arange(1, b["T11"].shape[0] + 1)
    d11, d22 = np.diag(b["T11"]), np.diag(b["T22"])
    ext = -2 * math.pi * float(np.sum((2 * n + 1) * (d11 + d22).real))
    sca = 2 * math.pi * float(np.sum((2 * n + 1) * (abs(d11) ** 2 + abs(d22) ** 2)))
    return ext, sca


def check_iitm_sphere(path_out, log=print, cases=None, max_steps=102400):
    """Check 1: a homogeneous sphere by the Riccati equation from the
    T matrix of the sphere of half its radius, steps doubled from 25
    until C_ext and C_sca change by less than 1e-12, against the
    Lorenz-Mie coefficients of tools/mie.py (whose time convention is
    the conjugate: T11 = -conj(b_n), T22 = -conj(a_n)), summed to the
    same n_max."""
    import mie
    rows = []
    if cases is None:
        cases = [(x, mr) for x in (1.0, 10.0, 50.0) for mr in (1.05 + 0j, 1.5 + 0.01j)]
    for x, mr in cases:
        nmax = int(x + 4.05 * x ** (1 / 3)) + 8
        # summed to the same order: Wiscombe's N (66 at x = 50) leaves out
        # terms the T matrix keeps (4.1e-10 of C_ext there)
        a, b = mie.coefficients(x, complex(mr.real, -mr.imag), nmax)
        nn = np.arange(1, len(a) + 1)
        ext0 = 2 * math.pi * float(np.sum((2 * nn + 1) * (a + b).real))
        sca0 = 2 * math.pi * float(np.sum((2 * nn + 1) * (abs(a) ** 2 + abs(b) ** 2)))
        r0 = x / 2
        st = t_matrix(1.0, r0, mr, nmax, 4 * nmax, "volume", mmax=1)
        starts = {blk["m"]: np.block([[blk["T11"], blk["T12"]],
                                      [blk["T21"], blk["T22"]]]) for blk in st}
        prev = None
        steps = 25
        converged = False
        while True:
            bl = _riccati_mapped(nmax, mr, lambda s_: r0 + (x - r0) * s_,
                                 lambda s_: x - r0, steps,
                                 lambda r: (0.0, math.pi / 2), 2 * nmax,
                                 lambda m, nn_: starts[m], 1)
            ext, sca = _sphere_cs_from_block(bl[1])
            if prev is not None and max(abs(ext / prev[0] - 1),
                                        abs(sca / prev[1] - 1)) < 1e-12:
                converged = True
                break
            prev = (ext, sca)
            if 2 * steps > max_steps:
                break
            steps *= 2
        row = {"x": x, "m": f"{mr.real:g}{mr.imag:+g}i", "nmax": nmax,
               "steps": steps, "converged": converged, "cext_iitm": f"{ext:.15g}", "cext_mie": f"{ext0:.15g}",
               "csca_iitm": f"{sca:.15g}", "csca_mie": f"{sca0:.15g}",
               "rel_cext": f"{ext / ext0 - 1:.3e}", "rel_csca": f"{sca / sca0 - 1:.3e}"}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


# TransitionMatrices.jl 0.7.0 (commit e4eedb7), ConformalIITM(n_max, 800,
# 8 n_max) in Float64, run here on 2026-12-10 (from Nr 400 to 800 C_ext
# moved by at most 5.5e-11): (eps, x_eq surface, m, n_max, C_ext, C_sca).
IITM_REFERENCE = (
    (0.5, 3.0, 1.5 + 0.02j, 16, 80.07653344690006, 73.44954714224349),
    (0.5, 3.0, 1.5 + 0.02j, 32, 80.11002924452178, 73.47925059568387),
    (2.0, 5.0, 1.33 + 0j, 18, 235.2845232753791, 235.2845232753784),
    (2.0, 5.0, 1.33 + 0j, 36, 235.36857939740187, 235.3685793974),
)


def _iitm_converged(eps, x, mr, nmax, tol=1e-11, steps=40):
    """t_matrix_iitm with the steps doubled until C_ext and C_sca change
    by less than tol; returns (C_ext, C_sca, steps)."""
    prev = None
    while True:
        e, c = cross_sections(t_matrix_iitm(eps, x, mr, nmax, steps))
        if prev is not None and max(abs(e / prev[0] - 1), abs(c / prev[1] - 1)) < tol:
            return e, c, steps
        prev = (e, c)
        steps *= 2
        if steps > 5000:
            return e, c, steps


def check_iitm_reference(path_out, log=print):
    """Check 2: the spheroids of IITM_REFERENCE, the tool's IITM with its
    steps converged, against TransitionMatrices.jl's boundary-conformal
    IITM at the same n_max; and the stable EBCM's values for check 3."""
    rows = []
    for eps, x, mr, nmax, ce, cs in IITM_REFERENCE:
        e, c, steps = _iitm_converged(eps, x, mr, nmax)
        eb, cb = cross_sections(t_matrix(eps, x, mr, 2 * nmax, 8 * nmax, method="stable"))
        row = {"eps": eps, "x": x, "m": f"{mr.real:g}{mr.imag:+g}i", "nmax": nmax,
               "steps": steps, "cext_tool": f"{e:.15g}", "cext_jl": f"{ce:.15g}",
               "rel_cext": f"{e / ce - 1:.3e}", "rel_csca": f"{c / cs - 1:.3e}",
               "vs_ebcm_cext": f"{e / eb - 1:.3e}", "vs_ebcm_csca": f"{c / cb - 1:.3e}"}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


def check_iitm_ebcm(path_quad, path_out, log=print):
    """Check 3 (reported, no criterion): the ten cases of section 171 by
    the IITM at the extended-precision code's n_max, the steps converged
    to 1e-7, against that code."""
    rows = []
    cases = []
    with open(path_quad) as fh:
        for r in csv.DictReader(fh):
            cases.append((r["m"], float(r["eps"]), float(r["x"]), int(r["nmax"]),
                          float(r["quad_cext"]), float(r["quad_csca"])))
    for label, eps, x, nmax, ce, cs in cases:
        mr = complex(label.replace("i", "j"))
        for n in (nmax,):
            e, c, steps = _iitm_converged(eps, x, mr, n, tol=1e-7)
            row = {"case": f"{label} a/b={eps} x={x}", "nmax": n, "steps": steps,
                   "rel_cext": f"{e / ce - 1:.3e}", "rel_csca": f"{c / cs - 1:.3e}"}
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


# -- the checks of section 179 -------------------------------------------------

def _reciprocity_error(T, nmax):
    """max |T^lk_{-m'n', -mn} - (-1)^(m + m') T^kl_{mn m'n'}| (Eq. 5.34)."""
    nn, mm = full_index(nmax)
    K = len(nn)
    pos = {(int(n), int(m)): i for i, (n, m) in enumerate(zip(nn, mm))}
    neg = np.array([pos[(int(n), -int(m))] for n, m in zip(nn, mm)])
    sign = (-1.0) ** (mm[:, None] + mm[None, :])
    err = 0.0
    for k in range(2):
        for j in range(2):
            A = T[k * K:(k + 1) * K, j * K:(j + 1) * K]
            B = T[j * K:(j + 1) * K, k * K:(k + 1) * K]
            err = max(err, float(np.max(np.abs(B[np.ix_(neg, neg)].T - sign * A))))
    return err


def _spheroid_semi_axes(eps, x_eq):
    """(a, a, b) of t_matrix_iitm's spheroid (surface-equivalent x_eq)."""
    rv = x_eq / _surface_radius(eps, 1.0)
    a = rv * eps ** (1 / 3)
    return (a, a, a / eps)


def check_iitm_tilted(path_out, log=print, steps=80):
    """Check 1 of section 179: the spheroids of IITM_REFERENCE's first n_max,
    tilted, by the general code, against the axisymmetric T matrix
    (t_matrix_iitm, the same radial steps) rotated by Eq. (5.29); the
    angular points doubled from 2 n_max (to at most 8 n_max) until the
    general T matrix changes by less than 1e-12 of its largest element."""
    rows = []
    tilts = (("40,30,20", (40.0, 30.0, 20.0)), ("0,90,0", (0.0, 90.0, 0.0)))
    for eps, x, mr, nmax in ((0.5, 3.0, 1.5 + 0.02j, 16), (2.0, 5.0, 1.33 + 0j, 18)):
        blk = t_matrix_iitm(eps, x, mr, nmax, steps)
        Ta = full_from_blocks(blk, nmax)
        ext0, sca0 = cross_sections(blk)
        scale = float(np.max(np.abs(Ta)))
        for label, deg in tilts:
            ang = tuple(math.radians(v) for v in deg)
            Tr = rotate_full(Ta, nmax, *ang)
            na = 2 * nmax
            prev = None
            while True:
                Tg = t_matrix_iitm_general(_spheroid_semi_axes(eps, x), mr, nmax,
                                           steps, ntheta=na, nphi=na, euler=ang)
                if prev is not None and \
                        float(np.max(np.abs(Tg - prev))) < 1e-12 * scale:
                    break
                prev = Tg
                if na >= 8 * nmax:
                    break
                na *= 2
            ext, sca = full_cross_sections(Tg)
            row = {"eps": eps, "x": x, "m": f"{mr.real:g}{mr.imag:+g}i", "nmax": nmax,
                   "euler_deg": label, "steps": steps, "angular": na,
                   "max_rel_element": f"{float(np.max(np.abs(Tg - Tr))) / scale:.3e}",
                   "rel_cext": f"{ext / ext0 - 1:.3e}", "rel_csca": f"{sca / sca0 - 1:.3e}",
                   "reciprocity": f"{_reciprocity_error(Tg, nmax) / scale:.3e}"}
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


ELLIPSOIDS = (
    # (a : b : c, volume-equivalent x, m)
    ((1.0, 0.75, 0.5), 2.0, 1.33 + 0j),
    ((1.0, 0.75, 0.5), 5.0, 1.5 + 0.02j),
    ((1.0, 2.0, 3.0), 2.0, 1.5 + 0.02j),
    ((1.0, 2.0, 3.0), 5.0, 1.33 + 0j),
)


def ellipsoid_semi_axes(ratio, xv):
    """Semi-axes (in 1 / k) with the given ratio and volume-equivalent x."""
    f = xv / (ratio[0] * ratio[1] * ratio[2]) ** (1 / 3)
    return tuple(f * v for v in ratio)


def ellipsoid_nmax(semi):
    """x + 4.05 x^(1/3) + 2 of the circumscribed sphere."""
    r = max(semi)
    return int(r + 4.05 * r ** (1 / 3)) + 2


def _iitm_general_converged(semi, mr, nmax, tol=1e-8, steps=20, log=None):
    """C_ext and C_sca in random orientation by t_matrix_iitm_general: the
    steps (per stretch between semi-axes) doubled at 3 n_max theta and 6
    n_max phi points until both change by less than tol, then the angular
    points doubled to confirm. Returns (ext, sca, steps, angular, T)."""
    prev = None
    nt, npf = 3 * nmax, 6 * nmax
    while True:
        T = t_matrix_iitm_general(semi, mr, nmax, steps, ntheta=nt, nphi=npf)
        cs = full_cross_sections(T)
        if log:
            log(f"  steps {steps} angular {nt}x{npf}: {cs[0]!r} {cs[1]!r}")
        if prev is not None and max(abs(cs[0] / prev[0] - 1),
                                    abs(cs[1] / prev[1] - 1)) < tol:
            break
        prev = cs
        steps *= 2
    T2 = t_matrix_iitm_general(semi, mr, nmax, steps, ntheta=2 * nt, nphi=2 * npf)
    cs2 = full_cross_sections(T2)
    if log:
        log(f"  steps {steps} angular {2 * nt}x{2 * npf}: {cs2[0]!r} {cs2[1]!r}")
    if max(abs(cs2[0] / cs[0] - 1), abs(cs2[1] / cs[1] - 1)) >= tol:
        raise RuntimeError("angular points not converged")
    return cs2[0], cs2[1], steps, f"{2 * nt}x{2 * npf}", T2


def check_iitm_ellipsoids(path_out, log=print):
    """The four ellipsoids of section 179 by the general IITM, converged
    to 1e-8, with the reciprocity of their T matrices (Eq. 5.34): the
    values that checks 2 to 4 compare."""
    rows = []
    for ratio, xv, mr in ELLIPSOIDS:
        semi = ellipsoid_semi_axes(ratio, xv)
        nmax = ellipsoid_nmax(semi)
        ext, sca, steps, ang, T = _iitm_general_converged(semi, mr, nmax, log=log)
        row = {"ratio": ":".join(f"{v:g}" for v in ratio), "x_v": xv,
               "m": f"{mr.real:g}{mr.imag:+g}i", "nmax": nmax, "steps": steps,
               "angular": ang, "cext": f"{ext:.12g}", "csca": f"{sca:.12g}",
               "reciprocity": f"{_reciprocity_error(T, nmax) / float(np.max(np.abs(T))):.3e}"}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


ADDA_AVG = """alpha:
min=0
max=360
Jmin=2
Jmax=5
eps=0
equiv=true
periodic=true
beta:
min=0
max=180
Jmin=2
Jmax=6
eps=1e-6
equiv=false
periodic=false
gamma:
min=0
max=360
Jmin=2
Jmax=6
eps=1e-6
equiv=true
periodic=true
"""


# Check 3 of section 179 as section 180 revised it, reported: the first
# ellipsoid of ELLIPSOIDS by TransitionMatrices.jl's IITM for arbitrary
# shapes (its SuperEllipsoid with both exponents 1, n_max = 10, r_min the
# smallest semi-axis), C_ext at its (N_r, N_theta, N_phi).
IITM_GENERAL_JL = (
    ((100, 32, 32), 8.594450137257988),
    ((200, 64, 64), 8.584876480387218),
    ((200, 128, 128), 8.587263346991204),
)


def adda_dpls(x_v):
    """Dipoles per wavelength for ADDA in check 4: 10, 20 and 40 at x_v = 2;
    10 and 20 at x_v = 5, where 40 would take about a day here."""
    return (10, 20, 40) if x_v <= 2 else (10, 20)


def check_iitm_adda(adda, path_ell, path_out, dpls=adda_dpls, jobs=4, log=print):
    """Check 4 of section 179 (reported): the ellipsoids of
    check_iitm_ellipsoids in random orientation by ADDA (the executable
    adda; its default wavelength 2 pi makes lengths 1 / k), with the
    orientation average to 1e-6 and the iterative solver to 1e-8, at
    increasing dipoles per wavelength (dpls(x_v)), against the IITM
    values; jobs runs of ADDA at a time."""
    import subprocess
    import tempfile
    from concurrent.futures import ThreadPoolExecutor
    with open(path_ell) as fh:
        ref = list(csv.DictReader(fh))
    tasks = [(r, dpl) for r in ref for dpl in dpls(float(r["x_v"]))]
    with tempfile.TemporaryDirectory() as tmp:
        avg = pathlib.Path(tmp) / "avg.dat"
        avg.write_text(ADDA_AVG)

        def run(i):
            r, dpl = tasks[i]
            ratio = [float(v) for v in r["ratio"].split(":")]
            mr = complex(r["m"].replace("i", "j"))
            out = pathlib.Path(tmp) / f"run{i}"
            cmd = [str(adda), "-shape", "ellipsoid", f"{ratio[1] / ratio[0]:.17g}",
                   f"{ratio[2] / ratio[0]:.17g}", "-eq_rad", r["x_v"],
                   "-m", f"{mr.real:.17g}", f"{mr.imag:.17g}", "-dpl", str(dpl),
                   "-orient", "avg", str(avg), "-scat_matr", "none",
                   "-eps", "8", "-dir", str(out)]
            subprocess.run(cmd, check=True, capture_output=True, cwd=tmp)
            vals = {}
            for line in (out / "CrossSec").read_text().splitlines():
                k, _, v = line.partition("=")
                vals[k.strip()] = float(v)
            ext, absn = vals["Cext"], vals["Cabs"]
            row = {"ratio": r["ratio"], "x_v": r["x_v"], "m": r["m"], "dpl": dpl,
                   "cext_adda": f"{ext:.10g}", "csca_adda": f"{ext - absn:.10g}",
                   "rel_cext": f"{ext / float(r['cext']) - 1:.3e}",
                   "rel_csca": f"{(ext - absn) / float(r['csca']) - 1:.3e}"}
            log(row)
            return row

        with ThreadPoolExecutor(jobs) as pool:
            rows = list(pool.map(run, range(len(tasks))))
    _write(path_out, rows)
    return rows


# -- the checks of section 182 -------------------------------------------------

ELEMENTS = [f"{i}{j}" for i in range(1, 5) for j in range(1, 5)]
BOOK_SIX = ("11", "22", "33", "44", "12", "34")


def reciprocal_random_t(nmax, seed=1):
    """A T matrix with random elements (falling as exp(-n) in each index)
    made to satisfy reciprocity, Eq. (5.34), by averaging it with its
    transform: a T matrix without any symmetry of shape, for check 2."""
    K = nmax * (nmax + 2)
    nn, mm = full_index(nmax)
    rng = np.random.default_rng(seed)
    sc = np.concatenate([np.exp(-nn), np.exp(-nn)])
    T = (rng.normal(size=(2 * K, 2 * K)) + 1j * rng.normal(size=(2 * K, 2 * K))) \
        * np.outer(sc, sc)
    pos = {(int(n), int(m)): i for i, (n, m) in enumerate(zip(nn, mm))}
    rows = np.array([pos[(int(n), -int(m))] for n, m in zip(nn, mm)])
    sg = np.where((mm[:, None] + mm[None, :]) % 2 == 0, 1.0, -1.0)
    R = np.zeros_like(T)
    for k in range(2):
        for j in range(2):
            blk = T[k * K:(k + 1) * K, j * K:(j + 1) * K]
            # R^{jk}_{-m'n', -mn} = (-1)^{m+m'} T^{kj}_{mn, m'n'}
            R[np.ix_(j * K + rows, k * K + rows)] = (sg * blk).T
    return (T + R) / 2


def check_mm96_spheroids(path_out, log=print, steps=80):
    """Check 1 of section 182: the spheroids of IITM_REFERENCE's first n_max,
    their full T matrix at two orientations, through MM96, against the
    book's average of the same T matrix at 0 to 180 degrees in steps of 1."""
    ang = np.arange(0.0, 180.5, 1.0)
    rows = []
    for eps, x, mr, nmax in ((0.5, 3.0, 1.5 + 0.02j, 16), (2.0, 5.0, 1.33 + 0j, 18)):
        blk = t_matrix_iitm(eps, x, mr, nmax, steps)
        ext0, sca0 = cross_sections(blk)
        ref = scattering_matrix_elements(expansion(orientation_d(blk, nmax), sca0, nmax),
                                         ang)
        Ta = full_from_blocks(blk, nmax)
        for label, deg in (("0,0,0", (0.0, 0.0, 0.0)), ("40,30,20", (40.0, 30.0, 20.0))):
            T = rotate_full(Ta, nmax, *(math.radians(v) for v in deg))
            S, csca, cext = full_scattering_matrix(T, nmax, ang)
            f11 = ref["f11"]
            six = max(float(np.max(np.abs(S[k] - ref["f" + k]) / f11)) for k in BOOK_SIX)
            ten = max(float(np.max(np.abs(S[k]) / f11))
                      for k in ELEMENTS if k not in BOOK_SIX + ("21", "43"))
            row = {"eps": eps, "x": x, "m": f"{mr.real:g}{mr.imag:+g}i", "nmax": nmax,
                   "euler_deg": label, "six_elements": f"{six:.3e}",
                   "other_elements": f"{ten:.3e}",
                   "rel_csca": f"{csca / sca0 - 1:.3e}", "rel_cext": f"{cext / ext0 - 1:.3e}"}
            rows.append(row)
            log(row)
            _write(path_out, rows)
    return rows


def check_mm96_numerical(path_out, cases, log=print):
    """Check 2 of section 182: MM96 against average_numerical at 5 to 175
    degrees in steps of 10, the quadrature (4 n_max + 4, 2 n_max + 4, 4
    n_max + 4) and 4 more points in each angle. cases: (label, T, nmax)."""
    ang = np.arange(5.0, 180.0, 10.0)
    rows = []
    for label, T, nmax in cases:
        S, csca, cext = full_scattering_matrix(T, nmax, ang)
        q1 = (4 * nmax + 4, 2 * nmax + 4, 4 * nmax + 4)
        q2 = tuple(v + 4 for v in q1)
        Z1 = average_numerical(T, nmax, ang, *q1)
        Z2 = average_numerical(T, nmax, ang, *q2)
        f11 = S["11"]
        diff = max(float(np.max(np.abs(S[k] - Z2[k]) / f11)) for k in ELEMENTS)
        quad = max(float(np.max(np.abs(Z1[k] - Z2[k]) / f11)) for k in ELEMENTS)
        off = max(float(np.max(np.abs(S[k]) / f11))
                  for k in ("13", "14", "23", "24", "31", "32", "41", "42"))
        ext, sca = full_cross_sections(T)
        row = {"case": label, "nmax": nmax, "quadrature": "x".join(map(str, q2)),
               "max_rel_element": f"{diff:.3e}", "quadrature_change": f"{quad:.3e}",
               "largest_off_block": f"{off:.3e}", "rel_csca": f"{csca / sca - 1:.3e}",
               "rel_cext": f"{cext / ext - 1:.3e}"}
        rows.append(row)
        log(row)
        _write(path_out, rows)
    return rows


def check_mm96_adda(adda, T, nmax, path_out, dpl=40, log=print):
    """Check 3 of section 182 (reported): the ellipsoid 1 : 0.75 : 0.5, x_v
    = 2, m = 1.33 (its full T matrix T) against ADDA's scattering matrix
    in random orientation (-scat_matr muel, the average of ADDA_AVG) at dpl
    dipoles per wavelength: F11 (ADDA's s11 times 4 pi / C_sca) and the
    ratios F_ij / F11 at ADDA's angles."""
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        avg = pathlib.Path(tmp) / "avg.dat"
        avg.write_text(ADDA_AVG)
        out = pathlib.Path(tmp) / "run"
        subprocess.run([str(adda), "-shape", "ellipsoid", "0.75", "0.5", "-eq_rad", "2.0",
                        "-m", "1.33", "0", "-dpl", str(dpl), "-orient", "avg", str(avg),
                        "-scat_matr", "muel", "-eps", "8", "-dir", str(out)],
                       check=True, capture_output=True, cwd=tmp)
        d = np.loadtxt(out / "mueller", skiprows=1)
        vals = {}
        for line in (out / "CrossSec").read_text().splitlines():
            k, _, v = line.partition("=")
            vals[k.strip()] = float(v)
    th = d[:, 0]
    A = {name: d[:, 1 + i] for i, name in enumerate(ELEMENTS)}
    S, _, _ = full_scattering_matrix(T, nmax, th)
    csca = vals["Cext"] - vals["Cabs"]
    rows = []
    f11 = 4 * math.pi * A["11"] / csca
    rel = np.abs(f11 / S["11"] - 1)
    rows.append({"element": "11", "dpl": dpl, "max_difference": f"{float(np.max(rel)):.3e}",
                 "at_deg": f"{th[int(np.argmax(rel))]:g}"})
    for name in ("12", "22", "33", "34", "44"):
        dif = np.abs(A[name] / A["11"] - S[name] / S["11"])
        rows.append({"element": name, "dpl": dpl,
                     "max_difference": f"{float(np.max(dif)):.3e}",
                     "at_deg": f"{th[int(np.argmax(dif))]:g}"})
    off = max(float(np.max(np.abs(A[k] / A["11"])))
              for k in ("13", "14", "23", "24", "31", "32", "41", "42"))
    rows.append({"element": "off_block", "dpl": dpl, "max_difference": f"{off:.3e}",
                 "at_deg": ""})
    for r in rows:
        log(r)
    _write(path_out, rows)
    return rows


# -- the checks of section 186 -------------------------------------------------

NTILDE_CASES = tuple((mr, eps, x) for mr in (1.05 + 0j, 1.2 + 0j, 1.5 + 0.01j)
                     for eps in (0.5, 2.0) for x in (2.0, 8.0))


def check_ntilde(path_out, log=print, extra=6):
    """Section 186: for each case, the book's n~_max (Eq. 5.269, from
    converge) against all orders (n~_max = n_max), and both against all
    orders of a larger T matrix (n_max + extra, 2 extra more Gauss points):
    the largest difference of the six elements over F11 at the same angle,
    every degree, and the time of the averaging."""
    import time
    ang = np.arange(0.0, 180.5, 1.0)

    def elements(p):
        c = expansion(p["d"], p["csca"], p["nt"])
        return scattering_matrix_elements(c, ang)

    def rel(a, b):
        return max(float(np.max(np.abs(a[k] - b[k]) / b["f11"])) for k in a)

    rows = []
    for mr, eps, x in NTILDE_CASES:
        nm, nt, ng = converge(eps, x, mr)
        t0 = time.perf_counter()
        book = particle(eps, x, mr, nmax=nm, ng=ng, ntilde=nt)
        t1 = time.perf_counter()
        full = particle(eps, x, mr, nmax=nm, ng=ng, ntilde=nm)
        t2 = time.perf_counter()
        big = particle(eps, x, mr, nmax=nm + extra, ng=ng + 2 * extra,
                       ntilde=nm + extra)
        fb, ff, fg = elements(book), elements(full), elements(big)
        row = {"m": f"{mr.real:g}{mr.imag:+g}i", "eps": eps, "x": x, "nmax": nm,
               "ntilde_book": nt, "ng": ng,
               "book_vs_larger": f"{rel(fb, fg):.3e}",
               "all_orders_vs_larger": f"{rel(ff, fg):.3e}",
               "rel_csca_book": f"{book['csca'] / full['csca'] - 1:.3e}",
               "seconds_book": f"{t1 - t0:.2f}", "seconds_all": f"{t2 - t1:.2f}"}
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
    elif part == "dd":            # tmatrix.py dd OUT_DIR
        check_dd_arithmetic(out / "dd_arithmetic.csv")
        check_dd_paper(out / "dd_paper.csv")
        check_dd_quad(out / "quad.csv", out / "dd_quad.csv")
        check_dd_beyond(out / "dd_beyond.csv")
    elif part == "stable":        # tmatrix.py stable OUT_DIR
        check_stable_paper(out / "stable_paper.csv")
        check_stable_quad(out / "quad.csv", out / "stable_quad.csv")
        check_stable_grid(out / "grid.csv", out / "stable_grid.csv")
        check_stable_beyond(out / "stable_beyond.csv")
        check_stable_fplus(out / "stable_fplus.csv")
    elif part == "iitm":          # tmatrix.py iitm OUT_DIR
        check_iitm_sphere(out / "iitm_sphere.csv")
        check_iitm_reference(out / "iitm_reference.csv")
        check_iitm_ebcm(out / "quad.csv", out / "iitm_ebcm.csv")
    elif part == "iitm_general":  # tmatrix.py iitm_general [ADDA] OUT_DIR
        check_iitm_tilted(out / "iitm_tilted.csv")
        check_iitm_ellipsoids(out / "iitm_ellipsoids.csv")
        if len(sys.argv) > 3:
            check_iitm_adda(sys.argv[2], out / "iitm_ellipsoids.csv",
                            out / "iitm_adda.csv")
    elif part == "mm96":          # tmatrix.py mm96 [ADDA] OUT_DIR
        check_mm96_spheroids(out / "mm96_spheroids.csv")
        semi = ellipsoid_semi_axes((1.0, 0.75, 0.5), 2.0)
        Te = t_matrix_iitm_general(semi, 1.33 + 0j, 10, 160)
        check_mm96_numerical(out / "mm96_numerical.csv",
                             [("ellipsoid 1:0.75:0.5, x_v 2, m 1.33", Te, 10),
                              ("random reciprocal", reciprocal_random_t(10), 10)])
        if len(sys.argv) > 3:
            check_mm96_adda(sys.argv[2], Te, 10, out / "mm96_adda.csv")
    else:
        raise SystemExit(f"unknown part {part}")
