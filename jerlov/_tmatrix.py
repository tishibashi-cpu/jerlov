"""Randomly oriented spheroids by the T-matrix method, for
:mod:`jerlov.spheroid` (DECISIONS.md sections 188 and 189).

Moved from ``tools/tmatrix.py``, where it was written and checked
(DECISIONS.md sections 170 to 187): the T matrix of a spheroid by the
cancellation-free EBCM of W. R. C. Somerville, B. Auguie and E. C. Le Ru
(2013), J. Quant. Spectrosc. Radiat. Transfer 123, 153-168,
doi:10.1016/j.jqsrt.2013.01.023 (with two misprints corrected, DATA.md
section 60), the convergence procedure and the analytical orientation
average of M. I. Mishchenko, L. D. Travis and A. A. Lacis (2002),
*Scattering, Absorption, and Emission of Light by Small Particles*
(Eqs. 5.266 to 5.268, 5.107, 5.141, 5.122 to 5.137, 4.75 to 4.80 and
4.109 to 4.114), averaged over every order up to n_max (section 187).

The relative refractive index is m = n + ik with k >= 0 for absorption;
sizes are in units of the wavelength in the medium over 2 pi; the
spheroid's a / b is eps, a normal to the axis of symmetry.
"""

from __future__ import annotations

import functools
import math

import numpy as np

from . import _backend

_LF = np.array([math.lgamma(k + 1) for k in range(2000)])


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
        t = t_matrix_stable(eps, x_eq, mr, n, ng, equal, mmax=0)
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
    t = t_matrix_stable(eps, x_eq, mr, nmax, ng, equal, mmax=0)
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
        t = t_matrix_stable(eps, x_eq, mr, nmax, ng2, equal, mmax=0)
        c1, c2 = _c12(t, nmax)
        e = max(abs(c1[-1] - base[0]) / abs(c1[-1]),
                abs(c2[-1] - base[1]) / abs(c2[-1]))
        if e <= tol:
            break
        ng, base = ng2, (c1[-1], c2[-1])
        if ng > nglimit:
            raise RuntimeError("the Gauss points did not converge")
    return nmax, ntilde, ng


def _lf(k):
    """log k! for integer arrays (k >= 0 where used)."""
    return _LF[np.clip(k, 0, None)]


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
    valid = (np.abs(m) <= n) & (np.abs(m2) <= n1)
    nmin = np.maximum(np.abs(n - n1), np.abs(mp))
    nmax = n + n1
    valid &= nmin <= nmax
    if not valid.any():
        return np.zeros(shape + (length,))[..., :want]
    nmid = (nmin + nmax) // 2
    fl = lambda v: v.astype(float)  # noqa: E731
    # initial values at Nmin
    a = np.abs(n - n1)
    case1 = (a >= np.abs(mp)) & (n >= n1)
    case2 = (a >= np.abs(mp)) & (n < n1)
    case3 = (a < np.abs(mp)) & (mp >= 0)
    lg1 = 0.5 * (_lf(n + m) + _lf(n - m) + _lf(2 * n1)
                 + _lf(2 * n - 2 * n1 + 1) - _lf(2 * n + 1)
                 - _lf(n1 + mp - m) - _lf(n1 - mp + m)
                 - _lf(n - n1 + mp) - _lf(n - n1 - mp))
    s1 = np.where((n1 + mp + m) % 2 == 0, 1.0, -1.0)
    lg2 = 0.5 * (_lf(n1 + m2) + _lf(n1 - m2) + _lf(2 * n)
                 + _lf(2 * n1 - 2 * n + 1) - _lf(2 * n1 + 1)
                 - _lf(n + mp - m2) - _lf(n - mp + m2)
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
                            + _lf(n + n1 - mp) - _lf(2 * n + 2 * n1)
                            - _lf(n + m) - _lf(n - m) - _lf(n1 + mp - m)
                            - _lf(n1 - mp + m)))
    fn, fm, fn1, fmp = fl(n), fl(m), fl(n1), fl(mp)
    if _backend.native is not None and length <= 10000:
        rows = np.stack((valid, fn, fm, fn1, fmp, nmin, nmax,
                         init_up, init_dn), axis=-1).reshape(-1, 9)
        result = _backend.native.cg(rows, length)
        return result.reshape(shape + (length,))[..., :want]
    out = np.zeros(shape + (length,))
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
                cc = np.sqrt((kk - fmp - 1) * (kk + fmp - 1)
                             * (fn1 - fn + kk - 1) * (fn - fn1 + kk - 1)
                             * (fn + fn1 - kk + 2)
                             * (fn + fn1 + kk)
                             / (4 * (kk - 1) ** 2 * (2 * kk - 3)
                                * (2 * kk - 1)))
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
                ee = ((2 * fm - fmp) * (kk + 2) * (kk + 1)
                      - fmp * fn * (fn + 1) + fmp * fn1 * (fn1 + 1)) \
                    / (2 * (kk + 2) * (kk + 1))
                ff = np.sqrt(np.clip((kk - fmp + 2) * (kk + fmp + 2)
                                     * (fn1 - fn + kk + 2)
                                     * (fn - fn1 + kk + 2)
                                     * (fn + fn1 - kk - 1)
                                     * (fn + fn1 + kk + 3), 0, None)
                             / (4 * (kk + 2) ** 2 * (2 * kk + 5)
                                * (2 * kk + 3)))
                two = np.where(k + 2 <= nmax, ff * nxt2, 0.0)
                val = dd * (ee * nxt - two)
            cur = np.where(dn, val, cur)
        out[..., k] = cur
        nxt2, nxt = nxt, cur
    return out[..., :want]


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
                    np.ldexp(pj.real, ej - emax)
                    + 1j * np.ldexp(pj.imag, ej - emax))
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
                 nf=None):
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
    fp, nf = fplus_auto(nmax, s, x, nf)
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
                 nf=None):
    """T = P Q^-1 with Q = P + iU (SAL's Eqs. 7, 28), each parity group
    inverted by _invert_group; SAL's sub-blocks, n, k from max(1, m)."""
    blocks = []
    for res in sal_matrices(eps, x_eq, mr, nmax, ng, equal, mmax, nf):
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
                    nf=None):
    """t_matrix's blocks by the cancellation-free EBCM (t_matrix_sal);
    SAL's T = P Q^-1 is minus the T = -RgQ Q^-1 of Mishchenko et al.
    (Eq. 5.115), with the same sub-block layout."""
    out = []
    for b in t_matrix_sal(eps, x_eq, mr, nmax, ng, equal, mmax, nf):
        t = b["T"]
        out.append({"m": b["m"], "n0": b["n0"], "T11": -t["11"],
                    "T12": -t["12"], "T21": -t["21"], "T22": -t["22"]})
    return out
