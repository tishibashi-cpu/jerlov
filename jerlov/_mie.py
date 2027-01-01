"""Mie scattering by one homogeneous sphere: the engine of
:mod:`jerlov.mie` (DECISIONS.md sections 167 and 169).

Written from the formulas of W. J. Wiscombe (1979), "Mie Scattering
Calculations: Advances in Technique and Fast, Vector-Speed Computer
Codes", NCAR Technical Note NCAR/TN-140+STR, doi:10.5065/D6ZP4414: the
size parameter x = 2 pi r / lambda, the relative refractive index
m = m_re - i m_im (m_im >= 0 absorbs, his Eq. 3), Q_ext, Q_sca and g
(Eqs. 6 to 8), S1 and S2 (Eqs. 9), a_n and b_n (Eqs. 16) with
zeta_n = psi_n + i chi_n, chi_n by upward recurrence (Eqs. 17, 19) and
psi_n by downward recurrence (his scheme (c), p. 13), A_n(mx) by
downward recurrence from A_N by Lentz's method (Eqs. 22 to 35), and the
number of terms by his Eq. (50). The same code as ``tools/mie.py``
(section 167), checked there against Wiscombe's printed results and
OSOAA.
"""

from __future__ import annotations

import math
from threading import RLock

import numpy as np

from . import _backend


def n_terms(x: float) -> int:
    """Wiscombe's Eq. (50): the number of terms of the Mie series."""
    if x <= 8.0:
        n = x + 4.0 * x ** (1 / 3) + 1.0
    elif x < 4200.0:
        n = x + 4.05 * x ** (1 / 3) + 2.0
    else:
        n = x + 4.0 * x ** (1 / 3) + 2.0
    return max(int(n), 2)


def lentz(n: int, z: complex, eps1: float = 1e-2,
          eps2: float = 1e-15) -> complex:
    """A_n(z) by Lentz's product form of the continued fraction
    (Wiscombe's Eqs. 23 to 35), with his two-step stride where a
    numerator or denominator has lost its digits (Eq. 32)."""

    def term(k):
        return (-1) ** (k + 1) * (2 * n + 2 * k - 1) / z

    a1 = (n + 1) / z
    prod = a1                                    # T_1 = a_1 = N_1
    k = 2
    ak = term(2)
    num = ak + 1.0 / a1                          # N_2
    den = ak                                     # D_2
    while True:
        if abs(num / ak) < eps1 or abs(den / ak) < eps1:
            # Eqs. 33 to 35: stride two iterations.
            ak1 = term(k + 1)
            xi1, xi2 = 1.0 + ak1 * num, 1.0 + ak1 * den
            prod *= xi1 / xi2
            ak2 = term(k + 2)
            num, den = ak2 + num / xi1, ak2 + den / xi2
            k += 2
            ak = ak2
            continue
        t = num / den
        prod *= t
        if abs(t.real - 1.0) < eps2 and abs(t.imag) < eps2:
            return prod
        k += 1
        ak = term(k)
        num, den = ak + 1.0 / num, ak + 1.0 / den
        if k > 10_000_000:
            raise RuntimeError("Lentz's method did not converge")


def _psi_down(x: float, nmax: int) -> np.ndarray:
    """psi_0 .. psi_nmax by downward recurrence from psi_{N*+1} = 0,
    psi_{N*} = 1 with N* well above nmax and x, rescaled as it goes to
    stay in range, then normalised against psi_0 and psi_1."""
    nstar = int(max(1.5 * nmax, nmax + 2 * x ** (1 / 3) + 30, 1.1 * x + 30))
    # Python floats in the loop: the same IEEE arithmetic as numpy's
    # scalars, without their overhead (DECISIONS.md section 169)
    v = [0.0] * (nstar + 2)
    v[nstar] = 1.0
    for n in range(nstar, 0, -1):
        v[n - 1] = (2 * n + 1) / x * v[n] - v[n + 1]
        if abs(v[n - 1]) > 1e150:
            for j in range(n - 1, nstar + 2):
                v[j] *= 1e-150
    u = np.array(v)
    psi0, psi1 = math.sin(x), math.sin(x) / x - math.cos(x)
    if x < 0.5:
        psi1 = x * x / 3 * (1 - x * x / 10 + x**4 / 280 - x**6 / 15120)
    big = max(abs(u[0]), abs(u[1]))
    v0, v1 = u[0] / big, u[1] / big
    scale = (psi0 * v0 + psi1 * v1) / (v0 * v0 + v1 * v1) / big
    return u[:nmax + 1] * scale


def coefficients(x: float, m: complex) -> tuple[np.ndarray, np.ndarray]:
    """a_n and b_n, n = 1 .. N (Wiscombe's Eqs. 16)."""
    nmax = n_terms(x)
    if _backend.native is not None and 0 < x <= 20000 and m.real > 0:
        return _backend.native.coefficients(x, m, nmax)
    z = m * x
    # A_n(z) by downward recurrence (Eq. 22) from A_N by Lentz's method.
    av = [0j] * (nmax + 1)
    av[nmax] = lentz(nmax, z)
    for n in range(nmax, 1, -1):
        av[n - 1] = n / z - 1.0 / (av[n] + n / z)
    an = np.array(av[1:], dtype=complex)
    # chi_n by upward recurrence (Eqs. 17, 19), which is stable; psi_n
    # by downward recurrence in Miller's manner (Wiscombe's scheme (c),
    # p. 13), which keeps its digits where psi_n is small (n > x, and
    # small x), scaled to psi_0 = sin x and psi_1 = sin x / x - cos x.
    cv = [0.0] * (nmax + 1)
    cv[0] = math.cos(x)
    if nmax >= 1:
        cv[1] = cv[0] / x + math.sin(x)
    for n in range(1, nmax):
        cv[n + 1] = (2 * n + 1) / x * cv[n] - cv[n - 1]
    chi = np.array(cv)
    psi = _psi_down(x, nmax)
    zeta = psi + 1j * chi
    order = np.arange(1, nmax + 1)
    da = an / m + order / x
    db = m * an + order / x
    a_n = (da * psi[1:] - psi[:-1]) / (da * zeta[1:] - zeta[:-1])
    b_n = (db * psi[1:] - psi[:-1]) / (db * zeta[1:] - zeta[:-1])
    return a_n, b_n


def angular(mu: np.ndarray, nmax: int) -> tuple[np.ndarray, np.ndarray]:
    """pi_n(mu) and tau_n(mu), n = 1 .. nmax, as (nmax, len(mu)) arrays."""
    mu = np.asarray(mu, dtype=float)
    pi = np.zeros((nmax + 1, mu.size))
    tau = np.zeros((nmax + 1, mu.size))
    pi[1] = 1.0
    tau[1] = mu
    for n in range(2, nmax + 1):
        pi[n] = ((2 * n - 1) * mu * pi[n - 1] - n * pi[n - 2]) / (n - 1)
        tau[n] = n * mu * pi[n] - (n + 1) * pi[n - 1]
    return pi[1:], tau[1:]


_ANGULAR: dict = {}


_lock = RLock()


def _angular_cached(mu: np.ndarray, nmax: int, *, exact=False):
    with _lock:
        return _lookup(mu, nmax, exact)


def _lookup(mu, nmax, exact):
    """angular() kept for the last set of cosines, extended as needed."""
    key = mu.tobytes()
    held = _ANGULAR.get(key)
    if held is None or held[0].shape[0] < nmax:
        _ANGULAR.clear()
        grown = 2 * held[0].shape[0] if held is not None else 64
        del held
        held = angular(mu, nmax if exact else max(nmax, grown))
        if not exact or held[0].nbytes * 2 <= 32 << 20:
            _ANGULAR[key] = held
    return held[0][:nmax], held[1][:nmax]


def sphere(x: float, m: complex, mu=None) -> dict:
    """Q_ext, Q_sca, Q_abs, g and, at the cosines mu, S1 and S2."""
    a_n, b_n = coefficients(x, m)
    nmax = a_n.size
    n = np.arange(1, nmax + 1)
    qext = 2.0 / x**2 * float(np.sum((2 * n + 1) * (a_n + b_n).real))
    qsca = 2.0 / x**2 * float(np.sum((2 * n + 1)
                                     * (abs(a_n)**2 + abs(b_n)**2)))
    k = n[:-1]
    g_sum = (np.sum(k * (k + 2) / (k + 1)
                    * (a_n[:-1] * np.conj(a_n[1:])
                       + b_n[:-1] * np.conj(b_n[1:])).real)
             + np.sum((2 * n + 1) / (n * (n + 1))
                      * (a_n * np.conj(b_n)).real))
    out = {"qext": qext, "qsca": qsca, "qabs": qext - qsca,
           "g": 4.0 / (x**2 * qsca) * float(g_sum), "terms": nmax}
    if mu is not None:
        pi, tau = _angular_cached(np.atleast_1d(np.asarray(mu, dtype=float)),
                                  nmax)
        c = (2 * n + 1) / (n * (n + 1))
        # real products of one stack, not complex ones of each: numpy
        # would turn the real tables complex for every sphere (section 169)
        ca, cb = c * a_n, c * b_n
        rows = np.stack([ca.real, ca.imag, cb.real, cb.imag])
        on_pi, on_tau = rows @ pi, rows @ tau
        out["s1"] = (on_pi[0] + on_tau[2]) + 1j * (on_pi[1] + on_tau[3])
        out["s2"] = (on_tau[0] + on_pi[2]) + 1j * (on_tau[1] + on_pi[3])
    return out


def mueller(s1: np.ndarray, s2: np.ndarray) -> dict:
    """F11, F12, F33 and F34 from S1 and S2: F11 = (|S2|^2 + |S1|^2) / 2,
    F12 = (|S2|^2 - |S1|^2) / 2, F33 = Re(S2 S1*), F34 = Im(S2 S1*)."""
    i1, i2 = abs(s1) ** 2, abs(s2) ** 2
    return {"f11": (i2 + i1) / 2, "f12": (i2 - i1) / 2,
            "f33": (s2 * np.conj(s1)).real, "f34": (s2 * np.conj(s1)).imag}
