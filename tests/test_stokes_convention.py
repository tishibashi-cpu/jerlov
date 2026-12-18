"""The package's Stokes V: its definition and handedness, and the sign of
the Mie F34 (DECISIONS.md section 184).

With fields E(t) = Re[(E1 e1 + E2 e2) exp(-i omega t)] in the basis
(e1, e2 = d x e1), the package's matrices act as the Jones calculus does
on (|E1|^2 + |E2|^2, |E1|^2 - |E2|^2, 2 Re(E1 E2*), 2 Im(E1 E2*)).
"""

from __future__ import annotations

import math

import numpy as np

from jerlov import _mie, polarisation


def _stokes(e1, e2):
    """The Stokes vector over I of fields (E1, E2), as (I, q, u, v)."""
    i = abs(e1) ** 2 + abs(e2) ** 2
    return (i, (abs(e1) ** 2 - abs(e2) ** 2) / i, 2 * (e1 * np.conj(e2)).real / i,
            2 * (e1 * np.conj(e2)).imag / i)


def _fields(n, seed):
    rng = np.random.default_rng(seed)
    return (rng.normal(size=n) + 1j * rng.normal(size=n),
            rng.normal(size=n) + 1j * rng.normal(size=n))


def test_reflect_is_the_jones_calculus_with_exp_minus_i_omega_t():
    """Check 1 for Fresnel's matrix: below and beyond the critical angle
    (where the coefficients are complex) from water into air."""
    cos_i = np.linspace(0.05, 1.0, 40)
    rp, rs, _, _, _ = polarisation.fresnel(cos_i, 1.34, 1.0)
    assert np.any(np.abs(rp.imag) > 0.1)              # beyond the critical angle
    e1, e2 = _fields(cos_i.size, 1)
    i0, q, u, v = _stokes(e1, e2)
    f, qn, un, vn = polarisation.reflect(q, u, v, rp, rs)
    i1, q1, u1, v1 = _stokes(rp * e1, rs * e2)
    assert np.allclose(f * i0, i1, rtol=1e-12, atol=0)
    for a, b in ((qn, q1), (un, u1), (vn, v1)):
        assert np.max(np.abs(a - b)) <= 1e-12


def test_total_internal_reflection_decays_with_exp_minus_i_omega_t():
    """Beyond the critical angle cos_t has a positive imaginary part: the
    transmitted field exp[i k (... + cos_t z)] decays into the second
    medium only with the time factor exp(-i omega t)."""
    cos_i = 0.2
    n1, n2 = 1.34, 1.0
    sin_t2 = (n1 / n2) ** 2 * (1 - cos_i ** 2)
    assert sin_t2 > 1
    ct = np.sqrt(complex(1 - sin_t2))
    assert ct.imag > 0
    rp, rs, _, _, _ = polarisation.fresnel(np.array([cos_i]), n1, n2)
    assert abs(abs(rp[0]) - 1) < 1e-12 and abs(abs(rs[0]) - 1) < 1e-12
    want_s = (n1 * cos_i - n2 * ct) / (n1 * cos_i + n2 * ct)
    assert abs(rs[0] - want_s) < 1e-15


def test_mie_ratios_are_the_jones_calculus_of_the_conjugate_amplitudes():
    """Check 1 for spheres: Wiscombe's S1, S2 (m = n - ik, exp(+i omega t))
    conjugated are the amplitudes of fields exp(-i omega t); the package's
    F33 = Re(S2 S1*) and F34 = Im(S2 S1*) then act as the Jones calculus."""
    ang = np.radians(np.arange(0.0, 180.1, 5.0))
    mu = np.cos(ang)
    for x in (0.5, 5.0, 20.0):
        for m in (1.05, 1.33 + 0.01j, 1.5 + 0.1j):
            out = _mie.sphere(x, complex(m.real, -complex(m).imag), mu)
            s1, s2 = out["s1"], out["s2"]
            f = _mie.mueller(s1, s2)
            ratios = (f["f12"] / f["f11"], np.ones_like(mu), f["f33"] / f["f11"],
                      f["f34"] / f["f11"], f["f33"] / f["f11"])
            e1, e2 = _fields(mu.size, 2)
            i0, q, u, v = _stokes(e1, e2)
            g, qn, un, vn = polarisation.apply_ratios(q, u, v, ratios)
            i1, q1, u1, v1 = _stokes(np.conj(s2) * e1, np.conj(s1) * e2)
            assert np.allclose(g * i0 * f["f11"], i1, rtol=1e-12, atol=0)
            for a, b in ((qn, q1), (un, u1), (vn, v1)):
                assert np.max(np.abs(a - b)) <= 1e-12
            assert np.max(np.abs(f["f34"])) > 0 or x == 0.5


def test_rotate_is_turning_the_axes():
    """Check 2: rotate gives the Stokes vector of the same fields on axes
    turned by chi from e1 towards e2."""
    e1, e2 = _fields(50, 3)
    _, q, u, _ = _stokes(e1, e2)
    chi = np.linspace(-3.0, 3.0, 50)
    c, s = np.cos(chi), np.sin(chi)
    # the new axes e1' = c e1 + s e2, e2' = -s e1 + c e2
    f1 = c * e1 + s * e2
    f2 = -s * e1 + c * e2
    _, q1, u1, _ = _stokes(f1, f2)
    qn, un = polarisation.rotate(q, u, c, s)
    assert np.max(np.abs(qn - q1)) <= 1e-12
    assert np.max(np.abs(un - u1)) <= 1e-12


def test_positive_v_is_left_handed_in_the_books_words():
    """Check 3: V > 0 turns the real field anticlockwise seen looking along
    d (left-handed in Mishchenko, Travis and Lacis 2002, section 1.4); the
    book's Eq. (1.54), with theta-hat = e1 and phi-hat = e2, gives the
    same V and the opposite U."""
    d = np.array([0.0, 0.0, 1.0])
    ex, ey = np.array([1.0, 0.0, 0.0]), np.cross(d, [1.0, 0.0, 0.0])
    for e1, e2 in ((1.0, -1j), (0.3 + 0.2j, 0.5 - 0.7j), (1.0, 0.4j)):
        _, _, u, v = _stokes(np.array([e1]), np.array([e2]))
        t = np.linspace(0, 2 * math.pi, 7)
        field = [np.real((e1 * ex + e2 * ey) * np.exp(-1j * w)) for w in t]
        # (E(t) x E(t + dt)) . d < 0: the field turns about -d, which is
        # anticlockwise for an observer looking along d
        turn = np.dot(np.cross(field[0], field[1]), d)
        assert np.sign(turn) == -np.sign(v[0])
        book_u = -2 * (e1 * np.conj(e2)).real
        book_v = 2 * (e1 * np.conj(e2)).imag
        i = abs(e1) ** 2 + abs(e2) ** 2
        assert abs(book_v / i - v[0]) < 1e-15 and abs(book_u / i + u[0]) < 1e-15
