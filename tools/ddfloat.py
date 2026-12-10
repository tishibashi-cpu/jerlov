"""Double-double arithmetic on NumPy arrays, DECISIONS.md section 174.

A number is a pair of float64 (hi, lo) whose sum is its value, about 32
significant digits. Written from T. J. Dekker (1971), "A floating-point
technique for extending the available precision", Numer. Math. 18,
224-242, doi:10.1007/BF01397083, not from any code:

- the exact sum of Moller and Knuth, his formula (4.16);
- the split into half-length numbers, his (6.5) with c = 2^27 + 1 (his
  6.2 for t = 53);
- the exact product, his (5.12) ("mul12");
- the double-length sum, product, quotient and square root, his Section 7
  and the procedures add2, mul2, div2 and sqrt2 of his appendix.

Complex numbers are pairs of them (CDD). Overflow is the caller's: the
split multiplies by 2^27 + 1, so a head above about 1e300 is first scaled
down by 2^-28 (exactly) and back.

This is a tool for the checks, not part of the package.
"""

from __future__ import annotations

import numpy as np

_C = 134217729.0                      # 2^27 + 1, Dekker (6.2)
_BIG = 2.0 ** 996


def two_sum(a, b):
    """z + zz = a + b exactly (Moller-Knuth, Dekker 4.16)."""
    z = a + b
    w = z - a
    zz = (a - (z - w)) + (b - w)
    return z, zz


def split(a):
    """Head and tail of half length (Dekker 6.5), with exact scaling for
    |a| above 2^996."""
    a = np.asarray(a, dtype=float)
    big = np.abs(a) > _BIG
    s = np.where(big, a * 2.0 ** -28, a)
    p = s * _C
    h = (s - p) + p
    t = s - h
    return np.where(big, h * 2.0 ** 28, h), np.where(big, t * 2.0 ** 28, t)


def mul12(x, y):
    """z + zz = x y exactly (Dekker 5.12)."""
    hx, tx = split(x)
    hy, ty = split(y)
    p = hx * hy
    q = hx * ty + tx * hy
    z = p + q
    zz = p - z + q + tx * ty
    return z, zz


def _as_dd(v):
    if isinstance(v, DD):
        return v
    v = np.asarray(v, dtype=float)
    return DD(v, np.zeros_like(v))


class DD:
    """Arrays of double-double numbers."""

    __slots__ = ("hi", "lo")
    __array_priority__ = 20

    def __init__(self, hi, lo=None):
        self.hi = np.asarray(hi, dtype=float)
        self.lo = np.zeros_like(self.hi) if lo is None else np.asarray(lo, dtype=float)

    # -- arithmetic (Dekker's Section 7) ---------------------------------
    def __add__(self, other):
        if isinstance(other, CDD):
            return NotImplemented
        y = _as_dd(other)
        r = self.hi + y.hi
        s = np.where(np.abs(self.hi) > np.abs(y.hi),
                     self.hi - r + y.hi + y.lo + self.lo,
                     y.hi - r + self.hi + self.lo + y.lo)        # add2
        z = r + s
        return DD(z, r - z + s)

    __radd__ = __add__

    def __neg__(self):
        return DD(-self.hi, -self.lo)

    def __sub__(self, other):
        if isinstance(other, CDD):
            return NotImplemented
        return self + (-_as_dd(other))

    def __rsub__(self, other):
        return _as_dd(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, CDD):
            return NotImplemented
        y = _as_dd(other)
        c, cc = mul12(self.hi, y.hi)                             # mul2
        cc = self.hi * y.lo + self.lo * y.hi + cc
        z = c + cc
        return DD(z, c - z + cc)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, CDD):
            return NotImplemented
        y = _as_dd(other)
        c = self.hi / y.hi                                       # div2
        u, uu = mul12(c, y.hi)
        cc = (self.hi - u - uu + self.lo - c * y.lo) / y.hi
        z = c + cc
        return DD(z, c - z + cc)

    def __rtruediv__(self, other):
        return _as_dd(other) / self

    def sqrt(self):
        """Dekker's sqrt2; zero where the value is not positive."""
        pos = self.hi > 0
        x = np.where(pos, self.hi, 1.0)
        c = np.sqrt(x)
        u, uu = mul12(c, c)
        cc = (x - u - uu + np.where(pos, self.lo, 0.0)) * 0.5 / c
        z = c + cc
        return DD(np.where(pos, z, 0.0), np.where(pos, c - z + cc, 0.0))

    def ldexp(self, e):
        """times 2^e, exactly."""
        return DD(np.ldexp(self.hi, e), np.ldexp(self.lo, e))

    def abs(self):
        neg = self.hi < 0
        return DD(np.where(neg, -self.hi, self.hi), np.where(neg, -self.lo, self.lo))

    # -- arrays ------------------------------------------------------------
    @property
    def shape(self):
        return self.hi.shape

    def __getitem__(self, idx):
        return DD(self.hi[idx], self.lo[idx])

    def __setitem__(self, idx, value):
        v = _as_dd(value)
        self.hi[idx] = v.hi
        self.lo[idx] = v.lo

    def copy(self):
        return DD(self.hi.copy(), self.lo.copy())

    def float(self):
        """The nearest float64 (the head)."""
        return self.hi + self.lo

    def sum(self, axis=-1):
        """Pairwise double-double sum along one axis."""
        h = np.moveaxis(self.hi, axis, -1)
        lo = np.moveaxis(self.lo, axis, -1)
        acc = DD(h, lo)
        while acc.hi.shape[-1] > 1:
            n = acc.hi.shape[-1]
            half = n // 2
            pair = acc[..., :half] + acc[..., half:2 * half]
            if n % 2:
                last = acc[..., 2 * half:]
                pair = DD(np.concatenate([pair.hi, last.hi], axis=-1),
                          np.concatenate([pair.lo, last.lo], axis=-1))
            acc = pair
        return acc[..., 0]


def zeros(shape):
    return DD(np.zeros(shape), np.zeros(shape))


def _as_cdd(v):
    if isinstance(v, CDD):
        return v
    if isinstance(v, DD):
        return CDD(v, zeros(v.shape))
    v = np.asarray(v)
    if np.iscomplexobj(v):
        return CDD(DD(v.real), DD(v.imag))
    return CDD(DD(v), zeros(np.shape(v)))


class CDD:
    """Complex double-double arrays: re + i im."""

    __slots__ = ("re", "im")
    __array_priority__ = 20

    def __init__(self, re, im=None):
        self.re = _as_dd(re)
        self.im = zeros(self.re.shape) if im is None else _as_dd(im)

    def __add__(self, other):
        y = _as_cdd(other)
        return CDD(self.re + y.re, self.im + y.im)

    __radd__ = __add__

    def __neg__(self):
        return CDD(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-_as_cdd(other))

    def __rsub__(self, other):
        return _as_cdd(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, DD) or (not isinstance(other, CDD)
                                     and not np.iscomplexobj(np.asarray(other))):
            y = _as_dd(other)
            return CDD(self.re * y, self.im * y)
        y = _as_cdd(other)
        return CDD(self.re * y.re - self.im * y.im,
                   self.re * y.im + self.im * y.re)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, DD) or (not isinstance(other, CDD)
                                     and not np.iscomplexobj(np.asarray(other))):
            y = _as_dd(other)
            return CDD(self.re / y, self.im / y)
        y = _as_cdd(other)
        d = y.re * y.re + y.im * y.im
        return CDD((self.re * y.re + self.im * y.im) / d,
                   (self.im * y.re - self.re * y.im) / d)

    def __rtruediv__(self, other):
        return _as_cdd(other) / self

    def conj(self):
        return CDD(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def ldexp(self, e):
        return CDD(self.re.ldexp(e), self.im.ldexp(e))

    @property
    def shape(self):
        return self.re.shape

    def __getitem__(self, idx):
        return CDD(self.re[idx], self.im[idx])

    def __setitem__(self, idx, value):
        v = _as_cdd(value)
        self.re[idx] = v.re
        self.im[idx] = v.im

    def copy(self):
        return CDD(self.re.copy(), self.im.copy())

    def complex(self):
        """The nearest complex128."""
        return self.re.float() + 1j * self.im.float()

    def sum(self, axis=-1):
        return CDD(self.re.sum(axis), self.im.sum(axis))


def czeros(shape):
    return CDD(zeros(shape), zeros(shape))


# -- elementary functions -------------------------------------------------------
# By argument reduction and Taylor series, summed by Horner's rule in
# double-double. The constants are pi/2 and ln 2 split into head and
# tail (from mpmath at 50 digits; the pairs are within 1.5e-33 of them).

_PI2 = DD(1.5707963267948966, 6.123233995736766e-17)
_LN2 = DD(0.6931471805599453, 2.3190468138462996e-17)


def _taylor(r, coefs):
    """sum_j coefs[j] r^j by Horner, r a DD array, coefs floats or DD."""
    acc = _as_dd(np.full(r.shape, 0.0))
    for c in reversed(coefs):
        acc = acc * r + c
    return acc


def _inv_factorials(n):
    """1/j! for j = 0 .. n - 1 in double-double."""
    out = [DD(1.0)]
    f = DD(1.0)
    for j in range(1, n):
        f = f / float(j)
        out.append(f)
    return out


_INVF = _inv_factorials(40)


def sin_cos(x):
    """sin and cos of a DD array, |x| below about 1e3: x = k pi/2 + r with
    |r| <= pi/4, then the Taylor series of sin r and cos r to r^35."""
    x = _as_dd(x)
    k = np.rint(x.hi / _PI2.hi)
    r = x - _PI2 * DD(k)
    r2 = r * r
    s = r * _taylor(r2, [_INVF[2 * j + 1] * ((-1.0) ** j) for j in range(18)])
    c = _taylor(r2, [_INVF[2 * j] * ((-1.0) ** j) for j in range(18)])
    q = np.mod(k, 4).astype(int)
    sin = DD(np.choose(q, [s.hi, c.hi, -s.hi, -c.hi]),
             np.choose(q, [s.lo, c.lo, -s.lo, -c.lo]))
    cos = DD(np.choose(q, [c.hi, -s.hi, -c.hi, s.hi]),
             np.choose(q, [c.lo, -s.lo, -c.lo, s.lo]))
    return sin, cos


def exp(x):
    """exp of a DD array: x = m ln 2 + r with |r| <= ln 2 / 2, the Taylor
    series of exp r to r^29, times 2^m exactly."""
    x = _as_dd(x)
    m = np.rint(x.hi / _LN2.hi)
    r = x - _LN2 * DD(m)
    return _taylor(r, _INVF[:30]).ldexp(m.astype(int))


def csin_ccos(z):
    """sin z and cos z of a CDD array: sin(a + ib) = sin a cosh b + i cos a
    sinh b, cos(a + ib) = cos a cosh b - i sin a sinh b."""
    z = _as_cdd(z)
    s, c = sin_cos(z.re)
    ep = exp(z.im)
    em = DD(1.0) / ep
    ch = (ep + em) * 0.5
    sh = (ep - em) * 0.5
    return CDD(s * ch, c * sh), CDD(c * ch, -(s * sh))


# -- integers and normalisation -------------------------------------------------

def from_int(i):
    """A Python integer as a DD scalar (head and tail of its value)."""
    hi = float(i)
    if not np.isfinite(hi):
        raise OverflowError(i)
    return DD(hi, float(i - int(hi)))


def normalise(v, axis=None):
    """(mantissa, exponent) with v = mantissa 2^exponent and the largest
    head of the mantissa in [0.5, 1): one exponent for the whole array
    (axis None) or one per element (axis 'each'). Works on DD and CDD."""
    if isinstance(v, CDD):
        mag = np.maximum(np.abs(v.re.hi), np.abs(v.im.hi))
    else:
        mag = np.abs(v.hi)
    if axis is None:
        top = float(np.max(mag)) if mag.size else 0.0
        e = int(np.frexp(top)[1]) if top > 0 else 0
        return v.ldexp(-e), e
    e = np.where(mag > 0, np.frexp(mag)[1], 0).astype(int)
    return v.ldexp(-e), e
