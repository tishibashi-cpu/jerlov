"""Scattering matrices and Fresnel's matrices for the vector Monte Carlo.
DECISIONS.md sections 145 to 149.

Stokes vectors are (I, Q, U, V) with Q = I1 - I2 and U = I(+45) - I(-45)
for a reference axis e1 normal to the direction of travel d and e2 =
d x e1. In a scattering plane e1 lies in the plane (Q = I_par - I_perp),
as in Hansen and Travis (1974), whose matrices these are; checked in
``tools/`` against Natraj et al. (2009), Kokhanovsky et al. (2010) and
Chowdhary et al.'s (2020) testbed.

For fields E(t) = Re[(E1 e1 + E2 e2) exp(-i omega t)] the Stokes
vector is (|E1|^2 + |E2|^2, |E1|^2 - |E2|^2, 2 Re(E1 E2*),
2 Im(E1 E2*)): V > 0 turns the field anticlockwise seen looking along d,
which Mishchenko, Travis and Lacis (2002) call left-handed. Fresnel's
matrices and the Mie F34 = Im(S2 S1*) (Wiscombe's amplitudes, m = n -
ik) follow this definition; the book's U has the opposite sign, so its
Z34 is -F34 (DECISIONS.md sections 184 and 185).

:class:`ScatteringMatrix` is public: the particles' matrix, which no water
type fixes, as ratios to its (1,1) element at stated angles. The rest is
the engine's.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from . import _data
from .backscattering import DEPOLARISATION_RATIO


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class ScatteringMatrix:
    """The particles' scattering matrix, as ratios to F11, for
    :func:`monte_carlo_light_field` (DECISIONS.md section 149).

    For particles in random orientation with a plane of symmetry the matrix
    has six elements; F11 is the phase function, which
    ``phase_function`` gives, and this holds the other five over F11 at
    ``angles_deg``, interpolated linearly in the angle between them:
    F12, F22, F33, F34 and F44 over F11. For spheres F22 = F11 and F44 =
    F33. Q is referred to the scattering plane, Q = I_par - I_perp, so
    F12 / F11 is negative where scattered light is polarised across the
    plane, as for Rayleigh scattering at 90 degrees. U and V are as in
    the module's docstring (V > 0 anticlockwise seen looking along the
    direction of travel); F34 has the sign of the package's Mie
    functions, the negative of the book of Mishchenko et al. (2002).

    ``source`` says where the values come from; it is required, because
    the package fixes no matrix (Petzold measured no polarisation).
    """

    angles_deg: np.ndarray
    f12: np.ndarray
    f22: np.ndarray
    f33: np.ndarray
    f34: np.ndarray
    f44: np.ndarray
    source: str

    def __post_init__(self) -> None:
        if not isinstance(self.source, str) or not self.source.strip():
            raise _data_missing("source", "where the matrix comes from")
        angles = np.array(self.angles_deg, dtype=float).ravel()
        if angles.size < 2 or not np.all(np.isfinite(angles)):
            raise ValueError("angles_deg must be at least two finite angles")
        if angles[0] != 0.0 or angles[-1] != 180.0:
            raise ValueError("angles_deg must run from 0 to 180 degrees")
        if np.any(np.diff(angles) <= 0):
            raise ValueError("angles_deg must increase")
        values = {}
        for name in ("f12", "f22", "f33", "f34", "f44"):
            v = np.array(getattr(self, name), dtype=float).ravel()
            if v.shape != angles.shape:
                raise ValueError(f"{name} must have one value for each angle")
            if not np.all(np.isfinite(v)):
                raise ValueError(f"{name} must be finite")
            if np.any(np.abs(v) > 1 + 1e-9):
                raise ValueError(f"{name} is a ratio to F11 and cannot be "
                                 "above 1 in size")
            values[name] = v
        tol = 1e-6
        if np.any(values["f22"] < np.abs(values["f12"]) - tol):
            raise ValueError("F22 cannot be below |F12| (the light scattered "
                             "by a polarised beam would be negative)")
        if np.any(values["f33"] ** 2 + values["f34"] ** 2 > 1 + tol):
            raise ValueError("F33^2 + F34^2 cannot exceed F11^2")
        object.__setattr__(self, "angles_deg", _data._frozen(angles))
        for name, v in values.items():
            object.__setattr__(self, name, _data._frozen(v))

    def ratios(self, angle_rad):
        """(F12, F22, F33, F34, F44) over F11 at ``angle_rad``."""
        deg = np.degrees(angle_rad)
        return tuple(np.interp(deg, self.angles_deg, getattr(self, name))
                     for name in ("f12", "f22", "f33", "f34", "f44"))


def _data_missing(name, what):
    from .water import MissingQuantityError
    return MissingQuantityError(f"{name} is required ({what}); there is no "
                                "default")


# -- the engine's matrices ---------------------------------------------------

def water_ratios(angle_rad, delta=DEPOLARISATION_RATIO):
    """Pure water's matrix over its (1,1) element: Hansen and Travis's
    (1974) form with the depolarisation ratio ``pure_water_vsf`` takes, so
    that its P11 has that function's shape (DECISIONS.md section 149)."""
    D = (1 - delta) / (1 + delta / 2)
    D2 = (1 - 2 * delta) / (1 - delta)
    c = np.cos(angle_rad)
    c2 = c * c
    p11 = 0.75 * D * (1 + c2) + 1 - D
    return (-0.75 * D * (1 - c2) / p11, 0.75 * D * (1 + c2) / p11,
            1.5 * D * c / p11, np.zeros_like(c), 1.5 * D * D2 * c / p11)


def water_p11(angle_rad, delta=DEPOLARISATION_RATIO):
    """Hansen and Travis's P11, per steradian (integral 1 over 4 pi)."""
    D = (1 - delta) / (1 + delta / 2)
    c = np.cos(angle_rad)
    return (0.75 * D * (1 + c * c) + 1 - D) / (4 * math.pi)


def apply_ratios(q, u, v, ratios):
    """The matrix over F11 on a Stokes vector over I, (1, q, u, v), in the
    scattering plane: returns the factor on I and the new (q, u, v)."""
    f12, f22, f33, f34, f44 = ratios
    i = 1 + f12 * q
    qn = f12 + f22 * q
    un = f33 * u + f34 * v
    vn = -f34 * u + f44 * v
    safe = np.where(i > 0, i, 1.0)
    return i, qn / safe, un / safe, vn / safe


def rotate(q, u, cos_chi, sin_chi):
    """(q, u) referred to axes turned by chi from e1 towards e2."""
    c2 = cos_chi * cos_chi - sin_chi * sin_chi
    s2 = 2 * sin_chi * cos_chi
    return q * c2 + u * s2, -q * s2 + u * c2


def cross(a, b):
    x = a[1] * b[2] - a[2] * b[1]
    y = a[2] * b[0] - a[0] * b[2]
    z = a[0] * b[1] - a[1] * b[0]
    # the same three rows np.stack would join, without its checks
    # (DECISIONS.md section 168)
    out = np.empty((3,) + np.shape(x), dtype=np.result_type(x, y, z))
    out[0], out[1], out[2] = x, y, z
    return out


def unit(v):
    return v / np.maximum(np.linalg.norm(v, axis=0), 1e-300)


def meridian_e1(d, azimuth_rad=None):
    """The reference axis in the meridian plane of directions d (3 x n),
    towards +z (down); straight up or down, the limit along the azimuth
    given (or +x)."""
    z = np.array([0.0, 0.0, 1.0])[:, None]
    e = z - d[2] * d
    small = np.linalg.norm(e, axis=0) < 1e-12
    if np.any(small):
        phi = (np.zeros(d.shape[1]) if azimuth_rad is None
               else np.broadcast_to(azimuth_rad, d.shape[1]))
        side = -np.sign(d[2])
        e[:, small] = np.stack([side * np.cos(phi), side * np.sin(phi),
                                np.zeros(d.shape[1])])[:, small]
    return unit(e)


def turn_to(q, u, e1, d, target):
    """(q, u) on axis e1 of direction d, referred to axis ``target``."""
    e2 = cross(d, e1)
    return rotate(q, u, np.sum(target * e1, axis=0),
                  np.sum(target * e2, axis=0))


def fresnel(cos_i, n1, n2):
    """Fresnel's amplitude coefficients in the basis (s x d, s), s normal
    to the plane of incidence: (rp, rs, tp, ts, cos_t), complex where all
    is reflected (then cos_t, tp and ts are 0)."""
    cos_i = np.asarray(cos_i, dtype=float)
    sin_t2 = (n1 / n2) ** 2 * (1 - cos_i * cos_i)
    ct = np.sqrt((1 - sin_t2).astype(complex))
    rs = (n1 * cos_i - n2 * ct) / (n1 * cos_i + n2 * ct)
    rp = (n2 * cos_i - n1 * ct) / (n2 * cos_i + n1 * ct)
    ok = sin_t2 < 1
    ts = np.where(ok, 2 * n1 * cos_i / (n1 * cos_i + n2 * ct), 0).real
    tp = np.where(ok, 2 * n1 * cos_i / (n2 * cos_i + n1 * ct), 0).real
    return rp, rs, tp, ts, np.where(ok, ct.real, 0.0)


def reflect(q, u, v, rp, rs):
    """Fresnel's reflection on (1, q, u, v) in the plane of incidence:
    the factor on I and the new (q, u, v)."""
    a2, b2 = np.abs(rp) ** 2, np.abs(rs) ** 2
    c = rp * np.conj(rs)
    i = 0.5 * ((a2 + b2) + (a2 - b2) * q)
    qn = 0.5 * ((a2 - b2) + (a2 + b2) * q)
    un = c.real * u - c.imag * v
    vn = c.imag * u + c.real * v
    safe = np.where(i > 0, i, 1.0)
    return i, qn / safe, un / safe, vn / safe


def transmit(q, u, v, tp, ts, cos_i, cos_t, n1, n2):
    """Fresnel's transmission, in power, on (1, q, u, v) in the plane of
    incidence: the factor on I (the flux that crosses) and the new
    (q, u, v)."""
    k = np.where(cos_i > 0, n2 * cos_t / (n1 * np.maximum(cos_i, 1e-300)),
                 0.0)
    tp2, ts2 = k * tp * tp, k * ts * ts
    g = np.sqrt(tp2 * ts2)
    i = 0.5 * ((tp2 + ts2) + (tp2 - ts2) * q)
    qn = 0.5 * ((tp2 - ts2) + (tp2 + ts2) * q)
    safe = np.where(i > 0, i, 1.0)
    return i, qn / safe, g * u / safe, g * v / safe


# -- published matrices (DECISIONS.md section 151, DATA.md section 55) -------

VOSS1984_CITATION = (
    "Voss, K. J. and Fry, E. S. (1984), 'Measurement of the Mueller matrix "
    "for ocean water', Appl. Opt. 23, 4427-4439, doi:10.1364/AO.23.004427, "
    "Table VI")
KOKHANOVSKY2003_CITATION = (
    "Kokhanovsky, A. A. (2003), 'Parameterization of the Mueller matrix of "
    "oceanic waters', J. Geophys. Res. 108(C6), 3175, "
    "doi:10.1029/2001JC001222, Eqs. (7), (10) and (11)")

#: Kokhanovsky's (2003) parameters for Voss and Fry's matrix (paragraphs 9
#: and 13): p(90), theta0 (rad), alpha (1/rad), xi.
KOKHANOVSKY2003_PARAMETERS = (0.66, 0.25, 4.0, 25.6)

_WHOLE_WATER = (
    "the whole water's matrix (sea water with its molecules), not the "
    "particles' alone: given to monte_carlo_light_field as the particles', "
    "pure water's polarisation is counted twice, by pure water's share of "
    "the scattering at each angle (DECISIONS.md section 151)")


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class MeasuredScatteringMatrix:
    """A scattering matrix as measured, over its (1,1) element, with the
    ensemble's standard deviations: :func:`voss1984_scattering_matrix`.

    Not a :class:`ScatteringMatrix`: the angles measured do not run from
    0 to 180 degrees.
    """

    angles_deg: np.ndarray
    f12: np.ndarray
    f12_std: np.ndarray
    f22: np.ndarray
    f22_std: np.ndarray
    f33: np.ndarray
    """F33 = F44 over F11."""
    f33_std: np.ndarray
    wavelength_nm: float
    note: str
    citation: str


def voss1984_scattering_matrix() -> MeasuredScatteringMatrix:
    """Voss and Fry's (1984) Mueller matrix of ocean water, as measured.

    Table VI of the paper: the average over the ensemble of samples
    (Atlantic, Pacific, Gulf of Mexico) of S12 = S21, S22 and S33 = S44
    over S11, with the ensemble's standard deviations (the variability of
    the samples, not the measurement's error), at 10 to 155 degrees in
    steps of 5, at 488 nm. S34 and the off-diagonal blocks are near zero
    and not given. DATA.md section 55.

    It is the whole water's matrix, molecules included. For a matrix over
    0 to 180 degrees to give :func:`monte_carlo_light_field`, see
    :func:`kokhanovsky2003_scattering_matrix`.
    """
    rows = _data._rows("voss1984_mueller.csv")

    def column(name):
        return _data._frozen(np.array([float(r[name]) for r in rows]))

    return MeasuredScatteringMatrix(
        angles_deg=column("angle_deg"), f12=column("s12"),
        f12_std=column("s12_std"), f22=column("s22"),
        f22_std=column("s22_std"), f33=column("s33"),
        f33_std=column("s33_std"), wavelength_nm=488.0,
        note=_WHOLE_WATER, citation=VOSS1984_CITATION)


def kokhanovsky2003_elements(angle_deg):
    """Kokhanovsky's (2003) Eqs. (7), (10) and (11) with his parameters
    for Voss and Fry's matrix: (p12, p22, p33) over p11 at ``angle_deg``,
    p44 = p33 and the others zero."""
    p90, t0, alpha, xi = KOKHANOVSKY2003_PARAMETERS
    t = np.radians(np.asarray(angle_deg, dtype=float))
    c, s = np.cos(t), np.sin(t)
    multipole = xi * np.exp(-alpha * t)
    p12 = -p90 * s * s / (1 + p90 * c * c)
    cz = np.cos(t - t0)
    p22 = (p90 * (1 + cz * cz) + multipole) / (1 + p90 * cz * cz + multipole)
    p33 = (2 * p90 * c + multipole) / (1 + p90 * c * c + multipole)
    return p12, p22, p33


def kokhanovsky2003_scattering_matrix() -> ScatteringMatrix:
    """Kokhanovsky's (2003) fit to Voss and Fry's (1984) Mueller matrix of
    ocean water, as a :class:`ScatteringMatrix` every 0.1 degree from 0 to
    180, for :func:`monte_carlo_light_field`.

    p12 = -p(90) sin^2 t / (1 + p(90) cos^2 t); p22 and p33 = p44 add a
    term xi exp(-alpha t) for the particles' forward scattering (his Eqs.
    (7), (10), (11)); p(90) = 0.66, t0 = 0.25 rad, alpha = 4 per rad,
    xi = 25.6. Voss and Fry measured 10 to 155 degrees; outside, these are
    the equations' values. Against their Table VI the fit is within the
    ensemble's standard deviation nearly everywhere (DECISIONS.md section
    151).

    **It is the whole water's matrix**, molecules included, measured at
    488 nm; the package adds pure water's own matrix to the particles',
    so given as the particles' it counts pure water's polarisation twice,
    by pure water's share of the scattering at each angle: little in
    turbid water, more near 90 degrees in clear water. The ``source``
    says so.
    """
    angles = np.round(np.arange(1801) * 0.1, 1)
    p12, p22, p33 = kokhanovsky2003_elements(angles)
    zero = np.zeros_like(angles)
    return ScatteringMatrix(
        angles_deg=angles, f12=p12, f22=p22, f33=p33, f34=zero, f44=p33,
        source=(f"{KOKHANOVSKY2003_CITATION}, fitted to "
                f"{VOSS1984_CITATION}; {_WHOLE_WATER}"))
