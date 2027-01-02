"""Mie scattering by a size distribution of homogeneous spheres.
DECISIONS.md sections 167 and 169, DATA.md section 58.

:func:`mie_junge` and :func:`mie_lognormal` sum the scattering of
spheres over Junge's law or the log-normal law, with the distribution's
parameters and the refractive indices given by the caller, none of them
defaulted, and return a :class:`MieScattering`: the cross sections per
particle, the asymmetry factor, the backscatter ratio, the phase function
on a table of angles and the scattering matrix. A :class:`MieScattering`
can be given to the Monte Carlo functions as their ``phase_function``
(and in a :class:`~jerlov.WaterLayer`), and its :attr:`~MieScattering.
matrix` as their ``polarisation``.

One sphere is computed by Wiscombe's (1979) formulas (NCAR Technical
Note NCAR/TN-140+STR, doi:10.5065/D6ZP4414), checked against his printed
test results and against the radiative transfer code OSOAA's Mie tables
(DECISIONS.md section 167). The laws are OSOAA's for hydrosols (its User
Manual V2.0, Eqs. 11 and 12):

    Junge:       n(r) = r^-slope for r_min < r <= r_max, else 0;
    log-normal:  n(r) = exp(-ln^2(r / r_mode) / (2 sigma^2))
                        / (r sigma sqrt(2 pi)).
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from . import _backend

from . import _data
from . import _parallel
from . import _mie
from .polarisation import ScatteringMatrix
from .water import MissingQuantityError, _as_array, _like_input

CITATION = (
    "Wiscombe, W. J. (1979), 'Mie Scattering Calculations: Advances in "
    "Technique and Fast, Vector-Speed Computer Codes', NCAR Technical Note "
    "NCAR/TN-140+STR, doi:10.5065/D6ZP4414"
)

#: The table's angles: 0, 300 angles from 0.001 to 10 degrees evenly
#: spaced in their logarithm (the forward peak), then every 0.5 degree to
#: 180 (DECISIONS.md section 169).
_ANGLES_DEG = np.concatenate([[0.0], np.geomspace(1e-3, 10.0, 300),
                              np.arange(10.5, 180.001, 0.5)])
_ANGLES_DEG[-1] = 180.0
#: Below a size parameter of _X_SPLIT, Gauss-Legendre in ln r with this
#: many nodes per factor e of radius (at least _MIN_NODES); above it,
#: Gauss-Legendre in x on panels of _PANEL_X with _PANEL_NODES nodes each,
#: about 0.25 apart: large spheres' side and back scattering oscillates
#: with x and must be sampled finely (DECISIONS.md section 169).
_NODES_PER_E, _MIN_NODES = 200, 64
_X_SPLIT, _PANEL_X, _PANEL_NODES = 100.0, 2.5, 10
#: The log-normal law is summed over r_mode exp(+-6 sigma).
_LOGNORMAL_WIDTH = 6.0
#: Wiscombe's codes were checked to this size parameter; the series has
#: about x terms (his p. 37).
_X_MAX = 20000.0


@dataclass(frozen=True, eq=False)
class MieScattering:
    """The scattering of a size distribution of homogeneous spheres, from
    :func:`mie_junge` or :func:`mie_lognormal`.

    Give it to the Monte Carlo functions as ``phase_function`` (it offers
    the :meth:`phase_function` and :meth:`cumulative` they use) and its
    :attr:`matrix` as ``polarisation``. The particles alone: pure water's
    scattering is not in it.
    """

    extinction_cross_section_um2: float
    """Per particle, square micrometres."""
    scattering_cross_section_um2: float
    """Per particle, square micrometres."""
    absorption_cross_section_um2: float
    """Per particle, square micrometres: extinction less scattering."""
    single_scattering_albedo: float
    """Scattering over extinction."""
    asymmetry_factor: float
    """The mean cosine of the scattering angle, from the Mie series of
    each sphere weighted by its scattering cross section."""
    backscatter_ratio: float
    """The share of scattering beyond 90 degrees, from the table."""
    angles_deg: np.ndarray
    """The table's angles: 0, 300 angles from 0.001 to 10 degrees evenly
    spaced in their logarithm, then every 0.5 degree to 180."""
    phase_values: np.ndarray
    """The phase function at :attr:`angles_deg`, 1/sr, normalised so that
    the trapezoid of 2 pi p sin(angle) over the table is one."""
    matrix: ScatteringMatrix
    """The scattering matrix's ratios to its (1,1) element on the same
    angles, for the Monte Carlo functions' ``polarisation``."""
    inputs: dict[str, Any] = field(repr=False)
    """The law, its parameters, the refractive indices, the wavelength and
    the quadrature."""

    def _angles(self, angle_deg) -> np.ndarray:
        query = _as_array(angle_deg)
        if query.ndim > 1:
            raise ValueError(
                "angle_deg must be a number or a 1-D array of them, not an "
                f"array of shape {query.shape}")
        if not np.all(np.isfinite(query)):
            raise ValueError("angle_deg must be finite numbers")
        if not np.all((query >= 0) & (query <= 180)):
            raise ValueError("angle_deg must lie in 0 to 180 degrees")
        return query

    def phase_function(self, angle_deg):
        """The phase function at ``angle_deg`` (0 to 180 degrees), 1/sr,
        log-linear between the table's angles."""
        query = self._angles(angle_deg)
        values = np.exp(np.interp(query, self.angles_deg,
                                  np.log(self.phase_values)))
        return _like_input(values, angle_deg)

    def cumulative(self, angle_deg):
        """The share of scattering within ``angle_deg`` of the forward
        direction: the trapezoid of 2 pi p sin(angle) over the table up to
        it, linear in the angle between the table's angles; 0 at 0
        degrees, 1 at 180."""
        query = self._angles(angle_deg)
        values = np.interp(query, self.angles_deg, self._cdf)
        return _like_input(values, angle_deg)

    @property
    def _cdf(self) -> np.ndarray:
        th = np.radians(self.angles_deg)
        f = 2 * math.pi * self.phase_values * np.sin(th)
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1])
                                               * np.diff(th))])
        return cdf / cdf[-1]

    def mean_cosine(self) -> float:
        """The mean cosine of the scattering angle from the table: the
        trapezoid of 2 pi p cos(angle) sin(angle). Within 1e-3 of
        :attr:`asymmetry_factor` (DECISIONS.md section 169)."""
        th = np.radians(self.angles_deg)
        f = 2 * math.pi * self.phase_values * np.sin(th)
        return float(_data.trapezoid(f * np.cos(th), th)
                     / _data.trapezoid(f, th))

    def __repr__(self) -> str:  # pragma: no cover - convenience only
        return (f"<MieScattering {self.inputs['law']} "
                f"g={self.asymmetry_factor:.4f} "
                f"bb/b={self.backscatter_ratio:.4g}>")


def _relative_index(value) -> complex:
    if value is None:
        raise MissingQuantityError(
            "refractive_index is required (the particles' index relative to "
            "the water, n + ik); there is no default")
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"refractive_index must be a number, not {value!r}")
    try:
        m = complex(value)
    except (TypeError, ValueError):
        raise TypeError("refractive_index must be a number, real or "
                        f"complex, not {type(value).__name__}") from None
    if np.ndim(value) != 0 or not (math.isfinite(m.real)
                                   and math.isfinite(m.imag)):
        raise ValueError(f"refractive_index must be one finite number, not "
                         f"{value!r}")
    if m.real <= 0 or m.imag < 0:
        raise ValueError(
            "refractive_index must have a positive real part and an "
            f"imaginary part, which absorbs, of 0 or more, not {value!r}")
    return m


def _positive(value, name, what) -> float:
    if value is None:
        raise MissingQuantityError(f"{name} is required ({what}); there is "
                                   "no default")
    x = _data.finite_number(value, name)
    if x <= 0:
        raise ValueError(f"{name} must be positive, not {value!r}")
    return x


def _common(wavelength_nm, refractive_index, medium_refractive_index):
    lam = _positive(wavelength_nm, "wavelength_nm", "in vacuum")
    m = _relative_index(refractive_index)
    if medium_refractive_index is None:
        raise MissingQuantityError(
            "medium_refractive_index is required (the water's, which sets "
            "the wavelength in it); there is no default")
    n_med = _data.finite_number(medium_refractive_index,
                                "medium_refractive_index")
    if n_med < 1:
        raise ValueError("medium_refractive_index must be at least 1, not "
                         f"{medium_refractive_index!r}")
    return lam, m, n_med


def _nodes(ln_lo, ln_hi, k):
    """Radii and their weights dr over [exp(ln_lo), exp(ln_hi)]: below
    x = _X_SPLIT in ln r, above it in x (DECISIONS.md section 169)."""
    ln_split = math.log(_X_SPLIT / k)
    radii, weights = [], []
    lo, hi = ln_lo, min(ln_hi, ln_split)
    if hi > lo:
        n = max(int(math.ceil((hi - lo) * _NODES_PER_E)), _MIN_NODES)
        t, w = _data._leggauss(n)
        r = np.exp((hi - lo) / 2 * t + (hi + lo) / 2)
        radii.append(r)
        weights.append(r * w * (hi - lo) / 2)
    x_lo, x_hi = k * math.exp(max(ln_lo, ln_split)), k * math.exp(ln_hi)
    if x_hi > x_lo and ln_hi > ln_split:
        panels = max(int(math.ceil((x_hi - x_lo) / _PANEL_X)), 1)
        t, w = _data._leggauss(_PANEL_NODES)
        edges = np.linspace(x_lo, x_hi, panels + 1)
        a, b = edges[:-1, None], edges[1:, None]
        x = ((b - a) / 2 * t + (b + a) / 2).ravel()
        wx = ((b - a) / 2 * w).ravel()
        radii.append(x / k)
        weights.append(wx / k)
    return np.concatenate(radii), np.concatenate(weights)


def _accumulate16(r, dn, k, m, mu, sums, device):
    """Batch the angular products, retaining the order of integration."""
    pi, tau = _mie._angular_cached(
        mu, _mie.n_terms(float(k * r.max())), exact=True)

    gpu = (device.Angular(pi, tau)
           if device is not None else None)
    batch = 64 if gpu is not None else 16

    def coefficients16(start):
        radii = r[start:start + 16]
        xs = k * radii
        count = xs.size
        width = _mie.n_terms(float(xs.max()))
        a = np.zeros((count, width), complex)
        b = np.zeros_like(a)
        for i, x in enumerate(xs):
            aa, bb = _mie.coefficients(x, m)
            a[i, :aa.size] = aa
            b[i, :bb.size] = bb

        # Zeros above the individual truncation orders contribute nothing.
        n = np.arange(1, width + 1)
        c = (2*n + 1) / (n * (n + 1))
        ext = 2 / xs**2 * np.sum((2*n + 1) * (a + b).real, axis=1)
        sca = 2 / xs**2 * np.sum(
            (2*n + 1) * (abs(a)**2 + abs(b)**2), axis=1)
        t = n[:-1]
        g = 4 / (xs**2 * sca) * (
            np.sum(t * (t+2) / (t+1) * (
                a[:, :-1] * a[:, 1:].conj()
                + b[:, :-1] * b[:, 1:].conj()).real, axis=1)
            + np.sum(c * (a * b.conj()).real, axis=1))
        a *= c
        b *= c
        rows = np.concatenate((a.real, a.imag, b.real, b.imag))
        return ext, sca, g, rows

    def block(start):
        if gpu is None:
            ext, sca, g, rows = coefficients16(start)
            count, width = len(ext), rows.shape[1]
            p = (rows @ pi[:width]).reshape(4, count, -1)
            u = (rows @ tau[:width]).reshape(4, count, -1)
        else:
            # Preserve the CPU reduction widths and only combine the
            # angular products. The last group may be shorter.
            stop = min(start + batch, r.size)
            pieces = [coefficients16(i) for i in range(start, stop, 16)]
            ext, sca, g = (np.concatenate([q[j] for q in pieces])
                           for j in range(3))
            count = stop - start
            width = max(q[3].shape[1] for q in pieces)
            packed = np.zeros((4, count, width))
            for j, (_, _, _, part) in enumerate(pieces):
                packed[:, 16*j:16*j+16, :part.shape[1]] = part.reshape(
                    4, -1, part.shape[1])
            pair = gpu.product(packed.reshape(-1, width)).reshape(
                4, count, 2, -1)
            if not np.isfinite(pair).all():
                raise ArithmeticError("nonfinite Metal angular product")
            p, u = pair[:, :, 0], pair[:, :, 1]
        f = _mie.mueller((p[0] + u[2]) + 1j * (p[1] + u[3]),
                         (u[0] + p[2]) + 1j * (u[1] + p[3]))
        return start, ext, sca, g, f

    starts = range(0, r.size, batch)
    # Small matrices spend more time scheduling than multiplying.
    blocks = (_parallel.ordered(block, starts) if pi.shape[0] >= 512
              else map(block, starts))
    for start, ext, sca, g, f in blocks:
        for i, ri in enumerate(r[start:start + batch]):
            dni = dn[start + i]
            area = math.pi * ri * ri * dni
            sums["number"] += dni
            sums["ext"] += area * ext[i]
            sums["sca"] += area * sca[i]
            sums["g"] += area * sca[i] * g[i]
            for name in f:
                sums[name] += dni * f[name][i] / (k*k)


def _sum(ln_lo, ln_hi, number_density, lam_nm, m, n_med, inputs):
    """Gauss-Legendre in ln r over [ln_lo, ln_hi]; ``number_density(r)``
    is n(r), the number per unit radius."""
    k = 2 * math.pi * n_med / (lam_nm * 1e-3)        # per micrometre
    x_max = k * math.exp(ln_hi)
    if x_max > _X_MAX:
        raise ValueError(
            f"the largest size parameter would be {x_max:.0f}; Wiscombe's "
            f"formulas were checked to {_X_MAX:.0f}, so the largest radius "
            "must be smaller or the wavelength longer")
    r, dr = _nodes(ln_lo, ln_hi, k)
    nodes = r.size
    dn = number_density(r) * dr                               # n(r) dr
    mu = np.cos(np.radians(_ANGLES_DEG))
    mu[0], mu[-1] = 1.0, -1.0
    sums = dict(number=0.0, ext=0.0, sca=0.0, g=0.0,
                f11=np.zeros(mu.size), f12=np.zeros(mu.size),
                f33=np.zeros(mu.size), f34=np.zeros(mu.size))
    m_engine = complex(m.real, -m.imag)        # Wiscombe's m = n - ik
    device = _backend.angular_device(x_max, nodes)
    if _backend.native is not None:
        if (device is not None and
                _backend.mie_device in ("auto", "adaptive")):
            # Keep CPU sums clean if a later Metal block fails.
            trial = {key: val.copy() if isinstance(val, np.ndarray) else val
                     for key, val in sums.items()}
            try:
                _accumulate16(r, dn, k, m_engine, mu, trial, device)
            except (RuntimeError, MemoryError, ArithmeticError) as error:
                warnings.warn(f"Metal unavailable, retrying on CPU: {error}",
                              RuntimeWarning, stacklevel=2)
                device = None
                _accumulate16(r, dn, k, m_engine, mu, sums, None)
            else:
                sums = trial
        else:
            _accumulate16(r, dn, k, m_engine, mu, sums, device)
    else:
        for ri, dni in zip(r, dn):
            s = _mie.sphere(k * ri, m_engine, mu)
            area = math.pi * ri * ri * dni
            sums["number"] += dni
            sums["ext"] += area * s["qext"]
            sums["sca"] += area * s["qsca"]
            sums["g"] += area * s["qsca"] * s["g"]
            f = _mie.mueller(s["s1"], s["s2"])
            for name in ("f11", "f12", "f33", "f34"):
                sums[name] += dni * f[name] / (k * k)
    ext = sums["ext"] / sums["number"]
    sca = sums["sca"] / sums["number"]
    f11 = sums["f11"]
    # per steradian: the sum of n F11 / k^2 over the sum of n sigma_sca
    phase = f11 / sums["sca"]
    th = np.radians(_ANGLES_DEG)
    norm = _data.trapezoid(2 * math.pi * phase * np.sin(th), th)
    phase = phase / norm
    angles = _data._frozen(_ANGLES_DEG.copy())
    matrix = ScatteringMatrix(
        angles_deg=angles, f12=sums["f12"] / f11, f22=np.ones(mu.size),
        f33=sums["f33"] / f11, f34=sums["f34"] / f11,
        f44=sums["f33"] / f11,
        source=f"Mie, {inputs['law']} (jerlov.mie, DECISIONS.md section "
               "169)")
    inputs = dict(inputs, nodes=nodes, nodes_per_e=_NODES_PER_E,
                  x_split=_X_SPLIT, panel_x=_PANEL_X,
                  panel_nodes=_PANEL_NODES, largest_size_parameter=x_max)
    if device is not None:
        inputs["angular_backend"] = "metal-fp32"
    elif _backend.mie_device in ("auto", "adaptive"):
        inputs["angular_backend"] = "cpu-fp64"
    out = MieScattering(
        extinction_cross_section_um2=ext, scattering_cross_section_um2=sca,
        absorption_cross_section_um2=ext - sca,
        single_scattering_albedo=sca / ext,
        asymmetry_factor=sums["g"] / sums["sca"], backscatter_ratio=0.0,
        angles_deg=angles, phase_values=_data._frozen(phase),
        matrix=matrix, inputs=inputs)
    object.__setattr__(out, "backscatter_ratio",
                       float(1.0 - out.cumulative(90.0)))
    return out


def mie_junge(wavelength_nm, /, *, slope=None, r_min_um=None, r_max_um=None,
              refractive_index=None,
              medium_refractive_index=None) -> MieScattering:
    """Mie scattering by spheres with Junge's size distribution.

    The number of particles per unit radius goes as r^-slope from
    ``r_min_um`` (excluded) to ``r_max_um`` and is zero outside, as
    OSOAA's hydrosols (DECISIONS.md section 169). Every argument is
    required; none has a default.

    Parameters
    ----------
    wavelength_nm:
        In vacuum.
    slope:
        The exponent of the number per unit radius, positive. (The
        number larger than r then goes as r^(1 - slope); a
        :class:`FournierForand`'s ``junge_slope`` is that slope.)
    r_min_um, r_max_um:
        The radii in micrometres between which there are particles,
        ``r_min_um`` below ``r_max_um``.
    refractive_index:
        The particles' index relative to the water, n + ik, the
        imaginary part 0 or more (it absorbs).
    medium_refractive_index:
        The water's, at least 1, which sets the wavelength in it: the
        size parameter is 2 pi r n_medium / wavelength.

    Returns
    -------
    :class:`MieScattering`. The largest size parameter may be at most
    20 000, to which Wiscombe's formulas were checked.

    Notes
    -----
    Large spheres' side and back scattering oscillates with their size,
    and the sum samples sizes above x = 100 about 0.25 apart. For laws
    that reach x of some thousands with much of their scattering there
    (radii to 200 micrometres with slopes of 3.5 and 4), the phase
    function beyond about 160 degrees is good to a few tenths of a
    percent, and at 180 degrees itself, the glory, to about 1.5 percent;
    the cross sections, the asymmetry factor and the backscatter ratio
    are good to 1e-3 or better (DECISIONS.md section 169). The cause is
    the narrow resonances and glory of large spheres with no absorption;
    an imaginary index of 1e-4 is enough for 1e-3 at every angle. A call
    for such a law takes some tens of seconds.
    """
    lam, m, n_med = _common(wavelength_nm, refractive_index,
                            medium_refractive_index)
    if slope is None:
        raise MissingQuantityError("slope is required (Junge's exponent); "
                                   "there is no default")
    nu = _positive(slope, "slope", "Junge's exponent")
    lo = _positive(r_min_um, "r_min_um", "the smallest radius")
    hi = _positive(r_max_um, "r_max_um", "the largest radius")
    if not lo < hi:
        raise ValueError(f"r_min_um ({lo!r}) must be below r_max_um "
                         f"({hi!r})")
    inputs = dict(law=f"Junge, slope {nu:g}, {lo:g} to {hi:g} um",
                  slope=nu, r_min_um=lo, r_max_um=hi,
                  refractive_index=m, medium_refractive_index=n_med,
                  wavelength_nm=lam, citation=CITATION)
    return _sum(math.log(lo), math.log(hi), lambda r: r ** -nu, lam, m,
                n_med, inputs)


def mie_lognormal(wavelength_nm, /, *, r_mode_um=None, sigma=None,
                  refractive_index=None,
                  medium_refractive_index=None) -> MieScattering:
    """Mie scattering by spheres with a log-normal size distribution.

    The number per unit radius is exp(-ln^2(r / r_mode) / (2 sigma^2)) /
    (r sigma sqrt(2 pi)) (OSOAA's Eq. 12), summed over r_mode exp(+-6
    sigma). Every argument is required; none has a default.

    Parameters
    ----------
    wavelength_nm:
        In vacuum.
    r_mode_um:
        The radius r_mode, micrometres, positive.
    sigma:
        The standard deviation of ln r, positive.
    refractive_index, medium_refractive_index:
        As for :func:`mie_junge`.

    Returns
    -------
    :class:`MieScattering`.
    """
    lam, m, n_med = _common(wavelength_nm, refractive_index,
                            medium_refractive_index)
    rm = _positive(r_mode_um, "r_mode_um", "the mode's radius")
    sg = _positive(sigma, "sigma", "the standard deviation of ln r")
    inputs = dict(law=f"log-normal, r_mode {rm:g} um, sigma {sg:g}",
                  r_mode_um=rm, sigma=sg, refractive_index=m,
                  medium_refractive_index=n_med, wavelength_nm=lam,
                  citation=CITATION)

    def density(r):
        b = np.log(r / rm) / sg
        return np.exp(-b * b / 2) / (r * sg * math.sqrt(2 * math.pi))
    return _sum(math.log(rm) - _LOGNORMAL_WIDTH * sg,
                math.log(rm) + _LOGNORMAL_WIDTH * sg, density, lam, m,
                n_med, inputs)
