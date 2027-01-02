"""Randomly oriented spheroids with a size distribution, by the T-matrix
method. DECISIONS.md sections 188 to 192.

:func:`spheroid_junge` and :func:`spheroid_lognormal` are
:func:`~jerlov.mie_junge` and :func:`~jerlov.mie_lognormal` for
spheroids of one aspect ratio in random orientation: the radius is that
of the sphere of equal volume, and the shape, the distribution's
parameters and the refractive indices are given by the caller, none of
them defaulted. They return a :class:`SpheroidScattering`, which the
Monte Carlo functions take wherever they take a
:class:`~jerlov.MieScattering`.

One spheroid is computed by the cancellation-free EBCM of Somerville,
Auguie and Le Ru (2013), with the convergence procedure and the
analytical orientation average of Mishchenko, Travis and Lacis (2002)
over every order (DECISIONS.md sections 170 to 187, where it was checked
against Mishchenko's code, his book's tables and extended precision).
Accepted are a / b from 0.5 to 3, the real part of the relative index
from 1.01 to 1.53 and its imaginary part to 0.01, and size parameters of
the sphere of equal volume up to 30, about 2 micrometres of radius at 550
nm in water. Not every hard particle in that range can be computed: with a
real part above 1.2 the flattest and longest shapes stop converging before
30, and the call then ends with an error (section 221;
:func:`size_parameter_max` gives the sizes). Soft particles, a
real part of at most 1.05 and an imaginary part of at most 0.005, may
reach 40, about 2.6 micrometres (section 192): beyond that double
precision no longer holds the results to 1e-6.
"""

from __future__ import annotations

import math

import numpy as np

from . import _data
from . import _parallel
from . import _tmatrix
from .mie import (MieScattering, _ANGLES_DEG, _LOGNORMAL_WIDTH, _common,
                  _positive, _relative_index)
from .polarisation import ScatteringMatrix
from .water import MissingQuantityError

CITATION = (
    "Somerville, W. R. C., Auguie, B. and Le Ru, E. C. (2013), 'A new "
    "numerically stable implementation of the T-matrix method for "
    "electromagnetic scattering by spheroidal particles', J. Quant. "
    "Spectrosc. Radiat. Transfer 123, 153-168, "
    "doi:10.1016/j.jqsrt.2013.01.023; Mishchenko, M. I., Travis, L. D. and "
    "Lacis, A. A. (2002), 'Scattering, Absorption, and Emission of Light by "
    "Small Particles', Cambridge University Press"
)

#: The range of the checks (DECISIONS.md section 188).
ASPECT_RATIO_RANGE = (0.5, 3.0)
REAL_INDEX_RANGE = (1.01, 1.53)
IMAGINARY_INDEX_MAX = 0.01
SIZE_PARAMETER_MAX = 30.0
#: Soft particles, ``m.real <= SOFT_INDEX_MAX[0]`` and ``m.imag <=
#: SOFT_INDEX_MAX[1]``, may reach SOFT_SIZE_PARAMETER_MAX (section 192).
SOFT_INDEX_MAX = (1.05, 0.005)
SOFT_SIZE_PARAMETER_MAX = 40.0
#: The convergence procedure's tolerance (Eqs. 5.266 to 5.268).
_DDELT = 1e-4
#: Gauss-Legendre nodes per factor e of radius, at least _MIN_NODES
#: (DECISIONS.md section 189).
_NODES_PER_E, _MIN_NODES = 32, 16


class SpheroidScattering(MieScattering):
    """The scattering of a size distribution of spheroids in random
    orientation, of one aspect ratio or a mixture of several, from
    :func:`spheroid_junge` or :func:`spheroid_lognormal`.

    The fields and methods are those of :class:`~jerlov.MieScattering`;
    the asymmetry factor is the expansion's (alpha_1 of order 1 over 3),
    and the matrix's F22 and F44 differ from F11 and F33. The particles
    alone: pure water's scattering is not in it.
    """

    def __repr__(self) -> str:  # pragma: no cover - convenience only
        return (f"<SpheroidScattering {self.inputs['law']} "
                f"{self.inputs['shape']} "
                f"g={self.asymmetry_factor:.4f} "
                f"bb/b={self.backscatter_ratio:.4g}>")


def _aspect(value) -> float:
    if value is None:
        raise MissingQuantityError(
            "aspect_ratio is required (a / b of the spheroid, a normal to "
            "its axis of symmetry: above 1 oblate, below 1 prolate); there "
            "is no default")
    eps = _data.finite_number(value, "aspect_ratio")
    lo, hi = ASPECT_RATIO_RANGE
    if not lo <= eps <= hi:
        raise ValueError(f"aspect_ratio must lie in {lo:g} to {hi:g}, the "
                         f"range checked, not {value!r}")
    return eps


def _shapes(aspect_ratio, aspect_weights):
    """The aspect ratios and their number fractions (summing to one), and
    how ``inputs`` name them (DECISIONS.md section 190)."""
    if aspect_ratio is not None and np.ndim(aspect_ratio) == 1 and not \
            isinstance(aspect_ratio, (str, bytes)):
        ratios = tuple(_aspect(v) for v in aspect_ratio)
        if not ratios:
            raise ValueError("aspect_ratio must not be an empty sequence")
        if aspect_weights is None:
            raise MissingQuantityError(
                "aspect_weights is required with a sequence of aspect "
                "ratios (the number fraction of each shape); there is no "
                "default")
        if isinstance(aspect_weights, (str, bytes)) or \
                np.ndim(aspect_weights) != 1:
            raise ValueError("aspect_weights must be a sequence of numbers, "
                             "one per aspect ratio")
        weights = [_data.finite_number(v, "aspect_weights")
                   for v in aspect_weights]
        if len(weights) != len(ratios):
            raise ValueError(f"aspect_weights has {len(weights)} values for "
                             f"{len(ratios)} aspect ratios")
        if any(v < 0 for v in weights) or sum(weights) <= 0:
            raise ValueError("aspect_weights must be 0 or more, not all 0")
        total = sum(weights)
        fractions = tuple(v / total for v in weights)
        name = "a/b " + ", ".join(f"{e:g}" for e in ratios) + \
            " (fractions " + ", ".join(f"{f:.4g}" for f in fractions) + ")"
        return ratios, fractions, name
    if aspect_weights is not None:
        raise ValueError("aspect_weights goes with a sequence of aspect "
                         "ratios, not a single one")
    eps = _aspect(aspect_ratio)
    return (eps,), (1.0,), f"a/b {eps:g}"


def _index_in_range(m: complex) -> None:
    lo, hi = REAL_INDEX_RANGE
    if not (lo <= m.real <= hi and m.imag <= IMAGINARY_INDEX_MAX):
        raise ValueError(
            f"refractive_index must have a real part in {lo:g} to {hi:g} "
            f"and an imaginary part of at most {IMAGINARY_INDEX_MAX:g}, the "
            f"range checked, not {m!r}")


def _particle(eps: float, x: float, m: complex):
    """C_ext, C_sca (in 1 / k^2) and the D sums of one spheroid of
    equal-volume size parameter x, every order averaged."""
    nmax, _, ng = _tmatrix.converge(eps, x, m, ddelt=_DDELT, equal="volume")
    blocks = _tmatrix.t_matrix_stable(eps, x, m, nmax, ng, "volume")
    cext, csca = _tmatrix.cross_sections(blocks)
    return cext, csca, _tmatrix.orientation_d(blocks, nmax), nmax


def size_parameter_max(refractive_index) -> float:
    """The largest size parameter of the sphere of equal volume accepted
    for this relative index: 40 for soft particles (real part at most
    1.05, imaginary part at most 0.005), 30 for the rest (DECISIONS.md
    section 192). An index outside the range of section 188 is refused
    as the spheroid functions refuse it.

    Accepted does not mean sure to converge. For a real part up to 1.2
    every shape checked, a / b from 0.5 to 3, converged up to 30. Above it
    all of them did only up to a size parameter of 27.5 for a real part up
    to 1.3, 22.5 up to 1.4 and 20 up to 1.53. Beyond those sizes the shapes
    near a / b 0.5, 2 and 3 can fail, and the call then raises a
    ``RuntimeError`` that names the particle; a / b from 0.67 to 1.5
    converged up to 30 at every index checked. Near those sizes the cross
    sections hold to 4e-6 and the phase function to 0.06 percent, not to the
    1e-6 of soft particles (section 221)."""
    m = _relative_index(refractive_index)
    _index_in_range(m)
    if (m.real <= SOFT_INDEX_MAX[0] * (1 + 1e-12)
            and m.imag <= SOFT_INDEX_MAX[1] * (1 + 1e-12)):
        return SOFT_SIZE_PARAMETER_MAX
    return SIZE_PARAMETER_MAX


def _not_converged(eps, x, r_um, m, err) -> str:
    return (f"the T matrix of the spheroid of a/b {eps:g}, relative index "
            f"{m.real:g} + {m.imag:g}i and size parameter {x:.4g} (radius "
            f"{r_um:.4g} um) did not converge in double precision ({err}). "
            "No value is returned. End the distribution at a smaller radius "
            "or take an aspect ratio nearer 1; size_parameter_max gives the "
            "sizes at which this is known to happen (DECISIONS.md section "
            "221)")


def _solve_particle(job):
    """Top-level worker so a spawned process can import it."""
    eps, i, x, radius, m = job
    try:
        return (eps, i), _particle(eps, x, m)
    except RuntimeError as err:
        raise RuntimeError(_not_converged(eps, x, radius, m, err)) from err


def _sum(ln_lo, ln_hi, number_density, lam_nm, m, n_med, shapes, inputs,
         nodes_per_e=None):
    """Gauss-Legendre in ln r over [ln_lo, ln_hi]; ``number_density(r)``
    is n(r), the number per unit radius of the equal-volume sphere, the
    same for each shape of ``shapes``, a sequence of (a / b, number
    fraction)."""
    k = 2 * math.pi * n_med / (lam_nm * 1e-3)        # per micrometre
    x_max = k * math.exp(ln_hi)
    x_lim = size_parameter_max(m)
    if x_max > x_lim * (1 + 1e-12):
        r_allowed = x_lim / k
        which = ("soft particles (real part at most 1.05, imaginary at "
                 "most 0.005)" if x_lim == SOFT_SIZE_PARAMETER_MAX
                 else "this index")
        raise ValueError(
            f"the largest size parameter would be {x_max:.4g}; spheroids "
            f"of {which} are accepted up to {x_lim:g}, a radius of "
            f"{r_allowed:.4g} um at this wavelength and medium, so the "
            "distribution must end there (DECISIONS.md sections 188 and "
            "192)")
    per_e = nodes_per_e or _NODES_PER_E
    n = max(int(math.ceil((ln_hi - ln_lo) * per_e)), _MIN_NODES)
    t, w = _data._leggauss(n)
    r = np.exp((ln_hi - ln_lo) / 2 * t + (ln_hi + ln_lo) / 2)
    dn = number_density(r) * r * w * (ln_hi - ln_lo) / 2      # n(r) dr
    # the largest first: a law that cannot be finished stops at once
    unique = dict.fromkeys(eps for eps, _ in shapes)
    jobs = [(eps, i, k * r[i], r[i], m)
            for i in reversed(range(n)) for eps in unique]
    # Check the largest particle before starting any child processes.
    key, value = _solve_particle(jobs[0])
    done = {key: value}
    done.update(_parallel.ordered(_solve_particle, jobs[1:], processes=True))
    weighted = [(dni if frac == 1.0 else frac * dni, done[eps, i])
                for eps, frac in shapes for i, dni in enumerate(dn)]
    ntot = max(p[3] for _, p in weighted)
    dsum = None
    number = ext = sca = 0.0
    for dni, (ce, cs, d, nt) in weighted:
        dd = _tmatrix.pad_d(d, nt, ntot)
        if dsum is None:
            dsum = {key: dni * v for key, v in dd.items()}
        else:
            for key in dsum:
                dsum[key] += dni * dd[key]
        number += dni
        ext += dni * ce
        sca += dni * cs
    assert dsum is not None
    coef = _tmatrix.expansion(dsum, sca, ntot)
    f = _tmatrix.scattering_matrix_elements(coef, _ANGLES_DEG)
    f11 = f["f11"]
    phase = f11 / (4 * math.pi)
    th = np.radians(_ANGLES_DEG)
    phase = phase / _data.trapezoid(2 * math.pi * phase * np.sin(th), th)
    angles = _data._frozen(_ANGLES_DEG.copy())
    # F34 in the package's convention, the book's -b2 (DECISIONS.md
    # sections 170 and 185)
    matrix = ScatteringMatrix(
        angles_deg=angles, f12=f["f12"] / f11, f22=f["f22"] / f11,
        f33=f["f33"] / f11, f34=-f["f34"] / f11, f44=f["f44"] / f11,
        source=f"T matrix, spheroids {inputs['shape']}, {inputs['law']} "
               "(jerlov.spheroid, DECISIONS.md section 189)")
    ext_um2 = ext / number / (k * k)
    sca_um2 = sca / number / (k * k)
    inputs = dict(inputs, nodes=n, nodes_per_e=per_e,
                  largest_size_parameter=x_max, ddelt=_DDELT)
    out = SpheroidScattering(
        extinction_cross_section_um2=ext_um2,
        scattering_cross_section_um2=sca_um2,
        absorption_cross_section_um2=ext_um2 - sca_um2,
        single_scattering_albedo=sca_um2 / ext_um2,
        asymmetry_factor=float(coef["alpha1"][1] / 3), backscatter_ratio=0.0,
        angles_deg=angles, phase_values=_data._frozen(phase),
        matrix=matrix, inputs=inputs)
    object.__setattr__(out, "backscatter_ratio",
                       float(1.0 - out.cumulative(90.0)))
    return out


def spheroid_junge(wavelength_nm, /, *, slope=None, r_min_um=None,
                   r_max_um=None, aspect_ratio=None, aspect_weights=None,
                   refractive_index=None,
                   medium_refractive_index=None) -> SpheroidScattering:
    """Randomly oriented spheroids with Junge's size distribution.

    As :func:`~jerlov.mie_junge`, with r the radius of the sphere of
    equal volume, from ``r_min_um`` (excluded) to ``r_max_um``. Every
    argument is required; none has a default.

    Parameters
    ----------
    wavelength_nm:
        In vacuum.
    slope:
        The exponent of the number per unit radius, positive.
    r_min_um, r_max_um:
        The equal-volume radii in micrometres between which there are
        particles; 2 pi r_max n_medium / wavelength at most 30, or 40
        for a refractive index with n at most 1.05 and k at most 0.005.
        With n above 1.2 some shapes do not converge that far
        (:func:`size_parameter_max`).
    aspect_ratio:
        a / b, a the semi-axis normal to the axis of symmetry and b along
        it: above 1 oblate, below 1 prolate, 1 a sphere; 0.5 to 3. Or a
        sequence of them, a mixture of shapes with the same size
        distribution.
    aspect_weights:
        With a sequence of aspect ratios, the number fraction of each
        (normalised to sum to one); required with a sequence, refused
        with a single aspect ratio.
    refractive_index:
        The particles' index relative to the water, n + ik: n from 1.01
        to 1.53, k from 0 to 0.01.
    medium_refractive_index:
        The water's, at least 1.

    Returns
    -------
    :class:`SpheroidScattering`.

    Notes
    -----
    Beyond the range (DECISIONS.md section 188) the call is refused rather
    than computed. Within it, a hard particle (n above 1.2) that does not
    converge raises a ``RuntimeError``; the largest particles are computed
    first, so that this comes early (section 221). One particle of
    size parameter 30 takes some seconds, one of 40 up to about a
    minute, so a call can take minutes to an hour.
    """
    lam, m, n_med = _common(wavelength_nm, refractive_index,
                            medium_refractive_index)
    _index_in_range(m)
    ratios, fractions, shape = _shapes(aspect_ratio, aspect_weights)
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
                  aspect_ratio=ratios[0] if len(ratios) == 1 else ratios,
                  aspect_weights=None if len(ratios) == 1 else fractions,
                  shape=shape,
                  refractive_index=m, medium_refractive_index=n_med,
                  wavelength_nm=lam, citation=CITATION)
    return _sum(math.log(lo), math.log(hi), lambda r: r ** -nu, lam, m,
                n_med, tuple(zip(ratios, fractions)), inputs)


def spheroid_lognormal(wavelength_nm, /, *, r_mode_um=None, sigma=None,
                       aspect_ratio=None, aspect_weights=None,
                       refractive_index=None,
                       medium_refractive_index=None) -> SpheroidScattering:
    """Randomly oriented spheroids with a log-normal size distribution.

    As :func:`~jerlov.mie_lognormal`, with r the radius of the sphere of
    equal volume, summed over r_mode exp(+-6 sigma), whose upper end
    must lie within the range (size parameter 30, or 40 for soft
    particles; :func:`size_parameter_max`). Every argument is
    required; none has a default.

    Parameters
    ----------
    wavelength_nm:
        In vacuum.
    r_mode_um:
        The equal-volume radius r_mode, micrometres, positive.
    sigma:
        The standard deviation of ln r, positive.
    aspect_ratio, aspect_weights, refractive_index, medium_refractive_index:
        As for :func:`spheroid_junge`.

    Returns
    -------
    :class:`SpheroidScattering`.

    Notes
    -----
    As for :func:`spheroid_junge`: a hard particle that does not converge
    raises a ``RuntimeError``.
    """
    lam, m, n_med = _common(wavelength_nm, refractive_index,
                            medium_refractive_index)
    _index_in_range(m)
    ratios, fractions, shape = _shapes(aspect_ratio, aspect_weights)
    rm = _positive(r_mode_um, "r_mode_um", "the mode's radius")
    sg = _positive(sigma, "sigma", "the standard deviation of ln r")
    inputs = dict(law=f"log-normal, r_mode {rm:g} um, sigma {sg:g}",
                  r_mode_um=rm, sigma=sg,
                  aspect_ratio=ratios[0] if len(ratios) == 1 else ratios,
                  aspect_weights=None if len(ratios) == 1 else fractions,
                  shape=shape,
                  refractive_index=m, medium_refractive_index=n_med,
                  wavelength_nm=lam, citation=CITATION)

    def density(r):
        b = np.log(r / rm) / sg
        return np.exp(-b * b / 2) / (r * sg * math.sqrt(2 * math.pi))
    return _sum(math.log(rm) - _LOGNORMAL_WIDTH * sg,
                math.log(rm) + _LOGNORMAL_WIDTH * sg, density, lam, m,
                n_med, tuple(zip(ratios, fractions)), inputs)
