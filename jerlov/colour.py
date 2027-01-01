"""From a spectrum to a colour, or to whatever a sensor or an eye would see.

Two things are easy to get wrong here and are checked rather than assumed.

**Coverage.** Integrating a spectrum that only spans 450-650 nm against
colour matching functions that span 360-830 nm silently drops the ends and
shifts the result. Every integration reports how much of the observer's
sensitivity the spectrum actually covered, and warns when the answer is not
essentially all of it.

**White.** A radiance spectrum has no colour until something is called white.
There is no default; the caller states the reference. Underwater the sensible
reference is usually the downwelling irradiance at that depth, which is what
makes a grey card look grey there rather than blue.
"""

from __future__ import annotations

import warnings

import numpy as np

from . import _data

#: Kept as a module-level name because tests and examples import it.
_trapezoid = _data.trapezoid

#: sRGB primaries and white point, IEC 61966-2-1.
SRGB_PRIMARIES = np.array([
    [0.6400, 0.3300],   # red
    [0.3000, 0.6000],   # green
    [0.1500, 0.0600],   # blue
])
SRGB_WHITEPOINT_XY = np.array([0.3127, 0.3290])   # D65


def _xy_to_xyz(xy: np.ndarray) -> np.ndarray:
    """Chromaticity to XYZ with Y = 1."""
    x, y = xy
    return np.array([x / y, 1.0, (1 - x - y) / y])


#: XYZ of the sRGB white, Y = 1. Adaptation maps a stated white onto this.
SRGB_WHITEPOINT_XYZ = _xy_to_xyz(SRGB_WHITEPOINT_XY)


class GamutWarning(UserWarning):
    """A colour fell outside the range the display can show.

    Underwater colours often do. Clipping changes them, so the caller is told
    rather than left to wonder.
    """


class CoverageWarning(UserWarning):
    """The spectrum did not span the observer's sensitivity.

    The integral is then over the overlap only, and the result is biased by
    however much was left out.
    """


def _rgb_matrix(primaries: np.ndarray,
                whitepoint_xy: np.ndarray) -> np.ndarray:
    """Derive the XYZ to linear RGB matrix from chromaticities."""
    x, y = primaries[:, 0], primaries[:, 1]
    m = np.vstack([x / y, np.ones(3), (1 - x - y) / y])
    scale = np.linalg.solve(m, _xy_to_xyz(whitepoint_xy))
    return np.linalg.inv(m * scale)


#: Derived here rather than hard-coded, so the primaries stay the source of
#: truth. `tests/test_colour.py` checks it against the published matrix.
XYZ_TO_LINEAR_SRGB = _rgb_matrix(SRGB_PRIMARIES, SRGB_WHITEPOINT_XY)


def cie_1931_cmf() -> tuple[np.ndarray, np.ndarray]:
    """Return ``(wavelengths, cmf)`` for the CIE 1931 2-degree observer.

    ``cmf`` has shape ``(n, 3)``, columns x-bar, y-bar, z-bar, at 1 nm from
    360 to 830 nm.
    """
    rows = _data._rows("cie1931_2deg_cmf.csv")
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    cmf = np.array([
        [float(r["x_bar"]), float(r["y_bar"]), float(r["z_bar"])] for r in rows
    ])
    return wl, cmf


def d65() -> tuple[np.ndarray, np.ndarray]:
    """Return ``(wavelengths, relative power)`` for CIE illuminant D65.

    This is the sRGB reference white, tabulated at 5 nm from 300 to 780 nm.

    It is a daylight phase, so it is a reasonable stand-in for the solar
    spectrum above the surface, but it is not a measurement of the light at
    any particular place or time: the real spectrum depends on solar
    elevation, atmosphere and the state of the surface.
    """
    rows = _data._rows("cie_d65.csv")
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    power = np.array([float(r["relative_spectral_power"]) for r in rows])
    return wl, power


def _resample(values, source_wl, target_wl) -> np.ndarray:
    """Interpolate onto ``target_wl``, leaving zeros outside the source."""
    return np.interp(target_wl, source_wl, values, left=0.0, right=0.0)


def _overlap(grid, other):
    """Keep interior samples and both exact limits of common support."""
    lo = max(grid[0], other[0])
    hi = min(grid[-1], other[-1])
    if hi <= lo:
        return np.empty(0)
    if lo == grid[0] and hi == grid[-1]:
        return grid
    return np.concatenate(([lo], grid[(grid > lo) & (grid < hi)], [hi]))


def _coverage(spectrum_wl, weight_wl, weight) -> float:
    """Fraction of the weight that the spectrum's range actually spans."""
    total = _trapezoid(weight, weight_wl)
    if total == 0:
        return 1.0
    grid = _overlap(weight_wl, spectrum_wl)
    if not grid.size:
        return 0.0
    values = np.interp(grid, weight_wl, weight)
    return float(_trapezoid(values, grid) / total)


@_data.positional_only()
def integrate_response(spectrum, wavelengths, response, response_wavelengths,
                       /, *, name: str = "response") -> np.ndarray:
    """Integrate a spectrum against one or more spectral sensitivities.

    Parameters
    ----------
    spectrum:
        Spectral radiance or irradiance, on ``wavelengths``.
    response:
        Shape ``(m,)`` for a single channel or ``(m, k)`` for ``k`` channels,
        on ``response_wavelengths``. Camera sensitivities and photoreceptor
        absorbances both fit here.

    Returns
    -------
    Array of shape ``(k,)``: the integral of spectrum times each channel over
    wavelength, in the units of the spectrum times nm.

    Notes
    -----
    Integrate over the common interval on the spectrum's grid, adding
    linearly interpolated endpoints where needed. The response is
    interpolated onto that grid. For finite inputs an empty interval or
    a single shared endpoint gives zero. Sample at 5 nm or finer:
    on coarser grids the narrow peaks of a response, or of the spectrum,
    fall between samples, and the error grows quickly. Interpolating the
    spectrum onto the response's grid instead is no cure, since it only
    trades this error for one in the shape assumed between the spectrum's
    samples.

    NaN in the spectrum, a gap, makes the integral NaN: it is not bridged.
    Infinity is refused.
    """
    spectrum = np.asarray(spectrum, dtype=float)
    wavelengths = np.asarray(wavelengths, dtype=float)
    if spectrum.ndim != 1 or wavelengths.ndim != 1:
        raise ValueError("spectrum and wavelengths must be one-dimensional, "
                         "one value per wavelength")
    response_wavelengths = np.asarray(response_wavelengths, dtype=float)
    if response_wavelengths.ndim != 1:
        raise ValueError("response_wavelengths must be one-dimensional")
    response = np.asarray(response, dtype=float)
    if response.ndim not in (1, 2) or 0 in response.shape:
        raise ValueError("response must be a nonempty vector or matrix")
    response = np.atleast_2d(response)
    if response.shape[0] != np.size(response_wavelengths):
        response = response.T
    if spectrum.shape != wavelengths.shape:
        raise ValueError("spectrum must have the same shape as wavelengths")
    if response.shape[0] != response_wavelengths.shape[0]:
        raise ValueError("response must be aligned with response_wavelengths")
    if np.any(np.isinf(spectrum)) or np.any(np.isinf(response)):
        raise ValueError(
            "the spectrum and the response must not be infinite; NaN marks "
            "a gap and gives NaN")
    if wavelengths.size < 2:
        raise ValueError("at least two wavelengths are needed to integrate")
    if response_wavelengths.size < 2:
        # One sample integrates to zero, which the coverage check read as
        # nothing left out.
        raise ValueError(
            "at least two response wavelengths are needed to integrate")
    for grid, label in ((wavelengths, "wavelengths"),
                        (response_wavelengths, "response_wavelengths")):
        if not np.all(np.isfinite(grid)):
            raise ValueError(f"{label} must all be finite numbers")
    # Descending wavelengths make the integral negative and the coverage
    # zero, so a reversed spectrum came out as a negative colour.
    for grid, label in ((wavelengths, "wavelengths"),
                        (response_wavelengths, "response_wavelengths")):
        if np.any(np.diff(grid) <= 0):
            raise ValueError(f"{label} must be strictly ascending")

    covered = [_coverage(wavelengths, response_wavelengths, response[:, k])
               for k in range(response.shape[1])]
    worst = min(covered)
    if worst < 0.999:
        which = (f"channel {covered.index(worst)} of {len(covered)}"
                 if len(covered) > 1 else "it")
        warnings.warn(
            f"the spectrum spans {wavelengths[0]:g}-{wavelengths[-1]:g} nm; "
            f"of the {name}, {which} is only {worst:.1%} covered "
            f"(all channels: {', '.join(f'{c:.1%}' for c in covered)}). "
            "The integral is over the overlap and is biased by what was left "
            "out",
            CoverageWarning,
            stacklevel=_data.caller_stacklevel(),
        )

    if np.isnan(spectrum).any():
        return np.full(response.shape[1], np.nan)
    grid = _overlap(wavelengths, response_wavelengths)
    if not grid.size:
        return np.zeros(response.shape[1])
    if grid is not wavelengths:
        spectrum = np.interp(grid, wavelengths, spectrum)
        wavelengths = grid
    resampled = np.stack(
        [_resample(response[:, k], response_wavelengths, wavelengths)
         for k in range(response.shape[1])],
        axis=1,
    )
    return _trapezoid(spectrum[:, None] * resampled, wavelengths, axis=0)


@_data.positional_only()
def spectrum_to_xyz(spectrum, wavelengths, /) -> np.ndarray:
    """Integrate a spectrum against the CIE 1931 2-degree observer.

    The result is unnormalised: it carries the units of the spectrum. Divide
    by the XYZ of whatever counts as white before converting to a display
    colour, or use :func:`spectrum_to_srgb`, which requires that reference.
    """
    cmf_wl, cmf = cie_1931_cmf()
    return integrate_response(
        spectrum, wavelengths, cmf, cmf_wl, name="CIE 1931 2-degree observer"
    )


def xyz_to_srgb(xyz, *, clip: bool = True) -> np.ndarray:
    """Convert XYZ, normalised so that white is Y = 1, to sRGB.

    Applies the sRGB transfer function of IEC 61966-2-1. Warns if any channel
    falls outside the display gamut, which underwater colours often do.
    """
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim == 0 or xyz.shape[-1] != 3:
        raise ValueError("xyz must end in an axis of three, X, Y and Z, not "
                         f"have shape {xyz.shape}")
    if np.any(np.isinf(xyz)):
        # Clipping turned an infinite X into a plain colour.
        raise ValueError("xyz must not be infinite; NaN gives NaN")
    linear = np.tensordot(xyz, XYZ_TO_LINEAR_SRGB.T, axes=([-1], [0]))

    outside = np.any(linear < -1e-9) or np.any(linear > 1 + 1e-9)
    if outside:
        warnings.warn(
            "the colour lies outside the sRGB gamut"
            + (" and has been clipped" if clip else ""),
            GamutWarning,
            stacklevel=_data.caller_stacklevel(),
        )
    if clip:
        linear = np.clip(linear, 0.0, 1.0)

    a = 0.055
    with np.errstate(invalid="ignore"):
        return np.where(
            linear <= 0.0031308,
            12.92 * linear,
            (1 + a) * np.power(np.maximum(linear, 0.0), 1 / 2.4) - a,
        )


@_data.positional_only()
def spectrum_to_srgb(spectrum, wavelengths, /, *, white, clip: bool = True):
    """Convert a spectrum to sRGB, relative to a stated white.

    Parameters
    ----------
    white:
        The spectrum that should come out white, on the same wavelengths.
        There is no default: a radiance spectrum has no colour until
        something is called white, and underwater the answer is usually the
        downwelling irradiance at that depth rather than a surface daylight.

    Notes
    -----
    The spectrum's XYZ is scaled component by component so that the stated
    white lands on the sRGB white point, which makes it come out exactly
    neutral. This is a von Kries-type adaptation carried out in XYZ rather
    than in cone space: transparent, and less accurate than CAT02 or Bradford
    for strongly coloured illumination.
    Underwater illumination is strongly coloured, so treat the result as
    "what a white-balanced camera would record" rather than as a prediction
    of appearance.

    Absolute brightness is lost: a perfect diffuser under the stated white
    maps to white whatever the light level.

    NaN in ``spectrum`` inside the observer's range, a gap, gives a NaN
    colour; a gap in ``white`` is refused, since nothing would then have a
    colour.
    """
    if white is None:
        raise ValueError(
            "white has no default: a spectrum has no colour until something "
            "is called white. Underwater this is usually the downwelling "
            "irradiance at that depth."
        )
    white = np.asarray(white, dtype=float)
    if white.shape != np.shape(spectrum):
        raise ValueError("white must have the same shape as the spectrum")

    xyz = spectrum_to_xyz(spectrum, wavelengths)
    white_xyz = spectrum_to_xyz(white, wavelengths)
    if np.any(np.isnan(white_xyz)):
        # NaN <= 0 is False, so a white with a gap passed the test below and
        # every colour came out NaN.
        raise ValueError(
            "the white reference has a gap (NaN) inside the observer's "
            "range, so its X, Y and Z are not determined")
    if np.any(white_xyz <= 0):
        raise ValueError(
            "the white reference has no power in one of X, Y or Z, so it "
            "cannot serve as a white"
        )
    return xyz_to_srgb(xyz / white_xyz * SRGB_WHITEPOINT_XYZ, clip=clip)
