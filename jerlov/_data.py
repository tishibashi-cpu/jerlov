"""Loading of the packaged coefficient tables.

Every table is a CSV shipped inside the package. Each row carries a ``status``
column recording what is known about that particular value; nothing is
silently cleaned up on the way in.
"""

from __future__ import annotations

import csv
import dataclasses
import functools
import inspect
import os
import sys
import threading
import warnings
from functools import lru_cache
from importlib import resources
from types import FrameType
from typing import Any, Callable, TypeVar

import numpy as np

#: numpy.trapezoid is the name from NumPy 2.0; before that it was numpy.trapz,
#: which 2.0 removed. The package claims to work from NumPy 1.24.0, so neither
#: can be assumed. This lives here rather than in a module about colour so
#: that anything integrating over a grid finds it: putting it in colour.py
#: meant two later modules reached for np.trapezoid and broke the oldest
#: supported NumPy.
trapezoid = (getattr(np, "trapezoid", None)
             or np.trapz)  # type: ignore[attr-defined]

_PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__)) + os.sep


def caller_stacklevel() -> int:
    """The ``stacklevel`` that points a warning at the caller's own code.

    Call it from the function that calls ``warnings.warn``. A fixed number
    is right only for one call path: ``Water.c`` reaches the flag check one
    frame deeper than ``Water.a`` does, and ``Scene`` deeper still, so a
    constant pointed some warnings at this package instead of at the line
    that asked for the value.
    """
    frame: FrameType | None = sys._getframe(1)
    level = 1
    while (frame is not None
           and frame.f_code.co_filename.startswith(_PACKAGE_DIR)):
        frame = frame.f_back
        level += 1
    return level


_F = TypeVar("_F", bound=Callable[..., Any])


def finite_number(value: Any, name: str) -> float:
    """One finite number, else ValueError (DECISIONS.md sections 105 and
    126).

    Text, arrays and bools are refused (``np.isfinite`` has no answer for
    text; a bool is a switch, not a quantity); what else NumPy counts as a
    number is accepted.
    """
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be one finite number, not {value!r}")
    try:
        ok = np.ndim(value) == 0 and bool(np.isfinite(value))
    except TypeError:               # text, say: isfinite has no answer
        ok = False
    if not ok:
        raise ValueError(f"{name} must be one finite number, not {value!r}")
    return float(value)


def positional_only(*, also_by_position: tuple[str, ...] = ()
                    ) -> Callable[[_F], _F]:
    """Keep the calls that 0.24.0 changed working, with a FutureWarning,
    until 2.0.

    The wavelength and spectrum arguments became positional-only in 0.24.0
    so that their names, which differ from function to function, are not
    part of what 1.0 promises (DECISIONS.md section 61). A call that still
    passes one by keyword gets the same answer and a warning; so does one
    that passes by position an argument named in ``also_by_position``,
    which became keyword-only. Both ways stop working in 2.0.
    """
    def decorate(function: _F) -> _F:
        parameters = inspect.signature(function).parameters.values()
        names = [p.name for p in parameters if p.kind is p.POSITIONAL_ONLY]
        positional = sum(p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
                         for p in parameters)
        name = function.__qualname__.replace(".__init__", "")

        @functools.wraps(function)
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            if also_by_position and len(args) > positional:
                extra = args[positional:]
                if len(extra) > len(also_by_position):
                    raise TypeError(f"{name}() takes {positional} "
                                    f"positional arguments but "
                                    f"{len(args)} were given")
                given = also_by_position[:len(extra)]
                for key, value in zip(given, extra):
                    if key in kwargs:
                        raise TypeError(f"{name}() got multiple values "
                                        f"for argument {key!r}")
                    kwargs[key] = value
                args = args[:positional]
                warnings.warn(
                    f"{name}(): pass {', '.join(given)} by keyword. Passing "
                    "it by position will stop working in jerlov 2.0 "
                    "(DECISIONS.md section 61).",
                    FutureWarning, stacklevel=caller_stacklevel())
            moved = []
            for i, key in enumerate(names):
                if i < len(args):
                    continue
                if key not in kwargs:
                    break
                args = (*args, kwargs.pop(key))
                moved.append(key)
            if moved:
                warnings.warn(
                    f"{name}(): pass {', '.join(moved)} by position, not by "
                    "keyword. The keyword will stop working in jerlov 2.0 "
                    "(DECISIONS.md section 61).",
                    FutureWarning, stacklevel=caller_stacklevel())
            return function(*args, **kwargs)

        return wrapper  # type: ignore[return-value]

    return decorate


_T = TypeVar("_T", bound=type)


def compared_by_value(cls: _T) -> _T:
    """Give a dataclass that holds arrays an ``==`` and a ``hash``.

    The generated ``==`` compares the fields as a tuple, which for two
    arrays raises NumPy's "truth value of an array is ambiguous", and the
    generated hash fails on an array. This compares field by field with
    ``numpy.array_equal``, NaN equal to NaN, so that a result of numbers
    keeps the answer the generated ``==`` gave it (DECISIONS.md section
    81). Use with ``@dataclass(frozen=True, eq=False)``.
    """
    names = [f.name for f in dataclasses.fields(cls)]  # type: ignore[arg-type]

    init = vars(cls)["__init__"]

    @functools.wraps(init)
    def immutable_init(self: Any, *args: Any, **kwargs: Any) -> None:
        init(self, *args, **kwargs)
        for name in names:
            value = getattr(self, name)
            if isinstance(value, np.ndarray):
                # Bytes own the storage. Unlike setflags alone, this also
                # prevents re-enabling writes through an alias.
                if value.dtype.hasobject:
                    raise TypeError("result arrays must not contain objects")
                data = np.frombuffer(value.tobytes(), dtype=value.dtype)
                object.__setattr__(self, name, data.reshape(value.shape))

    def same(a: Any, b: Any) -> bool:
        if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
            a, b = np.asarray(a), np.asarray(b)
            if a.shape != b.shape:
                return False
            try:
                return bool(np.array_equal(a, b, equal_nan=True))
            except TypeError:       # not numbers: no NaN to allow for
                return bool(np.array_equal(a, b))
        if a is b:
            return True
        try:
            if a != a and b != b:   # NaN
                return True
        except (TypeError, ValueError):
            pass
        return bool(a == b)

    def __eq__(self: Any, other: Any) -> Any:
        if other.__class__ is not self.__class__:
            return NotImplemented
        return all(same(getattr(self, n), getattr(other, n)) for n in names)

    def __hash__(self: Any) -> int:
        parts: list[Any] = []
        for n in names:
            value = getattr(self, n)
            if isinstance(value, np.ndarray) and value.ndim == 0:
                value = value.item()
            if isinstance(value, np.ndarray):
                data = np.array(value, dtype=float, order="C", copy=True)
                data[data == 0] = 0.0
                data[np.isnan(data)] = np.nan
                parts.append((data.shape, data.tobytes()))
            elif isinstance(value, (float, np.floating)) and np.isnan(value):
                parts.append("nan")
            else:
                parts.append(value)
        return hash((self.__class__.__name__, tuple(parts)))

    setattr(cls, "__init__", immutable_init)
    cls.__eq__ = __eq__             # type: ignore[assignment]
    cls.__hash__ = __hash__         # type: ignore[assignment]
    return cls


def _frozen(array: np.ndarray) -> np.ndarray:
    """Make a cached array read-only.

    The loaders below are cached, so every caller gets the same array
    objects. Writing into one would silently change the table for every
    later caller in the process.
    """
    array.setflags(write=False)
    return array

#: Values whose ``status`` is one of these should not be used without the
#: caller being told. See DATA.md sections 1-6.
QUESTIONABLE = frozenset({"suspect", "missing", "extrapolated",
                          "model_extrapolation", "reconstructed",
                          "extrapolated_by_dataset"})

#: Every status a spectrum can carry: the table in DATA.md, "The status
#: column". A caller's own flags must be one of these. The last three are
#: those of Austin & Petzold's (1986) Kd, which the table did not list
#: until DECISIONS.md section 60.
STATUSES = QUESTIONABLE | {"ok", "interpolated", "model", "jerlov_original",
                           "pure_seawater"}


def _read(name: str) -> list[dict[str, str]]:
    path = resources.files("jerlov.data").joinpath(name)
    # typeshed's Traversable.open does not list newline=, though the call
    # passes it on to the text wrapper, as the csv module asks.
    with path.open("r", encoding="utf-8",  # type: ignore[call-overload]
                   newline="") as handle:
        return list(csv.DictReader(handle))


@lru_cache(maxsize=None)
def _rows(name: str) -> tuple[dict[str, str], ...]:
    return tuple(_read(name))


def _to_float(text: str) -> float:
    return float(text) if text.strip() else float("nan")


@lru_cache(maxsize=None)
def spectrum(
    filename: str,
    water_type: str,
    quantity: str | None,
    value_column: str,
) -> tuple[np.ndarray, np.ndarray, tuple[str, ...]]:
    """Return ``(wavelengths, values, statuses)`` for one series.

    Rows whose value is empty are kept, with the value set to NaN, so that a
    gap in the published table stays visible instead of being interpolated
    across without comment.
    """
    wl: list[float] = []
    values: list[float] = []
    statuses: list[str] = []
    for row in _rows(filename):
        if row.get("water_type") != water_type:
            continue
        if quantity is not None and row.get("quantity") != quantity:
            continue
        wl.append(float(row["wavelength_nm"]))
        values.append(_to_float(row[value_column]))
        statuses.append(row.get("status", ""))
    if not wl:
        raise KeyError(
            f"no rows in {filename} for water_type={water_type!r}"
            + (f", quantity={quantity!r}" if quantity else "")
        )
    order = np.argsort(wl)
    return (
        _frozen(np.asarray(wl, dtype=float)[order]),
        _frozen(np.asarray(values, dtype=float)[order]),
        tuple(statuses[i] for i in order),
    )


@lru_cache(maxsize=None)
def notes(filename: str, water_type: str,
          quantity: str | None) -> dict[float, str]:
    """Map wavelength to the ``note`` column, for rows that carry one."""
    out: dict[float, str] = {}
    for row in _rows(filename):
        if row.get("water_type") != water_type:
            continue
        if quantity is not None and row.get("quantity") != quantity:
            continue
        note = row.get("note", "").strip()
        if note:
            out[float(row["wavelength_nm"])] = note
    return out


@lru_cache(maxsize=None)
def austin_model() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(wavelengths, M, Kw)`` from Austin & Petzold (1986)
    Table IV."""
    rows = _rows("austin1986_model.csv")
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    m = np.array([float(r["M_slope"]) for r in rows])
    kw = np.array([float(r["Kw_pure_seawater_per_m"]) for r in rows])
    order = np.argsort(wl)
    return _frozen(wl[order]), _frozen(m[order]), _frozen(kw[order])


@lru_cache(maxsize=None)
def austin_model_status() -> tuple[str, ...]:
    """The ``status`` of each row of :func:`austin_model`, in the same
    order."""
    rows = sorted(_rows("austin1986_model.csv"),
                  key=lambda r: float(r["wavelength_nm"]))
    return tuple(r["status"] for r in rows)


@lru_cache(maxsize=None)
def morel2001() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray,
                         tuple[str, ...]]:
    """Return ``(wavelengths, Kw, e, chi, statuses)`` from Morel &
    Maritorena (2001) Table 2."""
    rows = sorted(_rows("morel2001_kd.csv"),
                  key=lambda r: float(r["wavelength_nm"]))
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    kw = np.array([float(r["Kw_per_m"]) for r in rows])
    e = np.array([float(r["e_exponent"]) for r in rows])
    chi = np.array([float(r["chi_per_m"]) for r in rows])
    return (_frozen(wl), _frozen(kw), _frozen(e), _frozen(chi),
            tuple(r["status"] for r in rows))


@lru_cache(maxsize=None)
def morel1988() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(wavelengths, Kw, chi, e)`` from Morel (1988) Table 2."""
    rows = sorted(_rows("morel1988_kd.csv"),
                  key=lambda r: float(r["wavelength_nm"]))
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    kw = np.array([float(r["Kw_per_m"]) for r in rows])
    chi = np.array([float(r["chi_per_m"]) for r in rows])
    e = np.array([float(r["e_exponent"]) for r in rows])
    return _frozen(wl), _frozen(kw), _frozen(chi), _frozen(e)


@lru_cache(maxsize=None)
def bricaud1995() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(wavelengths, A, B)`` from Bricaud et al. (1995) Table 2."""
    rows = sorted(_rows("bricaud1995_aph.csv"),
                  key=lambda r: float(r["wavelength_nm"]))
    wl = np.array([float(r["wavelength_nm"]) for r in rows])
    a = np.array([float(r["A_m2_per_mg"]) for r in rows])
    b = np.array([float(r["B_exponent"]) for r in rows])
    return _frozen(wl), _frozen(a), _frozen(b)


@lru_cache(maxsize=None)
def gregg1990() -> tuple[np.ndarray, ...]:
    """Return ``(wavelengths, H0, a_ozone, a_water_vapour, a_oxygen)`` from
    Gregg and Carder (1990) Table 1: W m-2 nm-1 and cm-1."""
    rows = sorted(_rows("gregg1990_table1.csv"),
                  key=lambda r: float(r["wavelength_nm"]))
    columns = ("wavelength_nm", "H0_W_m2_nm", "a_ozone_per_cm",
               "a_water_vapour_per_cm", "a_oxygen_per_cm")
    return tuple(_frozen(np.array([float(r[c]) for r in rows]))
                 for c in columns)


@lru_cache(maxsize=None)
def b_from_c_ratio() -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Return ``(wavelengths, {statistic: ratio})`` from Smart (2007)
    Table 1."""
    rows = _rows("smart2007_b_from_c.csv")
    wl = sorted({float(r["wavelength_nm"]) for r in rows})
    out: dict[str, np.ndarray] = {}
    for stat in ("average", "min", "max"):
        by_wl = {
            float(r["wavelength_nm"]): float(r["b_minus_bw_over_c_minus_cw"])
            for r in rows
            if r["statistic"] == stat
        }
        out[stat] = _frozen(np.array([by_wl[w] for w in wl]))
    return _frozen(np.array(wl)), out


# -- what a public argument may be (DECISIONS.md section 126) ----------------

#: Parameters that take a name, not a number, whatever their annotation.
#: ``water`` and ``scattering`` take an object and say so themselves when
#: given a name; ``wind`` takes "flat" or a speed.
TEXT_PARAMETERS = frozenset({
    "source", "method", "colour_space", "text", "path", "types", "bound",
    "chromophore", "irradiance", "key", "material", "name", "panel",
    "quantities", "quantity", "raman_units", "scattering", "sky", "station",
    "surface_water_type",
    "surface_facets", "unit", "variable", "water", "water_type", "wind"})


def _refuse(value: Any, name: str, text_ok: bool, bool_ok: bool) -> None:
    """Refuse a bool or text where a number is meant, alone or inside an
    array, list, tuple or a dict's values. Other objects (a Water, a
    ScatteringFunction, ...) are left to the function."""
    if value is None:
        return
    if isinstance(value, (bool, np.bool_)):
        if not bool_ok:
            raise ValueError(f"{name} must be a number, not {value!r}: a "
                             "bool is not a quantity")
        return
    if isinstance(value, (str, bytes, np.str_, np.bytes_)):
        if not text_ok:
            raise ValueError(f"{name} must be a number or numbers, not the "
                             f"text {value!r}")
        return
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "b" and not bool_ok:
            raise ValueError(f"{name} must be numbers, not an array of "
                             "bools")
        if value.dtype.kind in "USa" and not text_ok:
            raise ValueError(f"{name} must be numbers, not an array of text")
        if value.dtype.kind == "O":
            for item in value.ravel():
                _refuse(item, name, text_ok, bool_ok)
        return
    if isinstance(value, (list, tuple)):
        for item in value:
            _refuse(item, name, text_ok, bool_ok)
        return
    if isinstance(value, dict):
        for item in value.values():
            _refuse(item, name, text_ok, bool_ok)


def checked(function: _F) -> _F:
    """Wrap a public function or method so that a bool or text given where
    a number is meant is refused with ValueError naming the parameter
    (DECISIONS.md section 126). Applied to every public name by
    ``jerlov/__init__.py``; idempotent."""
    if getattr(function, "_jerlov_checked", False):
        return function
    parameters = [p for p in inspect.signature(function).parameters.values()
                  if p.name not in ("self", "cls")]
    method = "self" in inspect.signature(function).parameters
    rules = {}
    for p in parameters:
        annotation = str(p.annotation)
        # A switch is annotated bool (clip, beta of visual_pigment_template,
        # include_sparse, include_non_types); bb_from_vsf's beta, a number,
        # is not.
        rules[p.name] = (p.name in TEXT_PARAMETERS or annotation == "str",
                         annotation == "bool")
    names = [p.name for p in parameters
             if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]

    @functools.wraps(function)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        given = args[1:] if method else args
        for i, value in enumerate(given):
            if i < len(names):
                _refuse(value, names[i], *rules[names[i]])
        for key, value in kwargs.items():
            text_ok, bool_ok = rules.get(key, (True, True))
            _refuse(value, key, text_ok, bool_ok)
        return function(*args, **kwargs)

    wrapper._jerlov_checked = True  # type: ignore[attr-defined]
    return wrapper  # type: ignore[return-value]


def check_public(namespace: dict, names: list[str]) -> None:
    """Apply :func:`checked` to every public function in ``names`` (in the
    package's namespace and in the module that defines it) and to every
    public method of every public class."""
    for name in names:
        obj = namespace[name]
        if inspect.isclass(obj):
            if issubclass(obj, BaseException):
                continue
            for attr, value in list(vars(obj).items()):
                if attr.startswith("_") or not inspect.isfunction(value):
                    continue
                setattr(obj, attr, checked(value))
        elif inspect.isfunction(obj):
            wrapped = checked(obj)
            namespace[name] = wrapped
            module = sys.modules.get(obj.__module__)
            if module is not None and getattr(module, name, None) is obj:
                setattr(module, name, wrapped)


_quadrature_lock = threading.Lock()


@lru_cache(maxsize=8)
def _rule(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return _frozen(t), _frozen(w)


def _leggauss(n):
    with _quadrature_lock:
        return _rule(n)
