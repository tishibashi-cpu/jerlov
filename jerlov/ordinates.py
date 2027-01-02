"""A light field under water without noise, and what it answers to, by
discrete ordinates with an adjoint. DECISIONS.md sections 222 to 250.

The second of the package's two ways to compute a light field; the first is
the Monte Carlo of :mod:`jerlov.monte_carlo`, whose names and
:class:`WaterLayer` it takes. It solves the scalar equation for the mean over
azimuth, which is all that Ed, Eu, Eo, the radiance looking straight down, Kd
and rrs need, and for the radiance in other directions when asked (sections 240
and 241); and gives with one more solution the derivatives of any of them by
every coefficient. The method is in :mod:`jerlov._ordinates`.

Every choice that sets the result is a required argument; nothing is
defaulted (DECISIONS.md sections 138 and 236).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from . import _data
from . import _ordinates as _engine
from .monte_carlo import (_checked_stack, _checked_surface, _count, _frozen_f,
                          _kinds_of, _layer_list, _layers_inputs,
                          _left_out, _number, _water_phase)
from .water import MissingQuantityError

#: Slopes a side of the waves' facets, and with half the directions half.
_SLOPES = 320
#: Nearer the horizontal than this, degrees, no radiance is given.
_LEVEL_DEG = 0.1
_UNSCATTERED = ("the sun's own beam: light that has not been scattered since "
                "the surface let it in is not in the radiance")

_AT_DEPTH = ("ed", "eu", "e0", "lu", "mean_cosine", "eu_over_ed",
             "e0_over_ed")
_TOWARDS = ("radiance", "radiance_over_ed")
#: The inputs of an uncertainty that each layer has.
_BY_LAYER = ("a", "particle_b", "pure_water_b", "particle_backscatter_ratio")


def _quantity(quantity, depths):
    """(name, index, direction), the index None for rrs and the direction, a
    zenith angle and an azimuth, for a radiance alone."""
    if quantity == "rrs":
        return "rrs", None, None
    names = _AT_DEPTH + ("kd",)
    if (not isinstance(quantity, tuple) or not quantity
            or len(quantity) != (4 if quantity[0] in _TOWARDS else 2)
            or quantity[0] not in names + _TOWARDS):
        raise ValueError(
            "a quantity is 'rrs'; or a pair of one of "
            f"{', '.join(names)} and the index of the depth (for kd, of the "
            f"interval between depths); or one of {', '.join(_TOWARDS)} with "
            "the index of the depth, a zenith angle and an azimuth, not "
            f"{quantity!r}")
    name, index, *direction = quantity
    index = _count("the index of a quantity", index, 0)
    size = len(depths) - (name == "kd")
    if index >= size:
        raise ValueError(f"{name} has {size} value(s) here; there is no "
                         f"index {index}")
    return name, index, tuple(direction) or None


def _with_slopes(found, z, name, index):
    """A quantity and its slopes by Ed, Eu, E0 and Lu, from the results at
    ``z``, the first just below the surface and the rest ``depths_m``."""
    unit = np.eye(z.size)
    if name == "rrs":
        ed, lu = found["ed"][0], found["lu"][0]
        return lu / ed, {"lu": unit[0] / ed, "ed": -unit[0] * lu / ed ** 2}
    i = index + 1
    ed, eu, e0 = (found[q][i] for q in ("ed", "eu", "e0"))
    if name == "kd":
        after, step = found["ed"][i + 1], z[i + 1] - z[i]
        return (math.log(ed / after) / step,
                {"ed": (unit[i] / ed - unit[i + 1] / after) / step})
    if name == "mean_cosine":
        return (ed - eu) / e0, {"ed": unit[i] / e0, "eu": -unit[i] / e0,
                                "e0": -unit[i] * (ed - eu) / e0 ** 2}
    if name == "eu_over_ed":
        return eu / ed, {"eu": unit[i] / ed, "ed": -unit[i] * eu / ed ** 2}
    if name == "e0_over_ed":
        return e0 / ed, {"e0": unit[i] / ed, "ed": -unit[i] * e0 / ed ** 2}
    return found[name][i], {name: unit[i]}


def _derived(found, depths):
    """Every field of the result from Ed, Eu, E0 and Lu, the first of each
    just below the surface."""
    ed, eu, e0, lu = (found[q][1:] for q in ("ed", "eu", "e0", "lu"))
    with np.errstate(divide="ignore", invalid="ignore"):
        return dict(ed=ed, eu=eu, e0=e0, lu=lu,
                    kd=np.log(ed[:-1] / ed[1:]) / np.diff(depths),
                    mean_cosine=(ed - eu) / e0, eu_over_ed=eu / ed,
                    e0_over_ed=e0 / ed,
                    rrs=float(found["lu"][0] / found["ed"][0]))


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class LightFieldSensitivity:
    """What :meth:`DiscreteOrdinatesLightField.sensitivity` returns: the
    derivatives of one quantity, the arrays by layer from the top.

    ``by_a`` is by the layer's absorption; ``by_particle_b`` by the particles'
    scattering, the shape of their phase function and a held;
    ``by_pure_water_b`` by pure water's scattering; all in the quantity's unit
    times metres. ``by_bottom_albedo`` is None with no bottom.
    ``by_sky_share`` is None for an overcast, which has no sun to give a share
    to.

    ``by_particle_backscatter_ratio`` (since 1.49.0) is by the part of the
    particles' scattering that goes beyond 90 degrees, a and b held: the phase
    function beyond 90 degrees is scaled by one number and the rest by
    another, so each half keeps its shape. Waters whose ratio differs differ
    in shape too, and this does not see it: between Fournier-Forand functions
    it told 0.68 to 0.98 of the change of ln rrs, but 0.28 to 0.54 of that of
    ln Kd, and between Petzold's stations it can have the wrong sign
    (DECISIONS.md section 250).
    :meth:`DiscreteOrdinatesLightField.phase_sensitivity` does see it. It is
    nan where the function has nothing on one side of 90 degrees.
    """

    quantity: str | tuple
    value: float
    by_a: np.ndarray
    by_particle_b: np.ndarray
    by_pure_water_b: np.ndarray
    by_bottom_albedo: float | None
    by_sky_share: float | None
    by_particle_backscatter_ratio: np.ndarray

    def as_dict(self) -> dict[str, Any]:
        """The fields as plain lists and numbers."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            out[f.name] = (value.tolist() if isinstance(value, np.ndarray)
                           else value)
        return out


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class PhaseFunctionSensitivity:
    """What :meth:`DiscreteOrdinatesLightField.phase_sensitivity` returns.

    The arrays have a row for each layer from the top and a column for each
    range of the scattering angle between consecutive ``edges_deg``.

    ``by_vsf`` is the change of the quantity for a change of the logarithm of
    the particles' volume scattering function in that range, so a hundredth of
    it is what 1 percent more there does; a is held and b follows. With
    ``by_shape`` b is held as well, the whole function scaled back to it: what
    an error of the shape alone does. ``share`` is the part of the particles' b
    that is scattered into the range.

    ``by_vsf_error`` is the change of ``by_vsf`` from a solution with half the
    directions and, with waves, half the slopes, as every ``*_error`` of
    :class:`DiscreteOrdinatesLightField`.
    """

    quantity: str | tuple
    value: float
    edges_deg: np.ndarray
    by_vsf: np.ndarray
    by_vsf_error: np.ndarray
    by_shape: np.ndarray
    share: np.ndarray

    def as_dict(self) -> dict[str, Any]:
        """The fields as plain lists and numbers."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            out[f.name] = (value.tolist() if isinstance(value, np.ndarray)
                           else value)
        return out


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class LightFieldUncertainty:
    """What :meth:`DiscreteOrdinatesLightField.uncertainty` returns.

    ``deviation`` is the standard deviation of each quantity, or of its
    logarithm where ``logarithms`` is True; ``correlation`` the quantities'
    with one another; and ``parts``, a row for each quantity and a column for
    each input, the deviation that input alone would give. To first order.
    """

    quantities: tuple
    inputs: tuple
    values: np.ndarray
    logarithms: bool
    deviation: np.ndarray
    correlation: np.ndarray
    parts: np.ndarray

    def as_dict(self) -> dict[str, Any]:
        """The fields as plain lists and numbers."""
        return dict(quantities=list(self.quantities),
                    inputs=list(self.inputs), values=self.values.tolist(),
                    logarithms=self.logarithms,
                    deviation=self.deviation.tolist(),
                    correlation=self.correlation.tolist(),
                    parts=self.parts.tolist())


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class DiscreteOrdinatesRadiance:
    """What :meth:`DiscreteOrdinatesLightField.radiance` returns.

    ``radiance``, per steradian and per unit planar irradiance just above the
    surface, has a row for each of ``depths_m`` and then the shape of
    ``zenith_deg`` and ``azimuth_deg``. A direction is that of travel: a
    zenith angle below 90 is light going down, above it light going up, and
    azimuth 0 is away from the sun. ``from_beam_deg`` is the angle in the
    water from the beam that a flat surface would let in, None under an
    overcast.

    ``radiance_error`` is the change from a solution with half the directions
    and, with waves, half the slopes, as every ``*_error`` of
    :class:`DiscreteOrdinatesLightField`. The sun's own beam is not in the
    radiance: light that has not been scattered since the surface let it in,
    flat or with waves, as in :func:`monte_carlo_light_field`.
    """

    depths_m: np.ndarray
    zenith_deg: np.ndarray
    azimuth_deg: np.ndarray
    from_beam_deg: np.ndarray | None
    radiance: np.ndarray
    radiance_error: np.ndarray
    inputs: dict
    left_out: tuple

    def as_dict(self) -> dict[str, Any]:
        """The values, their errors, the inputs and what was left out, as
        plain lists and numbers."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            out[f.name] = (value.tolist() if isinstance(value, np.ndarray)
                           else value)
        out.update(inputs=dict(self.inputs), left_out=list(self.left_out),
                   method="discrete ordinates, DECISIONS.md sections 240 "
                          "and 241")
        return out


@_data.compared_by_value
@dataclass(frozen=True, eq=False)
class DiscreteOrdinatesLightField:
    """What :func:`discrete_ordinates_light_field` returns.

    Everything is per unit planar irradiance just above the surface, by the
    names of :class:`MonteCarloLightField`: ``ed``, ``eu``, ``e0`` and
    ``lu``, the radiance seen looking straight down, at ``depths_m``;
    ``kd`` between consecutive depths; ``mean_cosine``, ``eu_over_ed`` and
    ``e0_over_ed``; and ``rrs``, Lu over Ed just below the surface.

    Each ``*_error`` is the absolute change of that value from a solution
    with half the directions and, with waves, half the slopes a side. It says
    how far the method has converged. It is not a standard error, and says
    nothing of the uncertainty of a and b, for which see :meth:`uncertainty`.

    The radiance in any other direction is asked of :meth:`radiance`.
    """

    depths_m: np.ndarray
    ed: np.ndarray
    ed_error: np.ndarray
    eu: np.ndarray
    eu_error: np.ndarray
    e0: np.ndarray
    e0_error: np.ndarray
    lu: np.ndarray
    lu_error: np.ndarray
    kd: np.ndarray
    kd_error: np.ndarray
    mean_cosine: np.ndarray
    mean_cosine_error: np.ndarray
    eu_over_ed: np.ndarray
    eu_over_ed_error: np.ndarray
    e0_over_ed: np.ndarray
    e0_over_ed_error: np.ndarray
    rrs: float
    rrs_error: float
    layers: tuple
    inputs: dict
    left_out: tuple

    def as_dict(self) -> dict[str, Any]:
        """The values, their errors, the inputs and what was left out, as
        plain lists and numbers."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            if f.name in ("layers", "inputs", "left_out"):
                continue
            out[f.name] = (value.tolist() if isinstance(value, np.ndarray)
                           else value)
        out.update(inputs=dict(self.inputs), left_out=list(self.left_out),
                   method="discrete ordinates, DECISIONS.md sections 236 "
                          "and 237")
        return out

    def radiance(self, zenith_deg, azimuth_deg, /
                 ) -> DiscreteOrdinatesRadiance:
        """The radiance at ``depths_m`` in directions other than straight up
        (DECISIONS.md sections 240 and 241, since 1.47.0).

        The directions are those of travel, in degrees, two numbers or arrays
        that broadcast together: ``zenith_deg`` from 0, straight down, to 180,
        straight up; ``azimuth_deg`` 0 away from the sun and 180 towards it,
        the two sides alike. So a sensor that looks down at 40 degrees from
        the vertical with the sun behind it sees the light of zenith 140 and
        azimuth 180.

        Refused with a ValueError: a direction within 0.1 degree of the
        horizontal, and one within 180 / ``directions`` degrees of the sun's
        beam in the water, 11.25 for 16 and 2.8 for 64, where this method does
        not hold; with waves, which spread the beam, within twice the root
        mean square of that spread more. To come closer take more directions
        or :func:`monte_carlo_layered_light_field`.

        One direction takes about half a second with 32 directions, and with
        waves five to eight the first time a wind is used; ask for several
        at once, which costs little more.
        """
        zenith, azimuth, beam = _towards(self.inputs, zenith_deg, azimuth_deg)
        given = self.layers, self.depths_m, self.inputs
        count = self.inputs["directions"]
        water, particles = _shapes(self.layers, self.inputs, count)
        value, other = (_solve(
            *given, n, slopes, water, particles, _engine.Radiance,
            cosine=np.cos(np.radians(zenith.ravel())),
            azimuth=np.radians(azimuth.ravel())).value[1:]
            for n, slopes in ((count, _SLOPES), (count // 2, _SLOPES // 2)))
        shape = (self.depths_m.size, *zenith.shape)
        return DiscreteOrdinatesRadiance(
            depths_m=self.depths_m, zenith_deg=_frozen_f(zenith),
            azimuth_deg=_frozen_f(azimuth),
            from_beam_deg=None if beam is None else _frozen_f(beam),
            radiance=_frozen_f(value.reshape(shape)),
            radiance_error=_frozen_f(np.abs(value - other).reshape(shape)),
            inputs=self.inputs,
            left_out=self.left_out if beam is None
            else (*self.left_out, _UNSCATTERED))

    def _gradients(self, quantities, directions, facets, water, particles):
        """The solution again, and for each quantity its value and the
        engine's derivatives."""
        wanted = [_quantity(q, self.depths_m) for q in quantities]
        given = (self.layers, self.depths_m, self.inputs, directions, facets)
        solution = _solve(*given, water, particles)
        found, z = solution.results(), solution.depths
        out = []
        for name, index, direction in wanted:
            if direction is None:
                value, slopes = _with_slopes(found, z, name, index)
                g = solution.gradient(slopes)
            else:
                zenith, azimuth, _ = _towards(self.inputs, *direction)
                if zenith.ndim:
                    raise ValueError("a quantity has one direction")
                seen = _solve(*given, water, particles, _engine.Radiance,
                              cosine=np.cos(np.radians(zenith.ravel())),
                              azimuth=np.radians(azimuth.ravel()), keep=True)
                here = np.eye(z.size)[index + 1]
                value, over = float(seen.value[index + 1, 0]), 1.0
                slopes = {}
                if name == "radiance_over_ed":
                    over = found["ed"][index + 1]
                    value = value / over
                    slopes = {"ed": -here * value / over}
                g = seen.gradient(slopes, here[:, None] / over)
            out.append((float(value), g))
        return out

    def _slopes(self, quantities):
        """For each quantity its value and derivatives (by layer by a, the
        particles' b and backscatter ratio, and pure water's b)."""
        directions = self.inputs["directions"]
        water, particles = _shapes(self.layers, self.inputs, directions)
        count = range(len(self.layers))
        halves = {id(p): (_engine.between(p, 0.0, math.pi / 2),
                          _engine.between(p, math.pi / 2, math.pi))
                  for p in particles}
        ratio, scattered = self._backscatter_ratio(), self._particle_b()
        out = []
        for value, g in self._gradients(quantities, directions, _SLOPES,
                                        water, particles):
            by_ratio = np.full(len(self.layers), math.nan)
            for k in count:
                if 0 < ratio[k] < 1:
                    ahead, back = (_engine.by_shape(g, k, x)
                                   for x in halves[id(particles[k])])
                    by_ratio[k] = scattered[k] * (
                        back / ratio[k] - ahead / (1 - ratio[k]))
            out.append((value, dict(
                a=g["a"],
                particle_b=np.array([_engine.by_shape(g, k, particles[k])
                                     for k in count]),
                pure_water_b=np.array([_engine.by_shape(g, k, water)
                                       for k in count]),
                particle_backscatter_ratio=by_ratio,
                bottom_albedo=g.get("albedo"),
                sky_share=(None if self.inputs["sun_zenith_deg"] is None
                           else g["sky_share"]))))
        return out

    def _particle_b(self):
        return np.array([x.b - x.pure_water_b for x in self.layers])

    def _shares(self, edges_deg):
        """The part of the particles' b in each range, by layer: what the
        table holds, and below ``cut_deg`` what goes straight on."""
        kind, kinds = _kinds_of(self.layers, self.inputs["cut_deg"])
        rows = []
        for p, _ in kinds:
            below = p["straight"] + (1 - p["straight"]) * p["cdf"]
            at = np.interp(np.radians(edges_deg), p["angles"], below,
                           left=0.0)
            rows.append(np.diff(at))
        return np.array([rows[k] for k in kind])

    def _backscatter_ratio(self):
        return self._shares(np.array([90.0, 180.0]))[:, 0]

    def phase_sensitivity(self, quantity: str | tuple, edges_deg, /
                          ) -> PhaseFunctionSensitivity:
        """Which scattering angles of the particles' phase function a quantity
        answers to (DECISIONS.md sections 249 and 250, since 1.49.0).

        ``quantity`` is one, as in :meth:`sensitivity`. ``edges_deg`` are the
        edges of the ranges of the scattering angle, degrees, two or more,
        increasing from 0 to 180; there is no default. An edge is 0 or not
        below ``cut_deg``: what is scattered by less than that goes straight
        on, and nothing is told apart there.

        With the sun and a flat surface the light scattered once from the beam
        into a view has turned by one angle, 180 degrees less the beam's in the
        water for rrs, and its share of the answer falls whole in the range
        that holds that angle. An edge close to it parts two ranges that the
        smallest change of the sun would fill the other way.

        For what an uncertain function does, multiply ``by_vsf``, or
        ``by_shape`` where b is known apart from it, by the deviations of the
        function's logarithm in the ranges, with their correlations.
        """
        _quantity(quantity, self.depths_m)
        edges = _edges(edges_deg, self.inputs["cut_deg"])
        directions = self.inputs["directions"]
        water, particles = _shapes(self.layers, self.inputs, directions)
        parts = {id(p): [_engine.between(p, low, high) for low, high in
                         zip(np.radians(edges[:-1]), np.radians(edges[1:]))]
                 for p in particles}
        b = self._particle_b()[:, None]
        made = []
        for n, facets in ((directions, _SLOPES),
                          (directions // 2, _SLOPES // 2)):
            ((value, g),) = self._gradients([quantity], n, facets, water,
                                            particles)
            made.append((value, b * np.array(
                [[_engine.by_shape(g, k, x) for x in parts[id(p)]]
                 for k, p in enumerate(particles)]), b * np.array(
                [[_engine.by_shape(g, k, p)]
                 for k, p in enumerate(particles)])))
        value, by, whole = made[0]
        share = self._shares(edges)
        return PhaseFunctionSensitivity(
            quantity, value, _frozen_f(edges), _frozen_f(by),
            _frozen_f(np.abs(by - made[1][1])),
            _frozen_f(by - share * whole), _frozen_f(share))

    def sensitivity(self, quantity: str | tuple, /
                    ) -> LightFieldSensitivity:
        """The derivatives of one quantity by every coefficient.

        ``quantity`` is ``"rrs"``, or a pair of a name and an index: ``("ed",
        0)`` is Ed at the first of ``depths_m``, and so for ``eu``, ``e0``,
        ``lu``, ``mean_cosine``, ``eu_over_ed`` and ``e0_over_ed``; ``("kd",
        0)`` is Kd between the first two; and ``("radiance", 0, 140.0,
        135.0)`` the radiance at the first depth towards a zenith angle and an
        azimuth, as :meth:`radiance` takes them, ``"radiance_over_ed"`` that
        over Ed at the same depth (both since 1.47.0).
        """
        ((value, by),) = self._slopes([quantity])
        return LightFieldSensitivity(
            quantity, value, _frozen_f(by["a"]), _frozen_f(by["particle_b"]),
            _frozen_f(by["pure_water_b"]), by["bottom_albedo"],
            by["sky_share"], _frozen_f(by["particle_backscatter_ratio"]))

    def uncertainty(self, quantities, /, *, deviations=None, correlation=None,
                    logarithms: bool = None,  # type: ignore[assignment]
                    ) -> LightFieldUncertainty:
        """What uncertain inputs do to one or several quantities, to first
        order (DECISIONS.md sections 232 and 233).

        Parameters
        ----------
        quantities:
            One, as in :meth:`sensitivity`, or a list of them.
        deviations:
            A dict of the inputs' standard deviations: the keys ``("a", k)``,
            ``("particle_b", k)``, ``("pure_water_b", k)`` and, since 1.49.0,
            ``("particle_backscatter_ratio", k)`` for layer k from 0,
            ``"bottom_albedo"`` and ``"sky_share"``. An input left out is
            taken as known. The ratio is changed with each half of the phase
            function keeping its shape (see :class:`LightFieldSensitivity`).
        correlation:
            The matrix of the inputs' correlations, in the order of
            ``deviations``. There is no default: a and b measured in the same
            waters go together, and only who measured them knows how much.
        logarithms:
            Whether the deviations are those of the inputs' logarithms, and
            so the result's of the quantities' logarithms. rrs goes about as
            b / a, and taken in a and b themselves its deviation comes out too
            small where theirs pass about a tenth; in the logarithms it
            holds (DECISIONS.md section 233).

        The derivatives are those at this result's a and b. With
        ``logarithms`` let those be the geometric means.
        """
        if isinstance(quantities, list):
            names = tuple(quantities)
        else:
            names = (quantities,)
        if not names:
            raise ValueError("quantities must name at least one")
        for q in names:
            _quantity(q, self.depths_m)
        inputs, sigma = self._deviations(deviations)
        r = _correlations(correlation, sigma.size)
        if logarithms is None:
            raise MissingQuantityError(
                "logarithms is required: whether the deviations are of the "
                "inputs or of their logarithms; there is no default")
        if not isinstance(logarithms, (bool, np.bool_)):
            raise TypeError(f"logarithms must be True or False, not "
                            f"{logarithms!r}")
        found = self._slopes(names)
        values = np.array([v for v, _ in found])
        slopes = np.array([[by[k] if isinstance(k, str) else by[k[0]][k[1]]
                            for k in inputs] for _, by in found])
        if logarithms:
            at = np.array([self._input(k) for k in inputs])
            if np.any(at <= 0):
                zero = inputs[int(np.argmin(at))]
                raise ValueError(f"{zero!r} is 0 here and has no logarithm")
            slopes = slopes * at / values[:, None]
        each = slopes * sigma
        covariance = each @ r @ each.T
        deviation = np.sqrt(np.clip(np.diag(covariance), 0.0, None))
        with np.errstate(divide="ignore", invalid="ignore"):
            between = covariance / np.outer(deviation, deviation)
        return LightFieldUncertainty(
            names, inputs, _frozen_f(values), bool(logarithms),
            _frozen_f(deviation), _frozen_f(between), _frozen_f(np.abs(each)))

    def _input(self, key):
        if isinstance(key, str):
            return self.inputs[key]
        name, k = key
        layer = self.layers[k]
        if name == "particle_b":
            return layer.b - layer.pure_water_b
        if name == "particle_backscatter_ratio":
            return self._backscatter_ratio()[k]
        return getattr(layer, name)

    def _deviations(self, deviations):
        if deviations is None:
            raise MissingQuantityError("deviations is required; there is no "
                                       "default")
        if not isinstance(deviations, dict) or not deviations:
            raise TypeError("deviations must be a dict of the inputs' "
                            "standard deviations, at least one")
        for key in deviations:
            known = (isinstance(key, tuple) and len(key) == 2
                     and key[0] in _BY_LAYER
                     and isinstance(key[1], (int, np.integer))
                     and not isinstance(key[1], bool)
                     and 0 <= key[1] < len(self.layers))
            if key == "bottom_albedo":
                known = self.inputs["bottom_albedo"] is not None
            elif key == "sky_share":
                known = self.inputs["sun_zenith_deg"] is not None
            if not known:
                raise ValueError(
                    f"{key!r} is not an input of this light field: they are "
                    "('a', k), ('particle_b', k), ('pure_water_b', k) and "
                    "('particle_backscatter_ratio', k) for k below "
                    f"{len(self.layers)}, 'bottom_albedo' with a bottom and "
                    "'sky_share' with a sun")
        sigma = np.array([_number(f"the deviation of {k!r}", v, low=0.0)
                          for k, v in deviations.items()])
        return tuple(deviations), sigma


def _correlations(correlation, size):
    if correlation is None:
        raise MissingQuantityError(
            "correlation is required: how the inputs go together, which only "
            "who measured them knows (DECISIONS.md section 26); for inputs "
            "known to be independent pass numpy.eye(n)")
    r = np.array(correlation, dtype=float)
    if r.shape != (size, size):
        raise ValueError(f"correlation must be {size} by {size}, in the "
                         "order of deviations")
    if not np.all(np.isfinite(r)) or not (
            np.allclose(r, r.T, rtol=0, atol=1e-9)
            and np.allclose(np.diag(r), 1, rtol=0, atol=1e-9)
            and np.linalg.eigvalsh(r).min() > -1e-9):
        raise ValueError("correlation must be a correlation matrix: "
                         "symmetric, 1 on the diagonal and with no negative "
                         "eigenvalue")
    return r


def _edges(edges_deg, cut_deg):
    """The edges of the ranges of the scattering angle, checked."""
    if edges_deg is None:
        raise MissingQuantityError("edges_deg is required: the ranges of the "
                                   "scattering angle; there is no default")
    edges = _angles("edges_deg", edges_deg, 180.0)
    if edges.ndim != 1 or edges.size < 2 or np.any(np.diff(edges) <= 0):
        raise ValueError("edges_deg must be two or more angles that increase")
    if np.any((edges > 0) & (edges < cut_deg)):
        raise ValueError(
            f"an edge must be 0 or not below cut_deg, {cut_deg:g} degrees: "
            "what is scattered by less goes straight on, and nothing is told "
            "apart there")
    return edges


def _shapes(layers, inputs, directions):
    """Pure water's shape and each layer's particles'."""
    size = 2 * directions
    w = _water_phase(inputs["wavelength_nm"], inputs["salinity_psu"])
    water = _engine.Shape(w["angles"], w["per_sr"], size)
    kind, kinds = _kinds_of(layers, inputs["cut_deg"])
    made = [_engine.Shape(p["angles"], p["per_sr"], size) for p, _ in kinds]
    return water, [made[k] for k in kind]


def _surface(inputs, directions, slopes):
    if inputs["wind"] == "flat":
        return None
    _, variance = _checked_surface(inputs["wind"], inputs["surface_facets"])
    return _engine.waves(variance, inputs["surface_facets"],
                         inputs["refractive_index"], directions, slopes)


def _solve(layers, depths, inputs, directions, slopes, water, particles,
           what=_engine.Solution, **more):
    sun = inputs["sun_zenith_deg"]
    tops = np.array([x.top_m for x in layers] + [inputs["depth_m"]])
    stack = [(float(h), x.a, _engine.Scattering(
        (x.pure_water_b, water), (x.b - x.pure_water_b, p)))
        for h, x, p in zip(np.diff(tops), layers, particles)]
    try:
        return what(
            stack, None if sun is None else math.cos(math.radians(sun)),
            inputs["sky_share"], inputs["refractive_index"],
            np.concatenate([[0.0], depths]), inputs["bottom_albedo"],
            directions, _surface(inputs, directions, slopes), **more)
    except (RuntimeError, np.linalg.LinAlgError) as error:
        raise RuntimeError(
            f"the method did not hold for this water ({error}); try another "
            "number of directions, or monte_carlo_layered_light_field"
        ) from None


def _angles(name, value, high):
    if value is None:
        raise MissingQuantityError(f"{name} is required; there is no default")
    x = np.asarray(value)
    if x.dtype.kind not in "iuf":
        raise TypeError(f"{name} must be a number or an array of numbers, "
                        f"not {value!r}")
    x = x.astype(float)
    if x.size == 0 or not np.all(np.isfinite(x)):
        raise ValueError(f"{name} must be finite, at least one")
    if np.any(np.abs(x - high / 2) > high / 2):
        raise ValueError(f"{name} must be from 0 to {high:g} degrees")
    return x


def _limit(inputs, sun, flat):
    """How near the beam this method goes, degrees: the finest angle that the
    polynomials of so many directions carry, and what waves spread the beam by
    (DECISIONS.md section 240)."""
    surface = _surface(inputs, inputs["directions"], _SLOPES)
    spread = 0.0 if surface is None else surface.sun(sun).spread(flat)
    return 180 / inputs["directions"] + 2 * math.degrees(spread)


def _towards(inputs, zenith_deg, azimuth_deg):
    """The directions, broadcast together, and their angles from the beam;
    those that the method cannot do are refused."""
    zenith, azimuth = np.broadcast_arrays(
        _angles("zenith_deg", zenith_deg, 180.0),
        _angles("azimuth_deg", azimuth_deg, 360.0))
    if np.any(np.abs(zenith - 90) < _LEVEL_DEG):
        raise ValueError("no radiance is given within "
                         f"{_LEVEL_DEG:g} degree of the horizontal, a zenith "
                         "angle of 90")
    if inputs["sun_zenith_deg"] is None:
        return zenith, azimuth, None
    sun = math.cos(math.radians(inputs["sun_zenith_deg"]))
    flat = _engine.into_water(sun, inputs["refractive_index"])
    z = np.radians(zenith)
    beam = np.degrees(np.arccos(np.clip(
        np.cos(z) * flat + np.sin(z) * math.sqrt(1 - flat ** 2)
        * np.cos(np.radians(azimuth)), -1, 1)))
    directions, limit = inputs["directions"], _limit(inputs, sun, flat)
    waves = "" if inputs["wind"] == "flat" else " and these waves"
    if np.any(beam < limit):
        k = np.unravel_index(np.argmin(beam), beam.shape)
        raise ValueError(
            f"the direction of zenith {zenith[k]:g} and azimuth "
            f"{azimuth[k]:g} is {beam[k]:.1f} degrees from the sun's beam in "
            f"the water; with {directions} directions{waves} this method "
            f"holds from {limit:.1f} on. Take more directions, up to 64, or "
            "monte_carlo_layered_light_field")
    return zenith, azimuth, beam


def discrete_ordinates_light_field(layers, wavelength_nm, /, *,
                                   salinity_psu=None, cut_deg=None,
                                   refractive_index=None, sun_zenith_deg=...,
                                   sky_share=None, depth_m=None,
                                   bottom_albedo=..., depths_m=None,
                                   directions=None, wind=...,
                                   surface_facets=...
                                   ) -> DiscreteOrdinatesLightField:
    """The light field in water of homogeneous layers without noise, by
    discrete ordinates (DECISIONS.md sections 236 and 237, since 1.46.0).

    It gives Ed, Eu, Eo and the radiance looking straight down at
    ``depths_m``, Kd between them, the mean cosine, Eu / Ed, Eo / Ed and rrs
    just below the surface, each with the error of the method; the radiance in
    other directions (:meth:`DiscreteOrdinatesLightField.radiance`); the
    derivatives of any of them by every coefficient
    (:meth:`DiscreteOrdinatesLightField.sensitivity`); and what uncertain a
    and b do to them (:meth:`DiscreteOrdinatesLightField.uncertainty`).

    :func:`monte_carlo_layered_light_field` answers the same question by
    another method. Take that one for polarisation, for Raman scattering, for
    the radiance close to the sun's beam or for water that absorbs nothing, and
    take it beside this one to check either. This one has no noise and takes
    hundredths of a second (with waves about a second more the first time a
    wind is used), so small differences between two waters show.

    Every argument is required; nothing is defaulted, because each sets the
    result and none is fixed by a water type (DECISIONS.md sections 4, 138 and
    236). A missing one raises :class:`MissingQuantityError`.

    Parameters
    ----------
    layers:
        The :class:`WaterLayer` from the top down, as in
        :func:`monte_carlo_layered_light_field`; a list of one for
        homogeneous water. ``a`` must be above 0 and ``polarisation`` None.
    wavelength_nm, salinity_psu:
        They set pure water's phase function in every layer.
    cut_deg:
        The particles' scattering by less than this, degrees, goes straight
        on, as in :func:`monte_carlo_light_field`.
    refractive_index:
        Of the water against air, 1 to 1.5.
    sun_zenith_deg:
        The sun's zenith angle in air, 0 to below 90, or None for an overcast.
    sky_share:
        The share of the planar irradiance just above the surface that comes
        from a sky of uniform radiance, the rest from the sun: 0 for the sun
        alone; 1 for an overcast, and then ``sun_zenith_deg`` is None.
    depth_m, bottom_albedo:
        ``math.inf`` and None for no bottom, or the depth of a Lambertian
        bottom and its albedo.
    depths_m:
        Where the field is reported, increasing, from 0, just below the
        surface, to the bottom.
    directions:
        How many in each of the two ranges of the cosine that total
        reflection separates, up and down: an even number from 16 to 64. In
        600 waters drawn over what the arguments take, 32 with the sun and 64
        with a sky were within the errors stated in DECISIONS.md section 237;
        the ``*_error`` fields say how it is in yours.
    wind, surface_facets:
        As in :func:`monte_carlo_light_field`, both required: ``"flat"`` and
        None, or a speed in m/s at 12.5 m and ``"one"`` or ``"all"``.

    Returns
    -------
    :class:`DiscreteOrdinatesLightField`.

    Examples
    --------
    >>> import jerlov
    >>> water = jerlov.WaterLayer(
    ...     top_m=0.0, a=0.1, b=0.3, pure_water_b=0.003,
    ...     phase_function=jerlov.mobley2002_fournier_forand(0.0183),
    ...     station_salinity_psu=None, polarisation=None)
    >>> field = jerlov.discrete_ordinates_light_field(
    ...     [water], 500.0, salinity_psu=35.0, cut_deg=0.1,
    ...     refractive_index=1.34, sun_zenith_deg=30.0, sky_share=0.0,
    ...     depth_m=float("inf"), bottom_albedo=None, depths_m=[0.0, 10.0],
    ...     directions=32, wind="flat", surface_facets=None)
    >>> field.kd.round(4)
    array([0.1275])
    """
    layers = _layer_list(layers, "layers")
    for k, layer in enumerate(layers):
        if layer.polarisation is not None:
            raise ValueError(
                f"layers[{k}] has a polarisation matrix; this method solves "
                "the scalar equation, so it must be None (see "
                "monte_carlo_layered_light_field for the vector equation)")
        if layer.a == 0:
            raise ValueError(
                f"layers[{k}] has a = 0; this method needs some absorption "
                "in every layer")
    wavelength_nm = _number("wavelength_nm", wavelength_nm, low=0.0,
                            low_open=True)
    salinity_psu = _number("salinity_psu", salinity_psu, low=0.0, high=45.0)
    cut_deg = _number("cut_deg", cut_deg, low=0.0, low_open=True, high=10.0)
    refractive_index = _number("refractive_index", refractive_index, low=1.0,
                               high=1.5)
    if sun_zenith_deg is ...:
        raise MissingQuantityError(
            "sun_zenith_deg is required (None for an overcast sky); there is "
            "no default")
    sky_share = _number("sky_share", sky_share, low=0.0, high=1.0)
    if sun_zenith_deg is None:
        if sky_share != 1:
            raise ValueError("with no sun (sun_zenith_deg None) all the light "
                             f"is the sky's: sky_share must be 1, not "
                             f"{sky_share:g}")
    else:
        sun_zenith_deg = _number("sun_zenith_deg", sun_zenith_deg, low=0.0,
                                 high=90.0, high_open=True)
        if sky_share == 1:
            raise ValueError("with sky_share 1 there is no sun: "
                             "sun_zenith_deg must be None")
    depth_m, bottom_albedo = _bottom(depth_m, bottom_albedo)
    depths = _depths(depths_m, depth_m)
    directions = _count("directions", directions, 16)
    if directions > 64 or directions % 2:
        raise ValueError("directions must be an even number from 16 to 64, "
                         f"not {directions}")
    _checked_stack(layers, "layers", depth_m, cut_deg)
    wind, slope_variance = _checked_surface(wind, surface_facets)

    inputs: dict[str, Any] = dict(
        wavelength_nm=wavelength_nm, salinity_psu=salinity_psu,
        cut_deg=cut_deg, refractive_index=refractive_index,
        sun_zenith_deg=sun_zenith_deg, sky_share=sky_share, depth_m=depth_m,
        bottom_albedo=bottom_albedo, directions=directions, wind=wind,
        surface_facets=surface_facets)
    water, particles = _shapes(layers, inputs, directions)
    fine, coarse = (_solve(layers, depths, inputs, n, slopes, water,
                           particles)
                    for n, slopes in ((directions, _SLOPES),
                                      (directions // 2, _SLOPES // 2)))
    value, other = (_derived(s.results(), depths) for s in (fine, coarse))
    fields: dict[str, Any] = {}
    for name, v in value.items():
        with np.errstate(invalid="ignore"):
            error = np.abs(np.asarray(v) - np.asarray(other[name]))
        fields[name] = v if name == "rrs" else _frozen_f(v)
        fields[f"{name}_error"] = (float(error) if name == "rrs"
                                   else _frozen_f(error))
    kind, kinds = _kinds_of(layers, cut_deg)
    inputs["layers"] = _layers_inputs(layers, kind, kinds)
    return DiscreteOrdinatesLightField(
        depths_m=_frozen_f(depths), layers=layers, inputs=inputs,
        left_out=_left_out(slope_variance, surface_facets, None,
                           layered=True), **fields)


def _bottom(depth_m, bottom_albedo):
    if depth_m is None:
        raise MissingQuantityError("depth_m is required (math.inf for no "
                                   "bottom); there is no default")
    depth_m = float(depth_m)
    if math.isnan(depth_m) or depth_m <= 0:
        raise ValueError(f"depth_m must be above 0, not {depth_m:g}")
    if bottom_albedo is ...:
        raise MissingQuantityError("bottom_albedo is required (None with no "
                                   "bottom); there is no default")
    if math.isinf(depth_m):
        if bottom_albedo is not None:
            raise ValueError("bottom_albedo is for a bottom; with depth_m "
                             "infinite it must be None")
        return depth_m, None
    if bottom_albedo is None:
        raise MissingQuantityError("a bottom needs bottom_albedo, 0 to 1; "
                                   "there is no default")
    return depth_m, _number("bottom_albedo", bottom_albedo, low=0.0,
                            high=1.0)


def _depths(depths_m, depth_m):
    if depths_m is None:
        raise MissingQuantityError("depths_m is required; there is no "
                                   "default")
    depths = np.array(depths_m, dtype=float).ravel()
    if depths.size == 0 or not np.all(np.isfinite(depths)):
        raise ValueError("depths_m must be finite numbers, at least one")
    if np.any(np.diff(depths) <= 0):
        raise ValueError("depths_m must increase")
    if depths[0] < 0 or depths[-1] > depth_m:
        raise ValueError("depths_m must lie within the water, from 0 to "
                         "depth_m")
    return depths
