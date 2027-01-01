"""Slanted sensor: how much brighter the water looks from the side than from
straight above.

For those who measure the reflectance of water from a boat or a tower. The
radiometer is tilted, usually by 40 degrees, and turned away from the sun, to
keep clear of the glint and of the boat's shadow. A model or a satellite's
product mostly looks straight down. This example computes how far the two
differ, by the radiance in any direction that
jerlov.discrete_ordinates_light_field gives (DECISIONS.md
sections 242 to 245).

    python examples/slanted_sensor.py

1. By the tilt, and by the heading from the sun.
2. At the usual 40 degrees, by the height of the sun.
3. By the water and the wavelength.
4. What else moves it: the particles' phase function, wind and the sky.
5. A heading at which the phase function hardly matters.
6. Against the slanted views of Lee et al. (2011).

Every number is the reflectance towards the sensor over the reflectance
straight down, just above the water, with the reflected sky already taken off.
The tilt is from the vertical, in the air. The heading is the way the sensor
looks: 0 towards the sun, 180 with the sun behind it. Under a minute in all.
"""

import dataclasses
import math

import numpy as np

import jerlov

WATER, WAVELENGTH = "III", 500.0
WATERS = ("IB", "III", "1C", "5C")
WAVELENGTHS = (412.0, 500.0, 650.0)
SALINITY, INDEX = 35.0, 1.34
SUN_ZENITH = 30.0
SUNS = (0.0, 15.0, 30.0, 45.0, 60.0, 75.0)
TILTS = (10.0, 20.0, 30.0, 40.0, 50.0, 60.0)
HEADINGS = (0.0, 45.0, 90.0, 135.0, 180.0)
#: The views used in the field: a tilt, and a heading from the sun.
TILT, USUAL = 40.0, (90.0, 135.0)
BACKSCATTER_RATIO = 0.018     # bbp / bp, a choice; part 4 changes it
OTHER_RATIOS = (0.010, 0.030)
STATIONS = ("AUTEC 8", "HAOCE 11", "NUC 2240")
STATION_SALINITY = 37.0       # of the water Petzold measured, a choice
WIND, SKY_SHARE = 5.0, 0.3
TURBID = (1.0, 10.0, 100.0)   # the particles' b of part 5, times this


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def layer(water, wavelength_nm, phase=None):
    """The Jerlov type as one layer, its particles by ``phase``."""
    if phase is None:
        phase = jerlov.mobley2002_fournier_forand(BACKSCATTER_RATIO)
    measured = isinstance(phase, jerlov.ScatteringFunction)
    w = jerlov.water(water)
    return jerlov.WaterLayer(
        top_m=0.0, a=float(w.a(wavelength_nm)), b=float(w.b(wavelength_nm)),
        pure_water_b=float(jerlov.pure_water_scattering(
            wavelength_nm, salinity_psu=SALINITY)),
        phase_function=phase, polarisation=None,
        station_salinity_psu=STATION_SALINITY if measured else None)


def solve(water=WATER, wavelength_nm=WAVELENGTH, sun=SUN_ZENITH, phase=None,
          wind="flat", sky_share=0.0, directions=32, more_particles=1.0):
    w = layer(water, wavelength_nm, phase)
    w = dataclasses.replace(w, b=w.pure_water_b + more_particles
                            * (w.b - w.pure_water_b))
    return jerlov.discrete_ordinates_light_field(
        [w], wavelength_nm,
        salinity_psu=SALINITY, cut_deg=1.0, refractive_index=INDEX,
        sun_zenith_deg=sun, sky_share=sky_share, depth_m=math.inf,
        bottom_albedo=None, depths_m=[0.0], directions=directions, wind=wind,
        surface_facets=None if wind == "flat" else "all")


def below(tilt):
    """The zenith angle at which light travels up through the water to a sensor
    of this tilt. A heading needs no turning round: light that travels
    away from the sun's side is seen by looking towards the sun."""
    return 180 - np.degrees(np.arcsin(np.sin(np.radians(tilt)) / INDEX))


def let_through(tilt):
    """The share of light a flat surface lets out of the water towards the
    tilt, by Fresnel's law."""
    i = np.radians(np.maximum(tilt, 1e-4))
    t = np.arcsin(np.sin(i) / INDEX)
    s = np.sin(i - t) / np.sin(i + t)
    p = np.tan(i - t) / np.tan(i + t)
    return 1 - (s ** 2 + p ** 2) / 2


def over_nadir(field, tilt, heading):
    """The reflectance towards the sensor over that straight down."""
    seen = field.radiance(below(np.asarray(tilt)), heading).radiance[0]
    return seen / field.lu[0] * let_through(tilt) / let_through(0.0)


def shape(field, angle_deg):
    """The volume scattering function of the layer solved, 1/m/sr: the water's
    and the particles', the latter from a measured function less the water in
    it."""
    w, p = field.layers[0], field.layers[0].phase_function
    pure = float(jerlov.pure_water_vsf(angle_deg, field.inputs[
        "wavelength_nm"], salinity_psu=SALINITY))
    if isinstance(p, jerlov.ScatteringFunction):
        nm = p.wavelength_nm
        own = float(p.vsf_at(angle_deg)) - float(jerlov.pure_water_vsf(
            angle_deg, nm, salinity_psu=STATION_SALINITY))
        own /= p.b - float(jerlov.pure_water_scattering(
            nm, salinity_psu=STATION_SALINITY))
    else:
        own = float(p.phase_function(angle_deg))
    return pure + (w.b - w.pure_water_b) * own


def turned(sun, tilt, heading):
    """The angle by which light of the sun is turned that is scattered once,
    towards the sensor, degrees, and the cosines of the two paths."""
    s, v = (math.asin(math.sin(math.radians(x)) / INDEX) for x in (sun, tilt))
    cosine = (-math.cos(s) * math.cos(v)
              + math.sin(s) * math.sin(v) * math.cos(math.radians(heading)))
    return math.degrees(math.acos(cosine)), math.cos(s), math.cos(v)


def once(field, sun, heading):
    """:func:`over_nadir` as it would be if light were scattered once."""
    angle, down, up = turned(sun, TILT, heading)
    nadir, _, _ = turned(sun, 0.0, 0.0)
    return (shape(field, angle) / shape(field, nadir) * (down + 1)
            / (down + up) * let_through(TILT) / let_through(0.0))


def percent(ratio):
    return " ".join(f"{100 * (v - 1):+6.1f}" for v in np.atleast_1d(ratio))


def tilt_part():
    rule("1. By the tilt and the heading")
    f = solve()
    out = over_nadir(f, np.array(TILTS)[:, None], np.array(HEADINGS))
    print(f"Type {WATER} at {WAVELENGTH:.0f} nm, the sun at {SUN_ZENITH:.0f} "
          "degrees from the vertical. How much brighter\nthan straight down, "
          "percent:")
    print("\n          heading from the sun\n  tilt  " + " ".join(
        f"{h:6.0f}" for h in HEADINGS))
    for tilt, row in zip(TILTS, out):
        print(f"  {tilt:4.0f}  {percent(row)}")
    print("Up to 20 degrees of tilt it is within 4 percent. At 40 the water "
          "is brighter\nwhichever way the sensor looks, most with the sun "
          "behind it.")
    return out


def sun_part():
    rule("2. By the height of the sun")
    print(f"The two views used in the field, a tilt of {TILT:.0f} degrees. "
          "Percent:")
    print("\n  sun, from the    heading\n  vertical       " + " ".join(
        f"{h:6.0f}" for h in USUAL))
    out = {}
    for sun in SUNS:
        out[sun] = over_nadir(solve(sun=sun), TILT, np.array(USUAL))
        print(f"  {sun:8.0f}       {percent(out[sun])}")
    print("The lower the sun, the more it matters, until it is very low. With "
          "the sun overhead\nno heading differs from another.")
    return out


def water_part():
    rule("3. By the water and the wavelength")
    print("The same two views, percent, with the sun at 30 and at 60 degrees:")
    print("\n                   sun at 30        sun at 60\n"
          "                    90    135       90    135")
    out = {}
    cases = [(w, WAVELENGTH) for w in WATERS] + [
        (WATER, wl) for wl in WAVELENGTHS if wl != WAVELENGTH]
    for water, wl in cases:
        out[water, wl] = np.array([over_nadir(
            solve(water, wl, sun), TILT, np.array(USUAL))
            for sun in (30.0, 60.0)])
        print(f"  {water:>3}, {wl:.0f} nm   " + "   ".join(
            percent(v) for v in out[water, wl]))
    every = np.array(list(out.values()))
    spread = np.ptp(every, axis=0)
    print("From the clearest type here to the most turbid, and from violet to "
          "red, the view\nat 135 degrees changes by "
          f"{100 * spread[0, 1]:.1f} percent of the reflectance with the sun "
          f"at 30, and the\none at 90 by {100 * spread[0, 0]:.1f}.")
    # the ratio's own derivatives: those of the radiance less those of Lu
    f = solve()
    w = f.layers[0]
    slopes = {}
    for heading in USUAL:
        one = f.sensitivity(("radiance", 0, float(below(TILT)), heading))
        two = f.sensitivity(("lu", 0))
        slopes[heading] = tuple(
            float(x[0] / one.value - y[0] / two.value) * by for x, y, by in (
                (one.by_a, two.by_a, w.a),
                (one.by_particle_b, two.by_particle_b, w.b - w.pure_water_b)))
    print("One percent more of a changes the two by "
          f"{slopes[90.0][0]:+.3f} and {slopes[135.0][0]:+.3f} percent, one "
          f"of the\nparticles' b by {slopes[90.0][1]:+.3f} and "
          f"{slopes[135.0][1]:+.3f}. a and b need not be known well to\n"
          "correct for the view.")
    return out, spread, slopes


def rest_part():
    rule("4. What else moves it")
    print("The same, type III at 500 nm, with one thing changed:")
    print("\n                           sun at 30        sun at 60\n"
          "                            90    135       90    135")
    cases = {"as before": {}}
    for ratio in OTHER_RATIOS:
        cases[f"bbp / bp {ratio:.3f}"] = dict(
            phase=jerlov.mobley2002_fournier_forand(ratio))
    for station in STATIONS:
        cases[f"Petzold {station}"] = dict(
            phase=jerlov.petzold_scattering(station))
    cases[f"wind {WIND:g} m/s"] = dict(wind=WIND)
    cases[f"{100 * SKY_SHARE:.0f} % from the sky"] = dict(sky_share=SKY_SHARE)
    out = {}
    for name, change in cases.items():
        out[name] = np.array([over_nadir(
            solve(sun=sun, **change), TILT, np.array(USUAL))
            for sun in (30.0, 60.0)])
        print(f"  {name:<21} " + "   ".join(percent(v) for v in out[name]))
    base = out["as before"]
    wind = np.abs(out[f"wind {WIND:g} m/s"] - base).max()
    measured = np.array([out[f"Petzold {s}"] for s in STATIONS])
    print(f"Wind changes it by {100 * wind:.1f} percent at most. The phase "
          "function is another matter: with\nthe three that Petzold measured "
          "the view at 90 degrees, the sun at 30, gives from\n"
          f"{percent(measured[:, 0, 0].min()).strip()} to "
          f"{percent(measured[:, 0, 0].max()).strip()} percent.")
    sun = SUN_ZENITH
    nadir, side, back = (turned(sun, t, h)[0] for t, h in (
        (0.0, 0.0), (TILT, USUAL[0]), (TILT, USUAL[1])))
    print("\nMost of it is light scattered once. With the sun at "
          f"{sun:.0f} it was turned by {nadir:.0f} degrees\nto go straight up, "
          f"by {side:.0f} to reach the sensor at 90 and by {back:.0f} at 135. "
          "If light\nwere scattered once and no more, percent, and in full:")
    print("\n                           at 90            at 135\n"
          "                         once   full       once   full")
    single = {}
    for name in ("as before", *(f"Petzold {s}" for s in STATIONS)):
        f = solve(sun=sun, **cases[name])
        single[name] = [once(f, sun, h) for h in USUAL]
        print(f"  {name:<18} " + "    ".join(
            percent([single[name][k], out[name][0, k]]) for k in (0, 1)))
    print("At 90 the function comes in by its ratio between "
          f"{side:.0f} and {nadir:.0f} degrees, and two of\nPetzold's three "
          f"rise steeply there. At 135 the angle is within {back - nadir:.0f} "
          "degrees of that of the\nview straight down, and little is left but "
          "the geometry: the slanted path gathers\nmore light.")
    return out, single, (nadir, side, back)


def equal_heading(sun, tilt):
    """The heading at which light scattered once has turned by the same angle
    to the sensor as to go straight up, degrees; None if there is none."""
    s, v = (math.asin(math.sin(math.radians(x)) / INDEX) for x in (sun, tilt))
    cosine = math.tan(v / 2) / math.tan(s) if s else math.inf
    return None if cosine > 1 else math.degrees(math.acos(-cosine))


def sky_heading(sun, tilt, angle_deg=135.0):
    """The heading at which the sun's light turns by ``angle_deg`` above the
    water, were it scattered towards the sensor there, degrees: about 135
    is where Harmel (2023) finds the least doubt in the sky's reflection. None
    if there is none."""
    s, v = math.radians(sun), math.radians(tilt)
    across = math.sin(s) * math.sin(v)
    top = math.cos(math.radians(angle_deg)) + math.cos(s) * math.cos(v)
    return None if abs(top) > across else math.degrees(math.acos(top / across))


def where_they_meet(tilt):
    """The sun's zenith angle at which the two headings are the same."""
    low, high = 30.0, 75.0
    while high - low > 1e-6:
        mid = (low + high) / 2
        if equal_heading(mid, tilt) > sky_heading(mid, tilt):
            low = mid
        else:
            high = mid
    return low


def heading_part():
    rule("5. A heading at which it hardly matters")
    print("So turn the sensor until the two angles are the same. With s and v "
          "the angles from\nthe vertical in the water of the sun's light and "
          "of the light seen, that is where\n"
          "    cos(heading) = -tan(v / 2) / tan(s).\n"
          "At a tilt of 40 degrees, for the phase function used so far and "
          "Petzold's three, in\nthe same order as above, percent. The last column is another "
          "heading, for below:")
    print("\n   sun  heading                                    sky")
    functions = [None, *(jerlov.petzold_scattering(s) for s in STATIONS)]
    out = {}
    for sun in (30.0, 45.0, 60.0, 75.0):
        heading = equal_heading(sun, TILT)
        out[sun] = heading, np.array([
            over_nadir(solve(sun=sun, phase=p), TILT,
                       np.array([heading, *USUAL])) for p in functions])
        print(f"  {sun:4.0f}  {heading:7.0f}   {percent(out[sun][1][:, 0])}"
              f"   {sky_heading(sun, TILT):5.0f}")
    here, *usual = (max(np.ptp(v[:, k]) for _, v in out.values())
                    for k in range(3))
    lowest = math.degrees(math.asin(INDEX * math.sin(math.asin(
        math.sin(math.radians(TILT)) / INDEX) / 2)))
    print(f"They differ by {100 * here:.1f} percent at most, where at 90 "
          f"degrees they differ by up to {100 * usual[0]:.0f}\nand at 135 by "
          f"up to {100 * usual[1]:.0f}. With the sun less than {lowest:.0f} "
          "degrees from the vertical there is no\nsuch heading. Whether the "
          "boat's shadow and the glint allow it is for you to see.")
    sky = np.array([over_nadir(solve(phase=p, sky_share=SKY_SHARE), TILT,
                               np.array([out[SUN_ZENITH][0], USUAL[0]]))
                    for p in functions])
    sky = np.ptp(sky, axis=0)
    print(f"That is for the sun alone. With {100 * SKY_SHARE:.0f} percent of "
          f"the light from the sky and the sun at {SUN_ZENITH:.0f}\nthey "
          f"differ by {100 * sky[0]:.1f} percent at that heading, and by "
          f"{100 * sky[1]:.1f} at 90.")
    thick = {}
    for times in TURBID:
        seen = []
        for sun in (30.0, 60.0):
            to = np.array([out[sun][0], *USUAL])
            fields = [solve(sun=sun, phase=p, more_particles=times,
                            directions=16) for p in functions]
            seen.append(np.ptp([over_nadir(g, TILT, to) for g in fields],
                               axis=0))
        w = fields[0].layers[0]
        thick[times] = w.b / w.a, np.max(seen, axis=0)
    print("\nIn water with more particles the light is scattered more often, "
          "and the angle counts\nfor less. By how much the four differ at "
          "most, the sun at 30 and at 60, percent:")
    print("\n  b / a   this heading     90    135")
    for ratio, v in thick.values():
        print(f"  {ratio:5.1f}   {100 * v[0]:12.1f}  {100 * v[1]:5.1f}  "
              f"{100 * v[2]:5.1f}")
    meet = where_they_meet(TILT)
    print("\nThe idea is not new: that views of one scattering angle in the "
          "water can stand for\none another is in the models of He et al. "
          "(2017) and Twardowski & Tonizzo (2018),\nboth after Zaneveld "
          "(1995). Harmel (2023) moves the heading with the sun for another\n"
          "reason, the doubt in the sky's reflection, least where the angle "
          "above the water is\nabout 135 degrees: the last column of the "
          "first table. That heading grows as the sun\nsinks and this one "
          f"shrinks. They meet with the sun at {meet:.0f}, at a heading of "
          f"{equal_heading(meet, TILT):.0f}.")
    return out, (here, *usual), lowest, sky, meet, thick


def lee_part():
    rule("6. Against Lee et al. (2011)")
    sets = jerlov.LEE2011_RRS_COEFFICIENTS
    f = solve(sun=0.0)
    w = f.layers[0]
    bbw = w.pure_water_b / 2
    bb = bbw + BACKSCATTER_RATIO * (w.b - w.pure_water_b)
    theirs = {k: float(jerlov.lee2011_rrs(w.a, bb, bb_water=bbw,
                                          coefficients=v))
              for k, v in sets.items()}
    print("Their coefficients, from HydroLight, for six slanted views. Each "
          "over their view\nstraight down with the sun overhead, and the same "
          "here:")
    print("\n  sun  tilt  heading    Lee et al.    here")
    out = {}
    for key in sets:
        if key == (0.0, 0.0, 0.0):
            continue
        sun, tilt, heading = key
        g = f if sun == 0 else solve(sun=sun)
        here = float(over_nadir(g, tilt, heading) * g.lu[0] / f.lu[0])
        out[key] = theirs[key] / theirs[0.0, 0.0, 0.0], here
        print(f"  {sun:3.0f}  {tilt:4.0f}  {heading:7.0f}    "
              f"{out[key][0]:10.3f}  {here:6.3f}")
    off = max(abs(here / lee - 1) for lee, here in out.values())
    print(f"The furthest apart are {100 * off:.1f} percent. Their phase "
          "function, sky and waves are not those\nused here.")
    return out, off


def closing():
    rule("Before you use any of this")
    print("- The numbers are for the light that leaves the water. A real "
          "sensor also sees the\n  sky and the sun reflected in the surface, "
          "more of it the more it is tilted; that\n  has to come off first "
          "(jerlov.rrs_from_above_water).")
    print("- The light leaves through a flat surface, in part 4 too, where the "
          "wind acts on\n  what is under water only.")
    print("- Deep water, alike from top to bottom; no polarisation and no "
          "Raman scattering;\n  the boat casts no shadow.")
    print(f"- Parts 1 to 3 and 6 take one shape for the particles' scattering, "
          f"bbp / bp {BACKSCATTER_RATIO:g}.\n  Part 4 shows that this choice "
          "matters more than the water does.")


def main():
    _banner()
    tilt = tilt_part()
    sun = sun_part()
    water, spread, slopes = water_part()
    rest, single, angles = rest_part()
    heading, spreads, lowest, sky, meet, thick = heading_part()
    lee, off = lee_part()
    closing()
    return dict(tilt=tilt, sun=sun, water=water, spread=spread, slopes=slopes,
                rest=rest, single=single, angles=angles,
                heading=heading, spreads=spreads, lowest=lowest, sky=sky, meet=meet,
                thick=thick, lee=lee,
                off=off)


if __name__ == "__main__":
    main()
