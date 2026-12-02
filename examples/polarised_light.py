"""Polarised light under water: how much, in which plane, and what the
scalar equation misses.

For those who look at the polarisation of underwater light: those who
study animals that see it, those who photograph through a polariser, and
divers. Light under water is partly polarised by scattering, most where it
is scattered through about a right angle, and the plane of polarisation is
set by where the light comes from. This example computes it with
jerlov.monte_carlo_light_field, which since 1.37.0 can carry the light as
Stokes vectors (DECISIONS.md sections 149 to 152).

    python examples/polarised_light.py

1. Looking horizontally at 5 m, the sun 40 degrees from the zenith, in a
   clear water and a turbid one: the degree of linear polarisation, and
   the angle of the plane of polarisation from the vertical, by the
   direction one looks in, from towards the sun to away from it.
2. What a calculation that ignores polarisation (the scalar equation)
   misses in the same waters: Ed, Eu, the radiance looking straight down
   and rrs.
3. The caveat on the scattering matrix used here: Kokhanovsky's (2003)
   fit to Voss and Fry's (1984) measurements of sea water, which is the
   whole water's matrix, given as the particles' (DECISIONS.md section
   151). How much it counts pure water's polarisation twice in these two
   waters.

The particles' phase function is a Fournier-Forand (n = 1.10, mu = 3.8)
and the surface is flat; ten batches of 20 000 photons each, about a
minute in all. The numbers carry Monte Carlo noise of a few percent in
each cell.
"""

import math

import numpy as np

import jerlov

#: The waters: (label, a, b per metre), at WAVELENGTH, pure water inside b.
WATERS = (("clear", 0.03, 0.10), ("turbid", 0.3, 2.0))
WAVELENGTH = 480.0
SALINITY = 35.0
SUN_ZENITH = 40.0
DEPTH = 5.0
PHOTONS, BATCHES, SEED = 20_000, 10, 152
#: The radiance's cells: the horizontal line of sight is the band of
#: zeniths 80 to 100 degrees (two cells), azimuth every 30.
ZENITH_STEP, AZIMUTH_STEP = 10.0, 30.0


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def _phase_function():
    return jerlov.fournier_forand(refractive_index=1.10, junge_slope=3.8)


def _pure_water_b():
    return float(jerlov.pure_water_scattering(WAVELENGTH,
                                              salinity_psu=SALINITY))


def light_field(a, b, polarisation, seed):
    """The light field of one water (the package's Monte Carlo)."""
    return jerlov.monte_carlo_light_field(
        a, b, WAVELENGTH, pure_water_b=_pure_water_b(),
        salinity_psu=SALINITY, phase_function=_phase_function(),
        cut_deg=1.0, refractive_index=1.34, sun_zenith_deg=SUN_ZENITH,
        depth_m=math.inf, bottom_albedo=None, depths_m=[DEPTH], slab_m=2.0,
        zenith_step_deg=ZENITH_STEP, azimuth_step_deg=AZIMUTH_STEP,
        photons=PHOTONS, batches=BATCHES, seed=seed, wind="flat",
        polarisation=polarisation)


def horizontal(field):
    """The horizontal band (zenith 80 to 100 degrees of the light's
    direction) by azimuth: the degree of linear polarisation and the
    angle of the plane of polarisation from the vertical, degrees. The
    light's azimuth 0 is travelling away from the sun, so it is seen
    looking towards the sun's azimuth."""
    band = slice(int(80 / ZENITH_STEP), int(100 / ZENITH_STEP))
    i = field.radiance[0, band].sum(axis=0)
    q = field.radiance_q[0, band].sum(axis=0)
    u = field.radiance_u[0, band].sum(axis=0)
    dolp = np.hypot(q, u) / i
    # Q = I_par - I_perp with the axis in the vertical plane: the plane of
    # polarisation is at half the angle of (Q, U) from the vertical
    angle = 0.5 * np.degrees(np.arctan2(u, q))
    return dolp, angle


def polarisation_part(matrix):
    rule("1. Looking horizontally at 5 m: how polarised, and in which plane")
    print(f"The sun {SUN_ZENITH:g} degrees from the zenith; Kokhanovsky's "
          "matrix (part 3).\nLooking from towards the sun (0) to away from "
          "it (180), the degree of\nlinear polarisation and the angle of its "
          "plane from the vertical (90 is\nhorizontal):")
    out = {}
    edges = np.arange(0.0, 180.0, AZIMUTH_STEP)
    for k, (label, a, b) in enumerate(WATERS):
        field = light_field(a, b, matrix, SEED + 100 * k)
        dolp, angle = horizontal(field)
        out[label] = dict(field=field, dolp=dolp, angle=angle)
        print(f"\n  {label} water, a = {a:g} and b = {b:g} per metre")
        print("  from the sun, deg " + "".join(
            f"{f'{e:.0f}-{e + AZIMUTH_STEP:.0f}':>9s}" for e in edges))
        print("  polarisation      " + "".join(f"{x:>9.2f}" for x in dolp))
        print("  plane, deg        " + "".join(
            f"{abs(x):>9.0f}" for x in angle))
    clear, turbid = out["clear"]["dolp"], out["turbid"]["dolp"]
    best = int(np.argmax(clear))
    tilt = np.abs(out["clear"]["angle"])
    print(f"\nIn the clear water the light is most polarised, "
          f"{clear.max():.2f}, looking {edges[best]:.0f} to\n"
          f"{edges[best] + AZIMUTH_STEP:.0f} degrees from the sun; in the "
          f"turbid one at most {turbid.max():.2f}: light\nscattered many "
          f"times, at every angle, mixes the planes. The plane leans\n"
          f"towards the horizontal, {tilt.min():.0f} to {tilt.max():.0f} "
          "degrees from the vertical in the clear\nwater, most nearly "
          "horizontal looking towards the sun or away from it.")
    return out


def scalar_part(polarised):
    rule("2. What the scalar equation misses")
    print("The same waters with polarisation=None (other seeds), the vector "
          "result over\nthe scalar one at 5 m:")
    out = {}
    for k, (label, a, b) in enumerate(WATERS):
        vec = polarised[label]["field"]
        sca = light_field(a, b, None, SEED + 100 * k + 50)
        ratios = dict(ed=float(vec.ed[0] / sca.ed[0]),
                      eu=float(vec.eu[0] / sca.eu[0]),
                      lu=float(vec.lu[0] / sca.lu[0]),
                      rrs=float(vec.rrs / sca.rrs))
        out[label] = ratios
        print(f"  {label:7s} Ed {ratios['ed']:.3f}   Eu {ratios['eu']:.3f}   "
              f"radiance straight up {ratios['lu']:.3f}   rrs "
              f"{ratios['rrs']:.3f}")
    print("Ed hardly changes; the light coming up, which has been scattered "
          "back, is\nwhere the scalar equation is off, by a few percent.")
    return out


def caveat_part(matrix):
    rule("3. The matrix is the whole water's")
    p_matrix = float(matrix.ratios(np.radians(90.0))[0])
    vsf = np.asarray(jerlov.pure_water_vsf([0.0, 90.0], WAVELENGTH,
                                           salinity_psu=SALINITY))
    # pure water's vsf goes as 1 + p cos^2: its polarisation at 90 degrees
    p_water = -(float(vsf[0] / vsf[1]) - 1.0)
    ff = _phase_function()
    bw = _pure_water_b()
    out = {}
    print(f"Kokhanovsky's fit to Voss and Fry's sea water gives p12(90) = "
          f"{p_matrix:.2f},\nfor the water with its molecules; given as "
          f"the particles' matrix, the\npackage adds pure water's, "
          f"{p_water:.3f}, by pure water's share of the scattering:")
    for label, a, b in WATERS:
        water = float(vsf[1])            # pure water's vsf at 90, 1/(m sr)
        particles = (b - bw) * float(ff.phase_function(90.0))
        share = water / (water + particles)
        bulk = share * p_water + (1 - share) * p_matrix
        out[label] = dict(share=share, bulk=bulk)
        print(f"  {label:7s} pure water {100 * share:4.1f} percent of the "
              f"scattering at 90 degrees; p12(90) of\n          the water "
              f"as computed {bulk:.3f} against {p_matrix:.2f}")
    print("So in the clear water the light is a little too polarised near "
          "right angles;\nin the turbid one hardly at all. Voss and Fry "
          "did not publish their samples'\nshares of water and particles, "
          "so the package does not correct for it.")
    return dict(out, p_matrix=p_matrix, p_water=p_water)


def assumptions_part():
    rule("What this assumed")
    print("""- One homogeneous water, infinitely deep, under a flat surface; the
  sun's beam unpolarised above the surface (the sky's own polarisation is
  left out) and no sky light.
- The particles' phase function a Fournier-Forand (n = 1.10, mu = 3.8),
  their scattering by less than 1 degree taken to go straight on.
- Their scattering matrix Kokhanovsky's (2003) fit to Voss and Fry's
  (1984) sea water at 488 nm, used at 480 nm: the whole water's matrix,
  given as the particles' (part 3).
- Pure water's matrix the package's, with the depolarisation ratio 0.09
  its phase function takes; refractive index 1.34.
- Monte Carlo noise: ten batches of 20 000 photons, a few percent in each
  cell; the standard errors are in the result for anyone who wants them.""")


def main():
    _banner()
    matrix = jerlov.kokhanovsky2003_scattering_matrix()
    polarised = polarisation_part(matrix)
    scalar = scalar_part(polarised)
    caveat = caveat_part(matrix)
    assumptions_part()
    return dict(polarised=polarised, scalar=scalar, caveat=caveat)


if __name__ == "__main__":
    main()
