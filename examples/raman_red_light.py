"""Red light deep down: water makes its own, by Raman scattering.

For those who look at red under water: photographers, those who study
animals that see or fluoresce red, and those who measure light at depth.
Water absorbs the sun's red within some metres. But a small part of the
green light that goes deeper is scattered by the water molecules with a
loss of energy, Raman scattering, and comes out red. This example computes
both with jerlov.monte_carlo_raman_light_field (DECISIONS.md section 204).

    python examples/raman_red_light.py

1. The red at each depth: how much is the sun's and how much is Raman
   light, at 600 and 650 nm, and where the second overtakes the first.
2. How fast the red fades above and below that depth.
3. What the uncertainty of the Raman coefficient does.
4. The Raman light in what comes back up at the surface.

Clear water with 0.1 mg/m3 of chlorophyll, the sun 30 degrees from the
zenith, a flat surface; ten batches of 5000 photons, some seconds for each
wavelength.
"""

import math

import numpy as np

import jerlov

WAVELENGTHS = (600.0, 650.0)
DEPTHS = (1.0, 5.0, 10.0, 20.0, 30.0, 40.0, 60.0)
CHLOROPHYLL = 0.1            # mg/m3
BACKSCATTER_RATIO = 0.01     # bbp / bp, a choice
SALINITY = 35.0
SUN_ZENITH = 30.0
#: Water's main Raman band, 3400 per cm, as a shift in 1/nm.
SHIFT = 3.4e-4
#: b_r at 488 nm, 1/m, in units of energy, from three papers (DATA.md
#: section 56); the first is the one used.
RAMAN_B_488 = {"Marshall & Smith 1990": 2.6e-4, "Bartlett et al. 1998": 2.7e-4,
               "Desiderio 2000": 2.4e-4}
#: Bartlett et al.: b_r goes as the exciting wavelength to this power.
RAMAN_POWER = -5.5
RAMAN_DEPOLARISATION = 0.17
PHOTONS, BATCHES, SEED = 5_000, 10, 204
#: The sun's part is taken from the run while its relative standard error is
#: below this, and continued with its last Kd below.
TRUSTED = 0.05


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def water(wavelength):
    """(a, b, pure water's b), 1/m, at the example's chlorophyll."""
    aw = float(jerlov.pure_water_absorption_table(wavelength,
                                                  source="pope1997"))
    bw = float(jerlov.pure_water_scattering(wavelength,
                                            salinity_psu=SALINITY))
    aph = float(jerlov.bricaud1995_aph(wavelength,
                                       chlorophyll_mg_m3=CHLOROPHYLL))
    bbp = float(jerlov.morel2001_bbp(wavelength,
                                     chlorophyll_mg_m3=CHLOROPHYLL))
    return aw + aph, bw + bbp / BACKSCATTER_RATIO, bw


def sunlight():
    """Ed just above the surface by wavelength, a clear sky."""
    wl = np.arange(400, 701)
    above = jerlov.gregg1990_irradiance(
        wl, sun_zenith_deg=SUN_ZENITH, visibility_km=15.0, day_of_year=172,
        pressure_hpa=1013.25, air_mass_type=1, relative_humidity=80.0,
        precipitable_water_cm=1.5, wind_speed_24h=3.0, wind_speed=5.0,
        ozone_du=300.0).above
    return lambda x: float(np.interp(x, wl, np.asarray(above, dtype=float)))


def excitation(wavelength):
    """The wavelength whose Raman light falls at ``wavelength``, nm."""
    return 1.0 / (1.0 / wavelength + SHIFT)


def run(wavelength, sun, seed):
    a, b, bw = water(wavelength)
    from_nm = excitation(wavelength)
    ea, eb, ebw = water(from_nm)
    b_r = RAMAN_B_488["Marshall & Smith 1990"] * (from_nm / 488.0) ** RAMAN_POWER
    field = jerlov.monte_carlo_raman_light_field(
        a, b, wavelength, pure_water_b=bw, salinity_psu=SALINITY,
        phase_function=jerlov.mobley2002_fournier_forand(BACKSCATTER_RATIO),
        cut_deg=1.0, excitation_nm=from_nm, excitation_a=ea,
        excitation_b=eb, excitation_pure_water_b=ebw,
        excitation_ratio=sun(from_nm) / sun(wavelength), raman_b=b_r,
        raman_depolarisation=RAMAN_DEPOLARISATION, raman_units="energy",
        raman_in_absorption=False, refractive_index=1.34,
        sun_zenith_deg=SUN_ZENITH, depth_m=math.inf, bottom_albedo=None,
        depths_m=DEPTHS, slab_m=1.0, zenith_step_deg=10.0,
        azimuth_step_deg=90.0, photons=PHOTONS, batches=BATCHES, seed=seed,
        wind="flat", surface_facets=None, polarisation=None)
    return dict(field=field, a=a, excitation_nm=from_nm, excitation_a=ea,
                raman_b=b_r)


def sun_part(field):
    """The sun's Ed at every depth, and the first depth at which it is
    continued with its last well-determined Kd."""
    ed = np.asarray(field.sun.ed, dtype=float).copy()
    batches = np.asarray(field.sun.batch_ed, dtype=float)
    se = batches.std(axis=0, ddof=1) / math.sqrt(len(batches))
    good = np.array([e > 0 and s < TRUSTED * e for e, s in zip(ed, se)])
    last = len(ed) if good.all() else int(np.argmin(good))
    kd = math.log(ed[last - 2] / ed[last - 1]) / (DEPTHS[last - 1]
                                                  - DEPTHS[last - 2])
    for i in range(last, len(ed)):
        ed[i] = ed[i - 1] * math.exp(-kd * (DEPTHS[i] - DEPTHS[i - 1]))
    return ed, kd, (DEPTHS[last] if last < len(ed) else None)


def overtaking_depth(sun, raman):
    """Where the Raman Ed equals the sun's, both exponential between the
    depths of the run."""
    gap = np.log(np.asarray(raman)) - np.log(np.asarray(sun))
    i = int(np.argmax(gap > 0))
    return DEPTHS[i - 1] + (DEPTHS[i] - DEPTHS[i - 1]) * (
        -gap[i - 1] / (gap[i] - gap[i - 1]))


def depth_part():
    rule("1. Whose red is it?")
    print("Ed over Ed just above the surface at the same wavelength:")
    sun = sunlight()
    out = {}
    for k, wavelength in enumerate(WAVELENGTHS):
        r = run(wavelength, sun, SEED + 100 * k)
        f = r["field"]
        ed, kd, continued = sun_part(f)
        raman = np.asarray(f.raman_ed, dtype=float)
        share = raman / (ed + raman)
        r.update(sun=ed, sun_kd=kd, raman=raman, share=share,
                 continued=continued, overtakes=overtaking_depth(ed, raman))
        out[wavelength] = r
        print(f"\n  {wavelength:.0f} nm, where water absorbs {r['a']:.3f} per "
              f"metre; its Raman light comes from\n  {r['excitation_nm']:.0f} "
              f"nm, where it absorbs {r['excitation_a']:.3f}")
        print("  depth, m   the sun's     Raman   Raman's share")
        for i, z in enumerate(DEPTHS):
            star = "*" if continued is not None and z >= continued else " "
            print(f"  {z:8.0f}   {ed[i]:.2e}{star}  {raman[i]:.2e}   "
                  f"{share[i]:7.1%}")
        print(f"  Raman light overtakes the sun's at {r['overtakes']:.0f} m.")
    print("\n* continued from the depth above with the sun's last "
          "well-determined Kd: too few\n  of its photons get there to count.")
    return out


def fading_part(fields):
    rule("2. How fast the red fades")
    print("Kd of the red as a meter would find it, per metre:")
    out = {}
    for wavelength, r in fields.items():
        total = r["sun"] + r["raman"]
        shallow = math.log(total[0] / total[1]) / (DEPTHS[1] - DEPTHS[0])
        deep = math.log(total[-2] / total[-1]) / (DEPTHS[-1] - DEPTHS[-2])
        exciting = r["field"].excitation
        green = float(exciting.kd[-1])
        own = math.log(r["raman"][-2] / r["raman"][-1]) / (
            DEPTHS[-1] - DEPTHS[-2])
        out[wavelength] = dict(shallow=shallow, deep=deep, raman=own,
                               exciting=green)
        print(f"  {wavelength:.0f} nm: {shallow:.3f} from 1 to 5 m, "
              f"{deep:.3f} from 40 to 60 m. There the Raman part alone\n"
              f"          fades by {own:.3f}, and the light that makes it, "
              f"{r['excitation_nm']:.0f} nm, by {green:.3f}")
    print("Deep down the red is made near where it is seen, so it fades as "
          "the light that\nmakes it. A Kd measured there is not that of the "
          "red's own water: it is far below\nthe absorption at that "
          "wavelength, which sunlight's could not be. (At 600 nm the\nsun's "
          "part still counts at 40 m, and raises it.)")
    return out


def coefficient_part(fields):
    rule("3. The Raman coefficient")
    print("The Raman light is proportional to b_r, so the published values "
          "at 488 nm move\nit in step, and the depth where it overtakes the "
          "sun's hardly:")
    out = {}
    used = RAMAN_B_488["Marshall & Smith 1990"]
    for name, value in RAMAN_B_488.items():
        depths = {wl: overtaking_depth(r["sun"], r["raman"] * value / used)
                  for wl, r in fields.items()}
        out[name] = depths
        print(f"  {name:22s} {value:.1e} per m   " + "   ".join(
            f"{wl:.0f} nm: {z:.1f} m" for wl, z in depths.items()))
    return out


def surface_part(fields):
    rule("4. What comes back up")
    print("The light travelling straight up at 1 m, looked at from above:")
    out = {}
    for wavelength, r in fields.items():
        f = r["field"]
        sun, raman = float(f.sun.lu[0]), float(f.raman_lu[0])
        se = math.hypot(f.sun.lu_se[0] / sun, f.raman_lu_se[0] / raman)
        ratio = raman / sun
        out[wavelength] = dict(ratio=ratio, se=ratio * se)
        print(f"  {wavelength:.0f} nm: Raman light adds {ratio:.1%} (+- "
              f"{ratio * se:.1%}) to the sun's")
    print("At 1 m the Raman light is a small part of what goes down and a "
          "large part of\nwhat comes up, because clear water sends so little "
          "red back.")
    return out


def assumptions_part():
    rule("What this assumed")
    print(f"""- One homogeneous water, infinitely deep, under a flat surface and the sun's
  beam alone; {CHLOROPHYLL:g} mg/m3 of chlorophyll, pure water's absorption by Pope &
  Fry (1997), phytoplankton's by Bricaud et al. (1995), backscattering by
  Morel & Maritorena (2001) over a ratio of {BACKSCATTER_RATIO:g}, a choice. No dissolved
  coloured matter, which would take some of the exciting light.
- The Raman band as one line, 3400 per cm from the exciting wavelength; it
  is some tens of nanometres wide in the red.
- b_r {RAMAN_B_488['Marshall & Smith 1990']:.1e} per metre at 488 nm (Marshall & Smith 1990), going as the
  exciting wavelength to the {RAMAN_POWER:g} (Bartlett et al. 1998).
- No fluorescence. Chlorophyll's, around 685 nm, adds red of its own.
- The sunlight's spectrum by Gregg & Carder's (1990) clear sky.""")


def main():
    _banner()
    fields = depth_part()
    fading = fading_part(fields)
    coefficient = coefficient_part(fields)
    surface = surface_part(fields)
    assumptions_part()
    return dict(fields=fields, fading=fading, coefficient=coefficient,
                surface=surface)


if __name__ == "__main__":
    main()
