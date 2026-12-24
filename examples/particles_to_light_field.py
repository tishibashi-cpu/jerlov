"""From a size distribution of particles to the light in the water.

For those who count and size particles, with a Coulter counter, a LISST or
under a microscope, and want to know what they do to the light. The chain is
particles, their scattering by Mie theory (jerlov.mie_junge), a and b for the
volume of particles there is, and the light field
(jerlov.monte_carlo_light_field). DECISIONS.md section 204.

    python examples/particles_to_light_field.py

1. What a cubic centimetre of particles in a cubic metre of water (1 ppm by
   volume) absorbs and scatters: watery, organic-like particles and
   mineral-like ones, with many small particles or fewer.
2. The light in water with each: Kd and Eu / Ed.
3. Which sizes do the work: the share of scattering and of backscattering
   by particles smaller than a radius.
4. Particles that are not spheres: small flat mineral-like ones against
   spheres of the same volumes (jerlov.spheroid_junge).

At 550 nm. About a minute, most of it the last part.
"""

import math

import numpy as np

import jerlov

WAVELENGTH = 550.0
SALINITY = 35.0
WATER_INDEX = 1.34
SUN_ZENITH = 30.0
#: Index relative to the water. Round numbers, not measurements.
KINDS = {"organic-like": 1.05 + 0.0005j, "mineral-like": 1.15 + 0.0005j}
#: The number per unit radius goes as r to minus this.
SLOPES = (3.5, 4.0)
R_MIN, R_MAX = 0.05, 20.0     # micrometres
#: Upper radii for part 3.
R_CUTS = (0.5, 1.0, 5.0)
#: Part 4: small particles, where a spheroid takes seconds.
SMALL_R_MAX = 0.35
FLAT = 3.0                    # a / b, an oblate three times as wide as thick
PHOTONS, BATCHES, SEED = 4_000, 10, 20400
DEPTHS = (1.0, 2.0, 3.0, 4.0, 5.0)


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def mie(slope, index, r_max=R_MAX):
    return jerlov.mie_junge(
        WAVELENGTH, slope=slope, r_min_um=R_MIN, r_max_um=r_max,
        refractive_index=index, medium_refractive_index=WATER_INDEX)


def moment(power, slope, r_max):
    """The integral of r^power r^-slope from R_MIN to r_max."""
    p = power - slope + 1.0
    if abs(p) < 1e-12:
        return math.log(r_max / R_MIN)
    return (r_max ** p - R_MIN ** p) / p


def mean_volume(slope, r_max=R_MAX):
    """The volume of the law's average particle, cubic micrometres."""
    return 4.0 / 3.0 * math.pi * (moment(3, slope, r_max)
                                  / moment(0, slope, r_max))


def per_ppm(cross_section_um2, slope, r_max=R_MAX):
    """1/m for 1 ppm by volume. The number per cubic metre is 1e-6 over the
    mean volume in m3 (1e-18 per um3) and the cross section 1e-12 m2 per
    um2, so the powers of ten cancel."""
    return cross_section_um2 / mean_volume(slope, r_max)


def pure_water():
    return (float(jerlov.pure_water_absorption_table(WAVELENGTH,
                                                     source="pope1997")),
            float(jerlov.pure_water_scattering(WAVELENGTH,
                                               salinity_psu=SALINITY)))


def light(a, bp, particles, seed):
    """The light field with these particles' a and b added to pure water."""
    aw, bw = pure_water()
    return jerlov.monte_carlo_light_field(
        aw + a, bw + bp, WAVELENGTH, pure_water_b=bw, salinity_psu=SALINITY,
        phase_function=particles, cut_deg=1.0,
        refractive_index=WATER_INDEX, sun_zenith_deg=SUN_ZENITH,
        depth_m=math.inf, bottom_albedo=None, depths_m=DEPTHS, slab_m=0.5,
        zenith_step_deg=10.0, azimuth_step_deg=90.0, photons=PHOTONS,
        batches=BATCHES, seed=seed, wind="flat", surface_facets=None,
        polarisation=None)


def mean_kd(field):
    """Kd from the first depth to the last, and its standard error."""
    ed = np.asarray(field.batch_ed, dtype=float)
    kd = np.log(ed[:, 0] / ed[:, -1]) / (DEPTHS[-1] - DEPTHS[0])
    return float(kd.mean()), float(kd.std(ddof=1) / math.sqrt(len(kd)))


def coefficients_part():
    rule("1. What 1 ppm of particles does, per metre")
    print("Radii 0.05 to 20 um, numbers per unit radius as r^-slope:")
    print("  particles      slope   number per ml        a       b     "
          "bb/b")
    out = {}
    for kind, index in KINDS.items():
        for slope in SLOPES:
            m = mie(slope, index)
            a = per_ppm(m.absorption_cross_section_um2, slope)
            b = per_ppm(m.scattering_cross_section_um2, slope)
            # 1 ppm is 1e6 cubic micrometres in a millilitre
            number = 1e6 / mean_volume(slope)
            out[kind, slope] = dict(mie=m, a=a, b=b, number=number,
                                    ratio=float(m.backscatter_ratio))
            print(f"  {kind:13s}  {slope:.1f}   {number:14.1e}   {a:.4f}   "
                  f"{b:5.2f}   {m.backscatter_ratio:.4f}")
    print("The further their index is from the water's, the more the same "
          "volume scatters.\nA steeper law, with more of the volume in small "
          "particles, sends more of it\nback; of hard particles it also "
          "scatters more in all.")
    return out


def light_part(water):
    rule("2. The light in water with 1 ppm of each")
    print("  particles      slope       Kd, 1/m            Eu/Ed at 1 m")
    out = {}
    aw, _ = pure_water()
    for k, ((kind, slope), w) in enumerate(water.items()):
        f = light(w["a"], w["b"], w["mie"], SEED + 100 * k)
        kd, se = mean_kd(f)
        r, r_se = float(f.eu_over_ed[0]), float(f.eu_over_ed_se[0])
        net = np.asarray(f.ed) - np.asarray(f.eu)
        e0 = np.asarray(f.e0)
        absorbed = (aw + w["a"]) * float(e0[0] / 2 + e0[1:-1].sum()
                                         + e0[-1] / 2)
        balance = absorbed / float(net[0] - net[-1])
        out[kind, slope] = dict(field=f, kd=kd, kd_se=se, r=r, r_se=r_se,
                                balance=balance)
        print(f"  {kind:13s}  {slope:.1f}   {kd:.4f} +- {se:.4f}   "
              f"{r:.4f} +- {r_se:.4f}")
    print(f"Pure water alone absorbs {aw:.4f} per metre here. Eu/Ed follows "
          "bb, which is b times\nbb/b: the mineral-like water is brighter "
          "by far more than its b is larger.")
    return out


def sizes_part(water):
    rule("3. Which sizes do the work")
    slope = SLOPES[1]
    print(f"Slope {slope:g}; the share of the whole law's by particles below "
          "a radius:")
    out = {}
    for kind, index in KINDS.items():
        whole = water[kind, slope]["mie"]
        total = moment(0, slope, R_MAX)
        print(f"  {kind}")
        for cut in R_CUTS:
            part = mie(slope, index, cut)
            number = moment(0, slope, cut) / total
            b = number * (part.scattering_cross_section_um2
                          / whole.scattering_cross_section_um2)
            bb = b * part.backscatter_ratio / whole.backscatter_ratio
            volume = moment(3, slope, cut) / moment(3, slope, R_MAX)
            out[kind, cut] = dict(b=float(b), bb=float(bb), volume=volume)
            print(f"    below {cut:3.1f} um: {volume:4.0%} of the volume, "
                  f"{b:4.0%} of b, {bb:4.0%} of bb")
    print("Backscattering comes from smaller particles than scattering does. "
          "A counter that\nstarts at 1 um misses much of what sends light "
          "back.")
    return out


def shape_part():
    rule("4. Particles that are not spheres")
    slope, index = SLOPES[1], KINDS["mineral-like"]
    print(f"Mineral-like, radii {R_MIN:g} to {SMALL_R_MAX:g} um, slope "
          f"{slope:g}, 1 ppm: spheres, and flat spheroids\n{FLAT:g} times as "
          "wide as thick with the same volumes, turned every way:")
    shapes = {
        "spheres": mie(slope, index, SMALL_R_MAX),
        "flat": jerlov.spheroid_junge(
            WAVELENGTH, slope=slope, r_min_um=R_MIN, r_max_um=SMALL_R_MAX,
            aspect_ratio=FLAT, refractive_index=index,
            medium_refractive_index=WATER_INDEX)}
    out = {}
    for k, (name, s) in enumerate(shapes.items()):
        a = per_ppm(s.absorption_cross_section_um2, slope, SMALL_R_MAX)
        b = per_ppm(s.scattering_cross_section_um2, slope, SMALL_R_MAX)
        f = light(a, b, s, SEED + 1000 + 100 * k)
        kd, se = mean_kd(f)
        r, r_se = float(f.eu_over_ed[0]), float(f.eu_over_ed_se[0])
        out[name] = dict(a=a, b=b, ratio=float(s.backscatter_ratio), kd=kd,
                         kd_se=se, r=r, r_se=r_se)
        print(f"  {name:8s} b {b:.3f}   bb/b {s.backscatter_ratio:.4f}   Kd "
              f"{kd:.4f} +- {se:.4f}   Eu/Ed {r:.4f} +- {r_se:.4f}")
    flat, round_ = out["flat"], out["spheres"]
    print(f"Being flat changes b by {flat['b'] / round_['b'] - 1:+.0%}, Kd by "
          f"{flat['kd'] / round_['kd'] - 1:+.0%} and Eu/Ed by "
          f"{flat['r'] / round_['r'] - 1:+.0%}: less than an\nindex or a "
          "slope one has to guess.")
    return out


def assumptions_part():
    rule("What this assumed")
    print(f"""- Every particle homogeneous, of one index in each kind; the indices are
  round numbers for watery and for hard particles, not measurements, and
  the imaginary part is the same for both.
- Junge's law from {R_MIN:g} to {R_MAX:g} um with nothing outside. The lower end matters:
  the number of particles is mostly there.
- 1 ppm by volume is a cubic centimetre per cubic metre: some 2.6 g of
  mineral, at 2.6 g per cubic centimetre, which is turbid water.
- Pure water by Pope & Fry (1997); no dissolved coloured matter.
- The sun's beam alone, {SUN_ZENITH:g} degrees from the zenith, a flat surface, no
  bottom.""")


def main():
    _banner()
    water = coefficients_part()
    fields = light_part(water)
    sizes = sizes_part(water)
    shapes = shape_part()
    assumptions_part()
    return dict(water=water, light=fields, sizes=sizes, shapes=shapes)


if __name__ == "__main__":
    main()
