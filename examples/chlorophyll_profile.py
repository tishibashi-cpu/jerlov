"""A sea whose chlorophyll changes with depth, and the uniform sea it is
taken for.

For those who work with chlorophyll profiles from floats and ships, or with
chlorophyll from satellites. In much of the open ocean chlorophyll peaks some
tens of metres down. A satellite sees one reflectance and gives one
chlorophyll. This example computes the light in such a sea with
jerlov.monte_carlo_layered_light_field, finds the uniform sea that reflects
the same, and asks what that uniform sea gets wrong (DECISIONS.md section
204).

    python examples/chlorophyll_profile.py

1. How thin the layers must be: the same profile cut into layers of 20, 10
   and 5 m.
2. The uniform sea that reflects the same, for peaks at different depths,
   against the mean of the profile weighted by how much each depth shows.
3. The light that uniform sea puts at 100 m, against the true one.

The light is at 443 nm, blue, where chlorophyll changes the reflectance
most. The reflectance is Eu / Ed at 1 m. Ten batches of 4000 photons a run,
fourteen runs, about a minute in all.
"""

import math

import numpy as np

import jerlov

WAVELENGTH = 443.0
SALINITY = 35.0
SUN_ZENITH = 30.0
BACKSCATTER_RATIO = 0.01      # bbp / bp, a choice
#: The profile, mg/m3: a background and a Gaussian peak on it.
BACKGROUND, PEAK, SIGMA_M = 0.1, 1.5, 10.0
PEAK_DEPTHS = (10.0, 30.0, 50.0, 70.0)
#: The profile is cut into layers down to here; below is the background.
CUT_M = 120.0
THICKNESSES = (20.0, 10.0, 5.0)
#: The uniform seas a reflectance is looked up in, mg/m3.
UNIFORM = (0.07, 0.1, 0.2, 0.4, 0.8, 1.6)
DEPTHS = (1.0, 20.0, 40.0, 60.0, 80.0, 100.0)
PHOTONS, BATCHES, SEED = 4_000, 10, 2040


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def chlorophyll(depth_m, peak_depth_m):
    z = (np.asarray(depth_m, dtype=float) - peak_depth_m) / SIGMA_M
    return BACKGROUND + PEAK * np.exp(-0.5 * z * z)


def layer(top_m, c):
    """A layer whose a and b follow from its chlorophyll."""
    bw = float(jerlov.pure_water_scattering(WAVELENGTH,
                                            salinity_psu=SALINITY))
    a = float(jerlov.pure_water_absorption_table(WAVELENGTH,
                                                 source="pope1997"))
    a += float(jerlov.bricaud1995_aph(WAVELENGTH, chlorophyll_mg_m3=c))
    bbp = float(jerlov.morel2001_bbp(WAVELENGTH, chlorophyll_mg_m3=c))
    return jerlov.WaterLayer(
        top_m=top_m, a=a, b=bw + bbp / BACKSCATTER_RATIO, pure_water_b=bw,
        phase_function=jerlov.mobley2002_fournier_forand(BACKSCATTER_RATIO),
        station_salinity_psu=None, polarisation=None)


def cut(peak_depth_m, thickness_m):
    """The profile as layers, each with its mean chlorophyll."""
    layers = []
    for top in np.arange(0.0, CUT_M, thickness_m):
        z = top + (np.arange(50) + 0.5) * thickness_m / 50
        layers.append(layer(float(top),
                            float(chlorophyll(z, peak_depth_m).mean())))
    return layers + [layer(CUT_M, BACKGROUND)]


def run(layers, seed):
    return jerlov.monte_carlo_layered_light_field(
        layers, WAVELENGTH, salinity_psu=SALINITY, cut_deg=1.0,
        refractive_index=1.34, sun_zenith_deg=SUN_ZENITH, depth_m=math.inf,
        bottom_albedo=None, depths_m=DEPTHS, slab_m=1.0,
        zenith_step_deg=10.0, azimuth_step_deg=90.0, photons=PHOTONS,
        batches=BATCHES, seed=seed, wind="flat", surface_facets=None)


def reflectance(field):
    """Eu / Ed at 1 m and its standard error."""
    return float(field.eu_over_ed[0]), float(field.eu_over_ed_se[0])


def ed_error(field, i):
    batches = np.asarray(field.batch_ed, dtype=float)[:, i]
    return float(batches.std(ddof=1) / math.sqrt(len(batches)))


def layers_part():
    rule("1. How thin must the layers be?")
    peak = PEAK_DEPTHS[1]
    print(f"{BACKGROUND:g} mg/m3 with a peak of {PEAK:g} more at {peak:.0f} "
          f"m, {SIGMA_M:.0f} m wide (sigma), cut into layers:")
    out = {}
    for k, thickness in enumerate(THICKNESSES):
        layers = cut(peak, thickness)
        absorbed = sum(x.a for x in layers[:-1]) * thickness
        f = run(layers, SEED + 100 * k)
        r, se = reflectance(f)
        out[thickness] = dict(field=f, r=r, se=se, a_depth=absorbed,
                              ed40=(float(f.ed[2]), ed_error(f, 2)))
        print(f"  {thickness:3.0f} m   a summed over {CUT_M:.0f} m "
              f"{absorbed:.3f}   Eu/Ed {r:.4f} +- {se:.4f}   Ed at 40 m "
              f"{f.ed[2]:.4f} +- {ed_error(f, 2):.4f}")
    print("Every cut holds the same chlorophyll, but not the same "
          "absorption: a grows more\nslowly than chlorophyll, so smearing "
          "the peak over a thick layer makes the sea\ntoo dark. Layers as "
          "thick as the peak's sigma already come close; the rest uses\n"
          "half that.")
    return out


def uniform_seas():
    """Eu / Ed and Ed of uniform seas by chlorophyll."""
    fields = [run([layer(0.0, c)], SEED + 1000 + 100 * k)
              for k, c in enumerate(UNIFORM)]
    return dict(r=np.array([reflectance(f)[0] for f in fields]),
                se=np.array([reflectance(f)[1] for f in fields]),
                ed=np.array([f.ed for f in fields], dtype=float))


def looked_up(r, seas):
    """The chlorophyll of the uniform sea of this reflectance: a smooth
    curve in log-log fitted to the seas, which evens out their noise."""
    x, y = np.log(np.array(UNIFORM)), np.log(seas["r"])
    curve = np.polyfit(x, y, 2)
    fine = np.linspace(x[0], x[-1], 2001)
    values = np.polyval(curve, fine)
    # the reflectance falls with chlorophyll
    return float(np.exp(np.interp(-math.log(r), -values, fine)))


def weighted(field, peak_depth_m):
    """The profile's mean, each depth weighted by exp(-2 Kd z): light that
    shows a depth has gone down to it and come back."""
    z = np.arange(0.25, CUT_M, 0.5)
    log_ed = np.interp(z, np.array(DEPTHS), np.log(np.asarray(field.ed)))
    w = np.exp(2.0 * (log_ed - math.log(field.ed[0])))
    return float((w * chlorophyll(z, peak_depth_m)).sum() / w.sum())


def seen_part(first, seas):
    rule("2. The uniform sea it is taken for")
    print("Uniform seas first, chlorophyll in mg/m3 and Eu/Ed:")
    print("  " + "   ".join(f"{c:g}: {r:.4f}" for c, r in zip(UNIFORM,
                                                              seas["r"])))
    print("\n  peak at    Eu/Ed              looks like   weighted mean   "
          "at the surface")
    out = {}
    for k, peak in enumerate(PEAK_DEPTHS):
        f = (first[THICKNESSES[-1]]["field"] if peak == PEAK_DEPTHS[1]
             else run(cut(peak, THICKNESSES[-1]), SEED + 2000 + 100 * k))
        r, se = reflectance(f)
        low, c, high = (looked_up(x, seas) for x in (r + se, r, r - se))
        mean = weighted(f, peak)
        out[peak] = dict(field=f, r=r, se=se, looks=c, low=low, high=high,
                         weighted=mean,
                         surface=float(chlorophyll(0.0, peak)))
        print(f"  {peak:3.0f} m   {r:.4f} +- {se:.4f}   {c:.2f} ({low:.2f}-"
              f"{high:.2f})      {mean:.2f}            "
              f"{out[peak]['surface']:.2f}")
    print("In brackets, one standard error of Eu/Ed either way. The weighted "
          "mean, which knows\nno more than the profile and the light, tells "
          "about what the sea looks like; the\nsurface value does not "
          "until the peak is deep.")
    return out


def deep_light_part(seen, seas):
    rule("3. What the uniform sea gets wrong")
    print("Ed at 100 m, over Ed above the surface: in the sea with the peak, "
          "and in the\nuniform sea that reflects the same:")
    x = np.log(np.array(UNIFORM))
    line = np.log(seas["ed"][:, -1])
    out = {}
    for peak, s in seen.items():
        true = float(s["field"].ed[-1])
        c = min(max(s["looks"], UNIFORM[0]), UNIFORM[-1])
        taken = float(np.exp(np.interp(math.log(c), x, line)))
        out[peak] = dict(true=true, uniform=taken, ratio=taken / true)
        print(f"  peak at {peak:3.0f} m   {true:.1e}   uniform {taken:.1e}   "
              f"{taken / true:5.2f} times")
    print("With the peak near the surface the uniform sea has that much "
          "chlorophyll all the\nway down and is far too dark; with a deep "
          "one it lacks the peak and is several\ntimes too bright. The "
          "reflectance alone cannot say which.")
    return out


def assumptions_part():
    rule("What this assumed")
    print(f"""- a: pure water's by Pope & Fry (1997) and phytoplankton's by Bricaud et al.
  (1995); no dissolved coloured matter, which absorbs strongly at 443 nm and
  would darken every sea here.
- b: pure water's, and the particles' backscattering by Morel & Maritorena
  (2001) over a ratio of {BACKSCATTER_RATIO:g}, the same at every depth, a choice.
- Those are fits to surface waters; deep phytoplankton hold more chlorophyll
  a cell, so a deep peak in chlorophyll need not be one in particles.
- The sun's beam alone, {SUN_ZENITH:g} degrees from the zenith, a flat surface, no
  bottom, no Raman scattering.
- "Looks like" compares one wavelength. A satellite's algorithm compares
  several, and would give another number.""")


def main():
    _banner()
    first = layers_part()
    seas = uniform_seas()
    seen = seen_part(first, seas)
    deep = deep_light_part(seen, seas)
    assumptions_part()
    return dict(layers=first, seas=seas, seen=seen, deep=deep)


if __name__ == "__main__":
    main()
