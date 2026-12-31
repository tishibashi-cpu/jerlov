"""Which error matters: what uncertain a and b do to Kd and rrs, and from how
deep.

For those who measure absorption and scattering, or choose the instrument for
it, and want Kd or the reflectance from them. Time and money go into one
coefficient or the other. This example computes the light field without noise,
by jerlov.discrete_ordinates_light_field, takes from it how much each result
answers to each coefficient, and draws up the budget (DECISIONS.md section
238).

    python examples/which_error_matters.py

1. What one percent of each coefficient does to Kd and to rrs, by wavelength.
2. A budget for the errors you put in, and which of them to make smaller.
3. From how deep rrs comes, by the derivatives of a sea cut into layers.
4. What the budget leaves out: the phase function.
5. Whether it holds: the water solved again with the errors in it.

Kd is the mean from 0 to 10 m and rrs is just below the surface. The errors in
part 2 are examples, not those of any instrument: put in your own. A few
seconds in all.
"""

import math

import numpy as np

import jerlov

WATER = "III"
WAVELENGTHS = (412.0, 440.0, 500.0, 550.0, 650.0)
SALINITY = 35.0
SUN_ZENITH = 30.0
DEPTH_M = 10.0
BACKSCATTER_RATIO = 0.018     # bbp / bp, a choice; part 4 changes it
OTHER_RATIOS = (0.010, 0.030)
#: The errors of a and b, standard deviations: put in your own.
A_FIXED, A_SHARE = 0.005, 0.05    # 1/m, and a share of a, added in squares
B_SHARE = 0.10                    # a share of the particles' b
CORRELATIONS = (-0.5, 0.0, 0.5)
#: Parts 2 to 5 are at one wavelength, part 3 in layers this thick.
WAVELENGTH = 500.0
THICKNESS_M, LAYERS = 5.0, 9
KD, RRS = ("kd", 0), "rrs"


def rule(title):
    print(f"\n{title}\n" + "-" * len(title))


def _banner():
    """Say which copy of the package is being used."""
    print(f"jerlov {jerlov.__version__} from {jerlov.__file__}")


def coefficients(wavelength_nm):
    """a, the particles' b and pure water's b of the type, 1/m."""
    water = jerlov.water(WATER)
    bw = float(jerlov.pure_water_scattering(wavelength_nm,
                                            salinity_psu=SALINITY))
    return (float(water.a(wavelength_nm)),
            float(water.b(wavelength_nm)) - bw, bw)


def solve(a, bp, bw, wavelength_nm, ratio=BACKSCATTER_RATIO, tops=(0.0,)):
    phase = jerlov.mobley2002_fournier_forand(ratio)
    return jerlov.discrete_ordinates_light_field(
        [jerlov.WaterLayer(top_m=float(top), a=a, b=bp + bw, pure_water_b=bw,
                           phase_function=phase, station_salinity_psu=None,
                           polarisation=None) for top in tops],
        wavelength_nm, salinity_psu=SALINITY, cut_deg=1.0,
        refractive_index=1.34, sun_zenith_deg=SUN_ZENITH, sky_share=0.0,
        depth_m=math.inf, bottom_albedo=None, depths_m=[0.0, DEPTH_M],
        directions=32, wind="flat", surface_facets=None)


def for_one_percent(field, quantity):
    """The percent the quantity changes for one percent more of a, of the
    particles' b and of pure water's."""
    s, w = field.sensitivity(quantity), field.layers[0]
    return (s.by_a[0] * w.a / s.value,
            s.by_particle_b[0] * (w.b - w.pure_water_b) / s.value,
            s.by_pure_water_b[0] * w.pure_water_b / s.value)


def errors(a):
    """The deviations of ln a and ln b."""
    return math.hypot(A_FIXED / a, A_SHARE), B_SHARE


def sensitivities_part():
    rule("1. What does one percent do?")
    print(f"Type {WATER}, the sun at {SUN_ZENITH:.0f} degrees. The percent "
          "that Kd and rrs change for one\npercent more of each coefficient:")
    print("              ------- Kd -------    ------- rrs ------")
    print("   nm      a      a     bp     bw      a     bp     bw    sum")
    out = {}
    for wl in WAVELENGTHS:
        f = solve(*coefficients(wl), wl)
        kd, rrs = (for_one_percent(f, q) for q in (KD, RRS))
        out[wl] = kd, rrs
        print(f"{wl:5.0f}  {f.layers[0].a:.3f}  " + "  ".join(
            f"{v:+.2f}" for v in kd) + "  " + "  ".join(
            f"{v:+.2f}" for v in rrs) + f"  {abs(sum(rrs)):5.2f}")
    print("(bp the particles' b, bw pure water's.)")
    print("Kd follows a almost percent for percent, and b far less. rrs "
          "falls with a as\nfast as it rises with all of b together: the last "
          "column is zero. It has to be.\nMake a and all of b larger by the "
          "same factor and the light does the same in less\ndepth; seen from "
          "above nothing has changed.")
    return out


def budget_part():
    rule("2. A budget")
    a, bp, bw = coefficients(WAVELENGTH)
    f = solve(a, bp, bw, WAVELENGTH)
    da, db = errors(a)
    print(f"At {WAVELENGTH:.0f} nm a is {a:.4f} per m, and the particles' b "
          f"{bp:.3f}. Say that a is known to\n{A_FIXED:g} per m and "
          f"{100 * A_SHARE:.0f} percent together, {100 * da:.1f} percent here, "
          f"and b to {100 * db:.0f} percent.")
    print("\ncorrelation   Kd, percent   rrs, percent")
    out = {}
    for r in CORRELATIONS:
        u = f.uncertainty([KD, RRS], deviations={
            ("a", 0): da, ("particle_b", 0): db},
            correlation=[[1.0, r], [r, 1.0]], logarithms=True)
        out[r] = u
        print(f"{r:+11.1f}   {100 * u.deviation[0]:11.1f}   "
              f"{100 * u.deviation[1]:12.1f}")
    alone = out[0.0]
    share = alone.parts ** 2 / alone.deviation[:, None] ** 2
    print("\nIf the two errors are independent, the share of the variance that "
          "a has is\n"
          f"{100 * share[0, 0]:.0f} percent for Kd and {100 * share[1, 0]:.0f} "
          "percent for rrs. Halving one of them gives")
    halved = {}
    for name, x, y in (("a halved", da / 2, db), ("b halved", da, db / 2)):
        u = f.uncertainty([KD, RRS], deviations={
            ("a", 0): x, ("particle_b", 0): y}, correlation=np.eye(2),
            logarithms=True)
        halved[name] = u.deviation
        print(f"  {name}: Kd {100 * u.deviation[0]:.1f} percent, rrs "
              f"{100 * u.deviation[1]:.1f}")
    print("Measure a better for Kd. For rrs the two weigh about alike here, and "
          "how they go\ntogether counts for as much as either: errors in the "
          "same direction spare rrs\nand add up in Kd.")
    return f, out, share, halved


def depth_part():
    rule("3. From how deep?")
    a, bp, bw = coefficients(WAVELENGTH)
    tops = THICKNESS_M * np.arange(LAYERS)
    f = solve(a, bp, bw, WAVELENGTH, tops=tops)
    s = f.sensitivity(RRS)
    by_a, by_b = (v / v.sum() for v in (s.by_a, s.by_particle_b))
    kd = float(f.kd[0])
    seen = np.exp(-2 * kd * np.r_[tops, np.inf])
    simple = seen[:-1] - seen[1:]
    print(f"The same water cut into layers of {THICKNESS_M:.0f} m. The share "
          "each has in what rrs answers to,\nand the share by the simple rule "
          f"exp(-2 Kd z), there and back, with Kd {kd:.3f} per m:")
    print("\n  depth, m       a       b    rule")
    for k in range(5):
        print(f"  {tops[k]:3.0f} to {tops[k] + THICKNESS_M:2.0f}   "
              f"{100 * by_a[k]:4.0f} %  {100 * by_b[k]:4.0f} %  "
              f"{100 * simple[k]:4.0f} %")
    above = by_a[:2].sum()
    print(f"The upper {2 * THICKNESS_M:.0f} m hold {100 * above:.0f} percent "
          "of it. The rule is close, and gives the top\na little too much. A "
          "profile of a and b that starts below the first 5 m has\nmissed "
          "most of what rrs is made of.")
    return by_a, by_b, simple


def phase_part(f, budget):
    rule("4. What the budget leaves out")
    a, bp, bw = coefficients(WAVELENGTH)
    print(f"All this took a backscattered share bbp / bp of "
          f"{BACKSCATTER_RATIO:g}. With the same a and b and another:")
    out = {}
    for ratio in OTHER_RATIOS:
        g = solve(a, bp, bw, WAVELENGTH, ratio)
        out[ratio] = g.kd[0] / f.kd[0] - 1, g.rrs / f.rrs - 1
        print(f"  {ratio:.3f}: Kd {100 * out[ratio][0]:+.0f} percent, rrs "
              f"{100 * out[ratio][1]:+.0f}")
    worst = max(u.deviation[1] for u in budget.values())
    low, high = sorted(abs(v[1]) / worst for v in out.values())
    print("For Kd that is about as large as the budget. For rrs it is "
          f"{low:.1f} and {high:.1f} times the\nlargest one of part 2: if the "
          "reflectance is what you want, measure the\nbackscattering before "
          "you measure a and b any better.")
    return out


def check_part(f):
    rule("5. Does it hold?")
    a, bp, bw = coefficients(WAVELENGTH)
    da, db = errors(a)
    print("The budget goes by derivatives, which are for small changes. The "
          "water solved again\nwith the errors in it, and the budget's word "
          "for it, percent:")
    print("\n                         Kd  budget     rrs  budget")
    out = {}
    for name, x, y in (("a one deviation up", da, 0.0),
                       ("a two up", 2 * da, 0.0),
                       ("b two up", 0.0, 2 * db),
                       ("a two up, b two down", 2 * da, -2 * db)):
        g = solve(a * math.exp(x), bp * math.exp(y), bw, WAVELENGTH)
        true = math.log(g.kd[0] / f.kd[0]), math.log(g.rrs / f.rrs)
        told = [e[0] * x + e[1] * y for e in (for_one_percent(f, KD),
                                              for_one_percent(f, RRS))]
        out[name] = true, told
        print(f"  {name:<21}{100 * true[0]:+6.1f}  {100 * told[0]:+6.1f}  "
              f"{100 * true[1]:+6.1f}  {100 * told[1]:+6.1f}")
    off = max(abs(t - s) for true, told in out.values()
              for t, s in zip(true, told))
    print(f"(As changes of the logarithm.) The furthest is off by "
          f"{100 * off:.1f}. Taken in the\nlogarithms, as logarithms=True "
          "does, the budget holds to two deviations here.")
    return out


def closing():
    rule("Before you use any of this")
    print("- The errors in part 2 are made up for the example. So are the "
          "correlations: only\n  who measured a and b knows them.")
    print(f"- One water, type {WATER}, one phase function in the parts 1 to 3 "
          "and 5, the sun at\n  30 degrees without a sky, a flat surface and "
          "no bottom.")
    print("- The error of the method is far below all of this, about "
          f"{100 * method_error():.2f} percent in rrs. It is\n  not in the "
          "budget, and neither is what the method leaves out: polarisation "
          "above all.")
    print("- The budget is of first order. For errors that pass a few tens of "
          "percent, solve\n  the water again as part 5 does.")


def method_error():
    f = solve(*coefficients(WAVELENGTH), WAVELENGTH)
    return f.rrs_error / f.rrs


def main():
    _banner()
    percent = sensitivities_part()
    f, budget, share, halved = budget_part()
    depth = depth_part()
    phase = phase_part(f, budget)
    check = check_part(f)
    closing()
    return dict(percent=percent, field=f, budget=budget, share=share,
                halved=halved, depth=depth, phase=phase, check=check)


if __name__ == "__main__":
    main()
