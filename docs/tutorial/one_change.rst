.. meta::
   :description: How the sun, sky, wind, bottom and phase function each change
      the underwater light field, by Monte Carlo runs that differ in one
      setting.

3. One change at a time
=======================

A single run says little about what made it so. To learn what matters, keep
one standard run and change one setting at a time. This chapter does so with
the run of chapter 2.

>>> import math
>>> import jerlov
>>> wl = 500.0
>>> water = jerlov.water("III")
>>> settings = dict(
...     pure_water_b=jerlov.pure_water_scattering(wl, salinity_psu=35.0),
...     salinity_psu=35.0,
...     phase_function=jerlov.mobley2002_fournier_forand(0.018),
...     refractive_index=1.34, polarisation=None, sun_zenith_deg=30.0,
...     wind="flat", surface_facets=None,
...     depth_m=math.inf, bottom_albedo=None,
...     depths_m=[1.0, 5.0, 10.0], slab_m=1.0,
...     zenith_step_deg=10.0, azimuth_step_deg=45.0,
...     cut_deg=1.0, photons=2_000, batches=10)

The function below runs the standard with some settings changed. It prints
Ed at 1 m, Kd from 5 to 10 m and R, and after each of the last two, in
brackets, how many standard errors of the difference it lies from the
standard run (the two runs' errors, squared, added and rooted). R is
Eu / Ed at 1 m, the **irradiance reflectance**. It follows the same causes
as rrs, but counts light coming up at every angle rather than straight up
alone, so it is far more certain with the same photons. Between -2
and 2 is no change that this run can see; beyond 3 is a change. Batch i uses
the seed plus i, so seeds 100 apart keep the runs independent.

>>> seeds = iter(range(100, 10_000, 100))
>>> def run(name, **changes):
...     f = jerlov.monte_carlo_light_field(
...         water.a(wl), water.b(wl), wl,
...         **{**settings, **changes}, seed=next(seeds))
...     s = standard or f
...     dk = (f.kd[1] - s.kd[1]) / math.hypot(f.kd_se[1], s.kd_se[1])
...     dr = ((f.eu_over_ed[0] - s.eu_over_ed[0])
...           / math.hypot(f.eu_over_ed_se[0], s.eu_over_ed_se[0]))
...     print(f"{name:<19} Ed {f.ed[0]:.2f}   Kd {f.kd[1]:.3f} ({dk:+5.1f})"
...           f"   R {f.eu_over_ed[0]:.4f} ({dr:+5.1f})")
...     return f
>>> standard = None
>>> standard = run("standard")
standard            Ed 0.90   Kd 0.112 ( +0.0)   R 0.0279 ( +0.0)

The sun and the sky
-------------------

>>> for zenith in (0.0, 60.0, 80.0):
...     f = run(f"sun at {zenith:.0f} degrees", sun_zenith_deg=zenith)
sun at 0 degrees    Ed 0.90   Kd 0.103 ( -9.1)   R 0.0260 ( -1.4)
sun at 60 degrees   Ed 0.85   Kd 0.137 (+21.5)   R 0.0353 ( +5.4)
sun at 80 degrees   Ed 0.58   Kd 0.150 (+30.5)   R 0.0416 ( +8.2)
>>> f = run("overcast", sun_zenith_deg=None)
overcast            Ed 0.85   Kd 0.121 ( +6.5)   R 0.0328 ( +3.3)

A lower sun raises Kd, by about half from overhead to 80 degrees: the light
slants more and has further to go for each metre of depth. The water has not
changed at all. R rises too, since slanted light needs a smaller turn to come
back up. A Kd is therefore not complete without its sun, and two that
differ by 20 percent may come from the same water. Refraction limits the
effect: under a flat surface no direct sunlight is more than about 48
degrees from the vertical, however low the sun.

At 80 degrees much of the light is also reflected and never enters, which is
why Ed at 1 m is low.

The wind
--------

``wind`` is a speed in m/s, and ``surface_facets="all"`` follows light that
one wave sends into another.

>>> f = run("wind 10 m/s", wind=10.0, surface_facets="all")
wind 10 m/s         Ed 0.90   Kd 0.112 ( +0.2)   R 0.0277 ( -0.1)
>>> low = run("sun 80, wind 10 m/s", sun_zenith_deg=80.0, wind=10.0,
...           surface_facets="all")
sun 80, wind 10 m/s Ed 0.69   Kd 0.167 (+44.2)   R 0.0489 (+14.3)

With the sun at 30 degrees the waves do nothing these runs can see to the
mean light. With the sun at 80 they matter: more light enters than through a
flat surface, and it is more slanted, so Kd and R rise as well. An effect can be absent in one setting and large in another,
so one test does not settle that something may be left out. Waves also make
the light near the surface flicker, which a mean does not show.

The bottom
----------

Give it a depth and an albedo, the share of light it reflects. Sand at 500
nm may reflect a few tenths.

>>> for depth, albedo in ((11.0, 0.4), (11.0, 0.0), (25.0, 0.4)):
...     f = run(f"{depth:.0f} m, albedo {albedo}", depth_m=depth,
...             bottom_albedo=albedo)
11 m, albedo 0.4    Ed 0.90   Kd 0.109 ( -2.2)   R 0.0573 (+21.5)
11 m, albedo 0.0    Ed 0.90   Kd 0.111 ( -0.8)   R 0.0269 ( -0.7)
25 m, albedo 0.4    Ed 0.90   Kd 0.111 ( -0.3)   R 0.0289 ( +0.9)

A bright bottom at 11 m makes R about twice as large. It moves Kd by 2
percent, too little to be sure of in runs of this size. The bottom is seen
by the light that goes down and comes back, so it fades about twice as fast
with depth as the light itself: at 25 m these runs cannot see it. The page `When the bottom shows through <../shallow.html>`_ shows the
same for each type and wavelength.

The phase function
------------------

>>> for ratio in (0.005, 0.010, 0.030):
...     f = run(f"bbp/bp {ratio:.3f}",
...             phase_function=jerlov.mobley2002_fournier_forand(ratio))
bbp/bp 0.005        Ed 0.90   Kd 0.098 (-14.1)   R 0.0121 (-13.7)
bbp/bp 0.010        Ed 0.90   Kd 0.104 ( -6.1)   R 0.0173 ( -8.6)
bbp/bp 0.030        Ed 0.90   Kd 0.120 ( +6.2)   R 0.0431 (+10.7)

This is the input the type does not come with. From the lowest ratio to the
highest it moves Kd by about a fifth and R more than threefold. That is
what an unknown phase function costs, and it is a reason to report the ratio
with any reflectance.

The page `Sun, wind and a hidden layer <../light.html>`_ lets you make such
changes with buttons, in clearer water.

What moved what
---------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Change
     - Kd
     - R
   * - A lower sun
     - raises it, by up to half
     - raises it, by up to half
   * - Wind, a high sun
     - not seen
     - not seen
   * - Wind, a sun at 80 degrees
     - raises it by a tenth more
     - raises it by a sixth more
   * - A bright bottom at 11 m
     - 2 percent or less
     - twice as large
   * - The backscatter ratio
     - about a fifth
     - more than threefold

Kd is set mostly by absorption and by how slanted the light is. R is set
by what sends light back up, over what absorbs it. A mistake in one input
can hide in one of them and show in the other.

Exercises
---------

1. Double a and leave b. What happens to Kd and to R?
2. Double b and leave a. (Remember that the pure water's part does not
   change.)

Answers
-------

>>> def other_water(name, a, b):
...     f = jerlov.monte_carlo_light_field(a, b, wl, **settings,
...                                        seed=next(seeds))
...     print(f"{name:<9} Kd {f.kd[1] / standard.kd[1]:.2f} times   "
...           f"R {f.eu_over_ed[0] / standard.eu_over_ed[0]:.2f} times")
>>> other_water("double a", 2 * water.a(wl), water.b(wl))
double a  Kd 1.87 times   R 0.49 times
>>> other_water("double b", water.a(wl), 2 * water.b(wl))
double b  Kd 1.18 times   R 1.94 times

1. Kd nearly doubles, and R falls to about half: the light is absorbed
   before it can come back.
2. Kd rises by much less than with a, and R nearly doubles.
