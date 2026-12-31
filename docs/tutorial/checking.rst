.. meta::
   :description: Five checks for a Monte Carlo light field in water: photon
      noise, energy balance, another method, a measurement, and what the model
      leaves out.

6. How to doubt it
==================

A code that runs without an error has shown only that it runs. This chapter
goes through five questions worth asking of any light field, with the water
of chapter 2.

>>> import math
>>> import jerlov
>>> wl = 500.0
>>> water = jerlov.water("III")
>>> a, b = water.a(wl), water.b(wl)
>>> bw = jerlov.pure_water_scattering(wl, salinity_psu=35.0)
>>> settings = dict(
...     pure_water_b=bw, salinity_psu=35.0,
...     phase_function=jerlov.mobley2002_fournier_forand(0.018),
...     refractive_index=1.34, polarisation=None, sun_zenith_deg=30.0,
...     wind="flat", surface_facets=None,
...     depth_m=math.inf, bottom_albedo=None,
...     depths_m=[1.0, 5.0, 10.0], slab_m=1.0,
...     zenith_step_deg=10.0, azimuth_step_deg=45.0,
...     cut_deg=1.0, photons=4_000, batches=10, seed=1)
>>> def run(**changes):
...     return jerlov.monte_carlo_light_field(
...         a, b, wl, **{**settings, **changes})

Are there enough photons?
-------------------------

>>> for photons in (1_000, 4_000, 16_000):
...     f = run(photons=photons)
...     print(f"{10 * photons:7d} photons   Kd {f.kd[1]:.4f} +- {f.kd_se[1]:.4f}"
...           f"   rrs {f.rrs:.4f} +- {f.rrs_se:.4f}")
  10000 photons   Kd 0.1123 +- 0.0007   rrs 0.0069 +- 0.0004
  40000 photons   Kd 0.1111 +- 0.0005   rrs 0.0078 +- 0.0009
 160000 photons   Kd 0.1117 +- 0.0003   rrs 0.0069 +- 0.0002

Kd is known to better than 1 percent from the first line on. rrs is not, and
its error did not even fall from the first line to the second. rrs is made
of rare photons that happen to be sent straight up, a few of which count for
much, so with few of them the error itself cannot be trusted. How many
photons are needed depends on the quantity; look at the error of the one you
use, and see that it falls as it should.

Does the energy add up?
-----------------------

Between two depths, the net light that goes in at the top and does not come
out at the bottom has been absorbed. What is absorbed is a times Eo. The run
counts Ed, Eu and Eo separately, so this is a real check:

>>> f = run(depths_m=[5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
>>> net = f.ed - f.eu
>>> absorbed = a * (f.e0[0] / 2 + f.e0[1:-1].sum() + f.e0[-1] / 2)
>>> print(f"lost from 5 to 10 m {net[0] - net[-1]:.4f}   absorbed {absorbed:.4f}")
lost from 5 to 10 m 0.2426   absorbed 0.2438

They agree to about half a percent. (The sum is the trapezoid rule over steps
of 1 m.) The same balance works on measured light, where it is used to find
a.

Does another method agree?
--------------------------

The package has a second method, the one of chapter 5, which follows no
photons:

>>> g = jerlov.discrete_ordinates_light_field(
...     [jerlov.WaterLayer(
...         top_m=0.0, a=a, b=b, pure_water_b=bw,
...         phase_function=settings["phase_function"],
...         station_salinity_psu=None, polarisation=None)],
...     wl, salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
...     sun_zenith_deg=30.0, sky_share=0.0, depth_m=math.inf,
...     bottom_albedo=None, depths_m=[1.0, 5.0, 10.0], directions=32,
...     wind="flat", surface_facets=None)
>>> f = run(photons=16_000)
>>> print(f"Kd {f.kd[1]:.4f} +- {f.kd_se[1]:.4f}   and {g.kd[1]:.4f}")
Kd 0.1117 +- 0.0003   and 0.1114
>>> print(f"rrs {f.rrs:.4f} +- {f.rrs_se:.4f}   and {g.rrs:.4f}")
rrs 0.0069 +- 0.0002   and 0.0069

They agree within about a standard error. That checks the method and not the
water: both were given the same a, b and phase function, and if those are wrong
both answers are.

A formula made by others is a check from further away. Lee et al. (2013) give Kd from a, bb and the sun by a formula fitted to runs
of HydroLight, a different code by a different method. It is the mean from
the surface to where 10 percent of the light is left, so compare the same
depths:

>>> bb = bw / 2 + 0.018 * (b - bw)
>>> kd = jerlov.lee2013_kd(a, bb, bb_water=bw / 2, sun_zenith_deg=30.0)
>>> z = math.log(10) / kd
>>> f = run(depths_m=[1.0, z])
>>> mean = -math.log(f.ed[1] / f.transmitted_at_surface) / z
>>> print(f"formula {kd:.4f}   this run {mean:.4f}   to {z:.1f} m")
formula 0.1173   this run 0.1117   to 19.6 m

And rrs, by the formula of Gordon et al. (1988):

>>> formula = jerlov.subsurface_rrs(
...     a, bb, coefficients=jerlov.GORDON1988_RRS_COEFFICIENTS)
>>> f = run(photons=16_000)
>>> print(f"formula {formula:.4f}   this run {f.rrs:.4f} +- {f.rrs_se:.4f}")
formula 0.0075   this run 0.0069 +- 0.0002

Neither formula knows this phase function, so a difference of several
percent is expected and no fault. One of a factor of two would be a mistake,
most often in the units, or in bb.

Does it agree with a measurement?
---------------------------------

This is the hardest check, and most often the one that cannot be made.
Jerlov printed a Kd for type III:

>>> measured = jerlov.water("III", source="jerlov1976").kd(wl)
>>> print(f"Jerlov (1976) {measured:.3f}   this run {f.kd[1]:.3f}")
Jerlov (1976) 0.115   this run 0.112

A close match, and it proves less than it seems to. Jerlov did not print the
sun or the depths, and chapter 3 showed that the sun alone can move Kd by
half as much again. The a and b were measured elsewhere, decades later, in
water given the same name. At other wavelengths and in other types the two
do not always agree. The page `Where the sources disagree
<../disagree.html>`_ shows where, in its third question.

What was left out, and does it matter here?
-------------------------------------------

>>> for line in f.left_out:
...     print("-", line)
- an atmosphere: the sun's beam or a sky of uniform radiance is given just above the surface
- waves: the surface is flat
- polarisation: the scalar equation
- inelastic scattering: no Raman scattering, no fluorescence
- water that varies with depth: one homogeneous layer

For Kd at 500 nm in the upper 10 m none of these is likely to matter much.
For the red light deep down, Raman scattering can be much of what there is
(:func:`~jerlov.monte_carlo_raman_light_field`, and
``examples/raman_red_light.py``). Waves are the subject of
chapter 3, and layers of chapter 4. No atmosphere is included in any of
them: for what a satellite measures, or for a sky that is neither a beam nor
uniform, use a code that has one.

Going on: OSOAA and HydroLight
------------------------------

OSOAA is free and has the atmosphere and polarisation; HydroLight is
commercial and is the one most used in ocean optics. The package writes the
water in the form each reads, so that the same type can be run there:

>>> text = jerlov.osoaa_user_profile(
...     water, wl, depths_m=[0, 10, 50],
...     pure_water=(jerlov.pure_water_absorption(wl), bw))
>>> for line in text.splitlines()[:3] + text.splitlines()[-3:]:
...     print(line)
Column 1: Depth (in m)
Column 2: Hydrosols absorption coefficient (in m-1)
Column 3: Hydrosols scattering coefficient (in m-1)
0 0.0597 0.294154167
10 0.0597 0.294154167
50 0.0597 0.294154167

Both codes add their own pure water, so it is taken off first; that is what
``pure_water`` is for. :doc:`../topics/other_software` has the rest, and
running a case in two codes is the best of the checks here.

A list to keep
--------------

1. Write down every input, and which of them you chose for want of a
   measurement.
2. Look at the standard error of the quantity you use.
3. Check the energy balance.
4. Compare with a formula or another code.
5. Change each chosen input within its plausible range, and report what the
   result does.

Exercises
---------

1. Do the last step for the Kd above: run with bbp/bp of 0.010 and 0.030,
   and with the sun at 0 and 60 degrees. What range would you report?
2. Leave out the factor 0.018 when computing bb, as if all particle
   scattering were backscattering. Would the formula for Kd have warned you?

Answers
-------

1. Four runs:

   >>> values = [run(phase_function=jerlov.mobley2002_fournier_forand(r),
   ...               sun_zenith_deg=s).kd[1]
   ...           for r in (0.010, 0.030) for s in (0.0, 60.0)]
   >>> print(f"{min(values):.3f} to {max(values):.3f} per metre")
   0.096 to 0.145 per metre

   The standard error of one run is far smaller than this range. The
   uncertainty is in the inputs, not in the photons.

2. The function takes any bb and cannot know, but the comparison would show
   it:

   >>> wrong = bw / 2 + (b - bw)
   >>> print(f"{jerlov.lee2013_kd(a, wrong, bb_water=bw / 2, sun_zenith_deg=30.0):.2f}")
   1.09
