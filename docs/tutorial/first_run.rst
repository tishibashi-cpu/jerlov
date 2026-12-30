.. meta::
   :description: Run a first Monte Carlo underwater light field in Python for
      Jerlov type III water, and read its irradiance, Kd and standard errors.

2. A first light field
======================

This chapter computes the light at 500 nm in water of Jerlov type III, with
the sun 30 degrees from the zenith, the point overhead, and reads the
result. Of the wavelengths in chapter 1, 500 nm, a blue-green, is the one
that goes furthest in this water.

The method is Monte Carlo. It follows many photons one at a time from the
surface: how far each goes, whether it is then absorbed or scattered, and
into which direction, are drawn at random with the probabilities that a, b
and the phase function give. Counting where they pass gives the light field.
Because the count is of a sample, every result has an error that shrinks
with more photons.

The settings
------------

Nothing has a default here, because each of these changes the result. Set
them once and keep them together:

>>> import math
>>> import jerlov
>>> wl = 500.0
>>> water = jerlov.water("III")
>>> a, b = water.a(wl), water.b(wl)
>>> settings = dict(
...     # the water
...     pure_water_b=jerlov.pure_water_scattering(wl, salinity_psu=35.0),
...     salinity_psu=35.0,
...     phase_function=jerlov.mobley2002_fournier_forand(0.018),
...     refractive_index=1.34,
...     polarisation=None,
...     # the light above, the surface and the bottom
...     sun_zenith_deg=30.0,
...     wind="flat", surface_facets=None,
...     depth_m=math.inf, bottom_albedo=None,
...     # where to report, and how finely
...     depths_m=[1.0, 5.0, 10.0, 20.0], slab_m=1.0,
...     zenith_step_deg=10.0, azimuth_step_deg=45.0,
...     # the sampling
...     cut_deg=1.0, photons=4_000, batches=10, seed=1)

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Setting
     - What it says
   * - ``pure_water_b``, ``salinity_psu``
     - how much of b is pure water, which scatters in its own pattern
   * - ``phase_function``
     - where the particles scatter; 0.018 is this tutorial's choice for
       type III, not a measurement
   * - ``refractive_index``
     - bends the light at the surface
   * - ``polarisation``
     - ``None``: follow the light's amount only
   * - ``sun_zenith_deg``
     - the sun's angle from overhead, in air
   * - ``wind``, ``surface_facets``
     - a flat surface; chapter 3 adds waves
   * - ``depth_m``, ``bottom_albedo``
     - no bottom
   * - ``depths_m``, ``slab_m``
     - the depths reported, and the thickness of the slab that Eo and the
       radiance are averaged over
   * - ``zenith_step_deg``, ``azimuth_step_deg``
     - the cells of direction the radiance is sorted into
   * - ``cut_deg``
     - scattering by less than this counts as going straight on, which
       saves time and hardly changes daylight
   * - ``photons``, ``batches``, ``seed``
     - 10 batches of 4000 photons; the same seed gives the same result

Run it
------

>>> field = jerlov.monte_carlo_light_field(a, b, wl, **settings)
>>> print("   m     Ed      Eu     Eo")
   m     Ed      Eu     Eo
>>> for i, z in enumerate(field.depths_m):
...     print(f"{z:4.0f}  {field.ed[i]:.3f}  {field.eu[i]:.4f}  {field.e0[i]:.3f}")
   1  0.897  0.0259  1.081
   5  0.586  0.0178  0.743
  10  0.336  0.0107  0.445
  20  0.105  0.0033  0.144

Everything is relative to the light falling on the sea: Ed just above the
surface is 1. The surface lets most of it in:

>>> print(f"{field.transmitted_at_surface:.3f}")
0.978

Three things to see in the table:

- **Ed falls** by a factor of about 8.5 from 1 to 20 m.
- **Eu is small**, about 3 percent of Ed. Little of the light in the sea
  travels up.
- **Eo is larger than Ed**. Slanting light counts for less on a level
  surface and fully in Eo. What a plankton cell receives is Eo.

How fast the light falls
------------------------

>>> for i in range(3):
...     top, bottom = field.depths_m[i], field.depths_m[i + 1]
...     print(f"{top:2.0f} to {bottom:2.0f} m   Kd {field.kd[i]:.4f} +- "
...           f"{field.kd_se[i]:.4f}   Kd/a {field.kd[i] / a:.2f}   "
...           f"Kd/c {field.kd[i] / (a + b):.2f}")
 1 to  5 m   Kd 0.1065 +- 0.0007   Kd/a 1.27   Kd/c 0.28
 5 to 10 m   Kd 0.1111 +- 0.0005   Kd/a 1.33   Kd/c 0.29
10 to 20 m   Kd 0.1168 +- 0.0005   Kd/a 1.40   Kd/c 0.31

Kd is much nearer a than c. Most scattered light still travels down, so
scattering does not remove it from Ed; it lengthens the path to a given
depth, and with it the absorption on the way. Using c for daylight, or Kd
for the beam of a lamp or a laser, is a common mistake.

Kd also grows with depth in water that is the same all the way down. As
light is scattered it becomes more slanted, and slanted light has further to
go for each metre of depth.

The error of a result
---------------------

The number after ``+-`` is the standard error: ten batches were run, and it
says how far their mean may be from what endless photons would give. A
difference of less than two standard errors is not one the run can show.

Quantities made of few photons are less certain. Few come back up, and fewer
still straight up:

>>> print(f"rrs {field.rrs:.4f} +- {field.rrs_se:.4f} per sr, "
...       f"{field.rrs_se / field.rrs:.0%}")
rrs 0.0078 +- 0.0009 per sr, 11%

The error falls as one over the square root of the number of photons: for a
tenth of the error, a hundred times the time.

It covers the sampling only. It says nothing of whether 0.018 was the right
ratio, or of what the calculation leaves out:

>>> for line in field.left_out:
...     print("-", line)
- an atmosphere: the sun's beam or a sky of uniform radiance is given just above the surface
- waves: the surface is flat
- polarisation: the scalar equation
- inelastic scattering: no Raman scattering, no fluorescence
- water that varies with depth: one homogeneous layer

Exercises
---------

1. Run with four times the photons. By how much do the errors of Kd (5 to 10
   m) and rrs shrink?
2. How deep does 1 percent of the light just below the surface reach, if Kd
   below 20 m stays that of 10 to 20 m?

Answers
-------

1. About a half is expected. The errors are themselves estimates from ten
   batches, uncertain by about a quarter, so the ratio seen varies:

   >>> more = jerlov.monte_carlo_light_field(
   ...     a, b, wl, **{**settings, "photons": 16_000})
   >>> print(f"Kd  {more.kd[1]:.4f} +- {more.kd_se[1]:.4f}   "
   ...       f"rrs {more.rrs:.4f} +- {more.rrs_se:.4f}")
   Kd  0.1117 +- 0.0003   rrs 0.0069 +- 0.0002

2. From 20 m, Ed has to fall from its value there to 1 percent of what
   entered:

   >>> below = field.transmitted_at_surface
   >>> z = 20.0 + math.log(field.ed[3] / (0.01 * below)) / field.kd[2]
   >>> print(f"{z:.0f} m")
   40 m
