.. meta::
   :description: What a radiative transfer calculation in water needs and
      gives: absorption, scattering, the phase function, the sun, the surface
      and the bottom.

1. What goes in, what comes out
===============================

Light entering the sea meets two fates. It can be **absorbed**, and is gone
as light, or **scattered** into another direction, and goes on. Everything
in this tutorial follows from how often each happens, and into which
directions the scattering goes.

.. figure:: ../figures/tutorial_overview.svg
   :alt: Inputs on the left, water, light and boundaries; the solution in
      the middle; irradiances, radiance, Kd and reflectance on the right
   :width: 100%

   What a radiative transfer calculation needs and what it gives.

What the water does
-------------------

Two coefficients say how often, per metre of path: a for absorption, b for
scattering. Their sum, c = a + b, is the beam attenuation, and 1 / c is the
mean distance light goes before one or the other happens. They are the
**inherent optical properties**, IOPs: they belong to the water, whatever
the sun does.

Both change with the light's wavelength, and with the water. Jerlov sorted
sea water into ten types by how clear it is: I, IA, IB, II and III in the
open ocean, from the clearest on, and 1C, 3C, 5C, 7C and 9C on coasts, from
the clearest to the most turbid. The package gives a and b for a type. Here
is III, the least clear of the ocean's, at four wavelengths in nanometres,
from blue to orange:

>>> import jerlov
>>> water = jerlov.water("III")
>>> print("  nm       a       b       c     b/c   1/c, m")
  nm       a       b       c     b/c   1/c, m
>>> for wl in (450.0, 500.0, 550.0, 600.0):
...     a, b, c = water.a(wl), water.b(wl), water.c(wl)
...     print(f"{wl:4.0f}  {a:6.4f}  {b:6.4f}  {c:6.4f}  {b / c:6.2f}  {1 / c:7.1f}")
 450  0.1120  0.3090  0.4210    0.73      2.4
 500  0.0835  0.2970  0.3805    0.78      2.6
 550  0.0878  0.2870  0.3748    0.77      2.7
 600  0.2410  0.2780  0.5190    0.54      1.9

At 500 nm in this water light meets something every 2.6 m on average, and
in 78 of 100 such meetings it is scattered, not absorbed. Most light is
therefore scattered several times before it is absorbed, and no simple
formula follows it. That is why a light field has to be computed.

Part of both coefficients is the water itself, and the rest is what is in
it:

>>> for wl in (450.0, 500.0, 550.0, 600.0):
...     aw = jerlov.pure_water_absorption(wl)
...     bw = jerlov.pure_water_scattering(wl, salinity_psu=35.0)
...     print(f"{wl:4.0f} nm   pure water is {aw / water.a(wl):4.0%} of a, "
...           f"{bw / water.b(wl):4.1%} of b")
 450 nm   pure water is  10% of a, 1.5% of b
 500 nm   pure water is  29% of a, 1.0% of b
 550 nm   pure water is  67% of a, 0.7% of b
 600 nm   pure water is  92% of a, 0.5% of b

Pure water does nearly all of the absorbing at 600 nm, a tenth of it at 450,
and hardly any of the scattering anywhere. The scattering is by particles.

Where scattering sends the light
--------------------------------

The third property of the water is the **phase function**: how scattered
light is shared out over the directions. Particles in the sea scatter mostly
forward, by a few degrees. The small part sent back, through more than 90
degrees, is what can come out of the sea again. For the particles alone it
is written bbp/bp, the backscatter ratio.

No Jerlov type comes with a phase function. The papers behind the types did
not give one, so the package asks you for it. This tutorial uses Fournier
and Forand's formula at a ratio you state:

>>> for ratio in (0.005, 0.018):
...     print(jerlov.mobley2002_fournier_forand(ratio))
<FournierForand n=1.066 mu=3.3656 bb/b=0.005>
<FournierForand n=1.099 mu=3.58 bb/b=0.018>

The other two numbers, n and mu, are what the formula itself takes: the
particles' refractive index, and how steeply their numbers fall with size.
The package finds the pair for the ratio you give.

Low ratios belong to water whose particles are mostly phytoplankton, and
higher ones to water with mineral particles. Petzold's measured functions
are the other choice (:func:`~jerlov.petzold_scattering`).

What the surroundings do
------------------------

The rest of the inputs are not the water's:

- **The light above**: the sun's angle, or an overcast sky.
- **The surface**: flat, or roughened by wind.
- **The bottom**: none, or one at a depth, with an albedo, the share of the
  light that it reflects.

What comes out
--------------

The full answer is the **radiance**: the light in every direction at every
depth. The quantities in common use are sums over it:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Name
     - What it is
   * - Ed
     - downwelling irradiance: the light falling on a level surface that
       faces up
   * - Eu
     - upwelling irradiance: the same for one that faces down
   * - Eo
     - scalar irradiance: the light arriving from all directions, each
       counted fully, as a small floating cell meets it
   * - Kd
     - how fast Ed falls with depth, per metre
   * - rrs
     - the light travelling straight up just below the surface, over Ed
       there, per steradian (the unit of solid angle): the beginning of
       what a satellite sees

These are **apparent optical properties** where they are ratios or rates,
such as Kd and rrs: the water sets most of their value, and the sun, the
surface and the bottom the rest. Chapter 3 shows how much that rest is.

What it does not know
---------------------

A calculation of the light knows nothing of the sea but what you give it. If
the b is wrong, or the phase function is another water's, the answer is
precise and wrong. That is why every input here has to be stated, and why
the last chapter is on checking.

Exercises
---------

1. Which of the four wavelengths goes furthest, on average, before it is
   absorbed? That distance is 1 / a.
2. Ask for the clearest type, ``jerlov.water("I")``. What does the package
   say, and why?

Answers
-------

1. 500 nm, but 550 nm is close:

   >>> for wl in (450.0, 500.0, 550.0, 600.0):
   ...     print(f"{wl:.0f} nm   {1 / water.a(wl):.1f} m")
   450 nm   8.9 m
   500 nm   12.0 m
   550 nm   11.4 m
   600 nm   4.1 m

2. The package's default source, Williamson & Hollins (2022), has no
   type I, and the package does not guess. Other sources, named by
   ``source=``, have it:

   >>> try:
   ...     jerlov.water("I")
   ... except Exception as error:
   ...     print(str(error).strip('"').split(" (")[0])
   source 'williamson2022' does not cover Jerlov 'I'
