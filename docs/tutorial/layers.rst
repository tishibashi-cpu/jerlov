.. meta::
   :description: Model the light in an ocean with a deep chlorophyll layer in
      Python, and find what of the layer shows in the reflectance seen from
      above.

4. A layer you cannot see from above
====================================

In much of the open ocean the chlorophyll is not highest at the surface but
in a layer some tens of metres down. This chapter builds such a sea, looks
at the light through the layer, and asks what of it shows from above.

Water from chlorophyll
----------------------

There is no Jerlov type here; a and b are built from a chlorophyll
concentration, by published fits for the open ocean, at 490 nm:

- a is pure water's (Pope & Fry 1997) plus phytoplankton's (Bricaud et al.
  1995);
- b is pure water's plus the particles', taken from their backscattering
  (Morel & Maritorena 2001) and a backscatter ratio you choose, here 0.01.

Dissolved coloured matter also absorbs and is **left out**; exercise 2 comes
back to it.

>>> import math
>>> import jerlov
>>> wl, salinity, ratio = 490.0, 35.0, 0.01
>>> particles = jerlov.mobley2002_fournier_forand(ratio)
>>> aw = jerlov.pure_water_absorption_table(wl, source="pope1997")
>>> bw = jerlov.pure_water_scattering(wl, salinity_psu=salinity)
>>> def layer(top_m, chlorophyll):
...     a = aw + jerlov.bricaud1995_aph(wl, chlorophyll_mg_m3=chlorophyll)
...     bp = jerlov.morel2001_bbp(wl, chlorophyll_mg_m3=chlorophyll) / ratio
...     return jerlov.WaterLayer(
...         top_m=top_m, a=a, b=bw + bp, pure_water_b=bw,
...         phase_function=particles, station_salinity_psu=None,
...         polarisation=None)
>>> for chlorophyll in (0.1, 3.0):
...     x = layer(0.0, chlorophyll)
...     print(f"{chlorophyll:.1f} mg/m3   a {x.a:.4f}   b {x.b:.4f}")
0.1 mg/m3   a 0.0213   b 0.0757
3.0 mg/m3   a 0.0703   b 0.3474

A :class:`~jerlov.WaterLayer` reaches from its ``top_m`` to the top of the
next, and the last one down to the bottom, if there is one.

Two seas
--------

>>> def run(layers, seed):
...     return jerlov.monte_carlo_layered_light_field(
...         layers, wl, salinity_psu=salinity, cut_deg=1.0,
...         refractive_index=1.34, sun_zenith_deg=30.0,
...         wind=5.0, surface_facets="all",
...         depth_m=math.inf, bottom_albedo=None,
...         depths_m=[1.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0],
...         slab_m=1.0, zenith_step_deg=10.0, azimuth_step_deg=45.0,
...         photons=2_000, batches=10, seed=seed)
>>> clear = run([layer(0.0, 0.1)], seed=100)
>>> deep = run([layer(0.0, 0.1), layer(30.0, 3.0), layer(50.0, 0.1)],
...            seed=200)

``clear`` holds 0.1 mg/m3 at every depth. ``deep`` is the same with 3 mg/m3
between 30 and 50 m.

Inside the water
----------------

>>> print("depth, m   Kd: no layer    layer at 30 to 50 m")
depth, m   Kd: no layer    layer at 30 to 50 m
>>> for i in range(6):
...     print(f"{deep.depths_m[i]:3.0f} to {deep.depths_m[i + 1]:2.0f}"
...           f"   {clear.kd[i]:.4f}        {deep.kd[i]:.4f}")
  1 to 10   0.0262        0.0264
 10 to 20   0.0276        0.0276
 20 to 30   0.0285        0.0279
 30 to 40   0.0282        0.0938
 40 to 50   0.0288        0.0970
 50 to 60   0.0289        0.0308
>>> for i in (3, 5):
...     print(f"Ed at {deep.depths_m[i]:.0f} m   {clear.ed[i]:.3f}"
...           f"          {deep.ed[i]:.3f}")
Ed at 30 m   0.436          0.438
Ed at 50 m   0.247          0.065

.. figure:: ../figures/tutorial_layer.svg
   :alt: Ed at 490 nm with depth, with and without a chlorophyll layer
      between 30 and 50 m
   :width: 100%

   The same two runs. The lines part where the layer begins.

Kd is that of the water at each depth: about three times as high in the
layer, and back near its old value below it. Ed remembers what it has passed
through: below the layer about a quarter as much light is left as without
it.

One Kd for the whole column, or a water type chosen by the surface, would
miss all of this.

From above
----------

Now move the same layer, 20 m thick, up towards the surface, and look at R,
the share of the light that comes back up, at 1 m:

>>> middle = run([layer(0.0, 0.1), layer(10.0, 3.0), layer(30.0, 0.1)],
...              seed=300)
>>> top = run([layer(0.0, 3.0), layer(20.0, 0.1)], seed=400)
>>> r0, se0 = clear.eu_over_ed[0], clear.eu_over_ed_se[0]
>>> for name, f in (("no layer", clear), ("30 to 50 m", deep),
...                 ("10 to 30 m", middle), ("0 to 20 m", top)):
...     r, se = f.eu_over_ed[0], f.eu_over_ed_se[0]
...     d = (r - r0) / math.hypot(se, se0)
...     print(f"{name:<11} R {r:.4f} +- {se:.4f} ({d:+5.1f}) {r / r0 - 1:+4.0%}"
...           f"   Ed at 60 m {f.ed[6]:.3f}")
no layer    R 0.0341 +- 0.0008 ( +0.0)  +0%   Ed at 60 m 0.185
30 to 50 m  R 0.0328 +- 0.0007 ( -1.3)  -4%   Ed at 60 m 0.048
10 to 30 m  R 0.0299 +- 0.0008 ( -3.7) -12%   Ed at 60 m 0.047
0 to 20 m   R 0.0254 +- 0.0008 ( -7.8) -26%   Ed at 60 m 0.047

The light at 60 m is the same wherever the layer is. The reflectance is not:
the layer absorbs blue light and lowers it, by about a quarter at the surface
and about half that from 10 m; at 30 m these runs cannot tell it from no
layer.

The reason is the way there and back. Light that shows the layer from above
has to go down to it and return, and is weakened both ways. A layer whose
top is at depth z has its mark reduced by roughly exp(-2 Kd z):

>>> for z in (10.0, 30.0):
...     print(f"{z:.0f} m   {math.exp(-2 * clear.kd[1] * z):.2f}")
10 m   0.58
30 m   0.19

A quarter times these factors is close to what the runs show. More photons
would find the few percent left at 30 m, but no satellite measures the
sea's reflectance that well. It sees the top of the ocean, roughly the first
1 / Kd, and hardly a layer below that.

``examples/chlorophyll_profile.py`` goes on from here: a smooth peak instead
of a block, and which uniform sea it is taken for. The page `Sun, wind and a
hidden layer <../light.html>`_ shows that sea under other suns and winds.

Exercises
---------

1. How thick is the part of this clear sea that a satellite sees, by that
   rule?
2. :func:`~jerlov.morel2001_kd` gives Kd from chlorophyll directly, as fitted
   to measurements at sea. Compare it with the Kd computed here for 0.1 and 3
   mg/m3. What could explain the difference?

Answers
-------

1. One over Kd:

   >>> print(f"{1 / clear.kd[0]:.0f} m")
   38 m

2. Side by side:

   >>> for chlorophyll, kd in ((0.1, clear.kd[1]), (3.0, deep.kd[3])):
   ...     fitted = jerlov.morel2001_kd(wl, chlorophyll_mg_m3=chlorophyll)
   ...     print(f"{chlorophyll:.1f} mg/m3   here {kd:.3f}   at sea {fitted:.3f}")
   0.1 mg/m3   here 0.028   at sea 0.031
   3.0 mg/m3   here 0.094   at sea 0.171

   The computed values are low, and more so at 3 mg/m3. The sea has what
   this chapter left out, first of all the dissolved matter that comes with
   phytoplankton and absorbs blue light. The calculation was right about the
   water it was given; the water was not complete.
