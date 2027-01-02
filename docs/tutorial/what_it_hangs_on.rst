.. meta::
   :description: How much Kd and reflectance change with absorption and
      scattering, and what uncertain measurements of them do, from a light
      field without noise in Python.

5. What the answer hangs on
===========================

Chapter 3 changed one setting at a time and asked whether the change could be
seen above the noise. Sometimes it could not. The package has a second method,
without photons and so without noise. It gives less, no polarisation
and nothing close to the sun's beam, but what it gives is exact enough to ask a sharper
question: how much does the answer change when an input changes a little?

The same water, without noise
-----------------------------

The water is described as a layer, as in chapter 4, here a single one:

>>> import math
>>> import jerlov
>>> wl = 500.0
>>> water = jerlov.water("III")
>>> a, b = water.a(wl), water.b(wl)
>>> bw = jerlov.pure_water_scattering(wl, salinity_psu=35.0)
>>> def layer(a, b, backscattered=0.018):
...     return jerlov.WaterLayer(
...         top_m=0.0, a=a, b=b, pure_water_b=bw,
...         phase_function=jerlov.mobley2002_fournier_forand(backscattered),
...         station_salinity_psu=None, polarisation=None)
>>> def solve(layer, directions=32):
...     return jerlov.discrete_ordinates_light_field(
...         [layer], wl, salinity_psu=35.0, cut_deg=1.0,
...         refractive_index=1.34, sun_zenith_deg=30.0, sky_share=0.0,
...         depth_m=math.inf, bottom_albedo=None, depths_m=[1.0, 5.0, 10.0],
...         directions=directions, wind="flat", surface_facets=None)
>>> f = solve(layer(a, b))
>>> print(f"Kd {f.kd[1]:.4f}   error {f.kd_error[1]:.7f}")
Kd 0.1114   error 0.0000003
>>> print(f"rrs {f.rrs:.5f}   error {f.rrs_error:.7f}")
rrs 0.00692   error 0.0000008

Most of the settings are those of chapter 2. Two are new. ``sky_share`` is
how much of the light comes from an even sky rather than the sun, and
``directions`` is how finely the method divides the directions of light. It
follows light in that many directions in place of photons.

The error printed is not a standard error, since nothing is drawn at random.
It is how much the answer moved from a run with half as many directions. Here
it is far below anything that matters. In chapter 6 the photons give the same
Kd and rrs, within their standard errors.

How much for one percent
------------------------

``sensitivity`` gives the derivative of one quantity by every coefficient.
The quantity is named as ``"rrs"``, or as a pair such as ``("kd", 1)``, the
second value of ``kd``, from 5 to 10 m.

>>> s = f.sensitivity(("kd", 1))
>>> print(f"dKd/da {s.by_a[0]:.3f}   dKd/db {s.by_particle_b[0]:.3f}")
dKd/da 1.157   dKd/db 0.066

So 0.01 per metre more absorption adds a little more than 0.01 to Kd, and as
much more scattering adds about a twentieth of that. Derivatives are easier
to compare as percent for a percent. Multiply each by its coefficient and
divide by the answer:

>>> def for_one_percent(quantity):
...     s = f.sensitivity(quantity)
...     print(f"{str(quantity):<11} a {s.by_a[0] * a / s.value:+.2f}   "
...           f"particles' b {s.by_particle_b[0] * (b - bw) / s.value:+.2f}   "
...           f"pure water's b {s.by_pure_water_b[0] * bw / s.value:+.2f}")
>>> for quantity in (("kd", 1), "rrs"):
...     for_one_percent(quantity)
('kd', 1)   a +0.87   particles' b +0.17   pure water's b +0.02
rrs         a -1.02   particles' b +0.78   pure water's b +0.24

One percent more a raises Kd by nearly one percent, one percent more of the
particles' b by about a sixth of one. Kd is mostly about absorption. For rrs
absorption and scattering pull against each other, and scattering, the
particles' and pure water's together, pulls as hard as absorption: the one
sends light back that the other would remove.

The three numbers for rrs add up to zero. That is no accident. Make a and b
both twice as large, pure water's part too, and the light does the same
things in half the depth. Seen from above nothing has changed. A reflectance
can tell the ratio of b to a, and not how much there is of both.

See for yourself
----------------

A derivative is a claim about a small change, so make one. With 10 percent
more a:

>>> more = solve(layer(1.1 * a, b))
>>> print(f"Kd {more.kd[1] / f.kd[1] - 1:+.3f}   rrs {more.rrs / f.rrs - 1:+.3f}")
Kd +0.087   rrs -0.092

Nine tenths of ten percent for Kd, as promised, and close to minus ten for
rrs. The second is a little less than the derivative says, because rrs goes
about as 1 / a, and that is a curve. The larger the change, the more the
curve counts.

If a and b are uncertain
------------------------

Suppose a is known to 10 percent and the particles' b to 20. What is Kd
worth, and rrs? ``uncertainty`` works that out from the derivatives. It wants
one more thing, the correlation of the two errors, and will not guess it. Two
values measured by one instrument may well be wrong together:

>>> for r in (-0.5, 0.0, 0.5):
...     u = f.uncertainty(
...         [("kd", 1), "rrs"],
...         deviations={("a", 0): 0.10, ("particle_b", 0): 0.20},
...         correlation=[[1.0, r], [r, 1.0]], logarithms=True)
...     print(f"correlation {r:+.1f}   Kd {100 * u.deviation[0]:.0f} percent"
...           f"   rrs {100 * u.deviation[1]:.0f} percent")
correlation -0.5   Kd 8 percent   rrs 22 percent
correlation +0.0   Kd 9 percent   rrs 19 percent
correlation +0.5   Kd 11 percent   rrs 14 percent

``logarithms=True`` says that the deviations are fractions of a and b, and
that those of the answers are fractions too. It also follows the curve of 1 /
a, and is the one to use when the errors are more than a few percent.

The same two errors make rrs known to 22 percent or to 14. If a and b are too
high together, Kd gets both errors and rrs is spared, since their ratio is
nearly right. If one is too high where the other is too low, it is the other
way round. An uncertainty given for a and b without their correlation leaves
this open.

The shape of the phase function
-------------------------------

The derivatives so far are by a and b, with the shape of the phase function held.
That shape is an input too, and seldom measured. Take a backscattered share
of 0.030 in place of 0.018, both of them plausible:

>>> other = solve(layer(a, b, backscattered=0.030))
>>> print(f"Kd {other.kd[1] / f.kd[1] - 1:+.2f}   rrs {other.rrs / f.rrs - 1:+.2f}")
Kd +0.09   rrs +0.52

For Kd that is like the errors above. For rrs it is twice as much as the
worst of them. No care spent on a and b makes up for it. The first question
about an uncertainty is which inputs it counts.

``phase_sensitivity`` says which scattering angles do this. Give it the edges
of the ranges you want to tell apart:

>>> p = f.phase_sensitivity("rrs", [0, 90, 150, 170, 180])
>>> for k in range(4):
...     print(f"{p.edges_deg[k]:3.0f} to {p.edges_deg[k + 1]:3.0f}   "
...           f"{100 * p.share[0, k]:5.2f} percent of b   "
...           f"{100 * p.by_vsf[0, k] / p.value:3.0f} percent of rrs")
  0 to  90   98.20 percent of b    12 percent of rrs
 90 to 150    1.57 percent of b    21 percent of rrs
150 to 170    0.20 percent of b    43 percent of rrs
170 to 180    0.03 percent of b     2 percent of rrs

The last column is what rrs gains, as a percent for a percent, when the
particles scatter more into that range. A five-hundredth of the scattering
carries two fifths of the answer. This light has been scattered once. The
sun's beam goes down at 22 degrees under the water, and to come straight up it must turn by
158. Move the sun and another angle takes over. The four numbers add up to 78, the
particles' b of the table above.

The backscattered share can also stand among the uncertain inputs, as
``("particle_backscatter_ratio", 0)``. It moves everything beyond 90 degrees by
one factor, and real functions do not differ so simply. Between the two above
that makes the change of rrs too small, and that of Kd by more than half.

``examples/which_error_matters.py`` goes on from here, over wavelengths and
over depth: which of a and b to measure better, and from how deep rrs comes.

Exercises
---------

1. Check the claim about doubling: solve the water with a, b and pure
   water's b all twice as large. What should Kd do?
2. You can halve the error of a or that of b, not both. Which, if you want
   Kd? Which, if you want rrs? Take them as independent.

Answers
-------

1. rrs stays. Kd at a given optical depth doubles, so compare it over half the
   depths:

   >>> twice = jerlov.discrete_ordinates_light_field(
   ...     [jerlov.WaterLayer(
   ...         top_m=0.0, a=2 * a, b=2 * b, pure_water_b=2 * bw,
   ...         phase_function=jerlov.mobley2002_fournier_forand(0.018),
   ...         station_salinity_psu=None, polarisation=None)],
   ...     wl, salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
   ...     sun_zenith_deg=30.0, sky_share=0.0, depth_m=math.inf,
   ...     bottom_albedo=None, depths_m=[0.5, 2.5, 5.0], directions=32,
   ...     wind="flat", surface_facets=None)
   >>> print(f"rrs {twice.rrs / f.rrs:.4f} times, Kd {twice.kd[1] / f.kd[1]:.4f}")
   rrs 1.0000 times, Kd 2.0000

2. ``parts`` holds what each error would do alone:

   >>> for name, errors in (("as they are", (0.10, 0.20)),
   ...                      ("a halved", (0.05, 0.20)),
   ...                      ("b halved", (0.10, 0.10))):
   ...     u = f.uncertainty(
   ...         [("kd", 1), "rrs"], deviations=dict(zip(
   ...             (("a", 0), ("particle_b", 0)), errors)),
   ...         correlation=[[1.0, 0.0], [0.0, 1.0]], logarithms=True)
   ...     print(f"{name:<12} Kd {100 * u.deviation[0]:4.1f}   "
   ...           f"rrs {100 * u.deviation[1]:4.1f} percent")
   as they are  Kd  9.4   rrs 18.6 percent
   a halved     Kd  5.6   rrs 16.4 percent
   b halved     Kd  8.8   rrs 12.8 percent

   Measure a better for Kd, and b for rrs. The errors do not simply add: they
   add in squares, so the larger part hides the smaller, and improving the
   smaller one hardly helps.
