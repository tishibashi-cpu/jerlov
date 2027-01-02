.. meta::
   :description: Water types that change with depth, and light for
      photosynthesis (PAR) under water, calculated with the jerlov Python
      package.

Light with depth
================

The type changes with depth
---------------------------

The classification is defined on the top 10 m, but clarity does not stay put.
Water that is Jerlov I at the surface is typically IB below 40 m; turbid
coastal water clears as you go down.

.. code-block:: python

   jerlov.water_type_at_depth("I", 60.0)     # 'IB'
   jerlov.water_type_at_depth("3C", 45.0)    # 'II'
   jerlov.water_type_at_depth("9C", 15.0)    # None: the paper declined to say
   jerlov.water_type_at_depth("I", [0, 30, 60])   # array(['I', 'IA', 'IB'], dtype=object)

``None`` means fewer than ten measurement campaigns supported a declaration, so
nothing is asserted. This is a lookup, not a correction applied on your
behalf.

To carry the downwelling irradiance down through that profile, with each 10 m
layer attenuating by the Kd of its own type:

.. code-block:: python

   d = jerlov.descend("1C", 45.0, wl)        # source="jerlov1976" by default
   d.layers          # ((0, 10, '1C'), (10, 20, '1C'), (20, 30, 'III'), ..., (40, 45, 'II'))
   d                 # <Descent 1C to 45 m: 1C 0-20, III 20-40, II 40-45 m; Kd from jerlov1976; ...>
   scene = jerlov.Scene.at_depth(jerlov.water("II"), 45.0, surface, wl, kd=d)

It refuses to go through a layer the paper declared nothing for, rather than
carrying the last type on: 3C stops at 70 m, 9C at 10 m.
``jerlov.profile_depth("3C")`` says how far a descent can go, and
``d.transmittance_at(z)`` gives any depth above the descent's bottom without
descending again.

Light for photosynthesis
------------------------

PAR, the photon flux from 400 to 700 nm, attenuated wavelength by wavelength
rather than with one coefficient, and the depth at which it falls to 1
percent of its surface value:

.. code-block:: python

   p = jerlov.par_profile(surface, wl, [0, 25, 50], kd=d, unit="energy")
   p.par                      # umol photons m-2 s-1 at each depth
   p.fraction                 # PAR(z) / PAR(0)
   p.depth_of_fraction(0.01)  # m
   p.kd_par(0, 1)             # effective Kd(PAR) over the top metre, 1/m
   p.spectrum_at(25)          # photons per nm at 25 m, on p.wavelengths_nm

``kd`` is a ``Water`` carrying Kd, an array, or a ``Descent``. ``unit`` has no
default, because PAR counts photons and an energy spectrum read as photons is
weighted wrongly with no sign of it. This is planar PAR, from Ed. PAR on
scalar irradiance, what a spherical sensor reads, is larger by a factor that
depends on the light field, which the package does not model; give it as the
mean cosine (Ed - Eu) / E0 and the reflectance Eu / Ed, neither of which has
a default:

.. code-block:: python

   p.scalar_par(mean_cosine=0.75, reflectance=0.02)   # E0 = Ed (1 - R) / mu

``reflectance=0`` leaves out the upwelling light, as a choice you make
(DECISIONS.md section 59).
``band=(lo, hi)`` integrates over another band instead, such as part of PAR
for the share of one colour; outside 400-700 nm the result is a photon flux
in that band, not PAR, and ``p.band_nm`` says which. ``photon_weight=`` weights
each photon by its wavelength, for a pigment's absorption or a receptor's
sensitivity, and the depths and Kd then follow the weighted flux.

A measured Kd with a standard uncertainty gives a range as well:

.. code-block:: python

   w = jerlov.Water.from_measurements(wl, kd=measured_kd,
                                      uncertainty={"kd": sigma_kd})
   p = jerlov.par_profile(surface, wl, [0, 25, 50], kd=w, unit="energy")
   p.depth_of_fraction_bounds(0.01)   # (shallower, deeper), m, Kd +- 1 sigma
   p.par_bounds(k=2)                  # (lower, higher) PAR, Kd +- 2 sigma

``kd_uncertainty=`` does the same beside an array ``kd``. The errors are taken
as fully correlated between wavelengths, the widest range any errors within
k sigma can give (DECISIONS.md section 57). The published types carry no
uncertainty, so they and ``descend`` give no range.

Jerlov measured quanta irradiance, 350-700 nm, by water type, and his
tables are shipped for checking against, with
``band=jerlov.QUANTA_BAND_NM`` to integrate over his band:

.. code-block:: python

   jerlov.jerlov1977_quanta("II")   # <QuantaLevels II: 30% 10.5 m, 10% 24 m, 3% 39 m, 1% 52 m; ...>

From II to 3C the package agrees with them within 2 m at every level. For
Jerlov I it agrees only through ``descend``; for IB it puts the 1 percent
level a third too deep, because Jerlov's IB water grew more turbid below
15 m; the profiles of quanta and the spectra measured at the stations he
drew on show the same. DATA.md section 22; DECISIONS.md sections 53-56.

Tyler measured the radiance from every direction at seven depths in a deep
lake, and his tables are shipped too, for checking a radiative transfer
model against:

.. code-block:: python

   jerlov.tyler1958_radiance(41.3)  # <RadianceDistribution Tyler 1958, 41.3 m, 19 tilts x 10 azimuths>

Since 1.33.0 the package computes a light field by Monte Carlo,
:func:`~jerlov.monte_carlo_light_field`, with every choice that sets it a
required argument: the phase function, the sun or an overcast sky, the
depth and the bottom, the photons and the seed among them. It gives Ed, Eu,
Eo, Kd, the mean cosine, the radiance in cells, the radiance looking
straight down at each depth by a collision estimator (``lu``, since
1.36.0, which stays precise where few photons come back) and rrs, each with its
standard error over batches, and says what it leaves out. Layers, Raman
scattering and polarisation have come since, below; for an atmosphere, use
OSOAA or HydroLight. :doc:`../tutorial/index` starts from nothing. Since 1.34.0 it takes a wind for a surface of Cox and
Munk's slopes, and since 1.35.0 ``surface_facets`` says whether light
that a facet sends back towards the surface is dropped, as OSOAA does
(``"one"``), or followed over every facet it meets (``"all"``); with the
sun 80 degrees from the zenith that is about 3 percent of the light that
enters (DECISIONS.md sections 139 and 141). ``examples/radiance_distribution.py`` compares it with
Tyler's tables, and it does not match them. DATA.md section 23; DECISIONS.md
section 138.

.. code-block:: python

   import math
   iii = jerlov.water("III")
   f = jerlov.monte_carlo_light_field(
       float(iii.a(500.0)), float(iii.b(500.0)), 500.0,
       pure_water_b=float(jerlov.pure_water_scattering(500.0, salinity_psu=35.0)),
       salinity_psu=35.0,
       phase_function=jerlov.petzold_scattering("NUC 2240"),
       station_salinity_psu=35.0, cut_deg=1.0, refractive_index=1.34,
       sun_zenith_deg=30.0, depth_m=math.inf, bottom_albedo=None,
       depths_m=[2.0, 5.0, 10.0], slab_m=1.0, zenith_step_deg=10.0,
       azimuth_step_deg=45.0, photons=20_000, batches=4, seed=0,
       wind="flat",    # or the wind speed in m/s, since 1.34.0
       polarisation=None)   # or the particles' ScatteringMatrix, since 1.37.0
   f.kd, f.kd_se    # Kd from 2 to 5 m and from 5 to 10 m, and their errors

Since 1.37.0 the same function can carry the light as Stokes vectors, under
a flat surface and, since 1.37.1, under waves. The particles' scattering
matrix is then a required argument, a :class:`~jerlov.ScatteringMatrix` of
F12, F22, F33, F34 and F44 over F11 at stated angles with its source; no
water type fixes it, and since 1.38.0 the package ships one with its caveat,
:func:`~jerlov.kokhanovsky2003_scattering_matrix`, Kokhanovsky's (2003) fit
to Voss and Fry's (1984) measurements of sea water, whose matrix is the
whole water's and so counts pure water's polarisation twice where water is
much of the scattering. The result adds Q, U and V in the radiance's cells
and Q and U of ``lu``. In the waters it was checked on, the scalar equation
misses the radiance straight up by up to 7 percent (DECISIONS.md section
149). V is 2 Im(E1 E2*) for fields with the time factor exp(-i omega t):
positive when the field turns anticlockwise seen looking along the
direction of travel (left-handed in Mishchenko, Travis and Lacis's 2002
words); Fresnel's matrices and the Mie F34 follow it, and the book's F34
has the opposite sign because its U does (DECISIONS.md section 185).

Since 1.41.0, :func:`~jerlov.monte_carlo_layered_light_field` takes water
in layers: a list of :class:`~jerlov.WaterLayer`, each with the depth of
its top, its own a, b and pure water's b, the particles' phase function
and, for the vector equation, their scattering matrix. Free paths are
drawn with the largest c of the layers, and a path's end is a scattering
with the probability c / c_max of the layer it ends in (null collisions,
exact for layers). One layer gives :func:`~jerlov.monte_carlo_light_field`'s
result bit for bit; every argument is required, ``wind`` and
``surface_facets`` too. It was checked against problem 3 of Mobley et al.
(1993), stratified water, and against an independent implementation with
two layers of different particles and matrices (DECISIONS.md sections 164
and 165). `chlorophyll_profile.py <https://github.com/tishibashi-cpu/jerlov/blob/main/examples/chlorophyll_profile.py>`_
puts a deep chlorophyll peak into layers and finds the uniform sea that
reflects the same.

Since 1.46.0, :func:`~jerlov.discrete_ordinates_light_field` answers much of
the same without noise, by discrete ordinates: Ed, Eu, Eo, Kd, the mean cosine,
the radiance looking straight down and rrs, for the same layers, sun, sky, bottom
and waves. It takes hundredths of a second, and about a second more the first
time a wind is used. Every argument is required here too, the number of
directions among them. Each value comes with an ``_error``, the change from a
solution with half the directions; that is how far the method has converged,
not a standard error.

>>> import jerlov
>>> water = jerlov.WaterLayer(
...     top_m=0.0, a=0.1, b=0.3, pure_water_b=0.003,
...     phase_function=jerlov.mobley2002_fournier_forand(0.0183),
...     station_salinity_psu=None, polarisation=None)
>>> field = jerlov.discrete_ordinates_light_field(
...     [water], 500.0, salinity_psu=35.0, cut_deg=0.1,
...     refractive_index=1.34, sun_zenith_deg=30.0, sky_share=0.0,
...     depth_m=float("inf"), bottom_albedo=None, depths_m=[0.0, 10.0],
...     directions=32, wind="flat", surface_facets=None)
>>> print(f"Kd {field.kd[0]:.4f} per m, rrs {field.rrs:.5f} per sr")
Kd 0.1275 per m, rrs 0.00595 per sr

What it adds is what the result answers to.
:meth:`~jerlov.DiscreteOrdinatesLightField.sensitivity` gives the derivatives
of one quantity by each layer's a and b, by the bottom's albedo and by the
sky's share:

>>> s = field.sensitivity(("kd", 0))
>>> print(f"by a {s.by_a[0]:.2f}, by the particles' b "
...       f"{s.by_particle_b[0]:.3f}")
by a 1.13, by the particles' b 0.060

and :meth:`~jerlov.DiscreteOrdinatesLightField.uncertainty` what uncertain a
and b do to it. How far the two go together has to be given, since only who
measured them knows; among the waters Williamson & Hollins gave one type the
median correlation is 0.4 (DECISIONS.md section 233). Here both are uncertain by
a tenth, taken in their logarithms:

>>> u = field.uncertainty(
...     [("kd", 0), "rrs"], deviations={("a", 0): 0.1, ("particle_b", 0): 0.1},
...     correlation=[[1.0, 0.4], [0.4, 1.0]], logarithms=True)
>>> print(f"Kd {u.deviation[0]:.3f}, rrs {u.deviation[1]:.3f}")
Kd 0.095, rrs 0.100

The shape of the particles' phase function is held in these. Since 1.49.0
:meth:`~jerlov.DiscreteOrdinatesLightField.phase_sensitivity` gives what each range
of scattering angles does, and the particles' backscattered share is an input of
``uncertainty`` too, ``("particle_backscatter_ratio", k)``. The share scales the function beyond
90 degrees as one, a and b held, and is a rough guide: for a Fournier-Forand function with 10
percent more or less of it, it told 0.68 to 0.98 of the change of ln rrs, but 0.28 to 0.54
of that of ln Kd. Between Petzold's stations it told neither, and could have the wrong sign.
The ranges, in tens of degrees, told both to within 0.07 (DECISIONS.md section 250):

>>> p = field.phase_sensitivity("rrs", [0.0, 90.0, 150.0, 170.0, 180.0])
>>> print((p.by_vsf[0] / p.value).round(2))
[0.1  0.19 0.45 0.02]

Since 1.47.0 the result gives the radiance in other directions too
(DECISIONS.md sections 240 and 241). A direction is that of the light, as in the
Monte Carlo: a zenith angle above 90 goes up, and azimuth 0 is away from the sun.
A sensor above the water that looks down at 40 degrees from the vertical, 135
degrees round from the sun's azimuth, sees light that travelled at 28.7 degrees from the
vertical below a flat surface:

>>> import math
>>> below = math.degrees(math.asin(math.sin(math.radians(40.0)) / 1.34))
>>> seen = field.radiance(180.0 - below, 135.0)
>>> print(f"{seen.radiance[0] / field.lu[0]:.3f} of that straight up")
1.073 of that straight up

``("radiance", 0, zenith, azimuth)``, and ``"radiance_over_ed"`` for the
reflectance towards such a sensor, are quantities that ``sensitivity`` and
``uncertainty`` take. The sun's own beam is not in the radiance, and close to it
the method does not hold: a direction within 180 / ``directions`` degrees of it,
and further with waves, is refused.
`slanted_sensor.py <https://github.com/tishibashi-cpu/jerlov/blob/main/examples/slanted_sensor.py>`_
says by how much a tilted sensor and one that looks straight down differ, and
which way to turn it so that the phase function hardly matters.

:doc:`../tutorial/what_it_hangs_on` goes through this from the start, and
`which_error_matters.py <https://github.com/tishibashi-cpu/jerlov/blob/main/examples/which_error_matters.py>`_
asks which of a and b to measure better.

The Monte Carlo stays the one to use for polarisation, Raman light, the radiance
close to the sun's beam and water that absorbs nothing, and the two are the check of each
other: over 40 waters drawn at random they agree within three standard
errors in 95 percent of the values (DECISIONS.md section 237).

Since 1.39.0, :func:`~jerlov.monte_carlo_raman_light_field` adds the light
that Raman scattering by water shifts into the wavelength from a shorter
one, by the same method: the water at both wavelengths, the irradiance at
the shorter one over that at the longer, the Raman coefficient, its
depolarisation ratio, whether the irradiances count energy or quanta and
whether the absorption at the shorter wavelength already counts the Raman
loss are all required. The package ships no Raman coefficient: the
published values at 488 nm differ by 12 percent (DATA.md section 56). It
was checked against Mobley et al.'s (1993) Raman problem (DECISIONS.md
sections 153 and 156). Since 1.40.0 it carries the Stokes vectors too,
with ``polarisation=`` the particles' :class:`~jerlov.ScatteringMatrix` as
:func:`~jerlov.monte_carlo_light_field` takes it: the Raman scattering
matrix is Kattawar & Xu's (1994), which is pure water's form with the
depolarisation ratio the function already takes (DECISIONS.md section
158). Leaving ``polarisation`` out takes the scalar equation with a
FutureWarning. `raman_red_light.py <https://github.com/tishibashi-cpu/jerlov/blob/main/examples/raman_red_light.py>`_
shows where the red under water is the sun's and where it is Raman light.

Since 1.42.0, :func:`~jerlov.monte_carlo_layered_raman_light_field` does
the same in water of layers: the water at the emitted wavelength and at
the exciting one as two lists of :class:`~jerlov.WaterLayer` with the
same tops, phase functions and matrices, the Raman arguments the run's.
Each Raman photon is born in the layer the exciting light scatters in
and travels the layers at the emitted wavelength. One layer gives
:func:`~jerlov.monte_carlo_raman_light_field`'s result bit for bit; it
was checked against an independent implementation that tracks the light
exactly through two layers (DECISIONS.md section 166).

Since 1.43.0 the particles can be spheres of a size distribution, by Mie
theory: :func:`~jerlov.mie_junge` and :func:`~jerlov.mie_lognormal` take
the law's parameters, the particles' refractive index relative to the
water and the water's own, none of them defaulted, and return a
:class:`~jerlov.MieScattering`, which any of the Monte Carlo functions
(and a :class:`~jerlov.WaterLayer`) takes as ``phase_function``, its
``matrix`` as ``polarisation``:

.. code-block:: python

   mie = jerlov.mie_junge(450.0, slope=4.0, r_min_um=0.05, r_max_um=20.0,
                          refractive_index=1.05 + 0.0005j,
                          medium_refractive_index=1.34)
   jerlov.monte_carlo_light_field(
       0.1, 0.5, 450.0, phase_function=mie, polarisation=mie.matrix, ...)

The a and b are still yours: Mie theory gives the shape of the
scattering and the cross sections per particle, not how many particles
there are. One sphere follows Wiscombe (1979) and was checked against
his printed results and the radiative transfer code OSOAA (DECISIONS.md
sections 167 and 169).

Since 1.44.0 the particles can also be spheroids of one aspect ratio in
random orientation: :func:`~jerlov.spheroid_junge` and
:func:`~jerlov.spheroid_lognormal` take the same arguments and the aspect
ratio a / b (a normal to the axis of symmetry), and return a
:class:`~jerlov.SpheroidScattering`, which the Monte Carlo functions take
as they take a :class:`~jerlov.MieScattering`. They are refused beyond
this range: a / b from 0.5 to 3, the real part of the
relative index from 1.01 to 1.53 and its imaginary part to 0.01, and
equal-volume radii to a size parameter of 30 (about 2 micrometres at
550 nm in water). A call takes seconds to minutes (DECISIONS.md sections
188 and 189). Since 1.45.0 a mixture of aspect ratios can be given with
their number fractions (``aspect_weights``), and soft particles, a real
part of at most 1.05 and an imaginary part of at most 0.005, may reach a
size parameter of 40, about 2.6 micrometres
(:func:`~jerlov.size_parameter_max`); beyond it double precision no
longer holds the results to 1e-6 (DECISIONS.md sections 190 to 192).

Within that range not every hard particle can be computed. Up to these size
parameters every shape checked converged, a / b from 0.5 to 3:

.. list-table::
   :header-rows: 1

   * - Real part of the relative index
     - Size parameter
     - Radius at 550 nm in water
   * - up to 1.2
     - 30
     - 1.96 micrometres
   * - up to 1.3
     - 27.5
     - 1.80 micrometres
   * - up to 1.4
     - 22.5
     - 1.47 micrometres
   * - up to 1.53
     - 20
     - 1.31 micrometres

Beyond them the shapes near a / b 0.5, 2 and 3 can fail to converge. The call
then ends with a ``RuntimeError`` that names the particle, and returns no
value. Shapes from 0.67 to 1.5 converged up to 30 at every index checked.
Near the sizes of the table the cross sections hold to 4e-6 and the phase
function to 0.06 percent, against extended precision.
Minerals in sea water, at 1.15 to 1.2 relative to the water, are not affected
(DECISIONS.md section 221).

`particles_to_light_field.py <https://github.com/tishibashi-cpu/jerlov/blob/main/examples/particles_to_light_field.py>`_
goes from a size distribution and a volume of particles to a, b and the
light field, with spheres and with flat spheroids.

What that limit cuts off depends on the size distribution. For spheres
under Junge's law from 0.05 to 50 micrometres at 550 nm, with relative
indices of 1.02, 1.05 and 1.05 + 0.005i, those beyond a size parameter of
40 give:

.. list-table::
   :header-rows: 1

   * - Slope
     - Share of the scattering
     - Share of the backscattering
   * - 3.5
     - 41 to 81 %
     - 8 to 36 %
   * - 4
     - 22 to 64 %
     - 1 to 6 %
   * - 4.5
     - 10 to 41 %
     - under 1 %

So for slopes of 4 and above the backscattering is nearly whole within
the limit, and what is missing is mostly light sent forward. The rest of
the distribution can be computed as spheres with
:func:`~jerlov.mie_junge`, but spheres are not spheroids: from size
parameters of 40 to 100, at an index of 1.05 and a / b of 0.5, 2 and 3,
the extinction of spheres of equal volume is 11 to 24 % low. More exact
methods for these sizes exist in the repository's ``tools``, not in the
package: they are too slow or miss the backscattering (DECISIONS.md
section 199).

Under a wavy surface the light flickers. Two field studies that give it only
in figures are shipped as values read off those figures, each with its
conditions and the precision of the reading:

.. code-block:: python

   jerlov.darecki2011_irradiance_cv()     # CV of Ed, 0.86-9.58 m, 443/532/670 nm
   jerlov.darecki2011_radiance_cv("a")    # CV of radiance, 13 angles in the sun's plane
   jerlov.gernez2009_cv_by("sun_zenith_deg")  # CV of Ed at 510 nm against the sun's zenith angle
   jerlov.darecki2011_spectral_cv()       # CV of Ed at 410-670 nm on five days of wind
   jerlov.gernez2009_cv_by("kd490_per_m") # ... against wave height, wind or Kd(490)
   jerlov.gernez2009_cv_by("wind_m_s", sky="overcast")    # overcast; or irradiance="Eu"
   jerlov.gernez2009_spectral_cv("Eu")    # CV of Eu at 412-683 nm, clear and overcast
   jerlov.gernez2009_band_cv("wind_m_s")  # CV of Ed at six bands against the conditions
   jerlov.gernez2009_diffuse_share()      # the sky's share of the light, as printed

They carry ``status = read_from_figure``. The package does not model the
fluctuations, which depend on the wind, the waves and the collector as much
as on the water. DATA.md sections 24 and 25; DECISIONS.md section 42.
