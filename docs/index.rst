.. meta::
   :description: jerlov is a Python package of the Jerlov optical water types:
      absorption, scattering and diffuse attenuation from the papers that
      published them, with provenance, and what follows from them.

jerlov
======

Version |release| · `Release notes`_ · `Citation metadata`_

The inherent optical properties of the Jerlov optical water types, with
provenance.

Jerlov's classification sorts sea water into a handful of types, from the
clearest oceanic water, type I, to turbid coastal water, 9C. This package
gives each type's absorption, scattering and diffuse attenuation from the
papers that published them, and builds on them: the light at depth, the
euphotic zone, how a coloured object looks through water, the heating of
the upper ocean, and, with a visual pigment template and a model of receptor
noise, how far apart two colours are to an eye.

.. figure:: figures/kd_types.svg
   :alt: Kd of the ten Jerlov types from 350 to 700 nm, and the colour of
      the daylight left at 10 m in each
   :width: 100%

   The ten types as Jerlov (1976) gave them: how fast daylight fades with
   depth, Kd, and the colour of what is left at 10 m, white-balanced at the
   surface and clipped to sRGB (the sun 30 degrees from the zenith, Kd
   constant with depth).
   Drawn from the package by ``tools/site_figures.py``.

Every coefficient carries the source it came from. Values that a published
table got wrong are flagged rather than quietly repaired, and quantities
that the data do not determine are refused rather than guessed.

**How the data are checked.** Each table has a build script. Where
published equations determine the values, tests check the calculations.
For observations we check transcriptions and selection criteria. Values
read from plots are identified as such. Reproducing published numbers
does not independently validate the underlying measurements.

**What is not claimed.** That this predicts what a camera will record
under water. That would need measurements which, as far as we can tell,
have not been made. DATA.md_ records what is uncertain and DECISIONS.md_
records where the model stops.

Installing
----------

.. code-block:: console

   pip install jerlov

It needs Python 3.11 or later and NumPy 1.24 or later.

Optional acceleration
~~~~~~~~~~~~~~~~~~~~~

``pip install "jerlov[native]"`` adds a C++ extension, ``jerlov-native``.
There are wheels for Linux, Windows and macOS; elsewhere pip builds it, with
a C++17 compiler and the Python development headers. The extension computes Mie coefficients (up to
16 radii per angular product), the two-way recurrence for spheroid
orientation averaging, and large Monte Carlo phase-table lookups.

Set ``JERLOV_BACKEND`` before importing jerlov. The default ``auto`` uses
the extension if installed. Choose ``python`` to force the original
implementation, or ``cpp`` to require the extension. The public calls
and units are the same. Floating-point results may differ in the last
digits. Record the backend when comparing runs.

To use more cores, set ``JERLOV_WORKERS`` before importing the package
(default 1, range 1 to 32). Start with 2 or 4 and one BLAS thread.
The native path distributes large Mie angular products and Monte Carlo
batches across threads. Spheroids use spawned processes, so run those
calculations inside ``if __name__ == "__main__":`` in an importable
script. In a notebook, use one worker for spheroids. Keep the seed and
batch count fixed when comparing Monte Carlo results. The Python backend
stays serial.

A first calculation
-------------------

>>> import jerlov
>>> w = jerlov.water("III")    # Williamson & Hollins (2022)
>>> w
<Water III source=williamson2022 300-800 nm, a, b>
>>> print(f"at 550 nm, per metre: a {w.a(550):.4f}, "
...       f"b {w.b(550):.4f}, c {w.c(550):.4f}")
at 550 nm, per metre: a 0.0878, b 0.2870, c 0.3748

The 550 nm values come from the published model. The nearest retained
measurements for type III are at 532 and 555 nm. Use
``jerlov.measured_points("III", "a")`` for the absorption observations.

The default source covers IB, II, III, 1C, 3C and 5C. For I, IA, 7C or 9C,
choose another source. For example, ``jerlov.water("I", source="jerlov1976").kd(550)``
gives 0.063 m⁻¹. Beam attenuation ``c = a + b`` describes losses from a
narrow beam. For the decrease of downwelling daylight use the diffuse
attenuation coefficient ``Kd``, which also depends on the light field.

The source is part of the answer. The same type has different coefficients
in different papers, so :func:`jerlov.water` takes ``source=``, and the
:class:`jerlov.Water` it returns says where its numbers came from and what
is doubtful about them.

Pages to look at
----------------

Use **Link to these settings** on each interactive page to share the
selected conditions. The link updates as the controls change.

- `Daylight on the way down <dive.html>`_: the colour and amount of
  sunlight left at each depth in the ten types, from 0 to 100 m, with the
  same water all the way down or as it typically changes.
- `Where the sources disagree <disagree.html>`_: the open questions,
  one figure each.
- `The waters side by side <waters.html>`_: every source of each type on
  one set of axes, a, b, c and Kd.
- `When the bottom shows through <shallow.html>`_: a bottom of chosen
  depth and albedo under each type, and how it changes the reflectance
  and colour seen from above.

- `Sun, wind and a hidden layer <light.html>`_: the light in clear ocean
  water with a chlorophyll peak at a chosen depth, under a chosen sun and
  wind, one case against another.

All five are made from the package's own values by ``tools/site_pages.py``
and say on the page what they assume.

Where to go next
----------------

.. toctree::
   :maxdepth: 1
   :caption: Tutorial

   tutorial/index

.. toctree::
   :maxdepth: 1
   :caption: Guides

   guides/light_at_depth
   guides/euphotic_zone
   guides/colours_through_water

.. toctree::
   :maxdepth: 1
   :caption: Topics

   choosing
   topics/seeing_through_water
   topics/depth_and_light
   topics/measurements
   topics/ocean_colour
   topics/other_software
   topics/solar_heating

.. toctree::
   :maxdepth: 1
   :caption: Reference

   api
   examples
   open_questions

.. toctree::
   :maxdepth: 1
   :caption: About

   about

- What 1.0 promises to keep working until 2.0: "Compatibility" in
  CONTRIBUTING.md_.
- Every release: CHANGELOG.md_.
- Citing: the concept DOI `10.5281/zenodo.22321312
  <https://doi.org/10.5281/zenodo.22321312>`_ always resolves to the latest
  version.
