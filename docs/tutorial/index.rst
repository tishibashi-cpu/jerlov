A light field, step by step
===========================

The guides stop at Kd, which a table can give. This tutorial goes one step
further: from the absorption and scattering of a water to the light field in
it, by the Monte Carlo that comes with the package. It is for someone who
has not run a radiative transfer code before. It needs Python and NumPy, the
package, and no knowledge of radiative transfer.

.. code-block:: console

   pip install jerlov

Read the chapters in order; each takes one idea further, and each can be
typed into Python from its first line. Every number shown is what the code
beside it prints, checked by the package's tests. A run takes seconds.

.. toctree::
   :maxdepth: 1

   overview
   first_run
   one_change
   layers
   checking

Each chapter ends with exercises and, below them, their answers.

What it does not teach: how to measure a, b or a phase function, how to
correct a satellite image, or a finished model of any real place. The runs
here are small, so that they are quick. Work to be published needs more
photons, and the checks of the last chapter.
