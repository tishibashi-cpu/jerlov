# Design decisions

Why this package is shaped the way it is, and what was considered and
rejected. `DATA.md` records what is known about the data; this file records
what was decided about the code.

Entries are append-only. If a decision is reversed, add a new entry saying so
rather than editing the old one.

---

## 1. The source is part of the API

`jerlov.water("III")` alone would be a lie. The same Jerlov type has
different coefficients in different papers, and at 510 nm the scattering
coefficients of Solonenko & Mobley and of Williamson & Hollins differ by a
factor of 2.6. A function that returns one number for "Jerlov III" hides a
choice that changes the answer.

So `source` is an argument, `Water` carries the `Source` it came from, and
`Water.caveats()` reports what is doubtful about it.

**Rejected:** picking the best source and hiding the rest. That is what the
literature already does implicitly, and it is why two groups can publish
incompatible tables under the same names without anyone noticing.

## 2. The equations' constants belong to the source, not to the equations

Both papers use the scattering model of Haltrin (1999), but Solonenko &
Mobley print and compute with a small-particle coefficient of 1.513 where
Haltrin gives 1.151302. Reproducing their table needs 1.513; using the model
correctly needs 1.151302.

A single module-level constant would therefore be wrong for one of them.
`ScatteringConstants` is attached to each `Source`.

**Rejected:** correcting Solonenko & Mobley to 1.151302. Their published
tables were computed with 1.513, and silently changing it would mean the
package could no longer reproduce the paper it claims to ship.

## 3. Williamson & Hollins is the default source

It is the only published set in which a and b rest on measurement rather than
on inverting Kd. `Source.measured` records the distinction so a caller can
check rather than take our word for it.

The cost is coverage: it has six water types, not ten. That is the honest
trade. Jerlov I, IA, 7C and 9C are absent because too few measurements exist,
and inventing them would defeat the point.

## 4. `bb` has no default

The backscattering coefficient is not determined by the Jerlov
classification. Deriving it from the two sources' particle concentrations
gives answers differing by up to a factor of 31, and neither is inside the
range reported in the literature (DATA.md section 10).

`Water.bb` therefore raises unless `backscatter_ratio` is passed. The
docstring gives the ranges so the caller can choose, and refuses values
outside (0, 0.5).

**Rejected:** a default of 0.0183, the Petzold average-particle value. It
would be defensible and would be wrong for most water, and nobody would ever
see it. Making the caller state it is the only way the choice stays visible.

**Rejected:** deriving bb ourselves from the World-wide Ocean Optics
Database, which holds 1,200 bb profiles that nobody appears to have used for
this. That is a paper's worth of work and out of scope; it is recorded in
DATA.md section 10 so that someone can do it.

## 5. No extrapolation, and none that is silent

The package itself never extrapolates. Asking for a wavelength outside a
table raises `ValueError`, and so does an angle outside Petzold's or Boss &
Pegau's tables. `kd_spectrum` applies the same rule to the Austin & Petzold
model range, `b_from_c` to Smart's, and `water_type_at_depth` and `descend`
make no statement below 200 m. A silently extrapolated value is
indistinguishable from a measured one at the point of use, and the caller
has no way to find out afterwards.

**Values that a source extrapolated are another matter.** Some shipped tables
contain them, because the source printed them: Williamson & Hollins' model
spectra outside 412-715 nm, the Dstl dataset's extension of Jerlov (1976) to
300-309 and 701-715 nm, Austin & Petzold's M below 365 nm, Petzold's power
law below 0.169 degree. They are inside the table's range, so they are
returned, but each is marked in the `status` column and warns with
`ProvenanceWarning` when used. The rule is that no extrapolated value is
silent, not that none exists.

**Two kinds of axis are not tables.**

- *Depth in a fitted formula.* `ShortwaveParameters.fraction_at` evaluates
  Paulson & Simpson's two exponentials at any depth, but they were fitted to
  the upper 100 m (50 m for `I_upper50`). Until 0.7.3 it extrapolated below
  that without a word; it now warns. `Scene.at_depth` applies one Kd at any
  depth, which is an approximation it states, not an extrapolation of data.
- *Analytic formulas.* `pure_water_vsf`, `pure_water_backscattering` and
  `pure_water_scattering` evaluate Morel's formula at any positive
  wavelength. The formula has no table to fall outside, but it was not
  established at every wavelength either, and its range is not enforced
  here.

## 6. Gaps stay gaps

Where a published value is wrong and could not be recovered, the value is
`nan` and interpolation across it yields `nan`. `numpy.interp` will happily
bridge a gap if the NaN is not in the sampled interval, so `Water._interp`
checks the bracketing samples explicitly.

**Rejected:** filling by interpolation, as Williamson & Hollins did in their
spreadsheet for the absorption values they could not recover. Their choice is
reasonable for their purpose and is carried in the
`williamson2022_value_per_m` column, but a package cannot make it on the
caller's behalf.

## 7. Reconstruction used the source's own constant

The `b` values reconstructed for the duplicated rows of Solonenko & Mobley
Table 7 were computed with their 1.513, not Haltrin's 1.151302, because the
purpose is to fill a hole in *their* table. For Jerlov 5C this agrees with
the Williamson & Hollins substitution to three decimal places, which is
evidence that both parties made the same choice independently.

A test fixes this: `test_solonenko_reconstruction_used_its_own_constant`
asserts the values match 1.513 and do **not** match 1.151302.

## 8. Warnings, not silence and not errors

Interpolating across a value that a paper got wrong produces a number that
looks no different from a sound one. Raising would make the package unusable
for exploratory work; saying nothing would make it dangerous.

`ProvenanceWarning` is emitted when a returned value rests on a wavelength
flagged `suspect`, `missing`, `extrapolated`, `reconstructed` or
`model_extrapolation`. Callers who do not want them can filter them; the
point is that the information exists.

## 9. Named water types are only an entry point

`water("III")` builds a `Water` from arrays and returns it. Everything
downstream works on the arrays. `Water.from_measurements` produces an object
of exactly the same kind.

This is deliberate. Solonenko & Mobley's own code path — a function per water
type — is how `UWOpticalSystemsDesignTools` ended up with three of its eight
profiles wrong: a bug in one branch is invisible from the others. One code
path means a defect shows up everywhere or nowhere.

## 10. NumPy only

`jkibele/OpticalRS` has been broken since 2019 because scikit-learn moved a
module. Nobody noticed for seven years because nothing was watching.

Runtime dependencies are NumPy alone. Interpolation is `numpy.interp`; CSV
reading is the standard library. `openpyxl` is needed only by `tools/`,
`matplotlib` only by the optional `plot` extra. CI runs weekly as well as on
push, so a break is noticed even when nobody has touched the code.

## 11. Tables live in the package; the scripts that made them do not

`jerlov/data/` is the single copy of every CSV. `tools/` holds the scripts
that produce them from the primary sources, and `sources/` holds the inputs
and is not tracked.

Running the scripts must reproduce the shipped CSVs byte for byte. This is not
decoration: a drift was found this way, when a fix applied directly to a CSV
had not been applied to the script that generates it.

## 12. Scope

In:

- Inherent optical properties of the Jerlov water types, with provenance
- Conversions between them, where a published relation exists
- Enough of the light field to answer "what does an object at distance r,
  seen by an observer at depth z, look like" (planned when this was
  written; now `Scene`, see section 13)

Out:

- Solving the radiative transfer equation. That is HydroLight's job.
- Remote sensing reflectance, the view from above the surface. HYDROPT and
  OpticalRS occupy that ground.
- Shortwave heating for ocean circulation models, where the Jerlov type is an
  integer index and no spectrum is involved. (Reversed in section 19.)
- Machine-learning image restoration.
- Deriving new coefficients from primary observations.

## 13. The path model, and what was left out of it

`Scene.observe` implements the single-scattering form for a horizontal path:

```
L(r) = L_target * exp(-c*r) + B_inf * (1 - exp(-c*r))
```

The direct term is exact given c. `Scene.transmittance` exposes `exp(-c*r)`
on its own, because that is the part with no approximation in it.

**B_inf is a required argument.** The usual estimate is
`bb * Ed / (2 pi c)`, but the `2 pi` assumes the backscattered light is spread
uniformly over the backward hemisphere, which real phase functions are not.
Since bb is already undetermined (section 4), a default here would be a guess
resting on a guess. `veiling_radiance_estimate` provides the formula for
callers with nothing better, but they have to reach for it.

**Horizontal paths only.** Observer and target at the same depth, so one
downwelling spectrum suffices. A slanted path needs integration along a
changing depth, and the extra machinery would not buy accuracy the rest of
the model can support. The main uses — a diver looking sideways, an ROV
looking at a structure — are horizontal.

**No forward-scatter blur.** Convolving a point spread function needs the
full phase function. With bb undetermined, the whole phase function certainly
is. The line is drawn at "the radiance of this point", not "the sharpness of
this image".

**Depth is recorded, not used.** With a horizontal path the depth enters only
through the downwelling irradiance. `Scene.at_depth` applies
`Ed(z) = Ed(0) exp(-Kd z)` and requires Kd to be supplied, because the default
IOP source does not carry it.

## 14. Colour needs a stated white, and coverage needs checking

`spectrum_to_srgb` requires `white`. A radiance spectrum has no colour on its
own, and underwater the reference that makes a grey card grey is the
downwelling irradiance at that depth, not daylight. Choosing one silently
would answer a question the caller did not ask.

The adaptation divides XYZ by the white's XYZ and rescales onto the sRGB
white point: a von Kries transform performed in XYZ rather than cone space.
It is cruder than CAT02 for strongly coloured illumination, which underwater
illumination certainly is. The docstring says so and calls the result "what a
white-balanced camera would record" rather than a prediction of appearance.

**Rejected:** normalising by luminance alone. It leaves a cast whenever the
white is not D65, which underwater it never is. This was implemented first
and was wrong; the tests now pin the behaviour for three different whites
including a deliberately blue-green one.

`CoverageWarning` exists because integrating a 450-650 nm spectrum against
colour matching functions that run from 360 to 830 nm gives a plausible
number that is simply wrong. The integral is reported over the overlap and
the caller is told what fraction that was.

The CIE 1931 observer and the D65 illuminant are shipped as data with the
same provenance treatment as everything else (DATA.md section 12). They were
transcribed rather than approximated: an analytic fit to the colour matching
functions would have been smaller, but it would have put numbers in the
package that came from nowhere in particular.

## 15. A declared minimum must be tested, not asserted

`pyproject.toml` says `numpy>=1.22`. Version 0.1.1 shipped using
`numpy.trapezoid`, which was added in NumPy 2.0. The package therefore did not
run on the versions it claimed to support, and the CI did not notice because
every job installed the newest NumPy available.

Two changes followed.

`jerlov/colour.py` resolves the name once at import:

```python
_trapezoid = getattr(np, "trapezoid", None) or np.trapz
```

`np.trapz` is the pre-2.0 name and was removed in 2.0, so neither can be
assumed.

The test matrix now includes a job pinned to the oldest declared NumPy. A
lower bound nobody tests is a guess, and this one was wrong for a whole
release.

**Rejected:** raising the floor to the version that happened to work. That
would fix the symptom by narrowing the claim, and would leave the next
lower-bound claim just as untested.

**It then happened again.** Two modules written later reached for
`np.trapezoid` directly, and the oldest-NumPy job caught them before release.
The shim had been sitting in `colour.py`, where nobody writing about
scattering would look for it. It now lives in `jerlov/_data.py`, which every
module already imports, and `tests/test_packaging.py` refuses any file in the
repository that names either `np.trapezoid` or `np.trapz`.

That is the general shape: a rule kept in one module is a rule the next module
does not know about. Either move it somewhere shared, or make a test enforce
it. Here both were needed, because the shared location alone would not have
stopped a third module from reaching past it.

## 16. Coefficients that cannot be told apart still get names

`Scene.attenuation_coefficients` returns beta_D, beta_B and B_inf for the
Akkaynak-Treibitz image formation model. Under the single-scattering model in
section 13 both betas are the beam attenuation coefficient c, so on its own
this adds nothing that `Water.c` does not already give.

Three options were weighed.

**Return them, plainly equal.** Honest, but a caller sees two names for one
number and may reasonably conclude the package distinguishes them.

**Refuse to provide them.** Also defensible: naming quantities you cannot
separate suggests you can. Rejected because the need is real. Implementations
that fit these coefficients bound them by guesswork for want of any physical
starting point; one such fitting code bounds them with hard-coded sigmoid
ranges. Withholding c helps nobody.

**Return them with the limitation in the type.** Chosen. The result carries
`are_distinct = False` and a `note` saying why, so the limitation travels with
the value instead of living in documentation the caller may not read.

`distance_range_m` is a required argument even though single scattering does
not use it. Akkaynak & Treibitz's point is that these coefficients vary with
range, so a value quoted without its range is not a well-defined quantity.
Accepting the argument and recording it also means the signature does not have
to change if the model is ever refined.

A test rebuilds the Akkaynak-Treibitz expression from the returned
coefficients and requires it to match `Scene.observe` exactly, so the two
routes cannot drift apart.

## 17. Examples are executable, and CI runs them

`examples/` holds scripts rather than notebooks. A notebook stores its
outputs in the file, so the diff is noisy and the stored output can disagree
with what the code now produces. Scripts can simply be run, and CI runs both
on every push: an example that has stopped working is a failed build, not
something a reader finds out.

Writing the first one immediately exposed an API fault. `water("III").a(550)`
returned `array([0.0878])`, so `float(...)` on it raised under NumPy 2. Scalar
input now gives a float, matching `numpy.interp`, with the behaviour pinned by
tests. Nothing else surfaced that; a reader following the README would have
hit it on their first line.

Each example prints the version and file it imported before doing anything.
`python examples/foo.py` puts `examples/` on `sys.path` rather than the
current directory, so an installed copy of the package wins over the working
tree, and the failure that produces looks like a missing method rather than a
stale install. Naming the file makes that impossible to miss twice.

There are five, chosen so that each reaches a different reader rather than
re-showing the same API: why the source is an argument, what to do with an
instrument reading, synthetic imagery, shortwave heating for ocean models, and
arbitrary spectral sensitivities. Before they were written, half the public
API appeared in no example at all, including the whole of the shortwave
module and every route for bringing your own measurements.

**Two obvious examples were left out.** Restoring the colour of a photograph
and predicting a visibility range are the two things a reader most wants, and
both are things the README says this package does not claim to do. An example
that appears to do them would contradict the disclaimer more loudly than the
disclaimer states it. Examples here show what the API does, not how well it
performs.

Each ends with the assumptions it made — the
stated backscatter ratio, the approximate veiling geometry, the horizontal
path, the invented reflectance spectra — rather than opening with them. A
reader who has just watched a red patch turn black at 8 m is more likely to
read that list than one who met it before seeing anything.

## 18. The repository checks its own consistency

`tests/test_packaging.py` asserts things about the repository rather than
about the physics.

The version is written in three files and has drifted twice, both times found
by a person noticing a wrong number in output. That is not a method, so it is
a test now. It also refuses a version that is not a plain `x.y.z`, since a
`.dev` suffix is not something to release.

Two further checks close the gap between the data and its documentation: every
shipped CSV must be named in `DATA.md`, and every shipped CSV must be written
by some script in `tools/`. A table nobody documented is a table with no
provenance, which is the one thing this package exists not to have.

A fourth asserts that the tests import `jerlov` from the working tree. That is
the `sys.path` trap in section 17, and it produced a failure that looked like
a missing method rather than a stale install.

Two more close the gap between the modules and their data, in both
directions: every table a module reads must be present, and every table a
build script writes must have arrived. `boss2001_chi.csv` once failed to reach
a working copy, and the first sign was thirteen FileNotFoundErrors deep inside
the backscattering tests. The check now names the file and says which script
makes it.

Two more again keep `.zenodo.json` honest: the entry count it quotes must
match `DATA.md`, and every shipped module must be mentioned somewhere in the
description. That file is read only when Zenodo archives a release, so nothing
else notices when it goes stale, and it had gone stale four times.

All of these skip when `pyproject.toml` is absent, so running the suite against
an installed wheel does not fail on files that are deliberately not shipped.

## 19. Shortwave penetration is in scope after all, reversing section 12

Section 12 lists as out of scope: "Shortwave heating for ocean circulation
models, where the Jerlov type is an integer index and no spectrum is
involved." **That is reversed.** `jerlov/shortwave.py` provides the Paulson &
Simpson (1977) parameters.

The reasoning was that a broadband two-exponential fit has nothing in common
with the spectral quantities in the rest of the package. That is still true,
and it is not the criterion that matters. The criterion this package actually
applies is whether a number's provenance can be established and checked, and
obtaining Paulson & Simpson showed that it can: they fitted Jerlov (1968)
Table XXI, and `tools/build_paulson1977.py` repeats the fit and reproduces R
for all six rows.

Two things settled it.

It is the most widely used application of the Jerlov classification. ROMS,
MITgcm, NEMO and CESM all carry these six numbers, generally copied from a
secondary source. A checkable copy is worth having.

Repeating the fit found something. The published parameters miss Jerlov's own
table by 46 percent at 1 m for types II and III (DATA.md section 14). That is
exactly the class of fact this package exists to surface, and it was not
visible until the fit was repeated.

The scope line in section 12 was drawn on a similarity of subject matter
rather than on whether the work could be done properly. That was the wrong
test.

## 20. Checking against a printed table is worth the transcription

`tests/test_reproduces_papers.py` now carries Jerlov (1976) Table XXVII as a
literal and compares all 158 cells against the shipped file. That file reaches
us through the Dstl dataset, which is a second-hand route, and until the scan
was obtained there was nothing to check it against.

It came out exact. Two independent reprints of the same table were also
compared: one is exact, and one has its unit off by a factor of ten and one
digit wrong (DATA.md section 16).

The comparison also found a bug here. The guard that stops interpolation
bridging a gap was firing on queries that land exactly on a sample, which are
not interpolated. It had survived 133 tests because none of them asked for a
tabulated wavelength immediately beside a gap. Checking cell by cell against
a printed page is a different kind of test from checking a package against
itself, and it found something the other kind could not.

## 21. Experimental validation is out of scope

The README says this package does not claim to predict what a camera will
record underwater, and that closing that gap needs measurements which do not
appear to exist. **Making them here is ruled out.** The tank, the turbidity
control and the calibrated instruments are not available, and a validation
done badly would be worse than none: it would put a number on the accuracy
that nobody could defend.

So the claim stays where it is. The package implements published coefficients
correctly, the tests demonstrate that, and the limits are stated. Anyone with
the facilities to check it against photographs is welcome to, and `examples/`
gives them the starting point.

**Rejected:** a partial validation, clear water only, with equipment to hand.
It would produce a figure that reads as validation and is not one.

## 22. Measuring bb is in scope; guessing it is still not

`jerlov/backscattering.py` converts a single-angle volume scattering
measurement into bb, following Boss & Pegau (2001).

This does not weaken section 4. `Water.bb` still refuses to supply a
backscattering ratio, because the Jerlov classification still does not
determine one. What changed is that a caller with an instrument no longer has
to guess: the route from a HydroScat or ECO-BB reading to bb is published,
settled, and now checked.

Three things shaped the API.

**The water half is computed, not transcribed.** Morel's formula for the
scattering of pure sea water is exact, so chi_w must give the same bb_w at
every angle and that value must equal the direct integral of the definition of
bb. `tools/build_boss2001.py` asserts both. Only chi_p, which rests on 41
measured scattering functions, is a table.

**The angle range is enforced.** 90 to 170 degrees, the span of Boss &
Pegau's Table 1, and a warning above a 10 percent quoted spread. At 170 the
spread is 34.8 percent against 2.6 to 6.4 at the other angles, and a caller
who picked that angle should be told rather than handed a number. (This said
the range was what the measurements cover, and "3 to 6"; their instrument
measured to 177.3 degrees, and the table is what stops at 170. Corrected in
0.5.1 after reading the paper again.)

**chi and chi_p are kept apart.** They are printed under the same symbol by
different authors, and differ by 9 percent at 140 degrees because one includes
water. The shipped table marks the rows from other authors
`other_definition` rather than dropping them: a reader comparing against those
papers needs to see why the numbers differ, not wonder where they went.

## 23. The prose is tested against the code

`tests/test_quoted_figures.py` recomputes every figure the documentation
states: the factor of 3.8 between the two published scattering coefficients,
the 5.1 across three routes, the 46 percent by which the shortwave fit misses
its own source, the 34.8 percent spread at 170 degrees, the 116.9 degree
crossing, the 65 percent by which a guessed backscattering ratio overstates
contrast. Two of them read the number out of `README.md` and compare it
against the call printed beside it.

Those figures were each computed once and then written into prose, where
nothing was watching them. A reader has no way to tell a stale number from a
current one, and the numbers are the reason to trust the package at all.

The direction of the fix matters when one fails. **Usually the prose is what
needs updating**; the code changed on purpose and the sentence did not follow.
Occasionally it is the other way round and the change to the code was a
mistake, which is the case the test exists for.

**Rejected:** generating the prose from the code, or a doctest-style
mechanism. The figures appear inside sentences that explain what they mean,
and a sentence written around a number is not something to generate. Checking
is enough.

This came from revising something else entirely and finding two claims there
that the code contradicted. The lesson transferred: a number written into
running text is a number nothing checks.

## 24. Planned

Recorded so the shape of the API can be judged against where it is going.

- ~~**Akkaynak-Treibitz coefficients**~~: done in 0.1.3, as
  `Scene.attenuation_coefficients`; see section 16. The distance range is a
  required argument, as planned.
- ~~**Petzold phase functions**~~: done in 0.7.0, as `petzold_scattering`,
  transcribed from Petzold's own report; see section 27.

Validation is deliberately staged. The package can claim that it implements
published coefficients correctly, and the tests demonstrate that. It cannot
claim that it predicts what a camera will record underwater; that needs
measurements that have not been made. The README says so.

## 25. A table worth shipping is worth an entry point

Three tables had been transcribed, checked against their papers and shipped,
and then left where only the private loader could reach them:
`jerlov1968_kd.csv`, `jerlov1968_total_irradiance.csv` and
`williamson2022_measured.csv`. An example read one of them through
`jerlov._data`, which is what a user would have had to do too.

That is the worst of both: the work of establishing the provenance was done,
and the user who needed the numbers either went without or copied them from a
secondary source, which is the situation this package exists to end. All three
now have public entry points, and `tests/test_packaging.py` fails if a shipped
table is never read by the package or if an example reaches into `_data`.

The KdH column of Solonenko & Mobley (2015) was held back at first: its
definition was not recorded in DATA.md, and a quantity whose meaning has not
been established from the paper does not get a public name. Reading the paper
established it (DATA.md section 19), and it is now `Water.kd_hydrolight`.
Reading it also showed that the tabulated values reach 87 percent within 20
percent of Jerlov, not the 90 the paper states, which is now recorded rather
than repeated.

## 26. Deeper than one Kd, and the caller's own doubts

**`descend`.** `Scene.at_depth` uses one Kd from the surface down, and says
so. Williamson & Hollins (2023) give the type that is typical in each 10 m
layer, so a descent can use the right Kd for each layer instead. Two choices
were made in it.

Where the paper declared no type, the descent stops with
`MissingQuantityError`. Carrying the last declared type on would have given
an answer at every depth, which is what a user would want and exactly the
guess the paper declined to make. A coastal descent therefore ends early: 9C
at 10 m, 3C at 70 m.

Every layer's Kd comes from one source, Jerlov (1976) unless the caller says
otherwise. Mixing sources between layers would make the profile a profile of
sources as much as of water; a source that lacks a type the profile passes
through is refused, by the same `KeyError` as `water()`.

**Flags and uncertainty on measurements.** `from_measurements` used to accept
only values, so a user's doubtful point looked as sound as the rest, while a
published one with the same doubt warned. The caller's statuses are the
package's own vocabulary, not free text: a status the package does not know
would have no defined meaning, and a misspelt `"suspect"` would never warn,
so both are refused. Uncertainty is carried and interpolated, but not
propagated into c or anything derived from it; propagation needs the
correlation between a and b, which only the caller knows.

**`Water.c` warns once.** It used to warn for a and for b separately, so a
wavelength flagged in both produced two warnings about one value of c.

## 27. Petzold's stations, one at a time

The report's eight ocean stations are shipped as they are: eight measured
waters, each with its own c, b, a and B/S. Three things that are commonly
done with them were not.

**No average.** The Petzold "average particle" phase function that HydroLight
users know, which Solonenko & Mobley describe as the average of his coastal,
harbor and ocean phase functions, is a later construction. It is not in the
report, and the report is what was checked, so it is not shipped under
Petzold's name.

**No Jerlov mapping.** Petzold gives c at one wavelength and classifies
nothing. Assigning his stations to Jerlov types would mean inventing the
mapping, which is the kind of number this package exists to keep out.
`backscatter_ratio` is offered as a measured alternative to a guessed
bb/b, with the water it came from attached, not as the ratio of a type.

**The report's extension is marked.** In the clearer waters nothing below
0.169 degree was usable, and the 0.1 to 0.158 degree values there follow the
printed power law exactly. They are shipped, since the report prints them and
counts them in s, but as `extrapolated`, and `vsf_at` warns on them.

## 28. An extra is a claim too

Section 10 said `matplotlib` was needed "only by the optional `plot` extra".
Nothing needed it: no module, test or example has ever imported it. The extra
was declared in anticipation of plotting helpers that were never written, and
an extra that installs something unused tells the reader a feature exists.
It was removed in 0.8.0, and `tests/test_packaging.py` now fails if any extra
installs a distribution that nothing in the repository imports.

The classifiers are the same kind of claim and were wrong the other way:
"Pre-Alpha" and no Python version, on a package with a tested lower bound and
a four-version CI matrix. They now list exactly the versions CI runs, and a
test keeps them so, for the reason in section 15.

**Rejected:** keeping `plot` as an empty extra so that existing
`pip install "jerlov[plot]"` commands stay silent. pip already installs the
package and only warns, and a silent no-op extra is the same false claim.

## 29. PAR, a descent into a scene, and the nearest type

Three additions in 0.9.0, each with a choice that could have gone the other
way.

**`Scene.at_depth` takes a `Descent`.** Until now a descent reached a scene
only by multiplying the surface spectrum by hand. `kd=` now accepts the
descent itself, and refuses one computed to another depth or on other
wavelengths: either mismatch gave a scene whose downwelling irradiance
belonged somewhere else, with nothing to show it. The water along the path is
still the caller's, and is not checked against the descent's last layer. A
caller may know the water there better than the typical profile does, and the
check would refuse exactly that case.

**PAR counts photons, and the unit has no default.** `par_profile` requires
`unit="energy"` or `"photons"`. Guessing either is wrong for the other kind
of spectrum, and the error is not a factor that cancels: it reweights the
blue against the red, so it changes the 1 percent depth as well as the
value. It is planar PAR, from Ed, and says so; PAR on scalar irradiance is
larger by a factor that depends on the light field, which nothing here
determines. The 1 percent depth is found from the spectrum, not from
ln(100) / Kd at a chosen wavelength, which is how it is usually quoted.
With D65 at the surface, the spectral answer is shallower than that at 490
nm by 15 to 21 percent in the oceanic types, and the gap closes through the
coastal ones until, in 7C and 9C, it is deeper, by 12 and 45 percent: there
the light that gets furthest is yellow-green, not blue. A first draft of
the example said "shallower in every type", having checked only the types
down to 5C.

Below a descent, PAR has no answer. `depth_of_fraction` raises when the
light has not fallen far enough by the bottom of the descent, rather than
carrying the last layer's Kd on, for the reason in section 26.

**`classify_kd` reverses an example, not a decision.** `from_one_measurement.py`
said "there is no classify() here, deliberately": a single Kd does not pin a
type, and the boundaries differ between the 1968, 1976 and 1978 editions.
Both objections stand, and they are answered by what the function returns
rather than by not having one.

- It ranks every type by distance and returns the whole ranking, so an
  ambiguous measurement looks ambiguous. The distance is the root mean
  square of ln(measured / type), so that a relative difference counts the
  same in clear water as in the red.
- It draws no boundaries. It compares with the spectra of one edition, named
  by `source`, and the result carries it.
- `beyond` says when the measurement lies outside every type, where the
  nearest is only an end of the classification.
- Wavelengths at which any type has no Kd are left out of every distance,
  and recorded, since distances over different wavelengths cannot be
  compared.

**Rejected:** interpolating between types to report "40 percent of the way
from II to III". The types are points chosen by Jerlov, not samples of a
continuum, and a fractional type would be a quantity nobody defined.

**Rejected:** using Aas et al. (2013)'s K(475) boundaries. They are one
author's reading of one edition, and the edition they read, Jerlov (1978),
was not obtained (DATA.md section 2).

## 30. Keywords are claims too

The Zenodo record and `CITATION.cff` listed "underwater visibility" as a
keyword. The README says the package does not predict what a camera will
record underwater, and no function computes a visibility range: the
examples leave that out on purpose (section 17). A keyword is how a search
finds the package, so it is a claim about what the package does, the same
kind of claim as the extra in section 28. It was removed in 0.9.3.

Three were added for what the package now does: "diffuse attenuation
coefficient", "photosynthetically available radiation" and "euphotic zone".
"underwater imaging" stays, since `Scene` and the colour functions are
for exactly that.

## 31. Checking against published measurements is in scope

Section 21 rules out experimental validation: no tank, no instruments, and a
validation done badly would put an indefensible number on the accuracy.
That stands.

Comparing the package with measurements someone else made and published is
a different thing, and it is in scope. It is the same kind of work as
checking a coefficient table against the paper that printed it: the
measurements have a provenance, the comparison can be repeated by anyone,
and it says something definite about one part of the package without
claiming anything about the rest.

Jerlov's quanta tables (DATA.md section 22) were the first chance. They
were transcribed with the same care as any coefficient table, checked
against each other, and the comparison is a test. What it showed is
recorded as it came out, including where the package is a third too deep:
a check that only reports agreement is not a check.

What it does not license: describing the package as validated. It agrees
with Jerlov's measurements of quanta irradiance with depth, for the types
he measured, with D65 standing in for his skies. That is all the
comparison says, and all the README says about it.

## 32. PAR over another band

`par_profile` integrated over 400-700 nm and nothing else. Two things
needed another band, and both worked around it: the check against Jerlov's
quanta meters, which counted 350-700 nm, integrated by hand in the tests,
and `euphotic_zone.py` took the share of each colour by zeroing the
surface spectrum outside it. The second was wrong by a rounding: the light
between the last sample of one colour and the first of the next was
divided between them by a ramp rather than at the boundary, and the
example printed 87 percent violet-blue where the integral over 400-500 nm
gives 88. In 0.10.0 `band=(lo, hi)` does
both, with the ends interpolated as 400 and 700 nm always were.

**The band has a default, though the unit has none.** Section 29 refuses to
guess the unit because either guess is wrong for the other kind of
spectrum, silently. 400-700 nm is not a guess: it is what PAR means, and
the function is named for it. A caller who wants another band says so.

**The attribute is still `par`.** Over 350-700 nm the result is not PAR,
and a second name for the same number would make every caller choose
between two. `ParProfile.band_nm` records the band, and the repr names it
whenever it is not 400-700 nm, so a flux over another band does not pass
for PAR when printed.

**Nothing outside the band is required.** As for PAR since 0.9.1, only the
samples inside the band and the one either side of each end are read, so a
gap or a flagged Kd outside it neither refuses nor warns.

**Rejected:** a separate function for the quanta band. It would be the
same integral with another pair of numbers, and a shortcut for one
instrument's band would invite one for each.

## 33. The light on the target's face is the caller's

`Scene.observe` gave the radiance leaving a target as
`reflectance * Ed / pi`: the face the observer sees was taken to receive
the whole downwelling irradiance. That is true of a face turned straight
up. The observer looks horizontally, so the face is usually vertical, and
receives only part of Ed, how much depending on the light field and on how
the target is turned. `lure_colours.py` (0.9.5) found that this share and
the backscatter ratio together move where a finish's contrast starts by up
to a factor of 124 among the finishes that keep their sign, and change the
sign for three of the six. It worked
around the assumption by scaling Ed before building the scene.

**It is now an argument, `face_irradiance_ratio`**: the irradiance on the
face divided by Ed. A ratio rather than an irradiance, so that Ed stays
what `Scene.at_depth`, `descend` and `veiling_radiance_estimate` mean by it,
and the veiling light is not dimmed along with the target, which is the
mistake scaling Ed invites. It may be an array on the scene's wavelengths,
since the shares of direct and diffuse light change with wavelength. It has
no upper bound: a face turned towards the sun receives more than a
horizontal one.

**It will have no default, as `bb` has none (section 4)**, but not yet.
Every release up to 0.10.0 took it as 1 without saying so, and code
written against them should not stop without notice. Leaving it out still
takes it as 1, with a `FutureWarning` naming the argument; a later release
will make it required. The examples now pass it, 1.0 where they had relied
on the old behaviour, and say so among their assumptions.

**Rejected:** an angle instead of a ratio. Turning the orientation of a
face into the light it receives needs the radiance distribution, which
nothing here determines, for the same reason the veiling light needs a
phase function (section 13).

**Rejected:** a default other than 1, such as the 0.25 `lure_colours.py`
uses. It would be no less a guess, and would change every existing result
without a warning.

## 34. The face irradiance ratio is required

Section 33 added `face_irradiance_ratio` in 0.11.0 and, so that existing
code would not stop without notice, took it as 1 with a `FutureWarning`
when it was left out. From 0.12.0 it has no default, and leaving it out
raises `MissingQuantityError`.

What decided it is what the default does when it is wrong. In the setting
of `lure_colours.py`, Jerlov 1C at 3 m, a target 0.5 m away, the
single-scattering veiling light and bb/b = 0.02, a red, a blue and a black
finish come out brighter than the water behind them with a ratio of 1 and
darker with 0.05. A default of 1 therefore gives the wrong sign of the
contrast for a face that receives little light, with nothing to show it.
That is the kind of answer `bb` (section 4) and the veiling radiance
(section 13) have no default to avoid.

The cost was weighed: one more keyword, in a method that already requires
`veiling_radiance`, a quantity harder to choose. A caller who does not know
the ratio can still pass 1.0, and then the assumption is in their own code,
where they and their readers can see it. The error says so, and names 1.0
as what earlier releases assumed.

**Rejected:** keeping 1 as a documented default without a warning. It would
leave every result that rests on it unmarked, which is what section 33 set
out to end. **Rejected:** keeping the `FutureWarning` indefinitely. It
announces a change; never making the change would make it false, and code
that silences warnings never sees it.

## 35. The spectrum at depth, and Kd between two depths

`ParProfile` gave PAR at depths and the depth of a fraction. Two examples
needed more and computed it themselves: `seagrass_depth_limit.py` took the
effective Kd(PAR) over the top metre as `-ln(fraction)`, and `isolumes.py`
multiplied the surface spectrum by `Descent.transmittance_at` to find where
the light peaks. In 0.13.0 the profile answers both.

**`kd_par(z1, z2)` is `ln(PAR(z1) / PAR(z2)) / (z2 - z1)`**, the quantity
two PAR readings at two depths give. It takes the two depths
rather than one, because PAR has no single coefficient: near the surface,
while the red is still being removed, it is larger than further down, and
a Kd(PAR) quoted without its depths is not one number. The name keeps
"par" over another band too, for the reason in section 32.

**`spectrum_at(z)` is in photons, on `wavelengths_nm`**, the grid
`par` is integrated over: the samples inside the band and its two
interpolated ends. Photons whatever the surface spectrum was given in,
since that is what `par` counts, and on that grid rather than the caller's
wavelengths, so that integrating it gives `par` exactly. Below a descent
both refuse, as `depth_of_fraction` does (section 29).

**Rejected:** a Kd(PAR) at one depth, the derivative. Between two close
depths `kd_par` gives it to any accuracy wanted, and a second method would
be a second name for the same thing.

## 36. A weight for each photon

PAR counts every photon from 400 to 700 nm alike. Nothing that uses light
does: a pigment absorbs some wavelengths more than others (PUR, the
photosynthetically usable radiation, weights PAR by the absorption of the
algae), an eye by its pigment's sensitivity, a sensor by its own response.
`integrate_response` integrated one spectrum against such a
curve, but the depth profile, the depth of a fraction and Kd between two
depths were PAR's alone. In 0.14.0 `par_profile` takes `photon_weight=`,
and every one of them follows the weighted flux. PAR is the weight 1.

**It weights photons, and says so in its name.** PUR and a visual
pigment's catch are both counts of absorbed photons, so the photon spectrum
is the one to weight. A response per unit energy, as a thermopile's, is a
different curve: as a photon weight it must first be divided by the
wavelength. Section 29 refused to guess the unit of the spectrum because the
two choices reweight the blue against the red; naming the weight's basis in
the argument is the same refusal, without a second argument to pass.

**`spectrum_at` stays unweighted.** It is the light in the water, which
does not depend on who is counting it.

**Rejected:** a separate function, such as `irradiance_profile(weight=)`,
with PAR as its special case. It would be `par_profile` under another name,
and the band, the weight and the result's name would then be spread over
two functions (section 32).

**Rejected:** shipping an absorption spectrum for phytoplankton, for PUR.
Which spectrum applies is a property of the algae, not of the water type,
so the type cannot choose it, for the same reason it cannot choose `bb`
(section 4). A caller with a measured spectrum passes it.

## 37. An example does not silence a warning it does not explain

The package warns rather than refuses when a value rests on a flagged
datum (section 5), on a partly covered sensitivity, or on a colour outside
sRGB. Those warnings are the provenance made visible, and an example that
hides them shows the opposite habit. 0.14.2 found one doing so for a
quantity it never used. Running every example with each `ignore` filter
turned into a log, in 0.14.3, found the rest:

- Six places in four examples ignored `ProvenanceWarning` where nothing
  raised one. They hid nothing, but would have hidden whatever came next.
  They are removed.
- Four places in two examples ignored every warning. In
  `synthetic_underwater_images.py` that hid a `CoverageWarning` on every
  swatch, since the spectra stop at 412 nm, and a `GamutWarning` on 25 of
  the 30 surface-balanced ones, and the text said neither. It now counts
  them and says so under each table, as `lure_colours.py` already did. The
  other two places, one in each example, hid nothing and are removed.

What stays: catching a warning by its category and saying in the text what
it was (`lure_colours.py`, `ultraviolet.py`, `euphotic_zone.py`), and
turning one into an error to show it is not raised (`light_at_depth.py`,
`from_one_measurement.py`). A test now refuses `simplefilter("ignore")`
without a category in an example, and CI runs every example with
`ProvenanceWarning` as an error, as the local checks already did.

## 38. An example may solve what the package does not

Section 12 puts solving the radiative transfer equation out of scope, and
that stands: the package does not ship a solver, and nothing it returns
rests on one. But the questions that need the angular light field, the
radiance from each direction, the mean cosine, the ratio of scalar to
planar irradiance, keep arriving at what the package does carry: a and b,
Petzold's phase functions, pure water's, and a Kd to check against.
Section 33 refused an orientation angle for want of exactly this.

`radiance_distribution.py` (0.14.4) answers them in user code: a Monte
Carlo solution in about 150 lines of NumPy, in the example, not the
package. That keeps the line section 12 drew. The package supplies
coefficients with their provenance; what is done with them, here a
solver, is the caller's, and the example shows one caller's choices with
every one of them stated.

What it must do to be worth showing: check itself against something that
needs no measurement, and against something that does. Gershun's law
recovers the a put in from the model's own irradiances, to within 2
percent, which tests the bookkeeping; Jerlov's (1976) Kd tests the result,
and the example says where it disagrees (a fifth too high at 450 nm),
since the a and b are Williamson & Hollins's and the phase function
Petzold's, not Jerlov's own.

Its choices are its own and are stated: one water type; the Petzold
station whose b is nearest that type's at 530 nm, with the next nearest to
show what the choice moves; the phase function only from the first angle
Petzold measured, the rest taken as unscattered, rather than the report's
extension, which the package flags; and a sun alone or a uniform overcast,
not a clear sky, whose mix of the two the package does not determine.

**Rejected:** moving the solver into the package. It would make every
figure it returns rest on choices the Jerlov type does not fix, the phase
function above all, and would answer them with a default. Section 4 is
why there is none.

**Rejected:** comparing with a published radiance distribution in the
same release. It is in scope (section 31) and planned, but a measured
water's a is rarely published and would have to be fitted, and which
phase function is used moves the result; that needs its own care.


## 39. Comparing the Monte Carlo example with Tyler's lake

Section 38 put off a comparison with a measured radiance distribution.
Tyler's (1958) Lake Pend Oreille tables are the one taken here: seven
depths in water with no definite sign of stratification, a clear sky, a sun
altitude the tables are all adjusted to, and a full sphere of directions
(DATA.md section 23). They are shipped, as `tyler1958_radiance`, so the
comparison can be repeated without the report. As with Jerlov's quanta
(section 31), what the package carries is the measurement; the model it
is compared with stays in the example.

The report gives the water's c and not its a, b or phase function, so the
comparison needs choices, and all of them were fixed before the model was
run on the lake:

- a from the measurement, by Gershun's law, not fitted to it: K of the net
  irradiance between two depths times the mean cosine, with Ed, Eu and E0
  integrated from the tables. The mean of the values from the pairs of
  depth tables that carry no suspect cell, 41.3-53.7 and 53.7-66.1 m.
  b = c - a, with c the surface value.
- The phase function of the Petzold station whose b is nearest that b,
  and the next nearest, as in section 38; not chosen again after the
  result.
- The sun alone and a uniform overcast, to bracket a clear sky, rather
  than a sky model the package would have to choose.
- Fresh water for the surface and for pure water's scattering, at the
  middle of Tyler's band. The comparison is of mean cosine, Eu / Ed,
  E0 / Ed, Kd, and the radiance in the sun's plane relative to overhead,
  at the three deepest tables.

One choice was corrected before the run, not after it. The plan first
used the depth pairs below 28.95 m, the deepest depth at which Table XI
gives the sun's glitter; but 29.0 m is that depth, its table carries the
glitter flags, and the pairs were reduced to the two above. a moves from
0.114 to 0.112 1/m.

What came out is recorded as it came out: the model's mean cosine is
higher than Tyler's at every depth, its Eu / Ed and E0 / Ed lower, its Kd
lower, and its radiance 65 and 85 degrees from the zenith 0.28 to 0.90 of
his relative to overhead. Neither the second phase function nor the
second sky closes it. Which of the model's simplifications makes the
difference is not established, and the example says so rather than
tuning one away.

**Rejected:** fitting a, b or the phase function to the tables. A model
fitted to the measurement agrees with it by construction and tests
nothing.

## 40. Looking for the cause of the difference from Tyler

Section 39 recorded that the Monte Carlo example's light field in Tyler's
lake is gathered closer about the vertical than the one he measured, and
left the cause open. This is what was done about it, written down before
the lake was run again.

First, the engine, since an error there would explain anything. Two
checks that need no measurement, run before this section was written:

- Isotropic scattering in deep water has an exact asymptotic light field:
  K = k c, where k solves (w / 2k) ln((1 + k) / (1 - k)) = 1 for the
  single-scattering albedo w, the mean cosine is (1 - w) / k, and the
  radiance goes as 1 / (1 - k mu). The engine, given an isotropic phase
  function, reproduces K, the mean cosine, Eu / Ed and E0 / Ed within
  3 percent at w = 0.72, the albedo nearest the lake's, and at 0.9; at
  0.5, within 6 percent, the largest difference being Eu / Ed at the
  deepest depth. That tests the path lengths, the
  weights, the roulette and the estimators.
- The turning of a direction by a scattering angle was checked on its
  own. It was exact everywhere except for a direction exactly straight up
  or down, where the test for that case could never be true and the
  photon kept its direction. No photon in the example starts exactly
  vertical, and a scattering lands exactly on the vertical only by a
  floating-point coincidence, so no figure was expected to change, and
  none did; it is corrected all the same.

Then the lake, changing one thing at a time from section 39, with the
sun alone (part 6 shows the two skies giving the same light field at
these depths):

- c at depth. The beam transmittance rose with depth, to give c = 0.377
  1/m at 61 m against 0.396 at the surface; with the deeper value b falls
  to 0.265.
- Every one of Petzold's eight phase functions, not only the two nearest
  in b. This is not a choice of the best: section 39's comparison stands
  with HAOCE 5 and HAOCE 11, and the eight give the range the phase
  function alone can move the result.
- The b at which the model's mean cosine, averaged over the three depths,
  equals Tyler's, with a and the phase function (HAOCE 5) held, found by
  bisection. This fits one number to one measured figure; it is a
  diagnosis, not a model of the lake. What it tests is whether the other
  figures, Eu / Ed, E0 / Ed and the radiance near the horizontal, then
  follow without being fitted, and what c = a + b that b implies.

Not run, and why:

- The band. Tyler's light spans 430 to 546 nm, and the model uses one
  wavelength. Spreading it over the band needs the lake's a at each
  wavelength, which the report does not give and which would have to be
  invented.
- Petzold's extension of his curves below his first measured angle, in
  place of taking that scattering as straight on. It moves directions by
  less than 0.2 degree, against cells 10 degrees wide.
- The surface: waves, and the barge's shadow. At these depths two skies
  as different as the sun alone and a uniform overcast give the same
  mean cosine (part 6), so the light field no longer remembers how the
  light entered.

Whatever comes out is recorded as it comes out, below, and section 39's
comparison is not changed by it.

What came out (part 7 of the example). c at depth moves the model further
from Tyler, to a mean cosine of 0.773. The eight phase functions span
mean cosines of 0.710 to 0.767, and HAOCE 11 and HAOCE 5, the two section
39 chose for being nearest in b, have the two lowest backscatter ratios
and the two highest mean cosines of the eight. With AUTEC 8, NUC 2200 or
NUC 2040 the model comes within 0.002 of Tyler's mean cosine and within
0.007 of his E0 / Ed, its Eu / Ed 1.11 to 1.14 times his. Holding HAOCE 5,
the model reaches his mean cosine at b = 0.48 1/m, c = 0.60, 1.5 times
the report's, and its Eu / Ed, E0 / Ed and horizontal radiance then come
close to his without being fitted. Either a different phase function or a
larger b would do; these figures do not separate the two, and the report
gives no phase function for the lake. Section 39's choice of the station
nearest in b is not a good guide to the phase function, which is worth
knowing wherever it is used, section 38 included.

## 41. An example may turn a face any way

Section 33 refused an angle for the target's face, because turning an
orientation into the light a face receives needs the radiance
distribution, which the package does not determine. That stands for the
package. `radiance_distribution.py` (section 38) now computes a radiance
distribution in user code, so an example can do what section 33 refused,
on the same terms: in the example, with its choices stated.

`painted_sphere.py` (0.15.1) lights a sphere with it: every face receives
the radiance from the half of the directions it faces, and the sunbeam if
it faces the sun, and is seen from above, from below, and horizontally
towards and away from the sun. Looking horizontally it does what
`Scene.observe` does, with `face_irradiance_ratio` for each face computed
rather than passed; looking up or down, the eye and the sphere are at
different depths, and the water between adds the background's radiance at
the eye less its radiance at the sphere thinned by exp(-c r), both taken
from the Monte Carlo.

Its check is the one the package's own convention makes possible: a face
turned straight up must receive Ed, and the irradiance it computes from
the binned radiance and the sunbeam agrees with the Ed the Monte Carlo
counts directly within 2 percent.

The Monte Carlo is copied from `radiance_distribution.py` rather than
imported, so that each example runs alone, as every other does; a test
holds the two copies identical.

What section 40 found applies here: the phase function moves the result,
and the station nearest in b is not a guide to it. The example shows
the next nearest station alongside, and the sphere's luminance against
the water seen from above and with the sun behind moves by a quarter to a
third.

**Rejected:** a function in the package that lights an oriented face.
It would rest on the Monte Carlo's choices, the phase function above all,
and would answer them with a default (section 4).

## 42. Values read from figures, and the fluctuations under waves

DATA.md section 20 said that reading numbers off a figure is not done
here. That was right for what it was said about, a curve averaged from
three laboratories' pure water that the paper never gave as numbers and
that the package did not need. It is lifted, under conditions, for
measurements that exist nowhere else as numbers.

The occasion is the fluctuation of the light under a wavy surface. The
two field studies at hand, Darecki, Stramski & Sokolski (2011) and Gernez
& Antoine (2009), give their results only in figures. Without reading
them the package can say nothing at all about the subject, and a caller
who reads them for themselves gets no record of how.

**The conditions.** A value read from a figure carries
`status = read_from_figure`, never `ok`. Its section of DATA.md says how
it was read and how closely, and its accessor carries that precision.
The reading is done from the published article, by a method that someone
else can repeat: from the drawing commands where the figure is vector
graphics, which gives the markers' coordinates exactly; from the pixels
where it is an image, to the pixel. The build script carries the
coordinates as literals, calibrates each axis on its own tick marks,
and checks the values against whatever the text says about them in
words. What cannot be read to the stated precision is not shipped:
Gernez & Antoine's standard deviation of the period, whose dashed bars
end between dashes, is left out.

**What is shipped, and what is not.** The measurements, with the
conditions they were made under: the depth, the sun, the wind, the
water's c, the collector's size and the sampling rate, as each paper
gives them. Not a model. How strongly the light fluctuates depends on the
wind, the waves, the sky and the size of the collector, none of which the
Jerlov type fixes; a function returning a fluctuation for a type and a
depth would answer them with a default (section 4), and building one from
these few profiles would be deriving new coefficients from observations
(section 12). The same holds for Gernez & Antoine's equation (8), the
change with wind speed: it is a published relation, but as printed it
does not give 1 at zero wind as its definition requires, and it is
recorded in DATA.md section 25 rather than shipped.

**The figures are not reproduced.** The package carries numbers read
from them, cited to the page; it does not carry the images.

**Rejected:** reading the figures less carefully because they are only
figures. A value read to a stated precision by a stated method is as
usable as a printed one to that precision, and one read by eye with no
record is not usable at all.

## 43. Type checking and linting

The package ships `py.typed`, which tells every caller's type checker
to trust its annotations, and until now nothing checked them. The first
run of mypy found two that said less than the code does:
`Descent.transmittance` and the interpolation behind `Water.a` and the
rest are floats for a scalar wavelength, and were annotated as arrays.

**What runs.** `ruff check .` with its default rules, which find unused
names and statements that cannot run, and `mypy` on `jerlov/` with its
defaults. Both run in a CI job of their own, on Python 3.13 and the
newest NumPy, at pinned versions. The weekly run is there to catch the world
breaking this package (the comment in `test.yml`); a new ruff rule or a
stricter mypy is not that, and should arrive as a change someone makes
here, not as a red build.

**The line length is held in the package only.** 79 characters, in
`jerlov/`. The examples print their paragraphs from f-strings, so a
source line is long where the printed line is not, and breaking it would
change what the reader sees or bury the sentence in string pieces. The
build scripts carry transcribed rows one table row to a line, and six of
them write several short statements to a line; their style is left
alone, since every edit to them means rerunning all of them. The rules
ruff applies to them otherwise, unused imports included, are kept.

**Rejected:** mypy's strict mode. Most of the public functions take
`wavelength_nm` as anything array-like and return a float or an array as
NumPy does; annotating that precisely is a change of its own, not a
condition for checking what is already annotated.

## 44. Light under waves, and the check against Darecki

Written before the example was run; the choices below were not changed
after its results were seen.

The light under a wavy surface flickers, and the package carries what
Darecki et al. (2011) measured of it (section 42). Waves are not set by
the water type, so a model of the flicker belongs in an example
(sections 4 and 12): `wave_focusing.py` (0.18.0).

**The sea surface.** The directional spectrum of Elfouhaily et al.
(1997), equation (67), p. 15794, with B_l from equations (31), (32), (2),
(3) and (34), B_h from (40), (41) and (44), and the spreading Delta from
(57) and (59), as printed. The sea is taken as fully developed,
Omega_c = 0.84 (p. 15783), since no fetch was recorded; there gamma is
1.7, so the logarithm in the formula for gamma, whose base the paper does
not state, does not enter. The paper gives no formula for the friction
velocity (p. 15792 points to Garratt 1977 or Wu 1982); the example takes
Wu (1982), equation (1), p. 9704: C10 = (0.8 + 0.065 U10) x 10^-3 and
u* = sqrt(C10) U10, which gives the u* = 0.38 m/s at U10 = 10 m/s that
Elfouhaily's Figure 11 caption states (p. 15793). The wind blows along
the sun's vertical plane, as You et al. (2010) took it.

**Wind heights.** Elfouhaily's wind is at 10 m, Cox and Munk's at 41 ft
(12.5 m, p. 199), and Darecki does not give a height. Darecki's winds are
taken as U10. Other heights follow the logarithmic profile with
kappa = 0.4 and Charnock's constant 0.0185 (Wu 1982, p. 9704).

**The realization.** A linear surface with random phases on a periodic
square 4 m across, 4096 points a side. Waves longer than the square are
left out, and the slope variance they would carry is computed from the
spectrum and printed. The heights and the slopes both enter the ray
tracing. The surface is frozen: the coefficient of variation is taken
over the positions under three realizations, in place of Darecki's time
series at one point. The surface is checked twice: its mean square slope
against what the spectrum gives for the same wavenumbers, and the
spectrum's mean square slope over all wavenumbers against Cox and Munk's
(1954) clean surface, 0.003 + 5.12 x 10^-3 W with W in m/s at 12.5 m
(equation (42), p. 221, where W is in cm/s), within the 0.004 they state.

The first check was written as "within 1 percent", and was changed before
the example was run at full size, when a smaller trial showed it could
not be met: a few waves near 4 m long carry much of the slope, their
amplitudes are random, and the mean square slope of one realization
varies by about a tenth (over 200 realizations on a coarse grid its mean
is within a percent of the spectrum's, so the realization is not biased).
The check is now within three times the spread that the spectrum itself
gives for the mean of the three realizations. The checks against Darecki
below were not changed.

**The light.** The sun at 30 degrees from the zenith (Darecki: 30 to 33;
You et al.: 30), a uniform disc 0.53 degrees across. Each surface point
refracts the sunbeam (n = 1.34 at every wavelength) with the Fresnel
transmittance, and the ray goes straight down to the depth asked for,
where it is collected on a horizontal grid; rays that would meet the
surface again are not followed. The sun's disc and the 2.5 mm collector
are applied together as one blur of that pattern: to first order a small
change in the sun's direction moves the whole pattern, by an ellipse that
grows with depth. Only the light that arrives unscattered carries the
pattern, weighted by exp(-c s) along its path. The rest of the sunlight,
scattered on the way, is a uniform background, its size taken from the
example's Monte Carlo (section 38) with a flat surface. Light scattered
through small angles still carries some of the pattern, so this makes the
modelled variation too small, more so with depth. A sky model is not
chosen here, as section 39 did not choose one, and the sky is left out;
any sky adds to the uniform background and makes the variation smaller
still. The two omissions push opposite ways and are
reported, not balanced.

**The water.** You et al. (2010), Table 1, p. 1046, measured in the Santa
Barbara Channel on 11 September 2008, the day of Darecki's Figure 13a:
c and the single scattering albedo for pure sea water and for the rest at
443, 532 and 670 nm. At 532 nm that gives c = 0.698 per m, against the
c(555) = 0.68 per m Darecki states. The particles scatter with Petzold's
phase function at the station whose b at 530 nm is nearest, as in
section 39. These are the example's values, cited where they are used,
and are not shipped.

**The comparison**, fixed before running: `darecki2011_irradiance_cv()`
at its six depths and three wavelengths, against the model at
U10 = 4.1, 5.5 and 6.4 m/s (Darecki's range, and You et al.'s 5.5). For
every depth and wavelength the example prints the measured coefficient of
variation, the modelled one at each wind, and their ratio. Agreement
means:

1. the modelled variation falls with depth at every wavelength and wind;
2. at every depth it is higher at 670 nm than at 443 nm, as Darecki
   found (p. 12);
3. down to 2.84 m, the measured value lies between half and twice the
   modelled one, at 5.5 m/s.

Below 2.84 m the model is expected to fall short (above), and the ratios
are printed without a mark. Nothing is fitted to the measurements; a
check that fails is reported as it is.

**Rejected:** Pierson and Moskowitz (1964), which You et al. used. Its
spectrum, equation (12), p. 5187, stops at gravity waves, and near the
surface the flicker comes from the short waves (Gernez and Antoine 2009,
p. 7). Also rejected: copying You et al.'s wave model, whose equation (8)
has twice the coefficient that Pierson and Moskowitz's equation (12)
gives when written in wavenumber, for a reason the paper does not state.

## 45. Looking for the cause of the shortfall against Darecki

Written after section 44's run and before any of the runs below.

Section 44's model fell short of Darecki's measurement: down to 2.84 m
the measured coefficient of variation is 1.5 to 2.7 times the model's at
5.5 m/s, more with depth, and the third check failed. As with Tyler
(section 40), the example changes one thing at a time from section 44's
model, at 5.5 m/s, and prints what each does. Nothing is fitted.

**The candidates.**

1. *The scattered light.* Section 44 spread every scattered photon
   evenly. A photon scattered on its way down has followed the same path
   as an unscattered one until then, so it carries the same pattern,
   shifted by how far the scattering has moved it by the time it reaches
   the depth. The light at a depth is then the unscattered pattern
   blurred by the distribution of those shifts, which a Monte Carlo
   gives directly: photons are started along the refracted sunbeam, their
   sideways shift from the unscattered line is recorded where they cross
   the depth going down, and a photon that has met the surface from below
   is spread evenly, since a flat surface would reflect it in a way the
   waves would not. This uses the same scattering as the example's other
   Monte Carlo, from functions copied unchanged.
2. *The phase function.* With the scattered light carrying the pattern,
   how narrow the forward peak is matters. Petzold's other stations whose
   b at 530 nm is within a factor of 3 of You et al.'s, in place of the
   nearest.
3. *The longest waves.* The square 2 m across instead of 4, with the same
   spacing: how much the waves between 2 and 4 m move the result, as a
   guide to what the waves longer than 4 m would.
4. *The shortest waves.* A point every 2 mm instead of every 1 on the 4 m
   square: how much the waves between 2 and 4 mm move it.

Not run: the sky, which can only lower the modelled variation; the wind,
whose whole range was run already; and the instrument's own changes of
depth, about 0.14 m (You et al. 2010, p. 1043), which no fixed depth can
represent.

**What is decided now.** Candidate 1 removes a simplification section 44
named rather than changing a choice, so whatever it gives, it becomes the
example's model from here on, section 44's three checks are applied to it
and printed beside the first result, and section 44's own result stays
printed as it was. Candidates 2 to 4 are shown as sensitivities only and
do not replace a choice.

## 46. A picture of the light shafts

`wave_focusing.py --png` (0.18.1) draws what section 44's surface does
to the water seen from below: the bright lines of section 44's pattern,
seen edge on, are the shafts that seem to spread from the sun. It is a
picture, not a check, and its choices are stated rather than tested
against anything.

**What is drawn.** Looking up towards the refracted sun from 6 m, 70
degrees across, at 532 nm: the unscattered sunbeam at each depth, found
every 5 cm on the 4 m square and blurred by the sun's disc, scattered
once towards the eye by Petzold's volume scattering function scaled to
You et al.'s b, and thinned by exp(-c s) on the way. Below Petzold's first
measured angle the function is held at its first value rather than
extended, since the package warns there. Beside it, the same under a flat
surface, on the same scale, and the one divided by the other.

**For speed** the picture's surface has a point every 4 mm rather than
every 1, on the same square and at 5.5 m/s; section 45 found a 2 mm grid
moves the variation by a few percent, and the shafts are centimetres
across. Lines of sight that run far sideways cross the square more than
once, so far from the centre the pattern repeats every 4 m.

**Left out.** Light scattered more than once, the sky, the sun's own
image and Snell's window: the picture shows where the scattered light
comes from, not everything the eye would see.

**Rejected:** a colour picture from the three wavelengths. Three samples
are not a spectrum, and `painted_sphere.py` uses twelve for its colours.
Also rejected: adding the scattered light from the Monte Carlo as a
background, whose 10 by 45 degree cells are far coarser than the glow
around the sun.

## 47. The ten-minute example runs once in CI

`wave_focusing.py` (section 44) takes about ten minutes, and CI ran it
twice in every job: once in the loop over the examples and once in the
test that recomputes the numbers its documentation quotes. That doubled
each job from about six minutes to about fifteen.

**The test runs it, and the loop skips it.** The test's fixture runs it
as the loop runs the others, with `ProvenanceWarning` an error, so what
the loop checked is still checked. What is no longer exercised in CI is
the script's own `__main__` block, which only reads `--png` and calls
`main()`; `--png` itself is run by hand before each release.

**Rejected:** skipping the test in CI, which would let the quoted numbers
drift without a failed build, and caching the example's output between
jobs, which would tie the jobs together for a few minutes' saving.

## 48. The sky's light under waves

Written before the runs below; the choices and the marks were not changed
after their results were seen.

Sections 44 and 45 left the sky out, and named the omission: light from
the sky arrives from every direction, is hardly gathered by the waves, and
adds to the light that does not flicker, so any sky lowers every modelled
coefficient of variation. Darecki's sun was in a clear sky, which still
sends a fifth or more of the light (Gernez and Antoine 2009 print 21 to 28
percent with the sun 20 to 50 degrees from the zenith, DATA.md section
25). Section 45's model fits Darecki's measurement within a factor of 2
down to 2.84 m and falls to about 0.5 to 0.8 of it below; this section
asks how far the sky moves that.

**The share of the sky.** Gregg and Carder (1990), as Gernez and Antoine
used it, for the direct and diffuse irradiance on a horizontal surface
just above the sea: equations (2), (4) and (6) with (5) and (7), the air
mass (13), Rayleigh's transmittance (15) and (16), the aerosol from the
Navy model reduced to a Junge distribution, (20) to (26), its optical
thickness (27) to (29), its forward-scattering probability (31) to (35)
and its single-scattering albedo (36), as printed (pp. 1660-1666). The
ozone, water vapour and oxygen transmittances multiply the direct and the
diffuse light alike, so the share of the sky does not need them, nor the
extraterrestrial spectrum. The light reflected back and forth between the
sea and the sky, which the paper also leaves out (p. 1660), is left out.
The aerosol is set by its optical thickness at 550 nm rather than by the
visibility; with the paper's 1 km scale height, V = 3.91 / tau km.

**Its check.** With Gernez and Antoine's settings (p. 4): 80 percent
relative humidity, a marine air mass (AM = 1), tau(550) = 0.2, 1013.25
hPa, and, since they give none, a wind of 5 m/s for both of the paper's
winds. They used Shettle and Fenn's maritime aerosol, not the Navy model,
and do not say at what wavelength, so this checks the order, not the
digits: at 20 to 70 degrees each share they print must lie within the
model's range over 442 to 560 nm, widened by 3 points either way. At 80
degrees it is printed without a mark. If the check fails the runs below
still go ahead, and the failure is printed with them.

**Darecki's sky.** Not recorded beyond clear (Darecki et al. 2011, the
sun 30 to 33 degrees from the zenith). The atmosphere is bracketed rather
than chosen: tau(550) = 0.05, 0.1, 0.2 and 0.4, each with a marine (AM =
1) and a continental (AM = 10) air mass, 80 percent relative humidity,
1013.25 hPa, and the wind at 5.5 m/s, You et al.'s, for both winds. The
two lowest optical thicknesses lie below the visibilities Gregg and
Carder observed (8 to 24 km, their Table 2) and stand for a clean marine
sky. The sun is at 30 degrees, as in section 44.

**The sky under the water.** Its radiance is taken as uniform, and its
light under the waves as uniform too: the example's Monte Carlo with
`sun_zenith=None`, a uniform overcast, flat surface, the same water and
phase function as section 45, gives the planar irradiance at each depth
per unit irradiance of the sky above the sea, with the Fresnel loss at the
surface. Times the ratio of diffuse to direct light from above, that is
added to the light that does not flicker in section 45's model, at each
wavelength, depth and wind, and nothing else changes. A real clear sky is
brighter near the sun, and that light is gathered by the waves somewhat
as the sun's is; taking it as uniform gives the sky its largest effect,
so section 45's model without a sky and this one with it bracket the
model's answer.

**What is printed.** For each atmosphere the sky's share at 443, 532 and
670 nm; section 44's three checks applied to the model with that sky; and
the range of measured / model at 5.5 m/s down to 2.84 m and below it. The
full table for the atmospheres with the smallest and largest share.

**Read beforehand.** If with every atmosphere the ratios below 2.84 m
come within 0.8 to 1.25, the sky accounts for the shortfall there; if they
rise but some stay below 0.8, it accounts for part; if none rises by more
than 0.05, it does not. Whatever the result, section 45's model stays the
example's model without a sky; this one is printed beside it, and nothing
is fitted.

**Rejected:** a sky radiance distribution from a radiative transfer
model, which would choose for the reader what Darecki did not record and
the package does not determine (section 39); and adding the sky to
section 44's model, which section 45 replaced.

**The result** (0.19.0, written after the run). The check passed: with
Gernez and Antoine's settings the model gives 21.3 to 44.9 percent at 560
nm with the sun at 20 to 70 degrees, against their 21 to 45, and more at
shorter wavelengths. The sky's share at 443 to 670 nm runs from 6.1
percent (tau 0.05, continental air, 670 nm) to 46.4 (tau 0.4, continental,
443 nm). Every atmosphere passes section 44's three checks. Below 2.84 m
the ratios, 0.54 to 0.77 without a sky, rise to 0.64 to 0.88 with the
smallest share and 0.86 to 1.20 with the largest; down to 2.84 m they rise
from 0.69 to 1.24 to 0.83 to 1.32 and 1.16 to 1.87. By what was read
beforehand the sky accounts for part of the shortfall below 2.84 m: they
all rise, but not every atmosphere brings them within 0.8 to 1.25. The
sky that comes closest below 2.84 m lowers the model too far near the
surface, where at 0.86 m the measurement becomes 1.75 to 1.87 times it, so
no one uniform sky fits every depth.

## 49. The examples run beside the tests in CI

In 0.18.2's CI each test job ran the tests, about 4.5 to 7.75 minutes,
and then the examples, about 1.5 to 2.75; the slowest job (Python 3.10
with numpy 1.22) took about 10.75 minutes, and the run waits for the
slowest job. The examples now run in a job of their own, on the same
versions and with the same commands, which starts with the tests instead
of after them. Every check that ran before still runs, on every version;
a failure in either job fails the run as before. The run should take the
length of the tests, about 8 minutes. A test checks that the two jobs
cover the same versions.

**Rejected:** running the tests in parallel processes (pytest-xdist),
which might save a minute or two more but adds a dependency and changes
how the tests run, for which they would first have to be shown safe;
running the slow examples on fewer versions, which removes checks and
barely shortens a run whose jobs already run at the same time; and a
coarser grid or cached results in `wave_focusing.py`, which would change
or stop checking the numbers its documentation quotes.

## 50. The tests run away from the source tree in CI too

The release workflow runs the tests against the installed wheel from a
copy of `tests/` with nothing beside it, and the tests that need the
source tree (the examples, the README) are marked to skip there. Until
0.19.1 nothing else ran that copy, so a test that needed the source tree
but was not marked passed every CI run and failed only at the tag: two
tests added in 0.19.0 did, and 0.19.0 never reached PyPI. CI's test job
now runs the same copy, with the same command, after the ordinary run,
on every version. It takes a few seconds.

**Rejected:** a test that inspects the other tests for the mark, which
would have to guess from their fixtures what touches the source tree;
running the copy is the check itself.

## 51. The release workflow makes the GitHub Release

Until 0.19.2 a release was made by hand: the GitHub Release was published
with a new tag, its text written each time from CHANGELOG.md, and the tag
started the workflow that uploads to PyPI. Zenodo archives the Release
when it is published, before the upload has run, so when the upload
stopped at 0.19.0 that version was on Zenodo and not on PyPI. And the text
was written twice, once in CHANGELOG.md and once for the Release.

**Now.** The workflow is run by hand from the Actions tab, on main. It
takes the version from `pyproject.toml`, stops if that version is tagged
already, builds and tests as before, uploads to PyPI, and only then makes
the tag and the Release, whose text `tools/release_notes.py` takes from
the version's section of CHANGELOG.md. A version with no section stops it
before anything is uploaded. The text joins CHANGELOG.md's wrapped lines,
since GitHub shows each line break in a Release as a break. Pushing a tag
by hand still runs the workflow, and then a Release that already exists
for the tag is left as it is, so the old way still works.

**Not yet seen.** The Release is made with the workflow's own token.
GitHub does not start other workflows for what that token does, but it
does send the repository's webhooks, through which Zenodo learns of a
Release; the first release made this way will show whether Zenodo
archives it. If it does not, the Release can be republished by hand, and
this section will be followed by one saying so.

**Rejected:** writing the Release's text by hand as before, which is the
duplication this removes; making the Release first and uploading after,
the order that let 0.19.0 reach Zenodo alone; and a separate workflow that
only makes the tag, since a tag pushed with the workflow token would not
start the upload.

## 52. An attenuation coefficient from a Secchi depth

Many of the attenuation coefficients behind the seagrass depth limits
that `seagrass_depth_limit.py` quotes were not measured. Where a report
gave none, Duarte (1991, p. 364) estimated one from the Secchi depth as
K = 1.7 / Sd, citing Poole & Atkins (1929), without saying for how many
reports; Duarte et al. (2007, pp. 652-653) did the same for all but 27 of
424. The example's docstring said "most" of both papers' coefficients
were estimated this way, which Duarte (1991) does not support; it says
what each paper says now. A user with only a Secchi depth, or comparing
with those papers, needs the same step.

**The source.** Poole & Atkins (1929), J. Mar. Biol. Assoc. U.K. 16,
297-324, doi:10.1017/S0025315400029829. Duarte's reference list gives it
the title of their earlier papers ("... the penetration of light into sea
water"); the volume and first page are right, and the paper is
"Photo-electric measurements of submarine illumination throughout the
year". Its Table III (p. 310) compares the Secchi depth D, the deepest at
which the disc was seen from either side of the ship, with the attenuation
coefficient from 0 to 20 m on 14 occasions in 1928 at Station E1, off
Plymouth. That coefficient is natural-log, per metre, of the light on a
horizontal surface, measured with potassium photoelectric cells behind
opal glass, and assumes 15 percent of the light is lost at the surface
(pp. 297-298, 309). D times it ran from 1.32 to 2.18, mean 1.70, from
which "a very rough rule for finding the opacity is 1.7/D" (p. 310); the
scatter shows the method cannot be "anything more than a rough
approximation" (p. 310). The cells' spectral response is not given there
as a waveband, so K stands for whatever they responded to. The tests
transcribe the table and recompute every product, the mean and the range.
One printed percentage in the table, 15.9 for Series 30 and 31, does not
follow from its own D and coefficient (17.0); it is not used.

**Now.** `jerlov.k_from_secchi(secchi_depth_m, coefficient=...)` returns
coefficient / Sd. The coefficient has no default: it is an empirical
ratio, not a property of light in water, so the caller names it. Poole &
Atkins's value is `jerlov.POOLE1929_SECCHI_COEFFICIENT` (1.7). Every call
raises a `ProvenanceWarning`, because the result is not a measurement and
nothing in it says so: it names the coefficient, says the rule defines no
waveband, and gives the 1.32 to 2.18 behind 1.7 and the authors' "very
rough rule". Depths that are not finite and positive, and a coefficient
that is not a single finite positive number, are errors.

**Checks.** Besides the table, the tests recompute K for a few depths and
arrays, the shape of the result, the warning on every call and the
errors. The seagrass example gets a fifth part: K for Secchi depths of 2,
5 and 10 m and the 11 percent depth, which the rule puts at ln(1 / 0.11)
/ 1.7 = 1.30 Secchi depths in any water, and 1.01 to 1.67 across Poole &
Atkins's own range. The example catches the warning by its type and
prints it under the table, as `synthetic_underwater_images.py` does with
its own, so CI, which runs the examples with `ProvenanceWarning` as an
error, still sees any other.

**Rejected:** 1.7 as a default, which would hide the one choice the
result depends on; shipping Table III as data, when only its mean and
range are used; a table of coefficients from other studies, whose papers
have not been read here; and converting the other way, from K to a
Secchi depth, which needs the contrast of the disc against the water as
well as the attenuation and is a different model.

## 53. Why IB's 1 percent level comes out 33 percent too deep: the plan

DATA.md section 22 found the package's 1 percent level of quanta for IB at
93 m against the 70 m of Jerlov (1977, Table 2), and IA at 100 m against
87, while the top 10 m agree. It read Table 5's Kd rising with depth as the
IB stations becoming more turbid below 15 m, and left two things open: why,
and whether the sky's spectrum, for which D65 stands in, matters. This
section is written before the computations below are run.

**A reading of the paper to test first.** Jerlov fitted three equations to
the means over water masses, z(30) = 0.50 z(10) - 0.0023 z(10)^2,
z(3) = 1.65 z(10) and z(1) = 2.18 z(10), and says they "are also valid for
the optical water types defined by the existing classification in terms
of spectral transmittance. The characteristic values of the optical types
are presented in Table 2" (p. 285). If the oceanic rows of Table 2 were made from z(10) with those
equations, their 3 and 1 percent levels are the pooled fit for all water
masses, not measurements of each type, and Tables 3 and 5, which follow
Table 2 (section 22), inherit that. The rising Kd would then be a property
of the fit rather than of the water.

**Test 1, the paper against itself.** For the five oceanic types, I to
III, compute z(30), z(3) and z(1) from the printed z(10) with Jerlov's
equations. Passes if every z(30) is within the printed rounding (0.5 m)
and every z(3) and z(1) within 3 percent, the "slight trend (+-3%)" Jerlov
allows z(1) / z(10) (p. 284). Repeat for the coastal types 1 and 3 and
report, without a criterion.

**Test 2, the package's own ratio.** With the comparison of section 22
unchanged (Jerlov 1976 Kd, D65, 350-700 nm, layer by layer where the
profile goes), compute z(10), z(3), z(1) and z(1) / z(10) for every type.
If Test 1 passes, IB's excess is explained by the ratio when the package's
z(10) is within 2 m of 33 and its z(1) / z(10) is far enough above 2.18
to account for the 23 m: the package's z(10) times 2.18 must then come
within 3 m of 70.

**Test 3, the sky.** Tilt D65 by (wavelength / 550 nm)^n for n from -2 to
2 in steps of 1, a range that covers a reddened sun low in the sky and a
blue overcast, and recompute IB's levels. The sky explains the excess only
if some n brings z(1) within 3 m of 70 while z(10) stays within 2 m of 33.
The same tilt applied as the quanta meter's response, through
`photon_weight`, tests the meter in the same way, with the same criterion.
Jerlov does not give the meters' response here, so this bounds it rather
than models it.

**What follows from each outcome.** If Test 1 passes, DATA.md section 22
is corrected: the comparison below 10 m is with a fit, and the reading of
Table 5 as water becoming more turbid is withdrawn. If it fails, that
reading stands and Tests 2 and 3 say only how much the sky and the meter
could move the result. Either way the numbers quoted are recomputed in
`tests/test_quanta.py`.

**Result.** None of the three tests passes, so the reading of section 22
stands and the cause is still open; what changed is how much is ruled out.

- Test 1 fails, narrowly. Every oceanic z(30) is within 0.2 m of
  Jerlov's equation and every z(3) within 2.4 percent, but the 1 percent
  level of type I is 3.6 percent above the equation's (103 m against
  106.8), outside the 3 percent set above. The other four are within 2.7
  percent. So it is not shown that Table 2 was made from the equations,
  and nothing in section 22 is withdrawn. That z(30) follows the
  quadratic to 0.2 m for all five types is recorded as an observation; the
  coastal types miss it by 0.37 and 0.38 m.
- Test 2 fails at its first condition: the package puts IB's 10 percent
  level at 37.4 m, not within 2 m of 33. The excess does not start below
  the 10 percent level; it grows with depth, 4.4 m at 10 percent, 11.6 m
  at 3 percent and 23.0 m at 1 percent. IB's z(1) / z(10) is 2.49 in the
  package against 2.12 in Table 2.
- Test 3 fails. Over n from -2 to 2 IB's 1 percent level moves from 98.9
  to 84.7 m. At n = +1, the only tilt that keeps z(10) within 2 m of 33
  (34.2 m), it is 89.2 m, 19 m too deep. The sky's spectrum, over that
  range, is not the cause.
- An error in the plan: the same tilt as the meter's response is not a
  second test. A weight on the photons multiplies the spectrum at the
  surface and at depth alike, so it gives exactly the levels of the same
  tilt applied to the sky, as the run showed. What the run tests is the
  product of the two, and neither alone nor together does it explain the
  excess within that range.

The numbers are recomputed in `tests/test_quanta.py`. DATA.md section 22
now says that the sky and the meter were tested and in what range.

## 54. IB's 1 percent level with Austin & Petzold's Kd: the plan

Section 53 ruled out the sky's spectrum and the meter's response over a
wide range, and found the package's IB already 4.4 m too deep at the 10
percent level. Deep in clear water the light that is left is blue, so the
levels depend most on Kd near 475 nm, and that is Jerlov's (1976) table.
Austin & Petzold (1986) revised Jerlov's Kd for the oceanic types from
other measurements (DATA.md), and `jerlov.water(t, source="austin1986")`
carries their values for I to III and 1C at 350-700 nm. This section is
written before the computation is run.

**Test 4.** Repeat the comparison of section 53, Test 2 (D65, 350-700 nm,
layer by layer with `descend`) with `source="austin1986"`. Austin &
Petzold's Kd explains IB's excess if IB's 10 percent level is within 2 m
of 33 and its 1 percent level within 3 m of 70, while II and III stay
within 2 m of Table 2 at every level, as they are with Jerlov (1976).
IA, against 41 and 87 m, and I, against 49 and 103 m, are reported with
the same tolerances but are not part of the criterion.

**Reported without a criterion.** The same with `source="solonenko2015"`,
both its `kd` and its `kd_hydrolight`. Both are fitted to Jerlov's (1968)
values (DATA.md section 19), so they are not an independent check, but
they show how much a smooth model of the same types moves the levels.

**What follows.** If Test 4 passes, DATA.md section 22 says that the
difference lies in Jerlov's (1976) Kd for IB and not in the water below,
and the reading of Table 5 as water becoming more turbid is withdrawn.
If it fails, section 22 says that Austin & Petzold's Kd does not explain
it either, and by how much.

**Result.** Test 4 fails, and on both counts. With Austin & Petzold's Kd
IB's levels are 14.7, 38.5, 67.7 and 95.8 m, deeper than with Jerlov
(1976), not shallower: 5.5 m too deep at 10 percent and 25.8 m at 1
percent. II's 1 percent level moves to 54.6 m, 2.6 m from Table 2, and
III's to 33.2 m, 2.2 m, so the agreement from II down is also slightly
worse. IA is 102.9 m against 87 and I 109.2 m against 103.

The fits of Solonenko & Mobley put IB deeper still: 98.5 m with their
`kd`, 104.1 m with `kd_hydrolight` (IB keeps its type to 200 m in the
profile, so one Kd is the whole descent).

So every published set of spectral Kd for IB that the package carries,
from Jerlov's first and third editions to Austin & Petzold's revision and
a radiative transfer model of the same types, puts the 1 percent level of
quanta between 93 and 104 m (98.4 m with the first edition), against 70
in Jerlov (1977). The difference
is not in one table's values. What is left is the 1977 paper's own IB:
which stations it was formed from, and how, which the paper does not
give per type (section 22). The numbers are recomputed in
`tests/test_quanta.py`, and DATA.md section 22 says so.

## 55. IB's 1 percent level against Nygård's profiles: the plan

Sections 53 and 54 left the 1977 paper's own IB as the only candidate:
which profiles it was formed from, and how. Two of its sources are now at
hand, in Tyler, J. E. (ed.) (1973), Data Report, SCOR Discoverer
Expedition, May 1970, SIO Ref. 73-16, Visibility Laboratory, Scripps
Institution of Oceanography, two volumes, which has no DOI: Morel's
spectral and total irradiance (vol. I, section F) and Nygård's direct
measurements of quanta (vol. II, section I). Jerlov's Table 1 counts 11
of Nygård's observations off Ecuador and Panama, 7 in the Caribbean and 1
in the Sargasso Sea. This section is written before any profile is read.

**What is read.** Nygård's tables give, station by station, the time, the
depth and the downwelling quantum irradiance Q, with Q at 0 m derived
from the reading above the surface; they are not normalised to the deck
monitor (vol. II, p. I-3). From the page images, not the text layer,
every lowering is transcribed that starts at 0 m and has at least three
depths. The station positions are taken from vol. I. Nothing is shipped
in the package; the transcription stays with the analysis.

**What is computed.** For each lowering, Q(z) / Q(0), and the depths of
10 and 1 percent by linear interpolation of ln Q in depth between the
readings that bracket them. A lowering that does not reach a level gives
no value for it. Where Q was read several times at one depth, the mean
of ln Q is used. The deck monitor is not used for the main result, as
Nygård advises; the levels with each reading scaled by the monitor are
reported beside it.

**The test.** Jerlov's types are keyed on the 10 percent level, so a
lowering counts as IB-like if its 10 percent level lies between the
midpoints of Table 2's neighbours, above 28.5 m and at most 37 m (II at
24, IB at 33, IA at 41). For the IB-like lowerings that reach 1 percent,
the median of z(1) / z(10) is compared with Table 2's 2.12 and with the
package's 2.49 (section 53). If it is nearer 2.12, the water measured
did attenuate faster below the 10 percent level than any spectral Kd for
IB allows, and the difference lies in the water, as section 22 read it.
If it is nearer 2.49, the measurements agree with the package and the
difference lies in how the 1977 paper formed its IB. Fewer than three
IB-like lowerings that reach 1 percent decides nothing, and is reported
as such. Every lowering's levels are reported, whatever its class.

**Not in this test.** Morel's profiles in vol. I, which Jerlov also used,
and the region of each station; both are reported if the test is
undecided, without changing the criterion.

**Rules settled while transcribing, before any level was computed.** The
tables needed choices the plan did not make. All 79 pages (vol. II, pp.
I-7 to I-85) were compared with their images, with a draft made from the
text layer.

- A lowering starts at the last 0 m reading before readings below the
  surface, so that a 0 m reading closing the previous lowering, or one
  taken on deck, is not mixed in. It ends where the depth first falls
  more than 6 m below the deepest reading so far, or where the instrument
  changes; within that, every reading counts, including one printed a
  few metres out of order (p. I-18). This keeps the long stationary
  series of the FC 31 meter, which go down in steps and come back up,
  and the quick FC 5 casts, which go down and up, on the same footing.
- Values printed in parentheses (p. I-12) are left out.
- Two pages give upwelling irradiance (pp. I-77, I-84) and are left out.
- Where the printed depth is plainly a slip it is kept as printed and
  noted, since the plan reads the tables, not corrects them: 10.7 m
  between 94.2 and 100.4 m (p. I-14), 4.9 m between 9.9 and 19.8 m (p.
  I-41), and 46 between 159 and 120 at 43.0 m (p. I-66). The last
  brackets the 10 percent level of its lowering; its effect is reported.
- A range in the monitor column is taken as its midpoint, and a reading
  with no monitor value takes the last one given before it in the same
  lowering.

**Result.** The test is decided, and on the side of section 22: the
measured water lost its light faster below the 10 percent level than any
spectral Kd for IB in the package allows.

- From the 19 stations, 48 lowerings start at 0 m with at least three
  depths. 37 reach both levels; 10, at the clearest stations, turn back
  before 1 percent, at 68 to 89 m; one turns before 10 percent.
- Five are IB-like, at stations 3, 12 (two) and 15 (two). Their z(1) /
  z(10) are 2.51, 1.89, 2.01, 1.73 and 1.95, median 1.95: 0.17 from
  Table 2's 2.12 and 0.54 from the package's 2.49. With the monitor the
  median is 1.99 (the first monitor value in a lowering stands for its
  start when the 0 m reading has none).
- Over all 37 lowerings that reach both levels the ratio runs from 1.59
  to 2.51, median 2.05, beside Jerlov's 2.18 for all water masses. The
  package's ratio for IB, 2.49, is at the top of what was measured.
- The two printed slips do not change the test. With 146 for the 46 at
  43.0 m, its lowering's 10 percent level moves from 40.3 to 47.1 m, not
  IB-like either way; 14.9 for the 4.9 m changes nothing.
- A first run had four lowerings that were not: a 0 m reading closing one
  cast taken as the start of the next, which began 8 to 92 minutes later
  or far below the surface (pp. I-13, I-53, I-59, I-80). Every real start
  is followed within 5 minutes by a reading shallower than 11 m. They are
  marked in the table and left out; two of them had been IB-like, and with
  them the median was also 1.95.

What this does not settle. The five lowerings come from three stations.
The quanta meters' spectral response (vol. II, Fig. 3) was not read, but
section 53 found that no tilt of the spectrum within (wavelength /
550)^-2 to ^2 brings the package's IB ratio below 2.33. Why the water
attenuated faster below 10 percent is not shown by quanta alone: R. C.
Smith's spectral irradiance at the same stations (vol. II, section G)
would show whether Kd at each wavelength rose with depth. The
transcription and the analysis are `tools/nygard1973_quanta.csv` and
`tools/nygard1973_levels.py`; `tests/test_quanta.py` recomputes the numbers
above. DATA.md section 22 says so.

## 56. Does the blue light's attenuation rise with depth? The plan

Section 55 found that Nygård's IB-like profiles of quanta lose their light
below the 10 percent level faster than any spectral Kd for IB in the
package allows: z(1) / z(10) 1.95 against 2.49. Deep in clear water the
light that is left is blue, so a constant Kd can be wrong there only if
the blue's own attenuation rises with depth, or if the light is not as
blue as the model makes it. R. C. Smith measured spectral downwelling
irradiance at the same stations (Tyler, ed., 1973, SIO Ref. 73-16, vol.
II, section G), which can tell the first from the second. This section is
written before any of Smith's spectra or attenuation coefficients is read.

**What is read.** For stations 3, 12 and 15, the three with IB-like
lowerings in section 55, every downwelling spectral table: depth, and
irradiance at each printed wavelength, from the page images. Where a
depth was scanned more than once, the mean of ln E is used at each
wavelength. Upwelling tables are not used. Smith gives stations 3 as
measured in clear weather and 12 and 15 as normalised to the deck monitor
in variable weather, with errors that can reach a factor of two (vol. II,
pp. G3-G4); that is reported with the result.

**What is computed.** For each pair of consecutive depths, Kd at each
wavelength printed at both, ln(E(z1) / E(z2)) / (z2 - z1). The blue Kd of
a layer is the mean of those at 465 to 505 nm, the band that carries most
of the quanta deep in IB water.

**Test 1.** At each station with at least two layers, the blue Kd of the
deepest layer over that of the shallowest. It rises with depth at a
station if the ratio exceeds 1.2, and is taken as not rising if it is
below 1.2. Blue attenuation rises with depth in this water if it rises
at two or more of the three stations; it does not if it fails to at two
or more. A station with fewer than two layers is reported and does not
count.

**Test 2, reported without a criterion.** Each layer's blue Kd over that
of Jerlov's (1976) IB at the same wavelengths.

**What follows.** If blue Kd rises, section 22's reading, water becoming
more turbid with depth, has direct spectral support at these stations,
and a Kd that does not change with depth cannot describe them. If it does
not, the faster loss of quanta has another cause, and the spectra are
examined for where the light deep down lies.

**Result.** Test 1 passes by its rule: blue Kd rises with depth at two of
the three stations.

- Station 3, clear weather, two layers at 469-498 nm: 0.025 1/m from 28.9
  to 57.4 m, 0.041 from 57.4 to 85.4 m, a ratio of 1.63. With only 479
  and 498 nm, the wavelengths of the other two stations, 1.29.
- Station 12, five layers at 479 and 498 nm: 0.046 1/m from 9.8 to 18.9
  m, 0.072 from 49.3 to 62.6 m, a ratio of 1.56. The layers between do
  not rise steadily: 0.063, 0.037, 0.065.
- Station 15, five layers: 0.064 1/m from 10.2 to 19.2 m and 0.066 from
  48.3 to 61.3 m, a ratio of 1.03, so it does not rise; but between them
  it reaches 0.109 and 0.083, and at every depth it is above Jerlov's IB.
- Test 2: against Jerlov's (1976) IB at the same wavelengths, 0.037 to
  0.038 1/m, the layers run from 0.68 to 1.11 times it at station 3, 0.98
  to 1.89 at 12 and 1.16 to 2.87 at 15. Every deepest layer is above it.

So at these stations the blue light deep down was attenuated more than
Jerlov's IB attenuates it, and at two of them more than in their own upper
layers; a Kd that does not change with depth describes neither. That is
the spectral side of section 55's quanta, and it supports section 22's
reading that the water was more turbid below.

Cautions. Stations 12 and 15 were normalised to the deck monitor in
variable weather, where Smith puts the error as high as a factor of two,
and give only two wavelengths in the band; their layer-to-layer swings
are of that order. Station 3, the one measured in clear weather, rises
on either set of wavelengths. What made the deeper water more turbid
(chlorophyll, which the report also measured, or other particles) is not
examined here. The transcription and the analysis are
`tools/smith1973_blue.csv` and `tools/smith1973_blue.py`;
`tests/test_quanta.py` recomputes the numbers.

## 57. Carrying the uncertainty of a measured Kd through to PAR

`Water.from_measurements(..., uncertainty={"kd": sigma})` has stored a
standard uncertainty since section 26, but nothing used it: a 1 percent
depth from a measured Kd came out as one number however good the
measurement. Section 26 declined to propagate uncertainty into c because
that needs the correlation between a and b, which only the caller knows.
A calculation that starts from Kd alone does not meet that problem, but
it meets a smaller one of the same kind: the correlation of the errors
between wavelengths, which decides how they add up in an integral over
the spectrum, and which is also only the caller's to know.

**Now.** The errors are taken as fully correlated between wavelengths:
the range reported is that of Kd shifted by k standard uncertainties at
every wavelength together, k = 1 by default, and the calculation is
repeated exactly with Kd + k sigma and Kd - k sigma, not linearised.
That is the assumption `Water.uncertainty` already makes when it
interpolates between wavelengths. It is also the safe one. PAR at any
depth falls as Kd rises at any wavelength, so the two shifted spectra
give the shallowest and the deepest depth that any errors within k sigma
at every wavelength can give; errors correlated less than fully give a
narrower range. When they are fully correlated and normal, the range is
exactly the interval of plus and minus k standard deviations, 68 percent
for k = 1.

- `par_profile` takes the uncertainty from a `Water` that carries one for
  Kd, or as `kd_uncertainty=`, an array on the wavelengths, beside an
  array `kd`. A `Descent` and the packaged types carry none, since no
  source publishes one; asking them for a range raises
  `MissingQuantityError`, as does a gap (NaN) in the uncertainty within
  the band.
- `ParProfile.depth_of_fraction_bounds(fraction, k=1)` returns the
  shallower and the deeper depth; `ParProfile.par_bounds(k=1)` the lower
  and higher PAR at each depth asked for. The surface PAR does not depend
  on Kd and has no range. A Kd minus k sigma below zero at any wavelength
  in the band is refused, not clipped: the uncertainty is then larger
  than the value, and the deeper bound would rest on a Kd that cannot be.
- `classify_kd(..., uncertainty=sigma)` ranks the types again with the
  measurement shifted by plus and minus k sigma, and
  `KdClassification.nearest_within_uncertainty` lists every type that comes
  out nearest in any of the three, the measurement's own nearest first.
  A shift of the whole spectrum moves a measurement along the scale from
  clear to turbid, which is where the types lie, but not across it; a
  type that only an error in the spectrum's shape would make nearest is
  not found. The docstring says so.

**Checks.** With a Kd that is the same at every wavelength, the depth of
a fraction f is ln(1 / f) / Kd whatever the spectrum, so the bounds must
be ln(1 / f) / (Kd plus and minus k sigma); the tests compute it so.
Zero uncertainty gives bounds equal to the depth; the bounds bracket it;
k scales them; the refusals above are tested; and a `Water` built with an
uncertainty gives the same bounds as the array it was built from. The
README shows it on a measured Kd.

**Rejected:** a first-order formula, which is exact only for small
uncertainty and is no simpler to compute than the two shifted spectra; a
Monte Carlo over independent errors, whose answer depends on how finely
the spectrum is sampled, since independent errors average away over more
samples; and a correlation argument, which would ask the caller for a
matrix almost nobody has, to give a range narrower than the one here.

## 58. IB against Morel's profiles, and the chlorophyll at the IB-like stations: the plan

Sections 55 and 56 rest on Nygård's quanta and Smith's spectra. The 1977
paper also drew on Morel's measurements on the same cruise, and the data
report gives the chlorophyll at every station. This section asks two
questions of them, and is written before either is read; while finding
where they are in the report, Morel's table for station 22, set 1 (vol.
I, p. F82), and the size-fractionated chlorophyll of section E for
stations 13 to 21 were seen in passing. Neither is a measurement the
tests below are decided on, except that station 22's lowering counts in
Test A like any other.

**Test A: Morel's profiles of quanta.** Morel's downwelling quanta-meter
tables (vol. I, section F) give, for each station and experiment ("set"),
the quanta at each depth as a percentage of the value above the surface,
already corrected to a constant surface irradiance (p. F3). Every
downwelling set with at least three depths below the surface is read from
the page images; a depth printed twice, at two gain settings, is averaged
in ln. The value just below the surface is taken as t times the value
above it, with t = 0.96 for the light lost at the surface; the 10 and 1
percent levels are then found as in section 55, by linear interpolation
of ln Q in depth. A set is IB-like if its 10 percent level lies above
28.5 m and at most at 37 m. For the IB-like sets that reach 1 percent,
the median of z(1) / z(10) is compared with Table 2's 2.12 and the
package's 2.49, as in section 55, and the result is taken only if it is
the same for every t from 0.92 to 1.00; otherwise, or with fewer than
three such sets, Test A decides nothing. Every set's levels are reported.

**Test B: chlorophyll where the blue Kd rose.** From the routine
fluorometric chlorophyll a of section C (vol. I, Table I), for stations 3,
12 and 15: the mean of the samples whose depth lies within the shallowest
and within the deepest of Smith's layers at that station (section 56).
Chlorophyll rises with depth at a station if the deeper mean exceeds the
shallower by more than 1.2 times. It is consistent with section 56 if it
rises at both stations where the blue Kd rose, 3 and 12; at 15, where the
blue Kd did not, it is reported. A layer with no sample in it leaves its
station uncounted, and is reported.

**What follows.** If Test A agrees with section 55, Morel's instrument and
method, with its own surface correction, give the same answer as Nygård's,
and the result does not rest on one instrument. If Test B is consistent,
phytoplankton deeper down is a sufficient explanation for the rise of the
blue Kd; if not, it is not shown to be one. Neither test gives a cause by
itself; neither changes the package.

**Result, Test A.** It agrees with section 55. All 53 downwelling sets,
at 23 stations, were read (vol. I, pp. F33-F85); 41 reach both levels, 10
turn back before 1 percent and 2 before 10 percent. With t = 0.96 four
sets are IB-like and reach 1 percent: station 10 set 2, station 12 set 1
and station 17 sets 3 and 4, with z(1) / z(10) of 2.16, 2.08, 2.18 and
2.12, median 2.14, against 2.12 in Table 2 and 2.49 in the package. Over
t from 0.92 to 1.00 the median runs from 2.08 to 2.17; at 0.92 and 0.94
station 15 set 2 is IB-like too, with 1.83 and 1.84. Over all 41 sets
the ratio runs from 1.86 to 2.89, median 2.16. So Morel's quanta meter,
with its own correction for the light at the surface, gives the answer
Nygård's did: in water whose 10 percent level is IB's, the 1 percent
level lies about 2.1 times as deep, not 2.5.

**Result, Test B.** It decides nothing, by its own rule. At station 12
no chlorophyll sample lies within Smith's shallowest layer, 9.8 to
18.9 m (the nearest are at 9 and 21 m), so the station is not counted,
and consistency needed it. At station 3 the chlorophyll rose from 0.061
mg m-3 in the shallowest layer to 0.172 in the deepest, 2.80 times, where
the blue Kd rose too; at station 15 it rose from 0.141 to 0.200, 1.42
times, where the blue Kd did not. At station 12 the deepest layer, 49.3
to 62.6 m, holds 0.12 mg m-3 (one depth), below the 0.21 to 0.23 of the
samples at 36 and 45 m. So chlorophyll is higher deep down at both
stations that can be counted, including one where the blue Kd was not;
a subsurface maximum of chlorophyll is consistent with the deeper water
being more turbid, but these data do not show it is the cause.

The transcriptions and analyses are `tools/morel1973_quanta.csv`,
`tools/morel1973_levels.py`, `tools/baird1973_chlorophyll.csv` and
`tools/baird1973_chlorophyll.py`; `tests/test_quanta.py` recomputes the
numbers. DATA.md section 22 says so.

## 59. Scalar PAR, from a mean cosine the caller gives

`par_profile` integrates the planar irradiance Ed, and since section 29
its docstring has said that PAR on scalar irradiance E0, what a spherical
quantum sensor reads and what a cell suspended in the water receives, is
larger by a factor the package cannot supply. The factor depends on the
light field: the sun, the sky, the surface and the scattering of the
water, none of which the package models (sections 12 and 38). It can be
measured, or computed by radiative transfer, as
`examples/radiance_distribution.py` does. So the caller gives it, as the
backscatter ratio is given in section 4.

**Now.** `ParProfile.scalar_par(*, mean_cosine, reflectance)` returns
scalar PAR at `depths_m`, umol photons m-2 s-1, from the identity

    E0 = (Ed - Eu) / mu = Ed (1 - R) / mu

where `mu` is the mean cosine of the whole light field, (Ed - Eu) / E0,
and R the irradiance reflectance Eu / Ed, both of the photon flux over
`band_nm` (and of the weighted flux if a `photon_weight` was given). It
is the definition of the mean cosine rearranged, not an approximation, so
the only error in it is the caller's error in mu and R.

- Both are keyword-only and have no default. R is asked for, rather than
  dropped, because leaving out the upwelling light is a choice: passing
  `reflectance=0` makes it, and its cost, a result too high by a factor
  1 / (1 - R), is then one the caller knows they have accepted.
- Each is a number, or one value per depth, of the shape of `depths_m`.
  Nothing is interpolated between depths, and so there is no
  `depth_of_fraction` for scalar PAR: it would need mu and R between the
  depths given. With mu and R the same at every depth the depth of a
  fraction is the planar one, and the docstring says so.
- mu must lie in (0, 1] and R in [0, 1), and together they must satisfy
  mu <= (1 - R) / (1 + R). That is E0 >= Ed + Eu, which holds for any
  light field, since a radiance counts fully in E0 and by its cosine in
  Ed or Eu; equality is light travelling only straight up and down. A
  pair outside it describes no light field and is refused.
- The mean cosine of the downwelling light alone, Ed / E0d, is a
  different and larger number; given here with `reflectance=0` it gives
  the downwelling part of scalar PAR only. The docstring says so.
- The bounds of section 57 are not repeated: `par_bounds()` divided the
  same way gives them, for mu and R taken as exact.

**Checks.** The tests compute three light fields whose ratio is known
without the package: a beam straight down (mu = 1, R = 0, scalar equals
planar); downwelling radiance the same from every direction of the upper
hemisphere and none from below (Ed = pi L, E0 = 2 pi L, so mu = 0.5,
R = 0, scalar twice planar); and light travelling only straight up and
down (E0 = Ed + Eu, at the limit mu = (1 - R) / (1 + R)). Per-depth
values are applied depth by depth, and the refusals above are tested.

**Rejected:** a default mean cosine, such as a value typical of clear
water, for the reason of section 4: it would be defensible somewhere,
wrong elsewhere, and invisible. Taking E0 / Ed directly, which is what
the radiance example prints: it is the same number as (1 - R) / mu, but
the mean cosine is the quantity measured and published, and taking it
with R keeps the upwelling light a visible choice. Interpolating per-depth
values to give a depth of a fraction: it would guess at the light field
between the depths the caller described.

## 60. A review of 0.22.0: what is broadcast, warned or refused

The whole package was read, and every suspected fault was run before it
was listed. Most gave a wrong result, or a result with no sign that it was
wrong; the rest gave an unhelpful error or a misplaced docstring. One more
turned up while planning the third fix. All are fixed in one release.

**1. Salinity as an array.** `pure_water_backscattering`,
`pure_water_scattering` and `bb_from_vsf` returned the value for the first
salinity only when it was an array and the wavelength a number:
`pure_water_scattering(500, salinity_psu=[0, 37])` gave the fresh-water
value alone. `pure_water_vsf` already broadcast the two. All four now do,
and return a float only when every argument was a single number.

**2. A negative Kd in `Scene.at_depth`.** An array `kd` was used as given,
so `kd=-0.1` made the light at 10 m e times brighter than at the surface.
`par_profile` has refused that since it was written. `at_depth` now
refuses a negative or infinite Kd, from an array or from a `Water`, as
`par_profile` does. NaN is still allowed: it marks a gap, and the
downwelling there comes out NaN, visibly. `depth_m` must also be finite:
an infinite depth with a Kd of 0 gave 0 times infinity, NaN, with no word.

**3. An unknown status given to `Water(...)`.** `from_measurements`
refuses a status that is not in the table of DATA.md, since a misspelt
flag would never warn. The constructor, which is public and documents the
same `flags`, accepted any string. It now refuses one too. Planning this
showed the shipped Kd of Austin & Petzold (1986) carries three statuses
the table did not list, `model`, `jerlov_original` and `pure_seawater`,
none of which warns. They are added to the table and to the statuses a
spectrum can carry, so that the check accepts the shipped data. They are
not questionable, so nothing that warns changes.

**4. Negative a, b or Kd in a water.** a, b and Kd in a `Water` are the
total coefficients, pure water included, and none can be negative. A
measured value can come out negative, from noise near zero or, more often,
because a was passed with the pure water already subtracted from it, as
an absorption meter reports. Three ways to treat it were weighed:

- *Set it to zero.* Rejected: that repairs data without a word, which the
  package does not do (sections 6 and 8).
- *Refuse it when the water is built.* Rejected: a single noisy
  wavelength outside the band of interest would make the whole
  measurement unusable, and its values could not even be read back.
- *Accept it, say so, and refuse a result that rests on it.* Chosen, as
  section 8 chose a warning over silence and over an error.

So: building a `Water` with a negative a, b or Kd raises a
`ProvenanceWarning` that names the quantity and the wavelengths, keeps the
values as given, and says what a negative total coefficient usually
means. `a()`, `b()`, `c()`, `kd()` and `bb()` return the values, as they
return any flagged value. A calculation that would turn them into a
result refuses: `Scene` if c is negative at any of its wavelengths,
`veiling_radiance_estimate` if c or bb is, and `Scene.at_depth` and
`par_profile` if Kd is, at the wavelengths each uses. A wavelength that
cannot be trusted can be set to NaN, a gap, or marked `"suspect"`; both
exist already.

**5. Smaller things.**

- `spectrum_to_srgb` refused a white with no power in X, Y or Z, but NaN
  failed that test (NaN <= 0 is False), so a white with a gap gave NaN
  with no word. A NaN white now raises.
- `integrate_response` reported a response sampled at one wavelength as
  fully covered, since its integral is zero; the result was zero. It now
  needs two response wavelengths, as it already needed two spectrum
  wavelengths, and both grids must be finite.
- Arguments that take one number gave NumPy's "truth value of an array
  is ambiguous" when given several: `Scene.transmittance(distance_m)` and
  `Water.bb(backscatter_ratio=...)`. They now say what they take. The
  wavelength queries of `Water` take a number or a 1-D array, and a 2-D
  one, which failed the same way inside, is refused with a message.
- `kd_spectrum` promises an answer of shape `kd.shape + at.shape`, but a
  2-D `at` failed inside the flag check, and an array `kd` with a 2-D
  `at` would not have broadcast to that shape. Both now work as promised.
- In `ParProfile.__init__` the docstring of `band_nm` stood after the
  line setting `_weight`. It is moved back.

**Checks.** Each fault above becomes a test that failed before the fix:
the salinity values against those computed one at a time, a negative and
an infinite Kd and an infinite depth refused by `at_depth`, a misspelt
status refused by the constructor and the shipped Austin types still
built, the warning and each refusal of item 4, a NaN white, a
one-wavelength response, the three shape errors, and `kd_spectrum` on a
2-D `at` against the same values computed one at a time.

## 61. What 1.0 promises, and the changes made before it

1.0 is a promise not to break the way the package is used until 2.0. It
is worth making only once what is promised has been looked at, so the
whole public surface of 0.23.0 was listed, 75 names in `jerlov.__all__`
(38 functions, 22 types, four warnings, one error, ten constants), and
each doubtful point was run before it was listed. This section records
what will be promised, and the changes 0.24.0 makes so that the promise
is one worth keeping. 1.0.0 follows as its own release.

### What is promised

- **The names in `jerlov.__all__`**, imported from `jerlov` itself.
  `jerlov.<module>` is not promised: `import jerlov.water` already gives
  the function `water`, not the module, because the function is bound to
  the package under the module's name. The one example that imported from
  a module, `from jerlov.sources import HALTRIN1999`, did so because the
  name was not exported; `HALTRIN1999` and its type `ScatteringConstants`
  (the type of `Source.scattering`) are added to `__all__`.
- **Reading the attributes of the types the package returns.** Building
  them is not promised: `ParProfile`, `Observation`, `Descent` and the
  rest take their internal values as arguments, and `Descent` has a
  private field `_kd`. The types a caller builds are `Water` (and
  `Water.from_measurements`), `Scene` and `Source`.
- **The arguments, their defaults and the exceptions**, under the rules
  below. The behaviour at run time is promised, not the type annotations,
  which are incomplete and will be filled in during 1.x.
- **The default source of each function** (`williamson2022` for `water`
  and `pure_water_absorption`, section 3; `jerlov1976` for `descend` and
  `classify_kd`). Changing one would change the numbers a call returns
  with no change to the call, so it waits for 2.0.
- **`None` meaning "not given".** `Water.bb(backscatter_ratio=None)` and
  `Scene.observe(face_irradiance_ratio=None)` refuse the omission with a
  `MissingQuantityError` that says what to pass and what passing 1.0 or a
  typical ratio would assume. Removing the `None` would turn that into a
  bare `TypeError`, so it stays, and is the pattern for any argument with
  no defensible default.

Not promised: writing to `SOURCES` (a dict, so it can be written, and
`get_source` would then find the entry), and anything whose name starts
with an underscore.

### The compatibility policy

1. **Correcting a shipped value is not a breaking change.** A number or a
   status that is wrong against its source is corrected in a minor
   release, and the CHANGELOG says so at the top of that release's entry,
   where "No shipped value changed." otherwise stands. Fidelity to the
   source comes before keeping a wrong number stable. A status that
   becomes `suspect`, and so starts to warn, is treated the same way.
2. **No default is added to an argument that has none.** Adding one
   would not break a call, but it would put a guessed value where the
   package now refuses to guess. A new choice gets a new argument or a new
   function instead.
3. **Nothing public is removed or renamed in 1.x.** An old name or way of
   calling keeps working with a `FutureWarning` (shown to users, unlike
   `DeprecationWarning`) for at least one minor release before 2.0, and is
   removed only in 2.0.
4. **Raising the minimum Python or NumPy is not a breaking change.** It
   goes in a minor release, under Packaging in the CHANGELOG.

The policy is written for contributors in CONTRIBUTING.md, and README
points to it in one line.

### The changes in 0.24.0

**1. Salinity has no default.** `pure_water_vsf`,
`pure_water_backscattering`, `pure_water_scattering` and `bb_from_vsf`
defaulted to `salinity_psu=37.0`, and nothing said why. It is not a small
choice: Morel's factor (1 + 0.3 S / 37) makes pure sea water at 37 scatter
30 percent more than fresh water. It is the kind of default section 4
refused for bb. As sections 33 and 34 did for `face_irradiance_ratio`,
it is removed in two steps. In 0.24.0, omitting it still uses 37 and
raises a `FutureWarning` that says what the number does and to pass it;
in 1.0.0 the omission raises `MissingQuantityError`. It also becomes
keyword-only in all four, as it already was in `bb_from_vsf`; passing it
by position still works, with a `FutureWarning`, until 2.0. The three
examples that relied on the default (`radiance_distribution.py`,
`painted_sphere.py`, `wave_focusing.py`) pass 37 explicitly and list it
under "Before you use any of this".

**2. One rule for the type of error.** An unknown name of a *record*
(a water type, a source, a Petzold station, a panel of a figure, a depth
of Tyler's tables) raises `KeyError`, as a lookup does. An argument that
names a *quantity or an option* outside its fixed set (`unit`, `bound`,
`quantity`) raises `ValueError`. `gernez2009_cv_by` and
`gernez2009_band_cv` raised `KeyError` for an unknown `variable`, and
`gernez2009_cv_by` and `gernez2009_spectral_cv` for an unknown `sky` or
`irradiance`, though these name quantities and options; they now raise
`ValueError`. This is done before 1.0 because a changed exception breaks
an `except` clause with no warning that could have been given. The one
`RuntimeError`, for a shipped CSV whose wavelength grids disagree, stays:
it reports a fault in the package, not in the call.

**3. Gernez & Antoine's Figure 8a joins the other panels.**
`gernez2009_cv_by_sun_zenith()` was written in 0.16.0, before
`gernez2009_cv_by`, and stayed the only way to reach Figure 8a; the clear,
downwelling entry of `GERNEZ2009_PLOTS` left the sun's zenith angle out.
`gernez2009_cv_by("sun_zenith_deg")` now returns Figure 8a as a
`ConditionFluctuation` with the same values, and that entry of
`GERNEZ2009_PLOTS` gains `"sun_zenith_deg"` at the front, as the other two
entries have it. The old function keeps working, returning its
`SunZenithFluctuation`, with a `FutureWarning`, until 2.0.
`GERNEZ2009_VARIABLES` keeps its value, the variables of Figures 8b-8d.

**4. The wavelength and spectrum arguments are positional-only.** The
same thing has four names: `wavelengths`, `wl`, `wavelength_nm` and, for
the wavelengths `kd_spectrum` evaluates at, `at`. Renaming them would
break every caller who passes them by keyword, and so would leaving them,
since each name is then part of the promise. Making them positional-only
(`/`) takes the names out of the promise. The parameters before them in
each signature become positional-only with them, since `/` covers a
prefix. A caller passing one by keyword still gets the same answer, with
a `FutureWarning` naming the change, until 2.0. The functions are
`Water(...)`, `Water.from_measurements`, `Water.a`, `b`, `c`, `kd`,
`kd_hydrolight`, `bb` and `uncertainty`, `pure_water_absorption`,
`pure_water_vsf`, `pure_water_backscattering`, `pure_water_scattering`,
`bb_from_vsf`, `b_from_c`, `kd_spectrum`, `spectrum_to_xyz`,
`spectrum_to_srgb`, `integrate_response`, `Scene(...)`, `Scene.at_depth`,
`veiling_radiance_estimate`, `descend`, `par_profile` and `classify_kd`.
The attribute names (`wavelengths` on `Descent`, `wavelengths_nm` on the
fluctuation types) are left as they are: they differ, but each is
documented and none is ambiguous.

**Left as they are, and recorded here.** `Scene(water, downwelling,
wavelengths)` and `Scene.at_depth(water, depth_m, surface_downwelling,
wavelengths)` put the depth in different places; `Water.range_nm` and
`Source.wavelength_range_nm` name the same thing differently;
`Water.caveats()` is a method and `Source.caveats` an attribute.
`solar_fraction(t, z)` and `shortwave_parameters(t).fraction_at(z)` give
the same number, the first as a short way in. The attribute names that
follow a paper's symbols (`beta_D`, `B_inf`, `R`, `zeta1_m`) stay. None of
these is worth a deprecation.

### Checks

Planned before the code was written:

- **No number changes.** Every example's output is compared with its
  output under 0.23.0, captured before any change, and must be identical
  apart from the version in the banner. The examples must raise no
  `FutureWarning`, so they show the new way of calling, as well as no
  `ProvenanceWarning` as before.
- Each change becomes a test: the four salinity functions warn when it is
  omitted and give the value at 37, and warn when it is passed by
  position and give the same value; every function in item 4 has its
  wavelength positional-only in its signature, and a keyword call gives
  the same value as a positional one, with a `FutureWarning`; the
  `ValueError`s of item 2; `gernez2009_cv_by("sun_zenith_deg")` against
  `gernez2009_cv_by_sun_zenith()` value for value, and the old function's
  warning; `HALTRIN1999` and `ScatteringConstants` in `__all__`; and no
  example importing from a module of the package.

**Added while making the changes.** The three examples' new line under
"Before you use any of this" is new output, so the comparison with 0.23.0
allows it beside the banner. Its figure, that fresh water scatters 23
percent less than water at 37, is item 1's 30 percent seen the other way
round; a first draft wrote 30 for both, and the examples now compute it.
CI runs the examples with `FutureWarning` an error as well as
`ProvenanceWarning`, so that none comes to show a replaced way of calling.

## 62. 1.0.0

1.0.0 makes the promise of section 61, under the rules CONTRIBUTING.md
sets out under "Compatibility". It changes one thing and keeps the rest of
0.24.0 as it is.

**The salinity becomes required.** Section 61 item 1 removed the default
of 37 in two steps; this is the second. Leaving `salinity_psu` out of
`pure_water_vsf`, `pure_water_backscattering`, `pure_water_scattering` or
`bb_from_vsf` raises `MissingQuantityError`, which says what the number
does and that 37 is what was assumed up to 1.0. `None` stays in the
signatures, meaning "not given", as section 61 made the pattern for an
argument with no defensible default.

**What stays.** Every other `FutureWarning` that 0.24.0 added is kept
until 2.0, as rule 3 of section 61 requires: a wavelength passed by
keyword, a salinity passed by position, and `gernez2009_cv_by_sun_zenith()`.
They are part of what 1.0 promises to keep working.

**Rejected:** removing those as well in 1.0, on the grounds that 1.0
starts the promise rather than continuing one. They have been out for
one release only, and removing them buys nothing a user would notice.

**The classifier** in `pyproject.toml` moves from "4 - Beta" to
"5 - Production/Stable". It says only that the interface is now held
stable; it says nothing about the data, whose doubts stay where they
were, in DATA.md and in the flags.

**Checks.** No shipped value changes, so every example's output must be
identical to its output under 0.24.0 apart from the version in the
banner, with `ProvenanceWarning` and `FutureWarning` errors as CI runs
them. The four functions must refuse an omitted salinity with
`MissingQuantityError` and no warning, and still give 0.24.0's values
when it is given; the other old ways of calling must still warn and
still work.

## 63. A documentation site

README.md has grown to one long page, and nothing lists the 77 public
names with their arguments. A site on GitHub Pages
(`https://tishibashi-cpu.github.io/jerlov/`) adds guides by purpose and a
reference of the API. It is a change to the project, not to the package:
the wheel carries nothing new, and the release is 1.0.1.

**Sphinx**, pinned at 9.0.4 in the workflow as ruff and mypy are (section
43). The docstrings are already written for it, in its roles (`:func:`,
`:class:`, `:data:`) and NumPy's sections, which `sphinx.ext.napoleon`
reads; MkDocs would show the roles as text. Only the built-in theme is
used. Sphinx is needed to build the site, never to use the package, so
the package still depends on NumPy alone.

**The pages.**

- *Home*: what the package is for and what it will not do, how to install
  it, a first calculation, and where to go next.
- *Three guides*, each for one reader and one question: the colour of the
  light at depth in each water type; the euphotic zone, where PAR falls to
  1 percent; and how far apart two colours stay under water. They use only
  the public API, and every number they show is printed by a code block
  that runs as a test (below). A number in the prose is either avoided or
  tested with the rest of `tests/test_quoted_figures.py`.
- *API reference*, one entry for each name in `jerlov.__all__`, under
  `jerlov.` as section 61 promises, built from the docstrings. A test
  checks that it covers `__all__` exactly. The constants' docstrings live
  in the modules that define them, where autodoc does not look for
  `jerlov.SOURCES`; the configuration finds them there, so that a dict
  does not show the docstring of `dict`.
- *Examples*: the seventeen scripts, with what each is for, linking to
  their source.
- *About*: why the package was started, written by its author, and how to
  report a wrong number. The author chose the wording; it names lure
  fishing as the hobby the first question came from.
- Compatibility, DECISIONS.md, DATA.md and the CHANGELOG are linked, not
  copied: a copy would drift from the file it copies.

**README stays whole** for now. It is the page PyPI shows, and
`tests/test_quoted_figures.py` checks the numbers it quotes; shortening it
would move those checks for no gain to a reader of either. It gains a
link to the site near the top. Whether to cut it down to an introduction
is left until the site has been read for a while.

**The numbers in the guides are tested.** Each guide is a reStructuredText
file whose `>>>` blocks `tests/test_docs.py` runs with `doctest`, from the
source tree, as the other tests run the examples. The outputs are
formatted (`print(f"{x:.3f}")`) rather than left to NumPy's repr, which
changed between NumPy 1 and 2.

**The build fails on any warning** (`sphinx-build -W --keep-going`), so a
docstring that does not render is a failed build, as a broken example is.
Cross-references are not checked strictly ("nitpicky"): in that mode
NumPy's own types and the free text of NumPy-style sections give some 140
false alarms, and quieting them would mean rewriting docstrings for the
tool's sake. The four references that name a module path
(`~jerlov.water.Water` and the like), which the promise of section 61 no
longer stands behind, are changed to the top-level name, and the two
docstrings that do not render are mended. No text in a docstring
changes otherwise.

**The workflow** (`.github/workflows/docs.yml`) builds the site on every
pull request and push, and deploys it to Pages only from `main`, with
`actions/upload-pages-artifact@v5` and `actions/deploy-pages@v5`, the
versions that run on Node.js 24 (section 43). The repository's Pages
source was set to GitHub Actions by its owner.

**Checks.** The site builds with no warning; `tests/test_docs.py` runs the
guides' code and checks the API page against `__all__`; the full test
suite, the wheel's tests outside the source tree and the oldest NumPy
pass; and every example's output is identical to its output under 1.0.0
apart from the version in the banner.

**Added while building the site.** A third docstring did not render:
`ScatteringConstants`, whose formula's continuation lines begin with "+"
and became a bulleted list; it is now a literal block, its text
unchanged. Alabaster's default page, 940 px, cut the docstrings'
79-character lines, so the page is widened to 1140 px. `pyproject.toml`
gains `[project.urls]` (documentation, source, changelog, issues), which
changes the metadata PyPI shows and nothing in the wheel's files. In the
guide on colours, the backscatter ratio was first written as 0.015 and
called typical of the ocean; the package's own docstrings put 0.015 at the
bottom of the coastal range, so the guide uses 0.01, the top of the
open-ocean one, and says so.

## 64. Visual pigments and receptor noise

The direction agreed in 2026-10 was to take from pavo, the R package for
colour vision, only its core: a template for the absorbance of a visual
pigment, with the wavelength of its peak given by the caller, and the
receptor-noise model of colour discrimination, with the noise given by the
caller. Both come from the primary papers, which the author obtained, and
every constant below was read from the page images.

**The template.** Govardovskii, V. I., Fyhrquist, N., Reuter, T., Kuzmin,
D. G. and Donner, K. (2000), "In search of the visual pigment template",
Visual Neuroscience 17, 509-528, doi:10.1017/S0952523800174036.

- The alpha-band is Lamb's (1995) form, eq. (1), p. 515:
  S(x) = 1 / (exp[A(a - x)] + exp[B(b - x)] + exp[C(c - x)] + D), x =
  lambda_max / lambda.
  For A1 pigments, A = 69.7, B = 28, b = 0.922, C = -14.9, c = 1.104,
  D = 0.674, and a = 0.8795 + 0.0459 exp[-(lambda_max - 300)^2 / 11940],
  eq. (2), p. 515. For A2, B = 20.85, b = 0.9101, C = -10.37,
  c = 1.1123, D = 0.5343, A = 62.7 + 1.834 exp[(lambda_max - 625) / 54.2]
  and a = 0.875 + 0.0268 exp[(lambda_max - 665) / 40.7], eqs. (6a) and
  (6b), p. 517.
- The beta-band is a Gaussian, eq. (4), p. 516:
  A_beta exp{-[(lambda - lambda_mbeta) / b]^2}. For A1,
  lambda_mbeta = 189 + 0.315 lambda_max and b = -40.5 + 0.195 lambda_max,
  eqs. (5a) and (5b), with A_beta = 0.26 (p. 516). For A2,
  lambda_mbeta = 216.7 + 0.287 lambda_max and
  b = 317 - 1.149 lambda_max + 0.00124 lambda_max^2, eqs. (8a) and (8b),
  p. 517.
- **A2's beta amplitude has no equation.** The paper says it "shows no
  correlation with lambda_max" and that it was fixed at 0.37 where the
  beta-peak lay outside the recording (p. 517); its Fig. 10 fits 0.37 and
  0.38 where it could be fitted. The template uses 0.37, the value the
  authors used, and the docstring and DATA.md say that it is that value and
  not a regression (decided with the author).
- The function is `visual_pigment_template(wavelengths, /, *, lambda_max,
  chromophore)`. Neither `lambda_max` nor `chromophore` ("A1" or "A2") has
  a default: the first is the species' and the cell's, the second differs
  between fish and between seasons, and both change the answer. It returns
  the sum of the two bands, which the paper calls a complete description
  of the absorbance (p. 525); `beta=False` gives the alpha-band alone.
- **Limits.** The paper states the templates for wavelengths above 330 nm
  (p. 525) and the full template for lambda_max above 350 nm (abstract);
  outside either is refused. The paper's own measurements span lambda_max
  357 to 569 nm for A1 and 444 to 619 nm for A2 (Table 1, p. 519). It
  claims the A1 template for "the whole range of lambda_max" (p. 525), so
  a lambda_max outside the measured range is returned, as a value its
  source extrapolated, with a `ProvenanceWarning` (section 5).
- **Not renormalised.** The alpha-band as printed peaks within 0.2
  percent of 1, not at exactly 1, and within 0.5 nm of lambda_max. It is
  returned as printed, as the package returns any published value.

**The receptor noise model.** Vorobyev, M. and Osorio, D. (1998),
"Receptor noise as a determinant of colour thresholds", Proc. R. Soc. Lond.
B 265, 351-358, doi:10.1098/rspb.1998.0302.

- Quantum catches are scaled so that the background gives 1 in every
  receptor (eqs. 1 and 2, p. 353). Two stimuli are separated by a distance
  Delta S, in units of the receptor noise, given for two, three and four
  receptor types by eqs. (3) to (5) (p. 353), all of which follow from the
  general form (A7) (p. 356) with the opponent channels left unspecified
  (A8) and the noise independent between receptors (A9).
- The function is `receptor_noise_distance(catches_a, catches_b, /, *,
  noise)`: the catches already scaled to the background, and `noise` the
  standard deviation e_i of each receptor channel. The noise has no
  default; the paper derives it from the noise of a single cell and the
  number of cells, e_i = nu_i / sqrt(eta_i) (eq. 7), both of which are the
  species'. It computes (A7) in closed form for any number of receptor
  types, from two upwards.
- **A misprint in eq. (4).** The last term of the trichromat's equation is
  printed e_3^2 (Delta q_1 - q_2)^2, without the Delta on q_2. Computed
  from (A7), as the paper says it is, the term is e_3^2 (Delta q_1 - Delta
  q_2)^2: with the Delta the printed equation agrees with (A7) to 2e-9 for
  random catches and noise, and read as printed it is wrong by orders of
  magnitude. Eqs. (3) and (5) agree with (A7) as printed.
- **The paper's form only.** The model is linear in the differences of the
  scaled catches, valid for stimuli close to the background, in bright
  light, for large static targets on an achromatic background (p. 353).
  The logarithmic form that pavo and later papers use comes from later
  work, which the package does not have; it is not added under this
  citation. The docstring says what the paper says the model is for, and
  that the distance at threshold depends on the criterion adopted.
- Scaling the catches to the background is done with `integrate_response`,
  which already integrates a spectrum against sensitivities; the docstring
  shows how, rather than adding a function for a division.

**Not added.** No species' values. The fish of NEXT_STEPS (*Dicentrarchus
labrax*, Brill et al. 2019) is left for an example in a later release,
where its values are quoted, not shipped, with how much the conclusion
moves if lambda_max moves by 15 nm.

**Checks.** Planned before the code:

- Each constant is tested against the page it was read from, by
  reproducing a number the paper prints from them: eqs. (5a) and (5b) at
  lambda_max = 502.6 nm give the "most accurate point" of p. 516, 347.3 and
  57.5 nm; eqs. (3) (A1) and (7) (A2), the paper's relations between
  lambda_max and the long-wave half-maximum, hold for the template within
  0.5 nm across the measured ranges; the alpha-band peaks within 0.5 nm of
  lambda_max at a height within 0.2 percent of 1.
- `receptor_noise_distance` against eqs. (3) and (5) as printed and eq. (4)
  as corrected, for random catches and noise; against (A7) computed
  directly with random opponent matrices F; and it gives zero for stimuli
  that differ from each other only in intensity (assumption 2).
- Refusals: a wavelength at or below 330 nm, a lambda_max at or below 350
  nm, an unknown chromophore, a noise that is not positive and finite,
  fewer than two receptors, and catches and noise of different lengths. A
  warning outside the measured ranges.
- No example's output changes.

**Corrected while writing the tests.** The misprint was said above to be
wrong "by orders of magnitude" when read as printed. How far off it is
varies widely with the catches, and for some it is less than twice the
distance, so that overstated it. What is true in
every case is simpler: read as printed, the last term holds the catch q_2
itself, so two identical stimuli come out a positive distance apart. DATA.md
section 26 says that, and the test checks it.

## 65. An example: colour differences as a fish's cones count them

1.1.0 added a visual pigment template and the receptor-noise distance.
No example yet runs the chain they make: a pigment's absorbance, the
quantum catches of a fish's cones, and the distance between two colours
in units of receptor noise, through water. This is that example, for a
reader in fish vision or visual ecology. NEXT_STEPS has asked for it
since the fish data were first looked at; section 64 decided that the
species' values are quoted in an example, not shipped.

**The fish.** Brill, R. W., Horodysky, A. Z., Place, A. R., Larkin,
M. E. M. and Reimschuessel, R. (2019), "Effects of dietary taurine level
on visual function in European sea bass (*Dicentrarchus labrax*)", PLOS
ONE 14(6), e0214347, doi:10.1371/journal.pone.0214347, read from its PDF.
They fitted A1 templates, the chromophore assumed and not measured, to
the photopic spectral sensitivity of whole-animal corneal ERG from
hatchery-reared juveniles (pp. 3-5). For fish fed 0 and 1.5 percent
taurine, combined, three pigments fit best (Table 4, p. 12): with the
template of Govardovskii et al. (GFRKD), 388, 501 and 603 nm, alpha-band
only ("Tri, alpha"); with that of Stavenga et al. (SSH), which fitted
better, 389, 512 and 611 nm. The example uses the GFRKD values in the
GFRKD template, `visual_pigment_template(..., beta=False)`, since that is
how they were fitted; the SSH values in the same template are one of the
variants below. The ERG gives the sensitivity of the whole eye, not of
single cones, and the fish were juveniles on experimental diets. The
example says all of this. (The table prints -log(L) for the SSH
trichromat as +120.7 where every other row is negative; that column is
not used.) No cone ratio or receptor noise has been measured for the
species.

**The water.** A horizontal path at 5 m in Jerlov II, 1C and 7C, the
light brought down by Jerlov's (1976) Kd. Along the path, a and b are
Solonenko & Mobley's (2015), not Williamson & Hollins's: the short-wave
cone needs light from 332 nm, and Williamson & Hollins's coefficients
below 412 nm are their model's extrapolation, while Solonenko & Mobley's
cover 300-700 nm, unflagged in these three types, and are fitted to the
same Kd. They are inverted from Kd, not measured (section 3), and the
example says so. The long-wave cone's tail beyond 700 nm is cut off; at
5 m there is almost no light there, and the example says so too. The sky
is D65, converted to photons, since a catch counts photons.

**What is computed.** Two painted surfaces side by side at the same
distance d, their catches scaled to those of the water's own light, the
background a fish looking along the path sees. The receptor-noise
distance between them, Delta S(d), as a share of Delta S at 0.5 m, and
the distance at which it falls to half, d_half. Three pairs of smooth
reflectances: a red and a green; a blue and a green; and two whites that
differ only below 400 nm, which only the short-wave cone can tell apart.

Because both surfaces receive the same veiling light, and both catches
are divided by the water's own, Delta S(d) / Delta S(0.5 m) does not
depend on the backscatter ratio, nor on the light on the face. The two
values the package refuses to guess cancel. The example states the
values it uses and says that they cancel, and a test checks that they do.

**Only what holds is said.** Before running it, the variants are fixed:
the lambda_max sets are the GFRKD values, the SSH values, and each of the
three GFRKD values moved by -15 and +15 nm (eight sets); the noise is
equal in the three cones, or one of them twice as noisy as the others
(four settings), so 32 variants in all. The noise enters only through
its ratios, so no absolute level is assumed. The example reports, for
each water and pair, the range of d_half over the variants, and two
orderings: of the pairs within each water, and of the waters for each
pair. An ordering is stated as a finding only if it is the same in all 32
variants; otherwise the example says it depends on the assumptions, and
on which.

**What it does not say.** Nothing about what a fish notices, or at what
distance it can tell two colours apart: that is visibility, which the
package does not predict (sections 17 and 21), and it would need a
threshold Delta S and a noise level, neither of which is known for the
species. Vorobyev & Osorio's model is for stimuli near the background, in
bright light, for large static targets (p. 353); close to the surfaces the
first is not met, and the example says so. Nothing ties it to fishing;
the targets are painted surfaces.

**Warnings.** Every long-wave lambda_max here lies above 569 nm, the
longest A1 peak Govardovskii et al. measured, so the template warns. The
example catches that `ProvenanceWarning` by type and says why, as section
37 requires.

**Version.** An example changes no API: 1.1.1.

**Checks.** The example's own numbers come from f-strings. A test runs it
and checks: that d_half is the same for two backscatter ratios and two
face ratios, to rounding; that every ordering it calls a finding holds in
all 32 variants, and every one it calls assumption-dependent fails in at
least one; and the quoted Table 4 values against the script's constants.
No other example's output changes.

**Changed on the first run, before any result.** Jerlov's (1976) Kd for 7C,
and for 9C, has no values below 350 nm, so the light coming down cannot
reach the short-wave cone in either; the first run stopped there, before
it computed anything. The types complete in both Jerlov's Kd and Solonenko
& Mobley's a and b from 332 to 700 nm are IB, II, III and 1C. The example
uses II, III and 1C, from clear oceanic water to the clearest coastal
type, and says that turbid water is not covered.

## 66. Kd from chlorophyll and from a and bb, remote sensing reflectance, and the Secchi depth: the plan

Two ways into the package that do not start from a Jerlov type, and two
quantities seen from above the water. The 2026 Jerlov Medal went to Z.
Lee for the work on the Secchi depth and on Kd from a and bb used below;
the chlorophyll route was already planned. Every constant below was read
from a page image of the primary paper.

**Section 12 is narrowed.** It lists remote sensing reflectance as out of
scope. As in section 19, the line was drawn on subject matter rather
than on whether a number's provenance can be established and checked,
and here it can: each relation below is printed with its constants, and
each paper says for which conditions they were fitted. So:

- In, now: the forward relations, from a and bb (and the sun) to Kd and
  to Rrs, and from Kd and Rrs to the Secchi depth.
- In, next (1.3.0, a section of its own before the code): the inverse,
  from Rrs to a and bb, by the quasi-analytical algorithm of Lee, Carder
  & Arnone (2002) as the IOCCG documents it, with its empirical steps
  named by version and checked against a published data set.
- Still out: reading satellite files and atmospheric correction. They
  need dependencies beyond NumPy (section 10) and are SeaDAS's and
  ACOLITE's work. The caller reads Rrs and passes arrays; an example may
  show how.

**1. Kd from chlorophyll.** Morel, A. and Maritorena, S. (2001),
"Bio-optical properties of oceanic waters: A reappraisal", J. Geophys.
Res. 106(C4), 7163-7180, doi:10.1029/2000JC000319.

- Kd = Kw + chi [Chl]^e, eqs. (3) and (5), pp. 7166-7167, with Kw, e and
  chi from Table 2 (p. 7168), 350 to 700 nm every 5 nm. [Chl] is
  chlorophyll a plus divinyl chlorophyll a, mg m^-3, by HPLC (p. 7164).
  Kd is that of the upper layer, from the surface to the first good
  irradiance spectrum, about one penetration depth (pp. 7165-7166).
- `tools/build_morel2001.py` writes `morel2001_kd.csv` from literals, after
  checking them against the text: Kw(420) = 0.00758 (p. 7167); chi and e
  at 390 and 350 nm, 0.119 and 0.67, 0.153 and 0.778 (Figure 7 caption,
  p. 7170).
- Rows below 400 nm repeat the values Morel & Antoine (1994) extrapolated
  below 400 nm (pp. 7169-7170), which the authors call "a kind of lower
  limit" for oligotrophic water and not appropriate for their
  Mediterranean data. They carry the status `extrapolated`, so a request
  there warns. Above 590-600 nm the 1988 values are kept unrevised (p.
  7168); DATA.md says so, without a flag, since the paper presents them
  as its values. The text's own Pope & Fry Kw at 380 nm, 0.0167 (p.
  7169), is not the table's 0.01510; DATA.md records that too.
- `morel2001_kd(wavelengths, /, *, chlorophyll_mg_m3)` returns Kd at the
  wavelengths, interpolating Kd computed on the table's grid. Chlorophyll
  has no default and is a single finite positive number. Outside 350-700
  nm is refused. The pooled data spanned 0.02 to over 30 mg m^-3 (p.
  7164); outside 0.02-30 the result is returned with a warning. The
  docstring says it is for case 1 water only, a statistical mean about
  which individual waters scatter (p. 7164).

**2. Kd from a, bb and the sun.** Lee, Z.-P., Du, K.-P. and Arnone, R.
(2005), "A model for the diffuse attenuation coefficient of downwelling
irradiance", J. Geophys. Res. 110, C02016, doi:10.1029/2004JC002275; and
Lee, Z., Hu, C., Shang, S., Du, K., Lewis, M., Arnone, R. and Brewin, R.
(2013), "Penetration of UV-visible solar radiation in the global oceans:
Insights from ocean color remote sensing", J. Geophys. Res. Oceans 118,
4241-4255, doi:10.1002/jgrc.20308.

- Lee et al. (2005) eq. (11), p. 7 of 10: Kd(E10%) = (1 + 0.005 theta) a
  + 4.18 (1 - 0.52 exp(-10.8 a)) bb, theta the solar zenith angle above
  the surface in degrees; Kd(E10%) is the mean from the surface to the
  depth of 10 percent of the surface irradiance. Fitted to Hydrolight runs
  with the sun at 10 to 60 degrees; good for Kd of about 0.05 to 5.7 m^-1
  (p. 6 of 10).
- Lee et al. (2013) eqs. (3) and (5) and Table 1, pp. 4242-4243: Kd =
  (1 + 0.005 theta) a + (1 - 0.265 eta_w) 4.259 (1 - 0.52 exp(-10.8 a)) bb,
  eta_w = bbw / bb, the share of pure sea water in the backscattering; the
  same layer; fitted with the sun at 5, 30 and 60 degrees, 360-560 nm;
  good for Kd of about 0.02 to 5.0 m^-1 (p. 4243). It corrects the 2005
  model's overestimate in clear water and the UV (p. 4243).
- `lee2005_kd(a, bb, /, *, sun_zenith_deg)` and `lee2013_kd(a, bb, /, *,
  bb_water, sun_zenith_deg)`, one function per paper since their inputs
  differ (section 1). The sun has no default. bb_water has no default
  either; `pure_water_backscattering` gives one for a stated salinity.
  a, bb and bb_water broadcast; each must be finite, a and bb positive,
  bb_water not negative and not above bb. A sun outside 0-90 degrees is
  refused; outside the fitted angles, or a Kd outside the stated range,
  is returned with a warning.

**3. Remote sensing reflectance from a and bb.** Gordon, H. R., Brown,
O. B., Evans, R. H., Brown, J. W., Smith, R. C., Baker, K. S. and Clark,
D. K. (1988), "A semianalytic radiance model of ocean color", J. Geophys.
Res. 93(D9), 10909-10924, doi:10.1029/JD093iD09p10909; and Lee, Z.,
Carder, K. L. and Arnone, R. A. (2002), "Deriving inherent optical
properties from water color: a multiband quasi-analytical algorithm for
optically deep waters", Appl. Opt. 41, 5755-5772,
doi:10.1364/AO.41.005755.

- Below the surface, rrs = g0 u + g1 u^2, u = bb / (a + bb): Gordon et
  al. eq. (2), p. 10910, as R/Q with l1 = 0.0949 and l2 = 0.0794, error
  "significantly less than 10%" for realistic phase functions, and for a
  sun at 20 degrees or more from the zenith; Lee et al. (2002) eq. (1), p.
  5756, who average Gordon's with Lee et al.'s coastal values to g0 =
  0.0895, g1 = 0.1247 (p. 5756). The coefficients are a required argument,
  with the two pairs as constants `GORDON1988_RRS_COEFFICIENTS` and
  `LEE2002_RRS_COEFFICIENTS`; the third pair Lee et al. quote, for coastal
  water, is from a paper not read here and is not shipped.
- Above the surface, Rrs = 0.52 rrs / (1 - 1.7 rrs), the inverse of Lee et
  al. (2002) eq. (8), p. 5757, fitted to Hydrolight for optically deep
  water and a sensor looking straight down.
- `subsurface_rrs(a, bb, /, *, coefficients)` and
  `above_surface_rrs(rrs, /)`. The docstrings say what neither includes:
  a bottom, Raman scattering, fluorescence, and any view but nadir.

**4. The Secchi depth.** Lee, Z., Shang, S., Hu, C., Du, K., Weidemann,
A., Hou, W., Lin, J. and Lin, G. (2015), "Secchi disk depth: A new theory
and mechanistic model for underwater visibility", Remote Sens. Environ.
169, 139-149, doi:10.1016/j.rse.2015.08.002.

- Eq. (33), p. 146: Z_SD = ln(|0.14 - Rrs_tr| / 0.013) / (2.5 Kd_tr), with
  Kd_tr the smallest Kd in the visible, Rrs_tr the Rrs (sr^-1, above the
  surface) at that wavelength, 0.013 sr^-1 the eye's contrast threshold
  (p. 146-147), 2.5 = 1 + 1.5 for the upwelling path (p. 145), and 0.14
  for a white disc of reflectance 0.85 seen through the surface (0.85 /
  pi times 0.54, p. 146; that is 0.146, printed 0.14).
- `lee2015_secchi_depth(wavelengths, kd, rrs, /)`: one Kd and one Rrs
  spectrum on the same wavelengths, all inside 400-700 nm; the paper used
  443-665 nm. The validation spanned Z_SD of 0.1 to 30 m (N = 338, about
  18 percent, pp. 146-147); a result outside that is returned with a
  warning. |0.14 - Rrs_tr| at or below 0.013 gives no positive depth and
  is refused.
- Section 52 rejected converting K to a Secchi depth because that needs
  the contrast of the disc against the water. This model supplies the
  contrast from Rrs, which is the difference; section 52's rejection of a
  bare ratio stands. Unlike Poole & Atkins's 1.7, which carries no
  information beyond the Secchi depth, this is a model with a stated
  validation, so it warns only outside it.

**An example.** `ocean_colour_and_secchi.py`: for II, III and 1C (the
types complete from 400 to 700 nm in Williamson & Hollins's a and b),
bb from a stated bb/b of 0.005, 0.01 and 0.02 and Morel's pure water
backscattering at 35 psu, the sun at 30 degrees: Lee 2013 Kd against
Jerlov's (1976) Kd; Rrs; the Secchi depth by Lee 2015 and the K that
Poole & Atkins's 1.7 would give from it; and, from chlorophyll, Morel &
Maritorena's Kd and the Jerlov type `classify_kd` finds nearest. A
statement about the comparison is called a finding only if it holds for
all three bb/b; the rest is said to depend on bb/b.

**Version.** New public names: 1.2.0.

**Checks.** Planned before the code:

- The build script's checks above, and the CSV reproduced byte for byte.
- Each function against its equation written out by hand in the test,
  for scalars and arrays; `lee2013_kd` with bb_water = 0 against the same
  form with 4.259; `above_surface_rrs` round-tripped through eq. (8) as
  printed; `subsurface_rrs` round-tripped through Lee et al. (2002) eq.
  (3), which returns u.
- 0.85 / pi x 0.54 = 0.146, within rounding of the 0.14 used.
- Refusals and warnings at every limit stated above, with NaN, inf,
  negative, empty, scalar and array inputs.
- The example's numbers from f-strings, recomputed by a test; no other
  example's output changes.

**Changed while writing the code, before any result was read.**

- *0.14 is not within rounding of its derivation.* The plan said the
  paper's 0.85 / pi x 0.54 = 0.146 was "printed 0.14", as if rounded. It
  rounds to 0.15. The package keeps 0.14, as eq. (33) prints it and as the
  validation used it; DATA.md section 27 records the difference, and what
  0.146 would change (Z_SD 1.8 to 2.0 percent deeper), and a test checks
  both.
- *The example's a and b are Solonenko & Mobley's, not Williamson &
  Hollins's.* The latter flag their a at 400 nm as a model extrapolation,
  which warns, and CI runs the examples with that warning as an error.
  Solonenko & Mobley's are unflagged from 400 to 700 nm for IB, II, III and
  1C, so IB is added. Their a and b also come with the Kd Solonenko &
  Mobley computed from them with Hydrolight, using Petzold's
  average-particle phase function, which gives a check on Lee et al.'s Kd
  with nothing else changed: part 1 of the example.
- *bb is built from the particles' ratio.* bb/b applied to the total b, as
  `Water.bb` does, can give a bb below pure water's own backscattering in
  clear water, which `lee2013_kd` refuses. The example takes bb = bb_w +
  r (b - b_w), with b_w and bb_w Morel's at 35 psu and r = bbp/bp of
  0.005, 0.0183 (Petzold's average particle, Hydrolight's) and 0.03, and
  both pairs of reflectance coefficients: six variants for the Secchi
  depth.

## 67. The quasi-analytical algorithm, from Rrs to a and bb: the plan

Section 66 put the inverse in reach and left it to a section of its own.
This is it. Two versions, chosen by the author: the one IOCCG Report 5
documents and tested, which can be checked against its published
statistics, and the current one, QAA_v6, which can be checked against
its author's own spreadsheet.

**The sources.**

- IOCCG (2006), *Remote Sensing of Inherent Optical Properties:
  Fundamentals, Tests of Algorithms, and Applications*, Lee, Z.-P. (ed.),
  Reports of the International Ocean-Colour Coordinating Group No. 5,
  IOCCG, Dartmouth, Canada; chapter 10 (Lee, Carder and Arnone), pp.
  73-77, and the synthetic data set of chapter 2, pp. 15-18, distributed
  by the IOCCG as `IOP_AOP_Sun30.xls` and `IOP_AOP_Sun60.xls`.
- Lee, Z. P., "Steps and calculations of the Quasi-Analytical Algorithm
  (QAA_v6)", IOCCG, `qaa_v6_202011.pdf` (6 pp., 2020; the algorithm was
  updated in March 2009 and November 2014), and the spreadsheet the IOCCG
  distributes with it, `QAA_v6-202011.xlsm`: its formulas, its macro (read
  as text, never run) and the results it stored for 12 example stations.
- Lee, Carder & Arnone (2002), already cited in section 66, for the
  algorithm's form.

**What the documents disagree on.** The v6 document's table of steps and
its text, and the spreadsheet, give three versions of three things:

| | table of steps | text | spreadsheet |
|---|---|---|---|
| g0, g1 | 0.089, 0.1245 | 0.0895, 0.1247 (eq. 1) | 0.08945, 0.1247 |
| exponent of xi | S (442.5 - 415.5) | S (443 - 411) (eq. 12) | S (443 - 412) |
| h0, h1, h2 | -1.146, -1.366, -0.469 | same | the same to 16 digits |

The package follows the spreadsheet: it is the computation its author
distributes, its stored results can be reproduced exactly, and its h are
the table's to the digits the table prints. DATA.md records the three
versions. The spreadsheet's aw at 555 nm is 0.0596 on its QAA sheet and
0.0595 ("Lee et al. (2015)") on its decomposition sheet; a header reads
530 nm over a column computed at 510 nm.

**The functions.** `qaa_ioccg2006(wavelengths, rrs, /, *, bands,
pure_water)` and `qaa_v6(wavelengths, rrs, /, *, bands, pure_water)`, one
per source (section 1).

- `rrs` is the remote sensing reflectance above the surface, sr^-1, at
  `wavelengths`, along its last axis; other axes are spectra.
- `bands` names the wavelengths that play each role: for v6 "412",
  "443", "490", "55x" and "670"; for 2006 "410", "440", "490", "510",
  "555" and "670". Each must be one of `wavelengths`. No default: the
  sensor decides (the v6 table gives 547 nm for MODIS, the text 550 or 555;
  Report 5 averaged 550 and 560 nm for its 555). The formulas use these
  wavelengths, not their names, wherever a wavelength enters (the power
  law of bbp, xi).
- `pure_water` is `(wavelengths, aw, bbw)`, interpolated linearly, and
  must cover every wavelength used, including 640 nm for 2006. No
  default: Report 5 used Pope & Fry's aw and Morel's bbw, the
  spreadsheet its own values, and `pure_water_absorption` and
  `pure_water_backscattering` give the package's.
- It returns a `QAAResult`: `a`, `bbp`, `adg` and `aph` at `wavelengths`,
  `eta` (Report 5's Y), and `reference_nm`, the reference wavelength each
  spectrum used (for 2006, NaN where the 555 and 640 nm solutions were
  blended, eq. 10.11).
- v6: a(55x) from chi = log10((rrs443 + rrs490) / (rrs55x + 5 rrs670 /
  rrs490 rrs670)) when Rrs(670) < 0.0015 sr^-1, else a(670) = aw(670) +
  0.39 (rrs670 / (rrs443 + rrs490))^1.14; eta = 2.0 (1 - 1.2 exp(-0.9
  rrs443 / rrs55x)); zeta = 0.74 + 0.2 / (0.8 + ratio); S = 0.015 +
  0.002 / (0.6 + ratio); adg(lambda) = adg(443) exp(-S (lambda - 443)).
- 2006: a(555) from Kd(555), eqs. 10.2-10.3; a(640) from eq. 10.4 with
  Rrs(640) from eq. 10.5; Y = 2.2 (1 - 1.2 exp(-0.9 rrs440 / rrs555));
  the blend of eq. 10.11; zeta = 0.71 + 0.06 / (0.8 + ratio); S = 0.015;
  xi = exp(S (440 - 410)).
- Nothing is filtered. Report 5 counts 476 of 500 decompositions as valid
  without saying by what rule, so a negative or NaN result is returned as
  computed, and the docstring says so.

**Out, still.** Reading satellite files and atmospheric correction
(section 66). The Rrs(670) limits and estimate of the v6 text, eqs. 7-9,
which the spreadsheet does not apply and which are for satellite data.

**The test data.** `tests/data/ioccg2006_sun30.csv`: of the 500 synthetic
spectra with the sun at 30 degrees, Rrs at the wavelengths used, the true
a, bb, adg and aph where compared, and the pure water values of the data
set; and `tests/data/qaa_v6_spreadsheet.csv`: the 12 stations' Rrs and the
stored results. Written by `tools/build_qaa_test_data.py` from the IOCCG
files in `sources/`, which needs `xlrd` and `openpyxl`, for the tools only
(section 10). Not in the wheel. The IOCCG asks that the data set be cited
as Report 5; DATA.md and the test do. Shipping the subset in the repository
was the author's decision.

**Checks.** Planned before the code. A prototype of the 2006 version, the
equations above as printed, was run on the synthetic data before this
section was written, to see whether a check against Table 10.1 was
possible at all; its numbers are the ones quoted here.

- v6 reproduces the spreadsheet's stored eta, bbp(555) and a at five
  wavelengths for all 12 stations, both branches, to a relative 1e-12
  (the prototype: 4e-16), and its decomposition to the same.
- 2006 against Table 10.1 (p. 76), on the synthetic data with the sun at
  30 degrees, Rrs(555) the mean of 550 and 560 nm as the report did: RMSE
  and bias in log10 (eq. 2.1, p. 18) for a(410), a(440), a(490),
  bbp(440) and bbp(555) within 0.002 of the table (the prototype: 0.000
  to 0.002). Slope and intercept are not tested: "Type II" (p. 17) does not
  say which regression, and the geometric mean and ordinary least squares
  give results that straddle the table's by up to 0.005; DATA.md records
  them. The decomposition rows are reported, not tested: the prototype
  counts 475 valid where the table has 476, by a rule the report does not
  give.
- Each step against its equation written out in the test; refusals for a
  missing or unknown band, a band not among the wavelengths, pure water
  that does not cover them, and spectra of the wrong length; NaN in Rrs
  passes through.
- An example shows the round trip: Rrs from the package's forward relation
  (section 66) for known a and bb, inverted by both versions.

**Version.** New public names: 1.3.0.

**Changed while writing the code.**

- *The script is `tools/qaa_test_data.py`, not `build_qaa_test_data.py`.*
  A `build_` script must write a table into `jerlov/data/`, and a test
  checks that; this one writes `tests/data/`.
- *The regressions were misdescribed.* The plan said the geometric mean
  and ordinary least squares "straddle" Table 10.1's slopes and intercepts
  "by up to 0.005". Computed for all five rows, the geometric mean is
  within 0.004 of the table everywhere; ordinary least squares matches the
  a rows to 0.003 but is off by up to 0.015 for bbp. DATA.md section 28
  gives the numbers. Neither is tested, as planned.
- *The round trip is a fifth part of `ocean_colour_and_secchi.py`*, not a
  new example: it starts from that example's waters and reflectance.
- `tools/README.md` still said eleven scripts read no file; with
  `build_morel2001.py` (section 66) it is twelve, and it says so now.

## 68. bb from the particles' backscattering ratio: the plan

`Water.bb(wl, backscatter_ratio=r)` returns r b, with b the total
scattering, pure water's included. In clear water this can put bb below
pure water's own backscattering: Solonenko & Mobley's type I is nearly
all water, and r = 0.0183 gives bb at 450 nm of 7.0e-5 1/m where the
water alone backscatters 1.75e-3. `lee2013_kd` refuses such a bb.
Section 66 met this in its example, which built bb = bb_w + r (b - b_w)
by hand with Morel's b_w and bb_w at 35 psu. Measured and published
ratios (Petzold's average particle, 0.0183; the 0.005-0.03 ranges in the
docstring) are mostly ratios for the particles, bbp/bp, not for the
whole water.

**The meaning of `backscatter_ratio` does not change** (section 61, the
compatibility rules). A second keyword is added:
`Water.bb(wl, /, *, particle_backscatter_ratio=r)`, which returns

    bb = 0.5 b_w + r (b - b_w)

**b_w is the source's own.** Both sources that give b built it from
Haltrin's (1999) two-component model, whose first term is pure water,
b_w = bw_coeff (400/lambda)^bw_exponent, with the constants each source
prints (`Source.scattering`). Subtracting that, and not Morel's or a
salinity-dependent b_w, leaves the particles' part of the source's own
b, for the same reason `pure_water_absorption` returns the source's aw
(section 20 of DATA.md): the difference must be within one source, not
between two tabulations. Haltrin's Eq. (3) gives 0.5 b_w as the water's
backscattering; the model's water term is symmetric. No salinity is
asked for, because none enters the source's b_w.

Checked before writing this: b - b_w is positive at every wavelength,
1 nm apart, of every type in both sources. The smallest margin is
Solonenko & Mobley's type I at 300 nm, where b exceeds b_w by 2.9
percent; for Williamson & Hollins it is a factor of 8.8 (IB, 300 nm).

**Refusals.**

- Both keywords, or neither: neither raises `MissingQuantityError` as
  now, its message naming both; both raise `ValueError`.
- A `Water` with no scattering model, made by `Water(...)` or
  `Water.from_measurements`, raises `MissingQuantityError` for the new
  keyword: its b_w is unknown, and is not guessed. The caller who
  measured b knows which b_w they removed and can compute bb themselves.
- r must be one number in (0, 0.5), as for `backscatter_ratio`.
- b's own refusals and warnings (range, extrapolated values) pass
  through unchanged, since b is read the same way.

**Linear interpolation.** `Water.b` interpolates the tabulated b
linearly; b_w is the formula at the wavelength asked. Between Solonenko
& Mobley's 17 wavelengths the interpolated b of a convex spectrum lies
above the true curve, so the margin above stays positive; the test
checks it at 1 nm.

**Out.** The particles' ratio is still the caller's: nothing here
derives it from the water type (DATA.md section 10 stands). Haltrin's
own Bs and Bl are not used for the same reason.

**Version.** A new keyword, no new public name: 1.4.0.

**Checks.** Planned before the code:

- The formula written out in the test with the source's constants, for
  scalars and arrays, both sources, several types.
- With r equal to 0.5, bb = 0.5 b (the water and the particles both
  symmetric); bb is never below 0.5 b_w for r in (0, 0.5).
- `backscatter_ratio` returns exactly what it did in 1.3.0.
- The refusals above, with NaN, inf, negative, zero, 0.5, arrays.
- The section 66 example keeps its own Morel-based construction (it
  states its b_w and salinity); its output does not change.

**Changed while writing the code.**

- *The example of the problem was a flagged value.* The plan's
  opening figures, Solonenko & Mobley's type I at 450 nm (bb 7.0e-5 1/m
  against the water's 1.75e-3), are arithmetically right, but every b of
  their type I is flagged `suspect`. The CHANGELOG and the test use their
  type IB, unflagged, at 450 nm: 0.0183 of the whole b gives 1.24e-3 1/m,
  below the water's 1.75e-3; the particles' ratio gives 2.93e-3.
  Williamson & Hollins's IB is not an example: there 0.0183 b is 2.47e-3.
- *A water without b says so first.* For a Kd-only source the new
  keyword raises b's own `MissingQuantityError` ("'b' is not available"),
  not the one about the scattering model, which would have described it
  as made from measurements.

## 69. The particles' ratio for the veiling radiance estimate: the plan

`veiling_radiance_estimate(water, downwelling, wavelengths, /, *,
backscatter_ratio)` computes bb as `water.bb(wavelengths,
backscatter_ratio=...)`, so it has the defect section 68 removed from
`Water.bb`: a bb below pure water's own in clear water, and the veiling
radiance with it, since B_inf is proportional to bb. Section 68 left it
out of scope; the user asked for it on 2026-11-11, in the same 1.4.0.

**The change.** A second keyword, `particle_backscatter_ratio`, passed
to `Water.bb` unchanged. `backscatter_ratio` keeps its meaning. Both
become optional in the signature, and `Water.bb` enforces section 68's
rule: neither raises `MissingQuantityError`, both raise `ValueError`.

**What a caller sees change.** Omitting both used to raise `TypeError`
(a required keyword missing) and now raises `MissingQuantityError`,
saying what to pass. No call that worked behaves differently; the
compatibility rules (section 61) do not count a different exception for
a call that already failed.

**Version.** 1.4.0, with section 68.

**Checks.** Planned before the code:

- With the new keyword, the result equals bb * Ed / (2 pi c) with bb from
  `Water.bb(..., particle_backscatter_ratio=...)`, written out in the
  test.
- With `backscatter_ratio`, exactly the 1.3.0 result.
- Neither, both, and a measured `Water` refused as `Water.bb` refuses.
- No example's output changes (none passes the new keyword).

## 70. Published pure water absorption spectra: the plan

`pure_water_absorption(wl, source=...)` returns the aw a Jerlov source
built its a on, so that `w.a(l) - pure_water_absorption(l)` is a
difference within one source; only Williamson & Hollins publish theirs.
Since 1.3.0 `qaa_v6` and `qaa_ioccg2006` require `pure_water` and have no
default, but a caller who wants the aw IOCCG Report 5 used, Pope & Fry
(1997), cannot get it from the package. This section adds the published
laboratory and in-situ spectra.

**A separate function, not more keys** (the user's choice, 2026-11-11).
These are not Jerlov sources: `water(..., source="pope1997")` could never
work, and mixing the keys would break the meaning of the existing
function and its default, which section 61 keeps. The new function has
no default: which aw to use is the caller's choice, as for `qaa_v6`.

    pure_water_absorption_table(wavelength_nm, /, *, source)

**The sources.** All four obtained by the user as PDFs; the DOIs
resolved at doi.org to the volume, issue and first page below.

| key | paper | what | range |
|---|---|---|---|
| `pope1997` | Pope & Fry, Appl. Opt. 36(33), 8710-8723, 10.1364/AO.36.008710, Table 3 | pure water, integrating cavity, 22 C | 380-727.5 nm, 2.5 nm |
| `smith1981` | Smith & Baker, Appl. Opt. 20(2), 177-184, 10.1364/AO.20.000177, Table I | pure water, from K of the clearest natural waters | 200-800 nm, 10 nm |
| `mason2016` | Mason, Cone & Fry, Appl. Opt. 55(25), 7163-7172, 10.1364/AO.55.007163, Table 2 | pure water, integrating cavity, 23 C | 250-550 nm; 10 nm to 300, then 2 nm |
| `lee2015` | Lee et al., Appl. Opt. 54(3), 546-558, 10.1364/AO.54.000546, Table 1 | "pure" seawater, inverted from Rrs in the clearest oceans | 350-550 nm, 5 nm |
| `lee2015_smoothed` | the same, with its "Smoothed aw" column at the five wavelengths that have one | | |

Lee et al. smooth four dips between 350 and 400 nm that they attribute
to imperfect removal of Raman scattering, and print the result as a
separate column at 360, 370, 385, 395 and 400 nm. Both are offered as
keys rather than one chosen silently (section 1).

**Behaviour.** Linear interpolation between printed wavelengths, no
extrapolation (`ValueError`), NaN refused, a float for a scalar, as
`pure_water_absorption`. An unknown key raises `KeyError` naming the
others. A value with a questionable status warns.

**The tables.** One CSV per paper, transcribed by one script,
`tools/build_pure_water_aw.py`, with the numbers as literals as printed
(Pope & Fry's standard deviation and percent, Mason's sigma, Lee's
smoothed column and Delta aw are carried, not used). Smith & Baker's is
a 1981 scan: read from the page image; the other three from the text,
compared with the image for Pope & Fry.

**Checks inside the papers, run before anything is written.**

- Pope & Fry: the percent column is sigma combined in quadrature with a
  2 percent calibration error and rounded up (p. 8718). All 140 rows
  satisfy it within the rounding of the printed aw and sigma (checked
  before writing this). The minimum is 0.00442 at 417.5 nm; Mason et
  al. quote Pope & Fry's minimum as 0.0044 at 418 nm.
- Smith & Baker: their Eq. (6), K = aw + bsw/2, holds for every row
  within rounding except 710 nm, where aw (0.839) exceeds K (0.834) as
  printed on the page; aw at 710 nm is kept as printed and marked
  `suspect`. Table II repeats K and aw every 50 nm and must agree.
- Mason et al.: the abstract gives the minimum as 0.000811 +/- 0.000227
  at 344 nm; the table's minimum is 0.81e-3 +/- 0.23e-3 there.
- Lee et al.: each smoothed value is "a simple average between the
  shoulders" (p. 554): the mean of the unsmoothed values either side of
  the dip, within rounding.

**Checks against other documents, in the tests.**

- The aw of the IOCCG synthetic data set (`tests/data/`), which Report 5
  attributes to Pope & Fry, against `pope1997` at its 31 wavelengths,
  400-700 nm.
- The aw the QAA_v6 spreadsheet labels "Lee et al (2015)" (412, 443,
  489, 510, 555 nm) is recorded in DATA.md against `lee2015`, not
  asserted: 555 nm lies outside the table.

**Out.** The uncertainties are carried in the CSVs but not returned;
salinity and temperature corrections of aw are not applied. Pope &
Fry's values beyond 700 nm are printed in their Table 3 but their
calibration used 700 nm and below (p. 8716); they are kept as `ok` and
the docstring and DATA.md say so.

**Version.** A new public name: 1.4.0, with sections 68 and 69.

**Corrected before the code.** Three page numbers above were written
before they were checked against the page footers. Pope & Fry's
percent rule is on p. 8719, not 8718; their statement that the
calibration used 700 nm and below is on p. 8717, not 8716; Lee et al.'s
Table 1 and "a simple average between the shoulders" are on p. 555, not
554. Pope & Fry's Table 3 is on pp. 8718-8719, Smith & Baker's Table I
on p. 182 and Table II on p. 183, Mason et al.'s Table 2 on p. 7170.

## 71. Removing Raman scattering from Rrs: the plan

`subsurface_rrs` and `above_surface_rrs` (section 66) give the
reflectance of elastic scattering alone, and both QAA versions (section
67) invert that. A measured Rrs also holds light Raman-scattered by the
water, which in clear water is a sizeable share in the green and red;
inverted as it is, it biases a and bb. Lee et al. (2013), already a
source of section 66, give an empirical correction.

**The source.** Lee, Z., Hu, C., Shang, S., Du, K., Lewis, M., Arnone,
R. and Brewin, R. (2013), J. Geophys. Res. Oceans 118, 4241-4255, DOI
`10.1002/jgrc.20308`; section 3.2, p. 4244, and Table 2, p. 4245:

    RF(l) = alpha(l) Rrs_T(440) / Rrs_T(550) + beta1(l) Rrs_T(550)^beta2(l)   (11)
    Rrs = Rrs_T / (1 + RF)                                                (13)

Rrs_T is the reflectance as measured, Raman included; RF is the ratio of
the Raman part to the rest (eq. 12). Table 2 gives alpha, beta1 and
beta2 at the six MODIS bands 412, 443, 488, 531, 551 and 667 nm, from
Hydrolight runs of the case 1 model of Morel & Maritorena (2001) with
chlorophyll 0.02 to 3 mg m-3. beta1 carries the unit of Rrs (sr-1). The
signs of beta2 are lost from the PDF's text and were read from the page
image: all six are negative, as the text says (p. 4244).

**The function.** `lee2013_raman_correction(wavelengths, rrs, /, *,
bands)`, returning `RamanCorrection` with `wavelengths`,
`raman_factor` and `rrs` (corrected). Two public names (the user's
choice, 2026-11-12: both RF and the corrected Rrs).

- `rrs` is Rrs_T above the surface, sr-1, along the last axis, as for
  the QAA functions; `bands` names the wavelengths playing "440" and
  "550", each one of `wavelengths`. No default: MODIS has 443 and 547 or
  551 nm, other sensors other bands.
- RF is computed at the six bands and **interpolated linearly in
  wavelength between them**, as the paper does with hyperspectral data
  (p. 4246). Wavelengths outside 412-667 nm raise `ValueError`.
- **Not offered: the paper's extension** (the user's choice). For its
  hyperspectral validation the paper "interpolated and extrapolated" RF
  to 350-550 nm without saying how, and set RF to 0 below 400 nm "to
  represent the assumed low Raman-scattering contribution". The first
  would need an extrapolation rule the paper does not give, the second
  is an assumption rather than a result, and neither can be checked
  against a published number. The docstring says what the paper did, so
  a caller can do it explicitly.
- Rrs_T must not be negative or infinite (as for QAA); NaN passes
  through. Rrs_T at the "550" band must be positive: it is raised to a
  negative power and divides.
- No warning for chlorophyll outside 0.02-3 mg m-3: it cannot be told
  from Rrs. The docstring states the range of the simulations.

**Checks.** Planned before the code:

- Table 2 transcribed as printed, checked against the page image; at the
  six bands RF equals eq. (11) written out by hand.
- Between bands, RF is the linear interpolation of the RFs at the bands.
- eq. (13) and its inverse: Rrs (1 + RF) returns Rrs_T.
- A plausibility check, not a validation: on the 500 spectra of the
  IOCCG Report 5 synthetic data set (`tests/data/`), which exclude
  inelastic scattering (Report 5, p. 15), so are Rrs rather than Rrs_T,
  RF is below the paper's "generally less than 0.20" at every spectrum
  for 440, 490, 510, 550 and 560 nm (maximum 0.135 at 560 nm; computed
  before writing this) and rises with wavelength.
- Refusals at every limit above; NaN, inf, negative, zero, empty,
  scalar and array inputs.

**Version.** New public names: 1.5.0.

**Corrected before the code.** Report 5 says the synthetic data exclude
inelastic scattering on p. 17, not p. 15 (p. 15 is where it says their
aw "were taken from Pope and Fry (1997)").

## 72. Chlorophyll to aph and bbp, for case 1 water: the plan

Section 66 gave Kd from chlorophyll (Morel & Maritorena 2001) and Kd,
Rrs and the Secchi depth from a and bb, but nothing from chlorophyll to
a and bb. With that link the two routes to Kd can be compared, and
chlorophyll leads on to Rrs and the Secchi depth (NEXT_STEPS section
0b, item 4).

**The sources, and one that could not be used.**

- Bricaud, A., Babin, M., Morel, A. and Claustre, H. (1995), J. Geophys.
  Res. 100(C7), 13321-13332, DOI `10.1029/95JC00463`. Table 2 (pp.
  13,326-13,327): a*ph(l) = A(l) [Chl]^-B(l), with A, B and r2 every 2
  nm from 400 to 700 nm and at 675 nm, from 815 spectra spanning
  [Chl] 0.02-25 mg m-3 (abstract). Obtained by the user; a scan, so all
  456 numbers were read from the page images and agree with the text
  layer. The text twice gives a*ph(440) = 0.0403 [Chl]^-0.332, the
  table's 440 nm row.
- Morel, A. and Maritorena, S. (2001), section 66's source, eqs. (9),
  (13) and (14), pp. 7170-7171.
- Not used: Bricaud, A., Morel, A., Babin, M., Allali, K. and Claustre,
  H. (1998), J. Geophys. Res. 103(C13), 31033-31044, DOI
  `10.1029/98JC02712`, obtained by the user. It refits the same kind of
  power law to 1166 spectra, for all particles and for phytoplankton,
  but prints the spectral coefficients only as a figure (Figure 4); the
  values "at 2-nm intervals can be provided on request" (p. 31,038).
  Only the 440 nm relations are printed. The user chose the 1995 table
  over reading the figure or asking the authors.

**The functions.** One per source (section 1); the user's choice,
2026-11-12, of these two and no more.

- `bricaud1995_aph(wavelengths, /, *, chlorophyll_mg_m3)`, 1/m:
  aph = [Chl] a*ph = A [Chl]^(1 - B), computed at the table's
  wavelengths and interpolated linearly between them; outside 400-700 nm
  `ValueError`. Outside 0.02-25 mg m-3 a `ProvenanceWarning`.
- `morel2001_bbp(wavelengths, /, *, chlorophyll_mg_m3)`, 1/m: eq. (13)
  with (14) and (9),

      bbp(l) = {0.002 + 0.01 [0.50 - 0.25 log10 Chl] (l/550)^v} bp550
      v = (1/2)(log10 Chl - 0.3) for 0.02 < Chl < 2, v = 0 above 2
      bp550 = 0.30 Chl^0.62

  **Eq. (10), as printed, is not used.** It is the 1988 form (maximum
  efficiency 0.02, a (550/l) dependence throughout), which the next
  paragraph modifies "in two ways": the maximum reset to 1 percent, and
  the exponent varying with [Chl], giving (13) and (14) (the user's
  choice). Eq. (9) is the paper's; its (9'), which subtracts pure
  water's scattering, is called negligible by the paper and not used,
  so that the function is what the paper computed. Within the paper,
  (14) gives v = -0.9995 at 0.02 and +0.0005 at 2 mg m-3, the "l^-1 at
  0.02" and "neutral at 2" its text describes; (14)'s unit is printed
  "mg-3".
  350-700 nm, the model's domain, as `morel2001_kd`. Below 0.02 mg m-3
  the first branch of (14) is used and warns, as does anything above
  30 (section 66's data range). Above 100 mg m-3 the bracket, which the
  paper says becomes zero at 100, turns negative: refused.
- [Chl] is one positive finite number for both, as for `morel2001_kd`;
  wavelengths a number or an array, NaN and inf refused.

**Not given: nonalgal particles, CDOM, pure water.** The example takes
them as stated choices: pure water from `pure_water_absorption_table`
(section 70) and `pure_water_backscattering`; nonalgal particles from
Bricaud et al. (1998) eqs. (3) and (5) with their mean slope, 0.011
nm-1; CDOM varied, as Bricaud et al. (1998) do in their appendix.

**Checks.** Planned before the code:

- `tools/build_bricaud1995.py` carries Table 2 as literals and checks:
  400-700 nm every 2 nm plus 675; the 440 nm row against the text's
  equation; at 443 nm, interpolated A and B within the ranges the text
  gives (A 0.0394-0.0406, B 0.330-0.344, p. 13,325); r2 within 0-1.
- Each function against its equations written out in the test, scalar
  and array; the (14) branch at 2 mg m-3; refusals and warnings at every
  limit above.
- The example: a and bb from chlorophyll into `lee2013_kd`, against
  `morel2001_kd`, for several chlorophyll values and stated CDOM and
  nonalgal choices; a statement about the comparison is a finding only
  if it holds for every choice.

**Version.** New public names: 1.6.0.

**Corrected before the code.** Two page numbers above were written
before they were checked: the 443 nm ranges of A and B are on p. 13,324
of Bricaud et al. (1995), not 13,325, and "can be provided on request"
on p. 31,037 of Bricaud et al. (1998), not 31,038.

## 73. Rrs with water and particles apart, Lee et al. (2011): the plan

Section 66's reflectance, rrs = g0 u + g1 u^2 with u = bb/(a + bb), treats
all backscattering alike. Molecular and particle scattering have
different phase functions, so their shares of bb reach the sensor
differently. Lee et al. (2011) keep them apart, and give coefficients for
other viewing geometries than straight down (NEXT_STEPS section 0b,
item 3).

**The source.** Lee, Z. P., Du, K., Voss, K. J., Zibordi, G., Lubac, B.,
Arnone, R. and Weidemann, A. (2011), "An inherent-optical-property-
centered approach to correct the angular effects in water-leaving
radiance", Appl. Opt. 50(19), 3155-3167, DOI `10.1364/AO.50.003155`
(resolved at doi.org); obtained by the user. Eq. (14), p. 3158:

    Rrs(l, W) = (G0w(W) + G1w(W) bbw/k) bbw/k + (G0p(W) + G1p(W) bbp/k) bbp/k,
    k = a + bb

Rrs above the surface: the paper folds the crossing of the surface into
the coefficients. They were fitted to Hydrolight runs on the 500 IOP sets
of IOCCG Report 5, bb/(a + bb) 0.0002-0.37 (p. 3159), with particle phase
functions blended from Petzold's average and a Fournier-Forand of
backscattering ratio 1 percent.

**Only seven geometries are printed.** The paper derived (6 x 7 x 13 + 6)
sets, for sun zenith 0-75 degrees, viewing zenith 0-70 and relative
azimuth 0-180, but Table 2 (p. 3159) prints "a few samples": seven
columns, (sun, view, azimuth) = (0, 0, 0), (0, 30, 90), (15, 30, 90),
(30, 30, 90), (0, 40, 135), (15, 40, 135), (30, 40, 135). The user chose
all seven (2026-11-12). Its nadir column, 0.0604, 0.0406, 0.0402,
0.1310, is the set Lee et al. (2013) quote (p. 4244). The table agrees
with the page image. Not offered: interpolation between geometries,
which the paper does not describe.

**The function and the constant.** One per source (section 1), as
`subsurface_rrs` takes `GORDON1988_RRS_COEFFICIENTS`:

- `LEE2011_RRS_COEFFICIENTS`: a read-only mapping from (sun zenith,
  viewing zenith, relative azimuth), degrees, to (G0w, G1w, G0p, G1p),
  the seven columns as printed.
- `lee2011_rrs(a, bb, /, *, bb_water, coefficients)`: eq. (14), sr-1.
  bbp = bb - bb_water. `coefficients` is four positive numbers, no
  default; one of the mapping's values or the caller's own (the paper
  says they "can be easily revised/updated"). a and bb as for
  `lee2013_kd`: positive, NaN passes; bb_water not negative and not
  above bb.
- Outside bb/(a + bb) 0.0002-0.37 a `ProvenanceWarning`: the fit's data
  did not reach there.

**Not claimed.** NEXT_STEPS recorded that this form was said to be more
accurate than Gordon's in clear water. The paper makes no such
comparison, so neither does the package.

**Checks.** Planned before the code:

- The seven columns against the page image and the nadir column against
  Lee et al. (2013); the count (6 x 7 x 13 + 6) against the angular grid
  the text gives (six sun angles; seven viewing angles from 10 to 70 at
  thirteen azimuths, plus nadir for each sun).
- Eq. (14) written out in the test, scalars and arrays; bb_water = bb
  leaves only the water terms; refusals and the warning at its limits.

**Version.** New public names: 1.7.0.

## 74. The downwelling distribution function D0, and Kd at another sun angle: the plan

Kd depends on the light field as well as on the water: the same water
has a larger Kd with the sun low. Jerlov's tables do not say at what sun
angle, or under what sky, their Kd were measured. Gordon (1989) showed
that dividing Kd by D0, the downwelling distribution function just
beneath the surface (the reciprocal of the mean cosine of the downwelling
light), removes most of that dependence (NEXT_STEPS section 0b, item 6).
The user chose (2026-11-12) to take D0 and the rescaling now and to
leave the oblique-path Scene (section 0, item 4) to a release of its
own.

**The source.** Gordon, H. R. (1989), "Can the Lambert-Beer law be
applied to the diffuse attenuation coefficient of ocean water?", Limnol.
Oceanogr. 34(8), 1389-1409, DOI `10.4319/lo.1989.34.8.1389` (resolved at
doi.org). A scan with a text layer, from a university course site;
equations and the table were read from the page images.

- Eq. (12), p. 1401, for a sky of uniform radiance:
  D0 = f / cos(theta_w) + 1.197 (1 - f), with f the fraction of the
  irradiance transmitted through the surface that is direct sunlight,
  and theta_w the sun's zenith angle in the water.
- Table 3, p. 1399: D0 computed exactly beneath a flat surface with a
  model atmosphere, at 440, 480 and 550 nm, for sun zenith 0-80 degrees
  and a diffuse sky (1.197), with 1/cos(theta_w) beside it.
- Accuracy of eq. (12) against Table 3 (p. 1402): within about 3 percent
  for the sun up to 60 degrees; at 80 degrees 5-8 percent too low (with
  their eq. 13 for the direct part) or 0.5-4 percent too high (eq. 14).
- K/D0 as nearly an inherent property: K/(c D0) and <K>/(c D0) fall on
  single curves of (1 - w0 F) for every sun angle and wavelength
  computed, fitted with an average error of 1.8 and 2.2 percent (p.
  1399).

**The refractive index.** The text gives "about 1.33 for the ocean"
(p. 1392). Table 3's 1/cos(theta_w) column is reproduced to its printed
rounding at every angle by n = 1.333 (checked before writing this) but
not by 1.33 (25, 60 and 80 degrees miss). The package uses 1.333 and
says why.

**The functions.** One per source (section 1):

- `gordon1989_d0(sun_zenith_deg, /, *, direct_fraction)`: eq. (12) with
  Snell's law at n = 1.333. f has no default: it depends on the sky
  and is the caller's measurement or estimate (the paper's shadow
  method). The sun from 0 up to but not including 90 degrees; above 60 a
  `ProvenanceWarning` citing the accuracy above. f within 0-1.
- `gordon1989_kd(kd, /, *, d0_from, d0_to)`: kd * d0_to / d0_from,
  rescaling a Kd measured under one light field to another, on the
  strength of K/D0 being nearly independent of the light field. Both
  D0 are required: **Jerlov's tables do not record the conditions, so
  the package cannot supply d0_from for them**, and the docstring says
  so. The paper's K is Kd just beneath the surface and <K> its mean over
  the upper half of the euphotic zone; the docstring says the rescaling
  is for those, not for Kd at depth.

**Not done here.** The oblique path for `Scene`; rough-surface
corrections to D0 (the paper's Fig. 9, readable only from a figure);
anything requiring a model of the sky.

**Checks.** Planned before the code:

- Snell's law at 1.333 against Table 3's 1/cos(theta_w) column, all
  seven angles, to its rounding; f = 0 gives 1.197, the table's diffuse
  row; f = 1 gives 1/cos(theta_w).
- Eq. (12) written out in the test; the rescaling written out;
  refusals (sun negative or at or above 90, f outside 0-1, NaN, D0 not
  positive, Kd negative) and the warning above 60 degrees.

**Version.** New public names: 1.8.0.

**Corrected while writing the code, before any result was read.** The
plan says n = 1.333 reproduces Table 3's 1/cos(theta_w) column at every
angle. It does not: at 40 degrees it gives 1.14148, which rounds to
1.141, and the page image prints 1.142. No single index reproduces all
seven rows: searched from 1.3200 to 1.3499 in steps of 0.0001, the most
rows matched is six, by n from 1.3325 to 1.3332, every one of them
missing 40 degrees. 1.333 is among those, matches the text's "about
1.33" better than 4/3 (which misses 40 and 80 degrees), and is kept.
DATA.md records the 40 degree row.

## 75. A slanted line of sight for Scene, Duntley (1963): the plan

Section 13 kept `Scene` to horizontal lines of sight, saying a slanted
one would need integration along a changing depth. In uniform water it
does not: Duntley (1963) gives a closed form, and a diver or a camera
looking down at the bottom or up at the surface is not a rare case
(NEXT_STEPS section 0, item 4). Section 74 left this to a release of its
own; the user chose the design below on 2026-11-12.

**The source.** Duntley, S. Q. (1963), "Light in the sea", J. Opt. Soc.
Am. 53(2), 214-233, DOI `10.1364/JOSA.53.000214`. A scan with a text
layer; the equations were read from the page images, at 300 dpi, after
the text layer garbled them. The PDF's page n is the journal's page
213 + n, checked on each page used.

- Eq. (8), p. 229: Cr/C0 = Tr * bN0 / bNr, the contrast transmittance,
  "rigorously true despite any amount of nonuniformity".
- "Uniform water", p. 229: when the background radiance's profile is a
  straight line on a log scale, eq. (9) dN/dr = -K(z,theta,phi) cos(theta) N,
  "where r cos(theta) = zt - z", and eq. (10) dN/dr = N* - alpha N, with
  alpha the beam attenuation coefficient (c in this package).
- Eq. (12), p. 230: the apparent radiance of the target, its own
  radiance attenuated by exp(-alpha r) plus the path radiance.
- Eq. (13), p. 230: radiance differences fall as exp(-alpha r) along
  any path.
- Eqs. (14)-(16), p. 231: the contrast against any background, against
  the water itself, and with K constant (the asymptotic light field),
  Cr/C0 = exp[(-alpha + K cos(theta)) r].
- p. 230: alpha and K are taken as constant along the path; in uniform
  water alpha is, K is not unless the light field is asymptotic, but
  "because underwater sighting ranges rarely exceed 2/K, the effect of K
  variation is seldom appreciable, except near the surface of the sea".

**Two misprints, found before any code.** Eq. (12) prints the factor in
front of the path radiance as exp[+K r cos(theta)]. With that sign, a
"target" that is the water itself (tN0 = N(zt)) does not come back as
the background radiance eq. (9) gives at the observer, and eq. (14)
cannot be derived from eq. (12) as the text says it is. With
exp[-K r cos(theta)] both hold, and eqs. (9), (13), (14), (15) and (16)
agree with one another; checked numerically (alpha 0.3, K 0.1,
cos(theta) 0.6, r 7). Eq. (16) prints an unmatched parenthesis,
"exp[-alpha+K cos(theta))]r"; eq. (15) makes the meaning plain.

**Which way theta points.** "r cos(theta) = zt - z" comes from
Duntley, Boileau and Preisendorfer (1957), where z is altitude; the 1963
paper uses depth instead (p. 229) and the sign of cos(theta) for
looking up or down is not stated again. The package does not take an
angle. It takes the two depths and the distance, and writes the
result without theta:

    path radiance = Nw(z) * (1 - exp[-c r - K (zt - z)])
    direct        = Lt * exp(-c r)

with Nw(z) the radiance of open water seen from the observer along this
line of sight, and K = -d ln Nw / dz along it, positive when that
radiance falls with depth, as it does looking up or down in daylight.
This is eq. (12) corrected, with K r cos(theta) replaced by the change
of ln Nw between the two ends; it follows from eqs. (8)-(10) alone.
Looking down (zt > z) the contrast falls faster than exp(-c r), looking
up more slowly, as Duntley's Fig. 29 and text describe. A horizontal
line (zt = z) gives `Scene.observe` exactly.

**The method.** `Scene.observe_slant(reflectance, distance_m, *,
target_depth_m, kd, water_radiance, radiance_attenuation,
face_irradiance_ratio)`, returning an `Observation`:

- The observer is at the scene's `depth_m`; a scene without one raises
  `MissingQuantityError`. `target_depth_m` not negative; `distance_m`
  not less than the difference of the depths, which is refused.
- `water_radiance`, Nw(z), has no default. For a horizontal line it is
  B_inf; `veiling_radiance_estimate` is for that case and the
  docstring says it is not for a slanted one.
- `radiance_attenuation`, K, has no default (the user's choice). It is
  not Kd: it belongs to one direction and depends on the light field;
  only in the asymptotic field is it the same in every direction
  (p. 231). A number or an array on the wavelengths.
- The target is lit by Ed(zt) = Ed(z) exp(-Kd (zt - z)), with `kd` as
  `Scene.at_depth` takes it (a Water carrying Kd, or an array; not a
  Descent, which starts at the surface). The user's choice.
- `Observation.transmittance` is exp(-c r) and `veiling` the path
  radiance above, so `Observation.contrast` gives eqs. (13)-(15) with
  no change.
- Uniform water between the two depths, as for the horizontal path.

**Not done here.** K varying along the path (Preisendorfer's integral,
p. 230); a target's illumination other than by exponential Kd; anything
about the surface or a window ([n(z)/n(zt)]^2, p. 229, is 1 underwater).

**Checks.** Planned before the code:

- zt = z gives `observe` to the last bit.
- A target that is the water (Lt = Nw(zt)) reads Nw(z) at the observer.
- Eq. (13), eq. (14) and eq. (15)/(16) through `Observation.contrast`,
  with K (zt - z) = -K' r cos(theta) written out.
- Looking down loses contrast faster than horizontally, looking up
  more slowly.
- Refusals: no depth on the scene, r < |zt - z|, negative depths,
  missing or negative inputs, K not finite.

**Version.** A new method on `Scene`, no new top-level name: 1.9.0.
DATA.md gains a section for the source and the two misprints.

## 76. The clear-sky irradiance at the sea surface, Gregg and Carder (1990): the plan

Most examples stand in D65 for the light above the sea, and every
depth calculation starts from a surface spectrum the caller has to find
(NEXT_STEPS section 0b, item 5). Gregg and Carder (1990) give the
direct and diffuse irradiance just above and just below the sea surface
under a cloudless maritime sky, at 1 nm from 350 to 700 nm, with a table
of everything spectral the model needs. Section 48 already used its
diffuse share in `examples/wave_focusing.py`, leaving out the gases and
the sun's spectrum because they cancel in the share. This section ships
the whole model. The user chose the design below on 2026-11-12.

**The source.** Gregg, W. W. and Carder, K. L. (1990), "A simple
spectral solar irradiance model for cloudless maritime atmospheres",
Limnol. Oceanogr. 35(8), 1657-1675, DOI `10.4319/lo.1990.35.8.1657`. A
scan with an OCR text layer, supplied by the user; the equations and
Table 1 were read from the page images at 300 dpi. The PDF's page n is
the journal's page 1656 + n, checked on each page used.

- Eqs. (2)-(7), p. 1660: direct and diffuse (Rayleigh and aerosol)
  irradiance above the surface; the ground-air term (8) is left out by
  the paper itself (p. 1660-1661).
- Eqs. (9)-(11), p. 1660: the same just below the surface, through the
  direct and diffuse surface reflectances.
- Eqs. (12)-(19), p. 1661: the sun's distance, the air masses, Rayleigh,
  ozone, oxygen and water vapour.
- Eqs. (20)-(36), pp. 1664-1666: the Navy aerosol model reduced to a
  Junge distribution, the Angstrom exponent, the optical thickness from
  the visibility, and the aerosol's forward scattering and
  single-scattering albedo.
- Eqs. (37)-(47), pp. 1666-1667: the sea surface's reflectance, specular
  and foam, for the direct and the diffuse light.
- Table 1, pp. 1662-1663: H0, the mean extraterrestrial irradiance (W
  m-2 nm-1), and the ozone, water vapour and oxygen absorption
  coefficients (cm-1), at every nm from 350 to 700. Water vapour and
  oxygen are printed from 560 nm; below that the paper has none.

**Table 1, transcribed.** 351 rows, as printed, to
`jerlov/data/gregg1990_table1.csv` by `tools/build_gregg1990.py`, every
value read against the page images. The OCR layer misreads four oxygen
entries (676, 677, 681 and 685 nm), which the page prints as 0.000, and
splits 689 nm across two lines. Water vapour and oxygen below 560 nm are
written as 0, stated in the file's note, since the paper prints nothing
there and its eqs. (18) and (19) give a transmittance of 1 for a zero
coefficient.

Checked before writing: 351 consecutive wavelengths; every coefficient
not negative; H0 averaged over 11 nm against Bird and Riordan's (1984)
Table 2-1 (SERI/TR-215-2436, the same Neckel and Labs revised spectrum
in 122 bands), within 5 percent at each of their wavelengths from 350 to
690 nm (it is within 1.5 percent except at 350 nm, the edge, and 430 nm,
the G band).

**The misprint in eq. (44).** The Fresnel reflectance is printed as
1/2 [1/2 sin2(theta - theta_r) / sin2(theta + theta_r) + tan2(...) /
tan2(...)], with a second 1/2 inside the bracket. As printed it gives
0.0159 at normal incidence, where Fresnel's law gives ((n-1)/(n+1))^2 =
0.0212 for n = 1.341, and 0.0143 at 40 degrees, where eq. (46) takes
over at 0.0253; without the inner 1/2 it gives 0.0254 there. The
package uses Fresnel's law without it.

**The function.** `gregg1990_irradiance(wavelength_nm, /, *,
sun_zenith_deg, day_of_year, pressure_hpa, air_mass_type,
relative_humidity, precipitable_water_cm, wind_speed_24h,
wind_speed, ozone_du, visibility_km=None,
aerosol_optical_thickness_550=None)`, returning a `SurfaceIrradiance`
with the direct and diffuse irradiance just above and just below the
surface, in W m-2 nm-1, the Angstrom exponent and the aerosol optical
thickness at each wavelength.

- **No input has a default** (the user's choice). Exactly one of the
  visibility and the aerosol optical thickness at 550 nm (the user's
  choice): the paper uses the visibility, tau(550) = 3.91 / V with a 1
  km scale height (eqs. 28, 29); a measured tau(550) replaces that step
  and nothing else.
- Wavelengths: whole nanometres from 350 to 700, the rows of Table 1.
  Anything else is refused rather than interpolated, so that no
  absorption coefficient is invented; the caller can interpolate the
  result.
- No ozone climatology (Van Heuklon 1979) and no sun position from
  place and time: both are the caller's.
- Refused: a sun at or below the horizon, relative humidity of 100
  percent or more (eq. 24 divides by zero there), air-mass type outside
  1-10, negative amounts, NaN.
- The ranges the paper's observations covered (Table 2, p. 1667) are in
  the docstring; outside them nothing warns, as the paper states no
  limit of validity.

**Checks.** Planned before the code:

- Table 5 (p. 1670), at its standard conditions (sun at 60 degrees,
  1013.25 hPa, AM 1, RH 80, WV 1.5, WM 3, W 5, V 10 km, 300 DU): the
  share of diffuse light in the global irradiance above the surface,
  56 percent, and at both ends of each of the eight ranges (sixteen
  values, 34 to 79 percent), to the printed whole percent. The rms and
  largest deviations in the same table are checked for their sign, for
  the wavelength of the largest within 10 nm and their size within 25
  percent; the paper does not define its rms closely enough to do more
  (a prototype matches the shares exactly and the deviations to 0.1 to
  3 points).
- Table 4 (p. 1669): V = 16 km with AM = 10, and V = 8 km with AM = 1,
  at 60 degrees with the other conditions as in Table 5: direct and
  diffuse 59:41 and 37:63, the Angstrom exponent 1.2 and 0.2, and the
  global irradiance over 350-700 nm about 2 W m-2 lower in the second.
- Eq. (44) at normal incidence gives ((n-1)/(n+1))^2; the direct
  reflectance is continuous at 40 degrees to within the paper's own
  rounding (0.0254 against 0.0253); foam reflectance at 20 m/s about 2.3
  percent, as Fig. 2 shows.
- The equations written out in a test at one set of conditions.

**Not done here.** Clouds; the ground-air multiple reflections
(dropped by the paper); the radiance distribution of the sky; changing
`wave_focusing.py`, whose share of the sky section 48 already checked.

**Version.** New public names: 1.10.0. DATA.md gains a section for the
source, the transcription and the misprint.

**Changed after the first run of the tests.** The plan checks the
wavelength of Table 5's largest deviation within 10 nm for all eight
inputs. For the 24 h mean wind that failed: the paper prints 358 nm and
the model's largest is at 381 nm. The deviation lies between 0.15 and
0.27 percent at every wavelength, and at 358 nm it is 0.261 against the
largest, 0.269, so where its largest falls is not a property of the
model worth checking. Its wavelength is
no longer checked; its sign and size still are, and pass. The other
seven inputs pass as planned.

## 77. An example: the clear sky against D65

Twelve examples stand D65 in for the light above the sea, because until
1.10.0 there was nothing better to hand. `gregg1990_irradiance` (section
76) gives a modelled spectrum for a stated sun and sky. The user asked
(2026-11-12) for an example that compares the two rather than one that
swaps one for the other, so that the reader sees how much the choice
matters and where.

**`examples/sunlight_and_d65.py`.** One atmosphere, stated at the top and
printed: Gregg and Carder's Table 5 standard conditions (1013.25 hPa,
air mass type 1, 80 percent humidity, 1.5 cm of water, winds of 3 and 5
m/s, 300 DU) with a visibility of 10 km, on 21 June (day 172), and the
sun at 0, 30, 60 and 80 degrees from the zenith. Visibilities of 5 and 25
km, the ends of Table 5's range, where the visibility is the question.
Five parts:

1. **The shape.** D65 and each sky, scaled to the same energy over
   400-700 nm. The ratio of 450 to 650 nm (D65 1.46; the model's skies
   1.15 to 1.30 for the sun up to 60 degrees, so redder than D65, and
   bluer again as the sun nears the horizon and the sky's light takes
   over), and the CIE 1931 chromaticity. The model stops at 700 nm and
   the colour matching functions go on to 830, so every chromaticity,
   D65's included, is computed over 350-700 nm, and the example prints
   how far that moves D65's own (x by 0.0002) and the coverage the
   package's warning reports.
2. **The level.** PAR above the sea in W m-2 for each sun and
   visibility. D65 has no level; any absolute quantity needs a sky.
3. **The 1 percent depth of PAR**, with `par_profile` and Jerlov's
   (1976) Kd, below D65 and below each sky (`.below`, through the
   surface). It is a ratio, so only the shape matters. The prototype
   finds the model's skies put it up to about 3 m shallower in IB and
   within a few tenths of a metre in the coastal types.
4. **A white card at depth** in Jerlov III, as a camera white-balanced
   to D65 in air records it, lit by D65 and by each sky. The prototype
   finds the blue channel differs by up to about 7 percent of its
   value, the green by about 1.
5. **D0 and Kd.** The share of direct light just below the surface at
   490 nm, from the model, as Gordon's (1989) f; `gordon1989_d0` with it
   for each sun; and `gordon1989_kd` carrying Jerlov II's Kd(490) from a
   sun at 30 degrees to the others. The example says plainly that
   Jerlov's tables do not record the sun they were measured under, so
   30 degrees is an assumption made to show the size of the effect, not
   a property of the table.

**What it does not claim.** The model is one cloudless maritime sky; real
skies have clouds and other aerosols. Nothing here says D65 is wrong for
the examples that use it: the point is the size of the difference, which
part 3 and part 4 put in the reader's own units.

**Checks.** `tests/test_quoted_figures.py` recomputes every figure the
examples README quotes for it, runs it with `ProvenanceWarning` as an
error except where it reports a warning on purpose (the coverage), and
checks that the 1 percent depths are a function of the shape only
(scaling a sky by 3 changes nothing).

**Version.** An example only, nothing in the API: 1.10.1.

**Differences from the plan, noted after the example was written.**
The green channel in part 4 differs by up to 2 percent, not "about 1"
(the prototype's 1.4 rounded the other way). The warnings the example
reports are the coverage of the colour matching functions and, from
10 m, the sRGB gamut; and in part 5 the `ProvenanceWarning` that
`gordon1989_d0` gives above 60 degrees is silenced for the 80 degree
row, which the example labels as the formula's rather than a
measurement's. Everything else is as planned.

## 78. An example: looking up and looking down

`Scene.observe_slant` (section 75) takes the radiance of the water along
the line of sight, Nw, and how fast it falls with depth, K; neither has a
default. The package already ships a measurement of both: Tyler's (1958)
radiance distribution in Lake Pend Oreille (DATA.md section 23), at seven
depths and every direction, with the lake's beam attenuation. It is also
the lake whose measurements Duntley (1963) draws on. The user chose this
example on 2026-11-12, after section 77's, in the same release.

**`examples/looking_up_and_down.py`.** An observer at 41.3 m, one of
Tyler's depths, chosen so that the targets at the depths above (29.0 and
16.6 m) and below (53.7 and 66.1 m) lie at nearly the same distances,
12.3 to 12.4 m and 24.7 to 24.8 m. Directions: straight up (tilt 0),
40 degrees from it, horizontal, 40 degrees from straight down (tilt 140)
and straight down, at an azimuth of 80 degrees from the sun so that no
cell near the sun's direction is used. Along a tilted line the distance
to a target at another of Tyler's depths is the difference of the depths
over the cosine of the tilt.

- **Nw and K from the tables, not fitted.** Nw is Tyler's radiance at the
  observer in that direction; K over each path is ln(Nw(z) / Nw(zt)) / (zt
  - z), from his values at the two ends, so `observe_slant` reproduces
  the measured background radiance at the observer exactly. A table of K
  by direction and depth shows Duntley's statement (p. 231) that in the
  asymptotic light field K is the same in every direction: near the
  surface it differs by direction by a factor of about two, at depth the
  directions agree within about a tenth.
- **The target** is black, so its inherent contrast against the water
  behind it is -1 and its lighting does not enter; `kd` is still required
  and is given as 0, with a comment saying it cannot matter here. The
  contrast left at the observer is `Observation.contrast` against the
  water's own radiance at the target's depth (Duntley's eq. 15).
- **The water.** `Scene` needs a and b; only c = a + b enters a black
  target's contrast and the path. Tyler gives c (0.396 1/m at the
  surface, p. 8) and no split, so the example passes a = c and b = 0 and
  says that the split is not used. One wavelength, 488 nm, the middle of
  Tyler's band (430-546 nm); the band is broad and the example says so.
- **A yardstick.** The distance at which the contrast falls to 2 percent
  of its start, from Duntley's eq. (16) with K at the observer held
  constant, beside the horizontal 3.91 / c. A yardstick, not a claim about
  what an eye or a camera can see.
- **The misprint**, in one line: Duntley's eq. (12) as printed would make
  the open water, looked at upward over 12.3 m, read a stated factor away
  from Tyler's measured value, and the corrected form reads it exactly.

Tyler's tables at 4.24 to 29.0 m carry suspect cells in the sun's
direction, and loading them warns; the example catches those warnings,
reports them, and uses none of those cells.

**Checks.** The quoted figures in `examples/README.md` are recomputed;
the background radiance at the observer equals Tyler's to 1e-12; the
horizontal line gives exp(-c r); looking up the contrast exceeds the
horizontal's, looking down it falls short, at both distances.

**Version.** Part of 1.10.1, with section 77's example; nothing in the
API.

**Differences from the plan, noted after the example was written.** The
plan expected Tyler's K to agree across directions "within about a
tenth" at depth. From 16.6 to 53.7 m it agrees within 12 percent; in the
deepest interval, 53.7 to 66.1 m, the directions part again by 22
percent, and the example says so rather than choosing the interval that
agrees. The first draft of part 4 wrote the corrected eq. (12) with a
sign wrong inside the bracket and read 1452 for Tyler's 1380; caught by
the plan's own check that the corrected form gives the measurement, and
fixed before anything was committed. The tilted lines reach the same
target depths at 16.1 to 32.4 m.

## 79. The ocean colour example, part 7: the reflectance by geometry, and Raman scattering

Two relations added since `ocean_colour_and_secchi.py` was written are
used by no example: `lee2011_rrs` (section 73), the reflectance with
water and particles apart at the seven geometries Lee et al. (2011)
print, and `lee2013_raman_correction` (section 71). The user chose
(2026-11-12) to add them to that example as a seventh part, in the same
release as sections 77 and 78.

**Part 7.** For IB, II, III and 1C, with Solonenko and Mobley's a and b
and the particles' backscatter ratio of Hydrolight's own phase function
(0.0183), as in parts 1 and 2:

- **By geometry.** At the six MODIS bands of Lee et al.'s (2013) Table 2
  (412 to 667 nm; a and b interpolated linearly from Solonenko and
  Mobley's 25 nm grid, as the package does), Rrs by Lee et al. (2011) at
  each printed geometry, against the nadir one, and the nadir one against
  Gordon et al.'s (1988) reflectance taken above the surface as part 2
  takes it. The prototype finds the off-nadir geometries up to about 9
  percent above nadir, and nadir up to about 21 percent away from Gordon
  et al.'s.
- **Raman.** Lee et al.'s (2013) RF on the same reflectance. RF is
  defined on a measured reflectance, which contains Raman scattering;
  these are elastic, so the example presents RF as the size of the share
  a measured spectrum would carry, not as a correction of these. The
  prototype finds 2 to 11 percent, largest at 667 nm in IB.
- **The Secchi depth**, by Lee et al. (2015) on part 2's grid, from Lee
  et al.'s (2011) nadir reflectance against Gordon et al.'s, with part
  1's Kd: how much the choice of reflectance model moves it.

**Checks.** The figures quoted in `examples/README.md` for part 7 are
recomputed; the example still runs with `ProvenanceWarning` as an error
outside what it reports; and the nadir reflectance at one band is
written out from Table 2's coefficients.

**Version.** Part of 1.10.1, with sections 77 and 78.

**Differences from the plan, noted after the part was written.** The
plan calls RF a "share"; Lee et al.'s (2013) RF is the Raman part
relative to the elastic part, Rrs_T = Rrs (1 + RF), and the example and
the README say so. Everything else is as planned: off nadir up to 9
percent above nadir, nadir up to 21 percent from Gordon et al., RF 2 to
11 percent, and the Secchi depth moving by at most 2.4 percent.

**Changed after the first full run of the tests.** A test that every
warning the example raises is one it reports failed: `lee2011_rrs` warns
that Jerlov III, with Solonenko and Mobley's a and b, has bb/(a + bb)
above 0.37 at 412, 443 and 488 nm (and at 425-500 nm on part 2's grid),
outside the range Lee et al. fitted to. The plan's "up to about 9" and
"up to about 21 percent" come partly from those bands. The example now
says which bands lie outside, gives the figures within the range (8 and
14 percent) and with the rest (9 and 21), notes that III's Secchi depth
by Lee et al. (2011) rests partly on them, and reports the warning; the
test accepts that warning only when the example reports bands outside.

## 80. A slanted line that the inputs cannot describe, and a source distribution that carries what its tests read (1.10.2)

A review of the whole package at 1.10.1, asked for by the user on
2026-11-12, found two defects. This section is the plan, committed before
the code.

**1. `Scene.observe_slant` returns a negative path radiance.** Section 75
writes the path radiance as

    veiling = Nw * (1 - exp(-c r - K (zt - z)))

and refuses a negative `Nw` and a negative `K`, but not the combination
that makes the bracket negative: looking up (`zt < z`) with
`K (z - zt) > c r`. Jerlov IB from Solonenko and Mobley has c of about
0.09 1/m; straight up over 5 m with K = 0.15 1/m the call returns a
veiling of -0.34 Nw and a `veiling_fraction` of 1.6, with no warning.
Section 75 did not consider the case.

The inputs then contradict each other, and that can be said from the
formula alone. `K` says the water's radiance along the line at the
target's depth is `Nw exp(K (z - zt))`. A target that is that water,
seen through `exp(-c r)`, must read as `Nw` at the observer (the check
section 75 rests on, Duntley's eq. 9); with `K (z - zt) > c r` its
attenuated radiance alone already exceeds `Nw`, and the path would have
to remove light to make up the difference. No path radiance does that.
Either K is too large for this water or c too small.

- **The change.** `observe_slant` raises `ValueError` where
  `c r + K (zt - z)` is negative at any wavelength, naming the first
  wavelengths, as a negative coefficient is refused (section 60). Zero is
  allowed: the path then adds nothing. NaN in c or K, a gap, passes and
  gives NaN as before. Because `distance_m` may fall short of the
  difference of the depths by a part in 1e12 (section 75's tolerance on
  the geometry), the test is against `-1e-9 c r`, not against zero.
- **Not a warning.** A negative radiance is not a doubtful value; it is
  not a radiance. The package refuses a negative Kd and a negative c for
  the same reason.
- **Compatibility.** A call that returned a negative radiance now
  raises. Section 61 promises the exceptions of calls that worked; this
  one returned something that cannot be, as the calls section 60 closed
  did, and the CHANGELOG says so under Fixed. No call whose result was
  not negative changes, bit for bit: the horizontal case and the tests of
  section 75 are run unchanged.
- **Checks.** The example above is refused; K (z - zt) = c r exactly is
  accepted and gives a veiling of 0; looking down is never refused for
  it; one wavelength over the limit among several is named; NaN passes;
  `examples/looking_up_and_down.py` and the README's call still run.

**2. The source distribution cannot run its own tests.** The sdist on
PyPI holds `tests/*.py`, which setuptools adds by itself, but not
`tests/data/`, so `test_qaa.py`, `test_raman.py` and
`test_pure_water_table.py` fail there (2 failed, 12 errors, unpacking
1.10.1's sdist). It also lacks `DATA.md` and `DECISIONS.md`, which the
package's own warnings and docstrings send the reader to, the CHANGELOG,
`tools/` (the record of how each table was made), `examples/` and the
rest of what the tests read once they find a `pyproject.toml` beside
them and take the directory for a source tree. `publish.yml` tests the
wheel with the repository's tests, so nothing noticed. Whoever packages
from the sdist, or reads it as the archived source, gets less than the
repository and a failing suite.

- **The change.** A `MANIFEST.in` that puts every tracked file in the
  sdist: the top-level documents, `.zenodo.json`, `.github/`, `docs/`,
  `examples/`, `tests/` with its data, `tools/`, and `sources/README.md`.
  The wheel does not change: it is built from `jerlov/` and its tables
  alone, and the build is checked for that.
- **The guard.** `publish.yml` gains a step, before anything is
  uploaded, that fails if a file `git ls-files` names is missing from
  the sdist. A test keeps the step in the workflow, as one does for the
  wheel's tables. Building an sdist inside the test suite needs the
  network and a build backend, so the suite does not do it.
- **Checks, by hand before the release.** The sdist built from this
  tree holds every tracked file; unpacked, with that tree on the path,
  its whole test suite passes; the wheel's file list is the same as
  1.10.1's.

**Version.** 1.10.2: two fixes, no new name, no shipped value changed.
The other findings of the review are recorded outside the repository for
later versions.

**Differences from the plan, noted after the code was written.** Inside
the tolerance the bracket `1 - exp(-c r - K (zt - z))` can still be a
rounding error below zero (about -4e-13 with K = c and the rise a few
parts in 1e12 over the distance), so it is taken as zero there:
`max(bracket, 0)`. A bracket that is not negative, or is NaN, is
unchanged. The publish step counts tracked files against the sdist's
members with the top directory removed; the sdist also holds
`setup.cfg` and `jerlov.egg-info/`, which setuptools writes.

## 81. The rest of the review of 1.10.1: documents, results that copy and compare, inputs that cannot be (1.10.3)

Section 80 fixed the two defects of the review and left thirteen findings.
The user asked on 2026-11-13 for all of them, as 1.10.3. This is the
plan, committed before the code. No shipped value changes, and no name is
added or removed.

**Documents (no behaviour changes).**

- DATA.md's table of files lacks `gregg1990_table1.csv`, added in 1.10.0;
  the test only looked for the name anywhere in the file. The row goes in,
  and the test becomes: every shipped table has a row, with the number of
  rows it has.
- DATA.md's table of statuses lacks nine values the shipped tables use:
  `transcribed`, `identity`, `second_highest`, `undeclared`, `included`,
  `excluded_sparse`, `not_a_water_type`, `other_definition` and
  `above_axis`. Each gets a row saying what its build script means by it,
  and a test keeps every status of every shipped table in that table.
  These are statuses of rows that are not spectra a `Water` carries, so
  `_data.STATUSES`, what a caller's own flags may be, does not change.
- The README never mentions seven functions of 1.4.0 to 1.8.0:
  `pure_water_absorption_table`, `lee2013_raman_correction`,
  `bricaud1995_aph`, `morel2001_bbp`, `lee2011_rrs`, `gordon1989_d0` and
  `gordon1989_kd`. They go into its two sections of entry points. Its
  example for the quasi-analytical algorithm uses the name `bbw` for a
  number and then for an array; the array gets its own name. A test checks
  that every `jerlov.<name>` the README writes exists. It does not run the
  README's code, whose inputs are the reader's.
- Docstrings that later versions left behind: `Scene`'s `depth_m` ("not
  used", but `observe_slant` uses it), `Observation.veiling` and
  `contrast` (horizontal only), the head of `ocean_colour.py` ("four
  relations", "the inverse is not here"), and the `pure_water` of both
  QAA functions, which do not name `pure_water_absorption_table`.
  `descend` gains the `KeyError` it raises when `source` lacks a type the
  profile passes through.
- The README says every example ends with its assumptions.
  `sources_disagree.py` does not; it gets the closing list the others
  have. `.gitignore` names `.DS_Store` twice. The Zenodo description joins
  its list of defects with two "and"s.

**Results that compare and copy.**

- Five result types are dataclasses with the generated `==`:
  `Backscattering`, `AttenuationCoefficients`, `QAAResult`,
  `RamanCorrection` and `SurfaceIrradiance`. Two equal results made
  separately raise NumPy's "truth value of an array is ambiguous", and
  `hash` fails on an array. The other result types switch `==` off, but
  a `Backscattering` of numbers, or a `SurfaceIrradiance` at one
  wavelength, compares by value today, and switching it off would turn
  that `True` into `False`. So these five compare field by field with
  `numpy.array_equal`, NaN equal to NaN, and hash to match: what worked
  keeps its answer, and what raised gets one. `QAAResult` and
  `RamanCorrection` get a short `repr`; the generated one prints every
  array.
- `gregg1990_irradiance`, `qaa_v6` and `qaa_ioccg2006` return the
  caller's own wavelength array, against the rule that what is received
  is copied; they copy. `Observation` and `AttenuationCoefficients` hold
  the `Scene`'s wavelength array itself; they get copies, and the
  `Scene`'s own is made read-only, since c was evaluated on it once and a
  change would leave the two out of step. `Scene.downwelling` stays
  writable: nothing is derived from it ahead of time.
- `ParProfile` cannot be pickled, so cannot go to another process: its
  optical depth is a function defined inside `par_profile`. The functions
  become small classes holding the same arrays. Every number must come
  out bit for bit as before.

**Inputs that cannot be.** The package's rule is that NaN marks a gap and
infinity is refused. These did not follow it, or took something else no
measurement can be. Each now raises `ValueError`:

- `Water`: an infinite a, b, Kd or uncertainty. (A negative one still
  warns and is kept, section 60: a corrected measurement can be slightly
  negative; none is infinite.)
- `Scene`, `Scene.at_depth`, `veiling_radiance_estimate`: an infinite
  downwelling irradiance. `observe`, `observe_slant`,
  `attenuation_coefficients`: an infinite veiling or water radiance.
- `Observation.contrast`: a background that is negative, infinite, or of
  a shape that is neither a number nor the wavelengths'.
- `kd_spectrum`: an infinite or negative Kd. A Kd below pure sea water's
  still only warns, as Jerlov's own type I is.
- `b_from_c`: an infinite c, and a `bw` or `cw` that is infinite or
  negative.
- `bb_from_vsf`: an infinite beta. `pure_water_vsf`: an angle that is NaN,
  infinite or outside 0 to 180 degrees.
- `xyz_to_srgb`, `integrate_response`: infinity in the XYZ, the spectrum
  or the response. NaN in a spectrum still gives NaN, a gap, and the
  docstrings of `integrate_response` and `spectrum_to_srgb` say so.

As in sections 60 and 80, a call that returned infinity, NaN from
infinity, or a negative radiance now raises; no call with finite,
possible inputs changes.

**Exceptions that say what was wrong.**

- `gregg1990_irradiance` raises `TypeError` both when neither of
  `visibility_km` and `aerosol_optical_thickness_550` is given and when
  both are. The package's pattern (sections 61 and 69) is
  `MissingQuantityError` for the first and `ValueError` for the second,
  and it follows it now. Section 69 already holds that a different
  exception from a call that failed anyway is not a breaking change.
- A number given as text reached `numpy.isfinite` and raised its
  `TypeError` in `gregg1990_irradiance`, the chlorophyll of the three
  case 1 functions, and `visual_pigment_template`'s `lambda_max`; these
  raise the `ValueError` the same functions raise for any other bad
  value. `tyler1958_radiance("abc")` raises the `KeyError` of an unknown
  depth. `ScatteringFunction.vsf_at` with a 2-D array of angles raised
  "truth value of an array is ambiguous"; it says a number or a 1-D array
  is wanted, as `Water` does.

**Packaging.** Python 3.14 joins the CI matrix and the classifiers, which
a test keeps equal; the suite passes on 3.14.6 with NumPy 2.5.

**Tidying.** `Scene.observe` and `observe_slant` check the target with the
same helper; `lee2013_raman_correction` and the QAA functions check
wavelengths, Rrs and bands with the same helpers. Messages and results do
not change.

**Checks.** A test for each refusal and each exception above; the two
DATA.md tables; the README's names; equality, hashing and `repr` of the
five types; copies not shared; a `ParProfile` pickled and read back gives
the same `par`, depths, bounds and spectrum; every example's output
compared with 1.10.2's, expected identical apart from the banner and the
new closing list of `sources_disagree.py`.

**Version.** 1.10.3. The user chose a patch version for it; the CHANGELOG
lists every call that now raises under Fixed.

**Differences from the plan, noted after the code was written.**

- `Scene.at_depth` also refuses a negative surface irradiance itself.
  It used to pass it on, and `Scene` refused the product; the exception
  is the same `ValueError`, raised one step sooner with the check for
  infinity.
- The README test checks more than that each `jerlov.<name>` exists: the
  name must be in `jerlov.__all__`, and the seven functions must be
  among them.
- A test not in the plan holds every example to having its section of
  assumptions, under one of the four headings the examples use, since
  the README's sentence about them had been untrue with nothing to
  notice.
- The equality treats two fields as the same when both are NaN, for a
  number as for an array, so that a result is never unequal to a result
  made the same way; none of the five types has a field that is a single
  NaN today.
- The output of the twenty examples that run in under a few minutes was
  compared with 1.10.2's line by line: the banner's version differs in
  each, and `sources_disagree.py` has its new closing list. Nothing else.

## 82. Coefficients for renderers: RGB, a Henyey-Greenstein g, and spectra (1.11.0): the plan

People who render water, for film, games or simulation, need an
absorption and a scattering coefficient and a phase function, and
commonly pick them by eye (NEXT_STEPS section 0, item 6). The package
holds sourced values for all three. This section hands them over in the
forms renderers take, without solving the radiative transfer equation
(sections 12 and 38): the renderer does the light, the package says
where the numbers came from and how far a renderer's simplification
moves them. The user chose the design below on 2026-11-14.

**Three forms, in a new module `jerlov/rendering.py`.**

1. `rgb_attenuation(water, /, *, colour_space, illuminant,
   distance_range_m)`, returning an `RgbAttenuation`: one extinction,
   absorption and scattering coefficient per channel of a linear RGB
   space, for renderers that work in RGB (Blender, Arnold, RenderMan,
   Unreal, Unity, Mitsuba and pbrt in their RGB modes).
2. `henyey_greenstein_fit(scattering, /, *, method)`, returning a
   `HenyeyGreensteinFit`: the asymmetry parameter g of a
   Henyey-Greenstein phase function for one of Petzold's stations, the
   only phase function most renderers offer.
3. `spectral_coefficients(water, /, *, range_nm)`, returning a
   `SpectralCoefficients`: a, b and c at the water's own wavelengths, for
   spectral renderers (Mitsuba 3, pbrt-v4), with no RGB step to lose.

Each result has `as_dict()`, plain lists, strings and numbers ready for
`json.dump`, carrying units, the source's citation and what was assumed.
No file format of any one renderer is written by the package; the
example does that. New public names: these three functions, their three
result types and `RGB_COLOUR_SPACES`, 108 in all.

**Why RGB is not a sampling of the spectrum.** A renderer in RGB
attenuates each channel as exp(-sigma_k r). The light that has crossed r
metres of water has the spectrum S(lambda) exp(-c(lambda) r), and its
channel k in a linear RGB space is R_k(r) = M_k . XYZ[S exp(-c r)], with
M the space's XYZ-to-RGB matrix. The channel's transmittance T_k(r) =
R_k(r) / R_k(0) is not one exponential, because the spectrum inside a
channel is attenuated unevenly, and it depends on the light S that
enters the water. So:

- **The illuminant has no default.** It is passed as `(wavelengths,
  power)`, as `jerlov.d65()` returns it; above the sea D65 is one
  choice, `gregg1990_irradiance` another, and under water the light at
  that depth. Its RGB in the chosen space is returned, so the light in
  the scene can be set to match.
- **The distances have no default.** sigma_k is fitted over the caller's
  `(near, far)` in metres, by least squares in ln T_k at 201 evenly
  spaced distances, through T = 1 at r = 0 as the renderer's model is.
  The result carries the fitted range and the largest relative error
  |exp(-sigma_k r) / T_k(r) - 1| over it, per channel.
- **The colour space has no default.** One of `RGB_COLOUR_SPACES`:
  `"linear_srgb"` (IEC 61966-2-1, the primaries the package already
  has), `"acescg"` (the AP1 primaries and the ACES white, x = 0.32168, y
  = 0.33767, from the Academy's ACEScg specification, read on
  docs.acescentral.com), `"rec2020"` (Rec. ITU-R BT.2020-2 (10/2015),
  Table 3, p. 3). The matrix is derived from the primaries, as for sRGB.
  No chromatic adaptation is made: a ratio within one channel needs
  none, and the illuminant's own RGB tells the caller what white it is.
- **A channel that turns negative is refused.** Clear water leaves a
  blue-green light that lies outside the sRGB gamut after a few metres,
  and the red channel, whose matching function is negative in the
  blue-green, then goes below zero (the user chose to refuse,
  2026-11-14). The `ValueError` gives the channel and the largest
  distance at which every channel is still positive; a narrower range
  or a wider space is the caller's remedy. A first look, with D65,
  Williamson & Hollins IB, linear sRGB: the red channel's T reaches
  -0.013 within 20 m. ACEScg and Rec. 2020 keep it positive there.
- **Absorption and scattering.** sigma_t is fitted from c, sigma_a from
  a in the same way, and sigma_s = sigma_t - sigma_a, so that the three
  add up as a renderer assumes; the albedo is sigma_s / sigma_t. A
  negative sigma_s is refused. **Rejected:** fitting b on its own, since
  sigma_a + sigma_s would then not equal sigma_t.
- **Everything else is as elsewhere.** The spectra are integrated on 1
  nm steps where the water, the illuminant and the CIE 1931 observer
  overlap, through `integrate_response`, so a water that does not span
  the observer warns with `CoverageWarning`; flagged values warn with
  `ProvenanceWarning` through `Water.a` and `Water.c`; a gap (NaN) in a
  or c inside that overlap is refused, since no colour can be formed
  across it; an illuminant with no power in a channel is refused.

A first look at how far one exponential is from the truth, D65, 0.5 to
10 m: in ACEScg the red channel is off by up to 8 or 9 percent in every
Williamson & Hollins type, green and blue by 0.1 to 8 percent. The
result says so per channel rather than the docstring in general.

**The Henyey-Greenstein g.** HG is the phase function almost every
renderer has (Mitsuba's `hg`, pbrt-v4's homogeneous medium's `g`,
Blender's anisotropy), and it fits ocean water badly: at small angles
it falls short of Petzold's measurements by a factor of up to about
140 when g matches the mean cosine, 310 when it matches B/S. Which property it is made to match is a choice, so `method` has no
default (the user's choice):

- `"backscatter_ratio"`: g such that HG scatters the station's B/S, as
  printed, beyond 90 degrees: B(g) = (1 - g) / (2 g) [(1 + g) /
  sqrt(1 + g^2) - 1], solved by bisection. A first look gives g = 0.822
  (AUTEC 8) to 0.941 (HAOCE 11).
- `"mean_cosine"`: g equal to the station's mean cosine, 2 pi times the
  integral of the phase function times cos(theta) sin(theta), the vsf
  interpolated in log-log as `vsf_at` does, plus the share of s below
  0.1 degree at a cosine of 1. That share, 3.4 to 14.5 percent of s, is
  the report's power-law extension at every station and enters the mean
  cosine at full weight, so this method warns with `ProvenanceWarning`.
  A first look gives 0.877 to 0.954, and an HG backscattering 19 to 35
  percent below the measured B/S.

The result carries the station, 530 nm, the method, g, the HG's B/S
beside the measured one, and ln(p_HG / p) at the report's 55 angles,
the fit's error where it is. `ScatteringFunction.mean_cosine()` is added
for the second method, warning in the same way. Petzold measured one
band in the green, and nothing here gives g a wavelength dependence;
the renderer will apply one g to all wavelengths, and the docstring
says so. The vsf includes pure water, as Petzold measured it.

**The spectra.** `spectral_coefficients` returns a, b and c at the
water's own wavelengths inside `range_nm` (required, inside the water's
range): no resampling, so a spectral renderer interpolates them as it
does its own spectra, and nothing is interpolated here first. Gaps stay
NaN (`None` in `as_dict()`), each value carries its status, flagged
values warn when the result is made, and a water without a or b raises
`MissingQuantityError`.

**The example.** `examples/rendering_export.py`, the twenty-second, for
people who render water: the RGB coefficients of two water types in the
three spaces with their errors, and the refusal in linear sRGB caught
and shown; g by both methods for the eight stations; and the same water
written as a Mitsuba 3 scene's medium (RGB and spectral) and as a
pbrt-v4 `MakeNamedMedium`, printed, not rendered. The file formats are
taken from the two renderers' own documentation; whether the Mitsuba
text loads is checked by hand in a scratchpad environment with Mitsuba
installed, not in CI, which installs NumPy only. A renderer's scene
unit is not a metre unless the caller makes it one; both formats have a
scale for that, and the example says so. Blender's Principled Volume is
included only if its mapping from colours and density to coefficients
can be stated from Blender's own manual or source; otherwise it is left
out and the example says why.

**Checks.** The three matrices against the primaries and whites they
come from (each primary maps to its own unit vector, the white to
(1, 1, 1)), and linear sRGB against the matrix the package already
has. `rgb_attenuation` against a water whose c does not vary with
wavelength (every channel then gives exactly c, with no error) and
against a direct sum over the spectrum for one case; the refusal at
the distance it reports; the coefficients adding up. HG: the closed
form of B(g) against numerical integration; the backscatter method
reproducing each station's B/S; the mean cosine's integral of p sin
reproducing the report's own s within 1 percent, so that the
interpolation is the report's; g = 0 and the warnings. Spectra: values
identical to `Water.a`, `b` and `c` at the same wavelengths;
`as_dict()` through `json.dumps` with `allow_nan=False`. Every input
for NaN, infinity, negatives, the wrong shape and a missing argument.

**Version.** 1.11.0: new public names, nothing changed.

**Differences from the plan, noted after the code was written.**

- The plan's first look at the mean cosine integrated Petzold's samples
  by the trapezoid rule in angle. The package integrates the vsf as a
  power law between the printed angles, as `vsf_at` interpolates it,
  which gives back the printed s within 0.24 percent at every station.
  The mean cosines are then 0.869 to 0.945, not 0.877 to 0.954, and the
  HG matched to them backscatters 5 to 30 percent less than the station,
  not 19 to 35. At 0.1 degree HG falls 58 to 164 times short when matched
  to the mean cosine and 68 to 310 times when matched to B/S.
- **Changed after the first run of the tests.** The refusal of a channel
  that turns negative gave the distance through whichever of c and a
  failed first in the fitted range. For IB in linear sRGB the light
  through a alone turns negative sooner (8.62 m) than through c (9.11 m),
  so a range ending at 9 m, inside the distance reported, was refused
  too. The message now gives the distance up to which every channel
  stays positive through both.
- Mitsuba 3.9.1's spectral variants sample 360 to 830 nm and render NaN
  where a medium's spectrum stops short of either end (DATA.md section
  36), found when the spectral medium was loaded and rendered by hand.
  Williamson & Hollins stop at 800 nm, so the example holds their 800 nm
  values to 830 nm, says so in the files and in its list of
  assumptions, and gives pbrt-v4 the same spectra. The package still
  returns only what the source has.
- The example writes pbrt-v4 a spectral medium only: pbrt-v4 renders
  spectrally and turns RGB into a spectrum, and its RGB spaces do not
  include ACEScg. Mitsuba's RGB variants take linear sRGB, by its
  documentation, so its RGB medium uses that space; its documentation
  asks for RGB values in [0, 1], so sigma_t is divided by its largest
  value, which goes in `scale`.
- Blender is included. Its manual gives the Volume Absorption and Volume
  Scatter nodes as absorption = (1 - Color) x Density and scattering =
  Color x Density, and its working space as Linear Rec. 709 by default
  with Linear Rec. 2020 and ACEScg available; Cycles' source does the
  same. The example gives the node values for ACEScg, and a test turns
  them back into the fitted coefficients. Blender's newer Volume
  Coefficients node, which takes the coefficients themselves, is not
  used, since which release brought it was not established.
- `illuminant_rgb` is scaled so that the illuminant's luminance Y is 1.
  A water or a scattering function of the wrong type raises `TypeError`.
- Found on reading the code back, before the first full run: a channel
  whose matching function is negative where the water absorbs grows as
  the light crosses it, and the fit then gives a negative coefficient a
  renderer cannot take. A sigma_t or sigma_a that is not positive is
  refused, which the plan did not list; a test builds such a water.

## 83. Three examples for people who render water, and the renderers run (1.11.1): the plan

Section 82 gave renderers their coefficients and said what each
simplification costs in the package's own terms: a relative error in a
transmittance, ln(p_HG / p) at Petzold's angles. People who render water
judge in other terms: a colour that looks wrong, a table a game reads
every frame, a glow around the sun. The user asked for examples that use
the new functions (2026-11-14) and chose three, one per reader. They
need nothing beyond NumPy and run in CI like the others. 1.11.1 adds no
public name.

**1. `rgb_versus_spectral.py`, for people who make images.** A few
reflectances seen through water, rendered twice: spectrally, the light
S rho(lambda) exp(-c(lambda) r) taken to XYZ, and as a renderer in RGB
does it, RGB(S rho) exp(-sigma_t r) with `rgb_attenuation`'s
coefficients, taken back to XYZ through the space's matrix. The
difference as a CIE 1976 colour difference, Delta E*ab, for three water
types, the three spaces and distances inside and beyond the fitted
range. Two references are shown, since both are how images are looked
at: one white, the illuminant itself, so that far things are dark and
their difference small; and the white patch at the same distance,
rendered spectrally, as a camera that sets exposure and white balance on
the scene would. The reflectances are invented smooth curves, a grey,
a white and three broad bands, and the example says so; no measured
chart is shipped and none is brought in. A first look: up to Delta E*ab
of about 8 in linear sRGB and 5 in ACEScg at 5 m, with the illuminant as
white. CIEDE2000 is not used: Delta E*ab is a few lines anyone can check
against the CIE's definition, and the point is the size of the
difference between two renderings, not a threshold of perception, which
the example does not claim. It can write the two renderings side by side
as a small PPM image with `--write DIR`, by the standard library.

**2. `water_lookup_tables.py`, for games and real-time rendering.**
Tables of the kind a shader samples each frame (NEXT_STEPS section 0,
item 6 (c), as an example first, before deciding whether it belongs in
the package): for one water type, by depth and by distance along a
horizontal line, the transmittance per RGB channel, from the spectrum as
section 82 defines it, and the path radiance per channel, B_inf (1 -
exp(-c r)) from `Scene.at_depth` and `veiling_radiance_estimate`, taken
to RGB. Every choice that fills them is stated at the top and has no
default in the package: the surface light, the Kd that carries it down,
the particles' backscattering ratio for B_inf, the colour space, the
grid. The tables are written as CSV, and as PPM images, with `--write
DIR`. The example says what the tables leave out: a slanted line, the
sun's direction, anything but single scattering for B_inf, which the
package calls an order of magnitude.

**3. `phase_function_choice.py`, for simulation.** What choosing HG, and
choosing how to fit it, does to the light a renderer scatters, at
Petzold's eight stations. With the sun in the water at a stated zenith
angle, the single-scattered radiance along a line of sight is
proportional to the phase function at the scattering angle between the
sun's direction and the line of sight; the ratio HG / measured is shown
from looking towards the sun to looking away, for both ways of choosing
g. And the share of the scattered light within 1, 10 and 90 degrees of
the forward direction, measured and HG: the glow around the sun. The
measured shares integrate the vsf between Petzold's angles as a power
law, as section 82 did, in the example's own code from the public
`angles_deg`, `vsf` and `fraction_below_0_1_deg`, and count the report's
extension below 0.1 degree, which the example says.

**The renderers, run.** Section 82's example wrote a pbrt-v4 medium and
Blender's node values without running either. Both are now run by hand
outside CI, in the scratchpad, and DATA.md section 36 says how:

- Blender 5.3.0 (the `bpy` module from PyPI), Cycles on the CPU: a slab
  of water 5 m thick between an orthographic camera and an emitting
  plane hidden from the volume's scattering, absorption alone and
  scattering alone, with volume bounces off. The transmittance read from
  the EXR is to agree with exp(-sigma r) per channel, in ACEScg and in
  Linear Rec. 709. A first run: absorption agrees to 7 digits, and
  scattering within 0.2 percent at 1024 samples, the Monte Carlo's
  noise; but only with Cycles' denoising off, which by default changed
  the values by about 5 percent and made a white emitter read 1.13.
- pbrt-v4, built from its repository on the CPU: the example's spectral
  medium in a slab, the same arrangement, the transmittance compared
  with the spectrum's own.

`rendering_export.py` then says what was run instead of "not run", and
its Blender part mentions the Volume Coefficients node, which Blender
5.3.0 has.

**Checks.** Every number the three examples print is computed, and the
ones the README quotes are recomputed by `test_quoted_figures.py`; each
example's warnings are caught by type and reported, and a test holds
each to reporting only those. For the first, a grey water (c the same
at every wavelength) gives a Delta E of zero at every distance, which
tests the two renderings against each other. For the second, the table
at depth 0 and distance 0 is a transmittance of 1, and the RGB
transmittance at the fitted distances agrees with `rgb_attenuation`'s
own data. For the third, the measured shares reach 1 at 180 degrees to
within the 0.24 percent of section 82, and HG's shares agree with its
closed form.

**Version.** 1.11.1: examples and documents, no change to the package's
code or values.

**Differences from the plan, noted after the code was written.**

- The second example's check against `rgb_attenuation` could not be the
  plan's: the function does not return its transmittances, and its fit
  is made at 201 distances, the table's at 30. The test holds the
  table's transmittance to within the largest error the fit reports
  over the same range, and to 1 at distance 0.
- The second example takes Kd from Jerlov (1976), since Williamson &
  Hollins give none, so its colours are formed over 360-715 nm, where
  Jerlov's Kd ends; beyond lies 0.05 percent of the observer's x-bar.
- The third example's prose originally said the blur of what is seen
  through water lives in the forward cone, and that multiple scattering
  hides part of what a phase function gets wrong; neither is computed
  here, and both were taken out before the commit.
- pbrt-v4 needed its Wayland support turned off to build in the
  container, and its camera medium named before the camera; Blender's
  working space is set by an operator, its property being read-only.

## 84. The RGB transmittance as a table (1.12.0): the plan

Section 82 fitted one exponential per channel and reported how far it is
from the channel's true transmittance. A renderer that reads a table
instead, as games and real-time renderers do (NEXT_STEPS section 0,
item 6 (c)), needs that true transmittance itself, at distances it
chooses, with nothing fitted. `examples/water_lookup_tables.py` (section
83) computed it in the example's own code; the user chose on 2026-11-14
to bring the transmittance into the package and to leave the path
radiance in the example, since the package calls its single-scattering
estimate an order of magnitude and a table would make it look like a
value.

**The function.** `rgb_transmittance(water, distances_m, /, *,
colour_space, illuminant)`, returning an `RgbTransmittance`: for each
distance r, T_k(r) = R_k(S exp(-c r)) / R_k(S), the channel's
transmittance exactly as section 82 defines it, through c. The same
colour spaces, the same illuminant with no default, the same 1 nm grid
where the water, the illuminant and the observer overlap, the same
warnings (`ProvenanceWarning` from the water, `CoverageWarning` from the
observer's coverage).

- `distances_m`: a number or a 1-D array of them, finite and not
  negative, in any order; the result keeps its shape, with a last axis of
  three channels.
- A channel at zero or below at any requested distance is refused, as in
  `rgb_attenuation`, with the distance up to which every channel stays
  positive: a table with a negative transmittance is not one a renderer
  can use, and clipping it would hide that the colour left the space.
- A gap (NaN) in c where the colour is formed, and an illuminant with no
  power in a channel, are refused as there.
- The result carries the colour space, the distances, the
  transmittances, the illuminant's RGB (Y = 1), the wavelength range,
  the water and its source, and `as_dict()` for `json.dump`.
- Depth is not an argument. The light at a depth is the caller's
  illuminant: `Scene.at_depth(...).downwelling`, or a measurement, so
  that how the light got down (which Kd, constant or not) stays the
  caller's choice, as it is for `Scene`.

**Shared code.** `rgb_attenuation` and `rgb_transmittance` compute the
transmittance in one private helper, so the two cannot drift; every
result of `rgb_attenuation` is to stay bit for bit as in 1.11.1, which a
test checks against values recorded before the change.

**The example.** `water_lookup_tables.py` takes its transmittance from
`rgb_transmittance` instead of its own integration; its printed numbers
are to stay as they are, and its path radiance stays its own, with its
caveats.

**Checks.** A grey water gives exp(-c r) in every channel exactly. At
the 201 distances `rgb_attenuation` fits over, the fitted exponential
departs from `rgb_transmittance` by exactly the error `rgb_attenuation`
reports. T is 1 at r = 0. A refusal at the distance reported, and none
just inside it. The shape of the result for a number, a list and a 2-D
array. Every input for NaN, infinity, negatives and a missing argument.

**Version.** 1.12.0: two public names are added, `rgb_transmittance`
and `RgbTransmittance`, 110 in all.

**Differences from the plan, noted after the code was written.**

- T at r = 0 is 1 to rounding, about 2 x 10^-15, not exactly 1: the
  illuminant's R_k(S) is taken once through `integrate_response`, as
  `rgb_attenuation` takes it, and the table by the same sum done another
  way. Taking R_k(S) the table's way would have moved `rgb_attenuation`'s
  results in their last bits, which the plan ruled out; the test allows
  1 x 10^-13.
- A distance at which a channel is refused is the reach through c alone,
  since only c is evaluated: for IB in linear sRGB 9.11 m, where
  `rgb_attenuation`, which also fits a, reports 8.62 m.
- `water_lookup_tables.py` prints and writes the same numbers as in
  1.11.1, compared line by line and cell by cell.
- **Changed after the first run of the tests, on NumPy 1.22.** The test
  compared `rgb_attenuation`'s results with values recorded under NumPy 2
  bit for bit, and under NumPy 1.22 the last bit of some differed. The
  1.11.1 code and the new code were then run under NumPy 1.22 side by
  side and agreed bit for bit, as they had under NumPy 2: the difference
  is NumPy's own rounding, not this change. The test now allows a
  relative 1 x 10^-14 in the coefficients and the illuminant's RGB, and
  an absolute 1 x 10^-14 in the errors, which are differences from 1.

## 85. Measured reflectances of ten materials, and reference images (1.13.0): the plan

NEXT_STEPS section 0, item 6 (d) asks for reference images: how coloured
surfaces look through each water type, at each depth and distance, for
checking a renderer or a photograph against. Every example so far has
used invented reflectances, `synthetic_underwater_images.py` among them,
which says that real work should use measured ones. This section ships
measured ones. The user chose on 2026-11-14 to use measured materials
rather than invented curves, to leave the classic ColorChecker aside
(its spectra are copyrighted; a request for permission is deferred),
and left the choice of materials to this plan.

**The source.** Kokaly, R. F., Clark, R. N., Swayze, G. A., Livo, K. E.,
Hoefen, T. M., Pearson, N. C., Wise, R. A., Benzel, W. M., Lowers, H. A.,
Driscoll, R. L., and Klein, A. J. (2017), USGS Spectral Library Version 7
Data, U.S. Geological Survey data release, DOI `10.5066/F7RR1WDJ`,
marked CC0 1.0; the report is USGS Data Series 1035, DOI
`10.3133/ds1035`. The use constraints in the release's metadata ask that
modifications be described and the USGS be acknowledged; DATA.md does
both. From `ASCIIdata_splib07a.zip`, the spectra as measured (not
resampled), the ASD spectrometer's records ("ASDFRa AREF"): absolute
reflectance, the reflectance relative to a Spectralon panel times the
panel's own (eq. 1, p. 4), at one channel per nm from 350 to 2500 nm,
with a bandpass of 3.4 to 8.7 nm (FWHM) between 350 and 830.

**The ten.** Chosen to span neutral and hue, from materials found in and
around water, none fluorescent (a fluorescent sample's measured
reflectance includes light the lamp made it emit, which water's light
would not): white PVC (GDS338), black ABS pipe (GDS341), light grey road
concrete (GDS375), red and blue nylon fabric (GDS431, GDS433), green
plastic tarp (GDS339), blue-green HDPE (GDS391), and three artists'
pigments, cadmium orange (GDS786), cadmium yellow (GDS788) and cobalt
violet (GDS803). Shipped from 350 to 830 nm, the CIE observer's range
and a little below, as printed, 4810 values; none is deleted in that
range and all lie between 0 and 1.

**The table.** `jerlov/data/usgs2017_reflectance.csv`, written by
`tools/build_usgs2017.py` from the downloaded zip, which checks each
record's header line names the sample, the wavelengths are the ASD's 1
nm channels, no value is the library's deleted-channel marker, and every
value lies in (0, 1). The sample descriptions the release carries as
HTML (1.3 GB with photographs) are behind a download page this container
cannot use, so DATA.md gives each sample's record line and name as the
ASCII file prints them, and says the descriptions were not read.

**The function.** `usgs2017_reflectance(material)`, returning a
`MeasuredReflectance` (the material's key, the library's record number
and name, the wavelengths and reflectances, the citation);
`USGS2017_MATERIALS` lists the ten keys. Reflectance at another
wavelength is the caller's interpolation, as for any spectrum here; the
values are what the library measured with the ASD's bandpass, which is
recorded. Three public names, 113 in all.

**The example.** `examples/reference_images.py`, the twenty-sixth: the
ten materials as a chart, seen through Jerlov IB, III and 1C at 5 and
15 m, at 1, 3, 5 and 10 m, with the direct light from `Scene.at_depth`
and the path radiance from the package's single-scattering estimate,
every choice stated (the surface light, Kd, the face irradiance ratio,
the backscattering ratio), balanced on the downwelling irradiance at
depth. It prints the sRGB values and, with `--write DIR`, writes them
as CSV (linear and encoded) and the charts as PPM images. It says what
the images are not: a photograph, a validated rendering, or a view of
anything but a horizontal line in uniform water.

**Checks.** The CSV against the zip, value by value, in the build
script; the function's values against the CSV; the ten keys; refusal of
an unknown material. In the example, a chart at distance 0 with no path
radiance reproduces each material's colour under the downwelling light,
and a material's colour moves towards the water's as the distance grows.

**Version.** 1.13.0: three public names and one shipped table.

**Differences from the plan, noted after the code was written.**

- The example takes Kd from Jerlov (1976) for each type, as
  `water_lookup_tables.py` does, so its colours are formed over
  360-715 nm, where that Kd ends. Its face irradiance ratio is 0.3, as in
  `fish_colour_differences.py`, and its backscattering ratio that of the
  Petzold station whose b at 530 nm is nearest each type's (AUTEC 7 for
  IB, HAOCE 5 for III and 1C), all stated in its output.
- The check that a colour moves towards the water's is made against the
  water's own colour, the path radiance at infinite distance balanced the
  same way, at every step outwards. A first version of the test asked
  chroma to fall at every step, and failed: the green tarp in IB gains
  chroma from 0 to 1 m, the water's blue-green adding to its green.
- The three neutral materials are tested to be less saturated under D65
  than every coloured one, not grey within a fixed margin: the concrete
  is a little warm, as light grey road concrete is.

## 86. Input files for two radiative transfer codes, OSOAA and HydroLight (1.14.0): the plan

NEXT_STEPS section 0, item 5: a Jerlov type's a, b and a measured phase
function written in the input formats of the radiative transfer codes
that solve what this package does not (sections 12 and 38). The user
chose on 2026-11-14 the recommended course on four questions: OSOAA and
HydroLight as targets; the pure water each code adds back a required
argument; OSOAA's polarization ratios required arguments; input files
only, the codes' outputs left for later.

**PlanarRad is left out.** Its Python driver, planarradpy (GPL v2,
github.com/marrabld/planarradpy), runs PlanarRad's own executables,
which were distributed from planarrad.com; that domain now redirects to
a parked page, and no other source was found. Files for a program no
one can obtain, and that could not be run, would be untested promises.

**OSOAA** (CS Group and LOA for CNES, GPL v3,
github.com/CNES/RadiativeTransferCode-OSOAA, commit 8e4914f), its User
Manual V2.0 (2025-01-30). With `-HYD.Model 3` the hydrosols are a
user's Mueller matrix (`-HYD.ExtData`, §3.6.3, pp. 80-81) and a user's
depth profile of absorption and scattering (`-HYD.UserProfile`, §3.6.4,
pp. 81-82), from which "pure seawater absorption and scattering
coefficients need to be subtracted" (§3.2.4, p. 37), at the run's single
wavelength. Built here with gfortran
13.3 from its Makefile, and run by hand before this plan:

- Jerlov III at 440 nm, less a pure water of the test's choosing (Pope
  & Fry's a, 0.00635, and Morel's b at 35 PSU, 0.00494): OSOAA's sea
  profile gives a total extinction of 0.4331 per metre and a share of
  scattering of 0.7206. Jerlov III's c and b/c with OSOAA's own pure
  seawater added back (a 0.00635 and b 0.00501629 at 440 nm, from its
  `fic/OSOAA_SEA_MOL_COEFFS_JUNE_2013.txt`) are 0.4331 and 0.7206: OSOAA
  adds its own pure water to the profile, as its manual says.
- The extinction and scattering cross-sections at the head of the
  `-HYD.ExtData` file are not used under `-HYD.Model 3`: two runs that
  differed only in them gave byte-identical radiances and fluxes.

**HydroLight** (Sequoia Scientific; commercial). The "standard format
for ac-9 data", §7.3 of the HydroLight 5.1 Technical Documentation
(Mobley 2012, pp. 55-56, as published with a University of Maine
course): ten header records, a record giving the number of wavelengths
and the wavelengths, then one record per depth of the depth, a at each
wavelength and c at each, ended by the last record repeated with a
negative depth; a and c "with the water ... removed", HydroLight adding
pure water back. HydroLight was not available and was not run; the
files follow the document, and say so. The phase function stays
HydroLight's choice: it uses discretized phase functions made by its
own code, which this package cannot produce.

**The functions**, in a new module, each returning the file's text for
the caller to write:

- `osoaa_user_profile(water, wavelength_nm, /, *, depths_m,
  pure_water)`: OSOAA's five comment lines (the water, its source, the
  wavelength, what was subtracted), then depth, a - a_w and b - b_w.
  `pure_water` is `(a_w, b_w)` at the wavelength, the values OSOAA adds
  back, with no default. The depths start at 0, as OSOAA requires, and
  are fewer than its limit of 500 (`CTE_NZ_MAX_USER_PROFILE`).
- `osoaa_phase_function(scattering, /, *, minus_f12_over_f11,
  f22_over_f11, f33_over_f11)`: the `-HYD.ExtData` file for one of
  Petzold's stations: F11 = vsf / b at Petzold's 55 angles, from 180
  degrees down as the manual's example orders them, and the three
  ratios, which Petzold did not measure, with no default (a number for
  every angle, or 55 values). The two cross-section lines carry the
  station's c and b in 1/m, which `-HYD.Model 3` does not read; the
  comment line says so, and that the file is for that model. The angles
  below 0.169 degree at the clearer stations are the report's extension
  and warn, as `vsf_at` does.
- `hydrolight_ac9_file(water, wavelengths, /, *, depths_m,
  pure_water)`: the standard-format file, with `pure_water` as
  `(a_w, b_w)` on the wavelengths, the values HydroLight adds back, and
  at least two depths, ascending from 0, since HydroLight fits linear
  splines between them.

In each, a value that turns negative after the pure water is subtracted
is refused (`ValueError` naming the wavelength): a code would read it as
a negative absorption or scattering. NaN and infinity are refused, a
water without a or b raises `MissingQuantityError`, and flagged values
warn as they do from `Water`. A Jerlov type does not vary with depth, so
every depth carries the same values; the depths are the caller's, to
match the run. Three public names, 116 in all.

**The example.** `examples/radiative_transfer_inputs.py`, the
twenty-seventh, for people who run OSOAA or HydroLight: Jerlov III's
files at 440 nm for OSOAA, with the pure seawater OSOAA adds back as
the caller would read it from OSOAA's own table, and the HydroLight file
from 400 to 700 nm, with every choice stated; and the OSOAA command line
that uses them. It runs neither code.

**Checks.** Each file parsed back by the rules its document states (the
header counts, the column order, the end marker) and the values
recovered exactly; the subtraction added back gives `Water.a` and `c`;
the refusals; the warnings. The OSOAA runs above are recorded in DATA.md
with the commit, the compiler and the numbers, as a check made by hand
outside CI.

**Version.** 1.14.0: three public names.

**Differences from the plan, noted after the code was written.**

- The module is `jerlov/interop.py`. Passing the water or the
  wavelengths by keyword warns with `FutureWarning`, as every other
  function under `positional_only` does (section 61), rather than
  raising.
- The OSOAA profile's five comment lines are its manual's three column
  descriptions and two comments: the water, its source and the
  wavelength, then the pure water subtracted. The file ends without a
  newline, as the manual asks. Each of `pure_water`'s two values may be
  one number for every wavelength in `hydrolight_ac9_file`.
- The files of the example were run once more in OSOAA, byte for byte:
  its sea profile gives c = 0.4330 per m and b/c = 0.72054, Williamson
  and Hollins's 0.433 and 0.72055. The run before the plan gave 0.4331
  because its profile had Morel's 0.00494 subtracted from b while OSOAA
  added its own 0.00502 back: the very mismatch the required argument
  is for.
- The example's HydroLight file takes off the aw that Williamson and
  Hollins built a on and Morel's bw at 35 PSU, its stated choice, and
  shows the alternative: Pope and Fry's (1997) aw is larger in the red
  and is refused from 650 nm in IB. At 440 nm, taking off Williamson and
  Hollins's aw where OSOAA adds its own would leave a short by 9.6
  percent in IB.

## 87. Reading OSOAA's results (1.15.0): the plan

NEXT_STEPS section 0, item 5, its second half: the outputs of a
radiative transfer code read back, so that what the code made of a
Jerlov type's IOPs can be set beside what the type's own sources
measured. The user chose on 2026-11-15 the recommended course on four
questions: OSOAA's fluxes and both of its standard radiance files; the
values returned as OSOAA prints them, normalized, with no solar
irradiance supplied; one real run kept in `tests/data` and not shipped;
HydroLight's outputs not read.

**HydroLight is left out.** Neither HydroLight nor a file it wrote was
available, and a reader written from a description alone, never given a
real file, would be an untested promise (as PlanarRad was in section
86).

**What OSOAA writes**, from its User Manual V2.0 (2025-01-30) and its
source at commit 8e4914f, checked against the run of section 86:

- `Advanced_outputs/Flux.txt` (§3.5.6, pp. 75-76): five header lines,
  then for each level its number, its altitude (positive in the
  atmosphere, negative in the sea, in m), and the direct, diffuse and
  total downward fluxes, the direct, diffuse and total upward fluxes,
  and their ratio Eu/Ed. The fluxes are "normalized to the solar
  irradiance at TOA": the extraterrestrial irradiance is pi, so the
  direct flux at the top of the atmosphere is pi cos(theta_s) (2.72070
  for the run's sun at 30 degrees; pi cos 30 = 2.72070). The manual gives
  the format as `2X,I4,1X,F14.5,2X,7(2X,E14.6E3)`; the source writes
  F12.5 (`OSOAA_SOS.F`, FORMAT 600). Both are read by splitting on white
  space.
- The surface appears twice: a level at altitude 0 above it and, in the
  sea, two levels printed `-0.00000`, at optical thicknesses 0 and 1e-4
  (`PROFILE_SEA.txt`). The sign of the printed zero tells the sea from
  the air.
- "Direct" is not the unscattered beam. OSOAA always truncates the
  forward peak of the hydrosols' phase function, and counts the light
  so removed as transmitted (§4.2.3, p. 96): in the run, the direct flux
  in the sea falls at 0.144 per m, not at c / cos(theta_w) = 0.467. The
  totals Ed and Eu are not affected; the reader says so and computes Kd
  from the totals only.
- `Standard_outputs/RESLUM_vsZ.txt` and `RESLUM_vsVZA.txt` (§3.5.1,
  pp. 57-64): a header stating the relative azimuth, and the fixed viewing
  zenith angle or depth, then rows of the depth (m, negative) or the
  viewing zenith angle (degrees, signed by the half-plane, §3.5.1), the
  scattering angle, I = pi L / Esun (1/sr), the reflectance pi L / Ed,
  the degree of polarization (percent), the polarized intensity pi
  L_pol / Esun and the polarized reflectance.
- `ListParam.txt` lists the run's parameters; it prints the
  `-HYD.UserProfile` file under the label `-HYD.ExtData` (two lines of
  that label in the run). The package does not read it: the example
  does, for the wavelength and the sun.

**The functions**, each reading the text of one file, as the writers of
section 86 return text:

- `read_osoaa_flux(text, /)` -> `OsoaaFlux`: the levels, the altitudes
  as printed, a mask of the levels in the sea, and the seven columns as
  printed, normalized as OSOAA normalizes them. `OsoaaFlux.kd(upper_m,
  lower_m)`: the mean Kd of the total downward flux between two depths
  (positive, m) inside the sea's levels, ln Ed interpolated linearly
  between levels, the first sea level standing for depth 0; outside the
  levels, refused.
- `read_osoaa_radiance_vs_depth(text, /)` -> `OsoaaRadianceProfile`: the
  relative azimuth and viewing zenith angle of the header, and each row's
  depth (positive, m), scattering angle, normalized radiance,
  reflectance, degree of polarization, normalized polarized radiance and
  polarized reflectance.
- `read_osoaa_radiance_vs_vza(text, /)` -> `OsoaaRadianceScan`: the two
  relative azimuths and the altitude or depth of the header, and the
  same columns against the signed viewing zenith angle.

No conversion to W/m2 or W/m2/sr: the manual leaves Esun to the user,
and so does the package. A file whose first line is not the one its
reader expects, a row with the wrong number of values, a Fortran field
overflow (`***`) or a value that is not finite is refused, naming the
line.

**The data.** One run, the files of section 86's example run by OSOAA:
`Flux.txt`, both `RESLUM` files, `ListParam.txt`, and the two input
files, in `tests/data/osoaa_iii_440/`, for the tests only (about 45
kB). OSOAA is GPL v3; these are its results, not its code. DATA.md
section 38 gains the run's parameters and what the readers recover.

**The example.** `radiative_transfer_inputs.py` gains `--read DIR`, a
results directory: Kd from OSOAA's Ed over the run's depths at its
wavelength, beside Jerlov's (1976) Kd and Solonenko & Mobley's (2015) for
the type, the irradiance reflectance Eu/Ed and the Q factor just below
the surface. In the run: 0.138 per m from 0 to 50 m, against 0.145 and
0.130. Without `--read` it does what it did. The examples stay
twenty-seven.

**Checks.** The run read back: the totals equal direct plus diffuse to
the printed digits; the direct flux at the top of the atmosphere is pi
cos 30 degrees; the printed Eu/Ed is the ratio of the printed totals;
the reflectance column of `RESLUM_vsZ` is pi I / Ed with Ed from
`Flux.txt` at the same depth; the input files are what section 86's
functions write today, byte for byte; refusals of each kind.

**Version.** 1.15.0: three readers and three result classes, six public
names, 122 in all.

**Differences from the plan, noted after the code was written.**

- The example sets OSOAA's Kd beside Jerlov's in both editions (0.129
  in 1968, 0.145 in 1976) and beside Solonenko and Mobley's K_d^H
  (0.123), the Kd HydroLight made of their own a and b, rather than
  beside their `kd()`, which is their bio-optical model's (DATA.md
  section 19), not a radiative transfer result.
- `RESLUM_vsVZA.txt` prints the nadir twice, as -0.00 and 0.00, one row
  for each half-plane, with one value; the reader keeps both, as for the
  two surface levels in the sea.
- A reader given a path rather than text raises `TypeError` and says to
  pass `Path(...).read_text()`.
- The example finds its files either in OSOAA's own folders
  (`Advanced_outputs/`, `Standard_outputs/`) or all in one, as
  `tests/data` keeps them.

## 88. A review of 1.11.0-1.15.0: three defects (1.15.1): the plan

The user asked on 2026-11-15 for the code added since the review of
1.10.1 (sections 80 and 81) to be reviewed: `rendering.py`,
`ScatteringFunction.mean_cosine`, `materials.py` and `interop.py`. Each
function was given inputs at and past its edges, and the input formats
were read again against OSOAA's and HydroLight's documents. Three defects
were found, each reproduced; the user asked for all three to be fixed, as
1.15.1. No shipped value changes, and no name is added or removed. This
release was written by Claude at the user's request, and its commits and
pull request name Claude as their author.

**1. `rgb_transmittance` holds every distance's spectrum at once.** The
transmittance is formed from an array of distances by wavelengths by
three channels, so memory grows with the table: 20,000 distances took
678 MB, and a 256 x 256 table, 65,536 distances, would take about 2.2 GB.
The fix forms it in blocks of distances, each row computed exactly as
before, so the values are unchanged to the last bit. `rgb_attenuation`
uses at most 4001 distances and was never affected.

**2. The writers print depths and wavelengths to six digits.**
`osoaa_user_profile` and `hydrolight_ac9_file` format each depth, and
the HydroLight file each wavelength, with `.6g`. Depths 0, 100.0000001
and 100.0000002 m are accepted as strictly ascending and written as 0,
100 and 100: a profile OSOAA would read as not ascending. Wavelengths
440.0000001 and 440.0000002 nm are both written 440, and a depth of
1234.56789 m is written 1234.57. The fix prints them with `.15g`, which
writes 0, 10 and 50 as before, so the run of section 86 is unchanged
byte for byte, and refuses a list whose printed values, read back, are
not strictly ascending.

**3. `osoaa_phase_function` takes polarization ratios of any size.** It
wrote -F12/F11 = 5 and F22/F11 = -3 without complaint. No element of a
Mueller matrix of scattering exceeds F11 in magnitude, so each of the
three ratios lies in [-1, 1]; the fix refuses a value outside it, naming
the ratio and the angle.

**Not changed.** `pure_water=(True, 0.0)` is read as (1.0, 0.0), as a
boolean wavelength is elsewhere in the package (`Water.a(True)`): a
convention, not a defect of these functions.

**Checks.** Each defect's reproduction becomes a test that fails before
the fix: the transmittance of 20,000 distances equal, bit for bit, to
the same distances asked for one at a time, with the block size made
small in the test; the three cases of the writers refused or written in
full; the ratios outside [-1, 1] refused and 1 and -1 accepted.

**Version.** 1.15.1.

## 89. Two open questions recorded beside the data they bear on (1.15.2): the plan

The user asked on 2026-11-15 which questions in ocean optics have long
stayed open, and then for the recent literature on them. Two of them bear
directly on what the package ships, and the user asked for both to be
recorded in its documents. Nothing in the code changes; this is the plan,
committed before the text. Each statement is one that was read in the
source itself, not in a search engine's summary of it: two such
summaries, that turbulence outweighs particles in scattering "up to
0.1 degree" and that Mason et al. are "lower by a factor of up to 5"
than Pope & Fry, are not in those papers' abstracts and are not used.

**1. Pure water absorption in the violet and near ultraviolet (DATA.md
section 29).** Which of the published spectra is right below about 450
nm is unsettled. The package ships four, and their ratios can be computed
from the shipped tables rather than quoted: Pope & Fry over Mason et al.
is 7.95 at 380 nm, 2.99 at 400, 1.46 at 420 and 1.22 at 440, and between
0.97 and 1.08 from 460 to 550 nm; Lee et al. over Mason et al. is 2.59 at
380 nm. These go into section 29, with a test that recomputes them, and
the docstring of `pure_water_absorption_table` points there. The package
continues not to choose.

**2. Scattering below Petzold's first angle (DATA.md section 21).**
Bogucki, Domaradzki, Ecke and Truman (2004), "Light scattering on
oceanic turbulence", Appl. Opt. 43(30), 5662-5668, DOI
10.1364/AO.43.005662, measured the volume scattering function from 1e-7
to 1e-3 rad (about 6e-6 to 0.06 degree, below Petzold's first angle of
0.1 degree) and found that "the total scattering coefficient b, due to
scattering on turbulent inhomogeneities, is between 1 and 10 m-1 under
typical oceanographic conditions", and that "optical measurements at
small angles are affected by turbulence-related scattering" (the
abstract). Petzold's extension below 0.1 degree is a power law of the
measured particle and water scattering; scattering by turbulence is not
in it, and how much of it a given water has depends on the day's mixing,
not on its particles. This goes into section 21, beside the extension it
qualifies.

**Version.** 1.15.2: documents only.

## 90. Where the closure between IOPs and Kd fails: OSOAA runs, factor by factor (1.15.3): the plan

The user asked on 2026-11-15 for the closure between the package's
sources to be taken apart: Williamson & Hollins's a and b for a Jerlov
type, put through a radiative transfer code, against the Kd Jerlov
printed for the same type. A single run (section 87) gave 0.138 per m for
III at 440 nm against Jerlov's 0.129 (1968) and 0.145 (1976). This plan
asks which of the inputs a Jerlov type does not fix moves that number,
and by how much. It does not settle which source is right; it measures
how far each unrecorded choice reaches. The user chose on 2026-11-15:
six types by twelve wavelengths; varying the sun, the phase function,
the pure water and the sky and surface; Jerlov 1968 and 1976 both as the
comparison; the runs kept in `tests/data` with a script in `tools/` and a
new section of DATA.md, no new public name.

**Why it is not circular.** Williamson & Hollins's a and b are averages
of measured IOPs, grouped by Jerlov type (DATA.md section 9); they were
not derived from Jerlov's Kd. Their measured points lie from 412 to 715
nm, so the wavelengths are the twelve Jerlov printed inside that range,
425 to 700 nm every 25.

**The base runs**, 6 types (IB, II, III, 1C, 3C, 5C) by 12 wavelengths,
72 runs of OSOAA (commit 8e4914f, as in section 86), each set out so that
a Jerlov type's own values decide everything a type does decide:

- a and b: Williamson & Hollins's, less OSOAA's own pure seawater at the
  wavelength (its `fic/OSOAA_SEA_MOL_COEFFS_JUNE_2013.txt`), so that the
  total OSOAA runs is the type's.
- Phase function: the Petzold station whose b at 530 nm is nearest the
  type's, as `reference_images.py` chooses (section 85), with the
  polarization ratios of section 86's example. Petzold's is the total of
  water and particles; OSOAA adds the water's own Rayleigh-like
  scattering on top, so the particles' phase function is approximated by
  the total, more so in the clearest water. Recorded, not corrected.
- Sun at 30 degrees from the zenith, OSOAA's maritime aerosol of optical
  thickness 0.1 at 550 nm, wind 7 m/s, as in section 86's run; a black
  seabed deep enough that doubling its depth changes Kd by less than 0.1
  percent (checked on one run of the clearest and one of the most turbid).
- Kd: from OSOAA's Ed, the mean over the first penetration depth, from
  just below the surface to where Ed falls to 1/e of its value there, and
  as a second figure to where it falls to 10 percent. Jerlov's tables do
  not record the layer either.

**The factors**, each varied alone on IB and III at all twelve
wavelengths, the others at the base:

- the sun: 0 and 60 degrees from the zenith (Jerlov's tables do not record
  it; DATA.md section 33);
- the phase function: AUTEC 8 (the clearest), HAOCE 5 and NUC 2200 (the
  most turbid but one), whatever the base station was;
- the pure water: the total a made with Pope & Fry's, Mason et al.'s and
  Lee et al.'s aw in place of the aw Williamson & Hollins built a on
  (`pure_water_absorption`), that is a - aw_WH + aw_X, at the wavelengths
  each covers (to 550 nm for Mason and Lee);
- the sky and surface: aerosol optical thickness 0.05 and 0.3, and wind 2
  and 15 m/s.

About 300 runs; each takes about 15 s.

**What is kept.** `tools/osoaa_closure.py` writes each run's two input
files with the package's own writers, runs OSOAA where it is built (the
path is the caller's), and reads `Flux.txt` with `read_osoaa_flux`. It
keeps, in `tests/data/osoaa_closure/`, a table of every run's
parameters and a table of Ed at the sea's levels, the total downward flux
as OSOAA printed it; Kd is computed from them. The full outputs are not
kept. The tests recompute every figure DATA.md quotes from those tables;
they cannot rerun OSOAA, which is GPL Fortran outside the package and
not in CI, and the new section says so.

**What the section will report**, for each type and wavelength: OSOAA's Kd
against Jerlov 1968 and 1976, and, factor by factor, the range over which
each moves it, beside the gap between the two editions of Jerlov. Solonenko
& Mobley's K_d^H, HydroLight's Kd from their own a and b, is listed for
reference where it exists. The question the numbers answer: is the gap
between IOPs and Kd larger than what the unrecorded conditions alone can
make?

**Version.** 1.15.3: no package code changes; a tool, test data, tests
and DATA.md section 39.

**Differences from the plan, noted after the code was written.**

- The plan took for granted that a type's total could always be given to
  OSOAA. It cannot from 650 nm: OSOAA adds its own pure water, which
  there is above the aw Williamson & Hollins built a on (0.340 against
  0.3315 per m at 650 nm, 0.624 against 0.5722 at 700), so a profile of
  their total less OSOAA's water would be negative, and the writer
  refuses it. Those 46 runs are kept as `not_run`, and a further 72 were
  added: every type's contents on OSOAA's own water, which can always be
  run. 408 runs in all, not about 300.
- The pure water factor is "a - aw_WH + aw_X" as planned; the contents on
  OSOAA's water are the same factor with aw_X OSOAA's.
- The seabed check was made on IB at 425 nm and 5C at 675 nm, since 5C at
  700 nm cannot be run.
- A sentence of the first draft of DATA.md section 39, that the gap for
  II and III was within the conditions, held only against 1976, and now
  says so; a test checks it against both editions.

## 91. Open questions in a document of their own, and an example for each (1.15.4): the plan

The user asked on 2026-11-15 for the work of sections 89 and 90, putting
numbers on what is unsettled in the literature, to go on, and for what it
finds to be shown, with the code that found it in `examples/`. They left
the names and form to this plan, asked that every document of the package
stay in English, and asked for it in the next version. Nothing in the
package's code changes; this is the plan, committed before the text.

**Why a document of its own.** DATA.md records what each shipped table
is and what is wrong with it. What sections 21, 29 and 39 found is of a
different kind: not about one table, but about where two sources, or a
source and a code, disagree, and by how much the unrecorded conditions
can account for it. Kept inside DATA.md, it is found only by someone
already reading about that table.

**`OPEN_QUESTIONS.md`**, at the top of the repository beside DATA.md and
DECISIONS.md, one section per question, each in the same five parts:

- *The question*, in a sentence a reader outside the field can follow;
- *What was done*: the data, the code, how many runs;
- *What was found*, every figure recomputed by a test;
- *What is not known*, and what measurement or calculation would move it;
- *Where*: the DATA.md and DECISIONS.md sections, the example, the release.

It opens by saying what the package does and does not do here: it does
not settle these questions, which need new measurements; it states how far
apart the published values are and how much of that the conditions a
source leaves unrecorded can explain. Three questions to begin with:
pure water absorption in the violet (DATA.md section 29), scattering below
Petzold's first angle (section 21), and the closure between Williamson &
Hollins's IOPs and Jerlov's Kd (section 39). Where a first draft said more
than the numbers did, as section 90 records, the document says so.

**On the documentation site**, a page `open_questions` lists each question
with its finding in a line and links to `OPEN_QUESTIONS.md` on GitHub, as
the site already links to DATA.md and DECISIONS.md, so that the text is
kept in one place. A test checks that every question in the document has
its line on the page.

**`examples/closure_with_jerlov_kd.py`**, the twenty-eighth example: it
reads the OSOAA runs of section 90, needing neither OSOAA nor anything not
in the repository, and prints, computing each figure as it goes, OSOAA's
Kd beside Jerlov's in both editions, how far each condition moves it, the
backscatter ratio the coastal types would need, and the runs that could
not be made. The tables and conclusions in `OPEN_QUESTIONS.md` are the
example's output, and a test runs it and compares.

**The runs move to `examples/data/osoaa_closure/`.** The examples run
against the installed package, but this one needs the runs, which are
results of the package rather than data it ships and stay out of the
wheel. So the example reads them from beside itself, and says that it
needs the repository; CI runs the examples from the repository. The tests
of section 90 read the same files, and are skipped away from the source
tree. `tools/osoaa_closure.py` writes there. Section 90's paths are left
as written, this section moving them.

**Version.** 1.15.4: a document, a page, an example, and data moved.

## 92. Section 90 was wrong: OSOAA's truncation, a Monte Carlo instead, and the closure again (1.15.4): the plan

The closure of section 90 rested on OSOAA's Kd, and OSOAA's Kd were too
low. Found on 2026-11-15, when Williamson & Hollins's own paper (Appl.
Opt. 61, 9951-9961, section 3.D and Table 5) reported their averaged a
and b agreeing with Jerlov's Kd to a mean absolute error of 14 to 17
percent, where section 39 had the coastal types at half of Jerlov's. The
user asked for the cause to be found, a replacement to be checked, and
the closure to be done again, in this release, before 1.15.4 is merged.
This is the plan, committed before the code.

**What was wrong.** OSOAA always truncates the forward peak of the
hydrosols' phase function (its User Manual V2.0, section 4.2.3, p. 96).
Given Petzold's phase functions, it reported a truncation coefficient of
1.90 to 1.95 (`PM_PHYTO.txt`), that is 95 to 98 percent of the hydrosols'
scattering treated as unscattered, where Petzold's own functions hold 84 to
89 percent within 23 degrees and 52 to 64 within 5. The share stayed
there when OSOAA was rebuilt with its hydrosol truncation angles narrowed
from 32 and 23 degrees to 8 and 5 (`CTE_HYD_MU1_TRONCA`,
`CTE_HYD_MU2_TRONCA` in `inc/OSOAA.h`), and when a 0 degree row was added
to the phase function; Kd did not move either. The spreading of light by
many small-angle scatterings, which raises Kd with depth, was lost: its
Kd/a stayed at 1.12 to 1.20 to six optical depths whatever b/a was. Why
OSOAA treats these phase functions so was not traced further; it is
recorded, and the closure no longer rests on it. The writers of section
86 are not wrong, but `osoaa_phase_function`'s docstring will say this.

**The replacement.** `tools/kd_monte_carlo.py`, written for this: a
homogeneous, infinitely deep water lit by a collimated beam at the
refracted sun, photons on exponential paths with weight b/c kept at each
scattering and Russian roulette below a small weight, the scattering
angle drawn from Petzold's tabulated function (a power law between his
angles and, below 0.1 degree, his extension). It models no sky, no
atmosphere and no surface reflection. Checked on 2026-11-15:

- with no scattering, Kd is a / mu0 within the noise (0.996 of it);
- against the relation of Morel and Loisel for optical depth 1, as
  Williamson & Hollins print it (their Eq. 2), for b/a from 0.5 to 10:
  within 1 percent with NUC 2240's phase function (bb/b 0.018), within 4
  with AUTEC 7's (0.026) and up to 8 percent lower with HAOCE 5's
  (0.014), the departures following the phase function's backscattering,
  which that relation does not take;
- against Solonenko and Mobley's relation for optical depth about 2.3
  (their Eq. 3), 2 to 10 percent lower; recorded.

It is a tool, checked only as far as this; it is not part of the package.

**The closure again**, with it: the six types at the twelve wavelengths,
the base as in section 90 (the type's own total a, the nearest Petzold
station, the sun at 30 degrees); then on IB and III the sun at 0 and 60
degrees, the stations AUTEC 8, HAOCE 5 and NUC 2200, and the pure water of
Pope & Fry, Mason et al. and Lee et al. in place of Williamson &
Hollins's. The aerosol and the wind are dropped: the Monte Carlo has no
sky. With no OSOAA water underneath, every run can be made. Kd over the
first penetration depth and to 10 percent. The runs, their seeds and
their Kd are kept in `examples/data/kd_closure/`, made by
`tools/kd_closure.py`. The OSOAA runs of section 90 stay in
`examples/data/osoaa_closure/` as the record of what went wrong, and the
tests use them to show OSOAA's Kd against the Monte Carlo's.

**The documents.** DATA.md section 39 is rewritten: what was found, what
had been wrong and why, OSOAA's Kd beside the Monte Carlo's. Section 38
gains the truncation. `OPEN_QUESTIONS.md`'s third question is rewritten
from the new runs and says plainly that the version published in 1.15.3
was wrong, and why. `closure_with_jerlov_kd.py` reads the new runs. The
statements of section 90 stay as written, this section correcting them.

**Version.** Still 1.15.4: the correction goes into its pull request,
which has not been merged.

**Differences from the plan, noted after the code was written.**

- The truncated share is 96.5 to 97.8 percent over all 362 OSOAA runs of
  section 90, read from each run's `PM_PHYTO.txt` and kept in
  `examples/data/osoaa_closure/truncation.csv` so that a test can
  recompute it; the plan's 95 to 98 came from four runs. Likewise OSOAA's
  Kd are 0.7 to 23.1 percent below the Monte Carlo's over its 62 base
  runs, not the 7 to 29 of the four runs first compared (which were the
  Monte Carlo above OSOAA, the other way round).
- The result: against Jerlov (1976), Williamson & Hollins's IOPs give Kd
  within what the sun, the phase function and the pure water together can
  make (0.77 to 1.53 times) everywhere except at the blue end, IB at 425
  to 475 nm above and 1C, 3C and 5C at 425 nm (3C also at 450) below. The
  phase function moves Kd by -6.4 to +14.5 percent, not the under 1.5
  that OSOAA's truncation had shown.
- `tests/test_osoaa_closure.py`, which checked figures no document now
  quotes, is replaced by `tests/test_kd_closure.py`, which also runs the
  Monte Carlo's checks and makes one stored run again from its seed.

## 93. The fault was the package's: `osoaa_phase_function` wrote F11 4 pi too small (1.15.5): the plan

Section 92 put the low Kd of section 90 down to OSOAA truncating Petzold's
phase functions too far, and said why OSOAA did so had not been traced.
The user asked whether that had come from reading OSOAA's source; it had
not, and they asked for it to be traced. It was, on 2026-11-15, and the
fault is in this package.

**What OSOAA does.** For a user's phase function (`-HYD.ExtData`,
`OSOAA_HYDROSOLS.F`, the branch IMOD = 2), OSOAA splines F11 in the cosine
onto its Gauss angles and passes it, unnormalised, to
`SOS_DECOMPO_LEGENDRE` (`OSOAA_PARTICLES_RAD.F`), which truncates it and
takes the truncation coefficient as A = 2 (1 - beta_0), with beta_0 =
(1/2) sum of F11 times the Gauss weights. That holds only if F11 is
normalised so that (1/2) of its integral over the cosine is 1, that is
its integral over the sphere is 4 pi. The manual does not say so in words
(section 3.6.3, p. 81: "phase function in intensity P11"), but its
example, an aerosol's F11 of 0.419 at 180 degrees, is of that scale.

**What the package wrote.** `osoaa_phase_function` (1.14.0 to 1.15.4)
wrote F11 = vsf / b, whose integral over the sphere is 1: 4 pi times too
small. Section 86 had said OSOAA normalises it; it does not, before the
truncation coefficient is taken. With the file multiplied by 4 pi and
nothing else changed, OSOAA truncated 65 to 70 percent instead of 96.5 to
97.8, and its Kd came within 2 to 8 percent of the Monte Carlo's for 5C
at 550 nm, IB at 450, III at 550 and 3C at 450.

**The fix.** `osoaa_phase_function` writes F11 = 4 pi vsf / b, says so,
and a test checks the normalisation; the docstring's warning about
OSOAA's truncation, which blamed OSOAA, goes. This changes the files the
function writes, a fix to a defect, not a change of behaviour the package
promised; the CHANGELOG says so under "Fixed".

**What is done again with OSOAA, by hand outside CI.**

- The run of sections 86 and 87, kept in `tests/data/osoaa_iii_440/`,
  with the corrected phase function. The readers' tests and the figures
  quoted from it (Kd of 0.1381 per m, the example's `--read` part) are
  recomputed.
- The 408 runs of section 90, with the corrected files, kept in
  `examples/data/osoaa_closure/` in place of the old ones, with their
  truncation coefficients. They become a second, independent calculation
  beside the Monte Carlo of section 92, whose conclusions do not change.

**The documents.** DATA.md sections 38 and 39, `OPEN_QUESTIONS.md`, the
example `closure_with_jerlov_kd.py`, `radiative_transfer_inputs.py`'s
figures and the README are corrected: the first answer of 1.15.3 was
wrong because the package wrote the phase function 4 pi too small, not
because of OSOAA, and section 92's account of the cause was itself wrong.
Sections 86, 90 and 92 stay as written, this section correcting them.

**Version.** 1.15.5.

**Differences from the plan.**

- The plan put the new OSOAA runs "in place of the old ones". The old
  runs are kept instead, in `examples/data/osoaa_closure_f11_too_small/`,
  so that the figures the documents still quote from them (96.5 to 97.8
  percent, 0.7 to 23.1 percent) stay recomputed by a test, as the rest of
  this package's figures are. The single run in `tests/data/` is
  replaced; release 1.15.4 keeps its old files, and the documents quote
  no figure from them.
- `tests/data/osoaa_iii_440/` gains the run's `PM_PHYTO.txt`, so that its
  truncation coefficient, 1.40215, is read by a test, and
  `tools/osoaa_closure.py` writes `truncation.csv` itself instead of a
  script outside the repository.
- With the corrected file OSOAA's Kd is 1.007 to 1.096 times the Monte
  Carlo's over the 62 base runs; the four trial runs, 2 to 8 percent
  above, are among them, with the same results. It is the higher the bluer the light and the
  clearer the water. OSOAA's sky, which the Monte Carlo lacks, may account
  for it; that was not checked. The station moves OSOAA's Kd by -5.8 to
  +14.9 percent, against the Monte Carlo's -6.4 to +14.5. Against Jerlov
  (1976) OSOAA's Kd lies outside the reach of the three conditions at the
  same places as the Monte Carlo's but for 5C at 425 nm, which it brings
  just inside. The documents say so.
- The first rerun stopped when the disk filled (each run keeps about
  60 MB of OSOAA's own files); the bulky files of finished runs were
  deleted as the runs went, which does not change the results.

## 94. Solonenko & Mobley's IOPs through the Monte Carlo and OSOAA, against their HydroLight Kd (1.15.6): the plan

The Monte Carlo of section 92 has been checked against a relation (Morel
and Loisel's) and, since 1.15.5, against OSOAA, which gives Kd 1.007 to
1.096 times its own. It has not been checked against HydroLight, and
OSOAA's excess has not been explained. The package already ships what
such a check needs: Solonenko & Mobley's (2015) retrieved a and b for
ten Jerlov types, and the K_d^H that HydroLight computed from them
(`kd_hydrolight`, DATA.md section 19). The user agreed on 2026-11-15 to
put those a and b through the Monte Carlo and OSOAA and set the result
beside K_d^H.

**What the paper says of the HydroLight runs** (Appl. Opt. 54, 5392-5401;
journal page = PDF page + 5391, checked page by page):

- p. 5396 (section 4): the retrieved a and b, "a Petzold average-particle
  phase function and appropriate boundary conditions (sun zenith angle,
  clear sky, infinite water depth)", no inelastic scattering.
- p. 5394: the phase function is eta beta_w + (1 - eta) beta_p (Eq. 2),
  eta = bw / (bw + bp); beta_w's shape "can be found in" Morel & Loisel;
  beta_p is "the averaged Petzold phase function obtained by averaging the
  coastal, harbor, and ocean phase functions", mean cosine 0.924. The
  pure water absorption is an average of Pope & Fry, Buiteveld et al. and
  Pegau et al., not printed.
- p. 5395: bw = 5.83e-3 (400 / lambda)^4.322 (Eq. 8a), the coefficient
  and exponent the package's `ScatteringConstants` for this source hold.
- p. 5401 (Appendix A): HydroLight's modelling depth was 10 scattering
  lengths, 6 for Jerlov III.
- p. 5393: Jerlov measured the oceanic types at a sun elevation of 75
  degrees and the coastal at 45; p. 5394 uses those (mu_w 0.98 and 0.85)
  in the paper's own Kd relation, Eq. (3).

**What is not stated, and what is done about it.** Decided before any run.

- The sun of the HydroLight runs: not printed. The base takes the paper's
  own choice for Eq. (3), 15 degrees from the zenith for I to III and 45
  for the coastal types; 0, 30 and 60 degrees are run as a factor.
- The average-particle phase function: not shipped (section 27, "No
  average") and not in hand. The base takes the Petzold station whose mean
  cosine is nearest the paper's 0.924: NUC 2240 (0.9255; its bb/b is
  0.018). All eight stations are run as a factor; what they span stands in
  for not knowing the average's shape. If the user obtains the average's
  table, it can be run on the same cells.
- The sky: "clear sky", nothing more. The base takes the share of Ed just
  below the surface that is diffuse from `gregg1990_irradiance`, for the
  run's sun and wavelength, with the atmosphere of
  `examples/sunlight_and_d65.py` (day 172, 1013.25 hPa, air mass type 1,
  80 percent, 1.5 cm, winds 3 and 5 m/s, 300 DU) and tau_a(550) = 0.2;
  0.05 and 0.4 as a factor; and none at all, as section 92 ran. The sky's
  radiance is taken as uniform in the air.
- Which depth K_d^H belongs to: not stated (the modelling depth is not
  that). Kd is taken, as in section 92, from the surface to the first
  penetration depth and to 10 percent of Ed; the latter, which the
  paper's Eq. (3) uses (optical depth about 2.3), is the one compared, the
  other reported beside it.
- The pure water: the Monte Carlo needs only the totals a and b, which
  are what is shipped. OSOAA adds its own pure water back, so its own aw
  and bw are subtracted (`osoaa_user_profile(pure_water=...)`) and the
  totals it runs are S&M's; the share of b it scatters as water is then
  OSOAA's own bw, not Eq. (8a). Where S&M's a is below OSOAA's aw the run
  cannot be made and is recorded as not run, as in section 90.

**The Monte Carlo gains two options** (`tools/kd_monte_carlo.py`, not the
package), both off by default, and off it draws exactly the same random
numbers as before, so the 240 runs of section 92 are reproduced bit for
bit (checked on a run before and after):

- `water_share`, eta: at each scattering the photon is turned by pure
  water's phase function, 1 + 0.835 cos^2 (the shape of
  `pure_water_vsf`, Morel's delta = 0.09; whether it is the very shape of
  Morel & Loisel's paper is not checked), with probability eta, and by
  the station's otherwise. The station's function is Petzold's measured
  total, water included, as OSOAA was given it in sections 90 and 93;
  nothing is subtracted from it.
- `sky_share`: that fraction of Ed just below the surface enters as
  diffuse light, uniform in radiance in the air, weighted by Fresnel's
  transmittance (n = 1.34, unpolarised) and refracted; the rest is the
  sun's beam, as before.

New checks, in `--check`: with no scattering and only the sky, Kd equals
a over the mean cosine of the refracted, Fresnel-weighted uniform sky,
computed by quadrature, within the noise; with eta = 1 the sampled angles
have a mean cosine of 0 and half go backwards.

**The runs** (`tools/sm_closure.py`, written to
`examples/data/sm_closure/`): the 143 cells of the ten types from 350 to
700 nm every 25 nm where a, b and K_d^H are all given (flags kept in the
file). On every cell: (1) as section 92 (no water share, no sky, the
base sun and station); (2) the water share alone; (3) the base: water
share and sky. On the base, one at a time: the seven other stations, the
sun at 0, 30 and 60 degrees, tau_a(550) 0.05 and 0.4. About 2000 runs of
400 000 photons, seeded by run number.

Then Williamson & Hollins's 72 base cells of section 92 again with the
water share (their scattering constants hold the same Eq. 8a), and with
the water share and the sky (sun 30 degrees, tau_a 0.2), to see how far
section 92's figures and OSOAA's excess over the Monte Carlo move.

OSOAA (as built for section 93, by hand, outside CI): the 143 cells as the
base above, with OSOAA's own atmosphere (its maritime model of section 90
at an AOT of 0.2, and 0.05) and a wind of 2 m/s, the phase function of
NUC 2240 as `osoaa_phase_function` writes it since 1.15.5.

**What will be read off, decided now.**

1. The Monte Carlo against HydroLight, at the base, Kd to 10 percent:
   the ratio to K_d^H, per type and over all cells. It is called in
   agreement if the median lies within 0.95 to 1.05 and 90 percent of the
   cells within 0.90 to 1.10; otherwise the documents say it is not, and
   by how much.
2. The cells where K_d^H lies outside what the factors (station, sun,
   aerosol, the depth Kd is taken to) move the base's Kd: listed.
3. OSOAA against the Monte Carlo on the same inputs: the ratio, beside
   section 93's 1.007 to 1.096.
4. Whether the water share and the sky move the Monte Carlo toward OSOAA
   on Williamson & Hollins's runs, and by how much; and how far the
   figures of section 92 and `OPEN_QUESTIONS.md`'s third question move.
   If they move, the documents are corrected and say so.

None of this says anything about Jerlov's Kd: K_d^H and the Monte Carlo
are both computed from the same retrieved IOPs.

**The documents.** A fourth question in `OPEN_QUESTIONS.md` (and the
site's page), DATA.md section 40, a part of
`examples/closure_with_jerlov_kd.py` that reads the new runs, the README
of `tools/` and of the examples, the figures recomputed in
`tests/test_quoted_figures.py`. Nothing shipped changes.

**Version.** 1.15.6.

**Differences from the plan.**

- Seeds: the plan said "seeded by run number". Before the first run every
  run of one cell was given the same seed instead, so that the
  differences between them are not swamped by the noise; the runs of
  Williamson & Hollins's cells take the seeds of their runs in
  `examples/data/kd_closure/`.
- Added after the first run: section 92's 168 factor runs (sun, station,
  pure water) with the water share and the sky. The first run had only
  the base with them, and part 5 of the example needs the reach of the
  conditions taken from the same Monte Carlo. They were appended, so the
  first 2289 rows are byte for byte those of the first run (checked);
  2457 runs in all, not "about 2000".
- OSOAA: 286 runs (the base at an AOT of 0.2 and again at 0.05); at 29 of
  the 143 cells S&M's a or b is below OSOAA's own pure water, and those
  are recorded as not run.

**What was found** (2026-11-16), as read off in the plan:

1. The Monte Carlo with the water share and the sky over K_d^H, Kd to 10
   percent: median 0.970, 94.4 percent of the 143 cells within 10
   percent. The criterion is met. With the water share alone, 0.951 and
   90.2 percent (met); as section 92 ran it, 0.945 and 79.7 percent (not).
2. No cell lies outside what the stations, the sun, the aerosol and the
   depth make of the base's Kd.
3. OSOAA over the Monte Carlo on the same inputs: 0.986 to 1.037 at the
   114 cells it can run; over K_d^H, median 0.978.
4. On Williamson & Hollins's cells the water share moves the Monte
   Carlo's Kd by -0.1 to +4.7 percent, with the sky +1.3 to +7.6, and
   OSOAA over it goes from 1.007-1.096 to 0.991-1.018: section 93's
   excess is accounted for. The conditions' reach becomes 0.79 to 1.44
   (was 0.77 to 1.53); against Jerlov (1976) the same blue cells lie
   beyond it, and IB at 500 nm (1.27) just beyond. `OPEN_QUESTIONS.md`'s
   third question says so; its conclusion does not change. DATA.md
   section 39 and the example's parts 1 to 4 keep section 92's figures
   as what was first run.

**Caught before the commit, by reading the output.** The example's part 5
first printed "the same places as in section 3", because it looked only
for cells that came inside the reach, not for IB at 500 nm, which went
outside; it now reports both. DATA.md section 40's first draft said the
ratio was 0.93 to 1.00 "for most types" (it is six of ten) and that
"three codes" agree to a few percent (HydroLight was not given the same
phase function; only OSOAA and the Monte Carlo were); both were
corrected. A test first required the sky to raise Kd by more than 3
percent, a figure not taken from any calculation; it failed at 2.1
percent, and now requires only a rise.

## 95. Why the blue end disagrees: the Kd measured in the same waters (1.15.7): the plan

`OPEN_QUESTIONS.md`'s third question leaves one thing unexplained: at the
blue end, Williamson & Hollins's averaged IOPs give Kd 1.41 to 1.55 times
Jerlov's (1976) for IB and 0.53 to 0.66 for the coastal types, beyond
what the unrecorded conditions can make (section 94). The user chose this
on 2026-11-16, together with two smaller items it needs: how far Jerlov's
two editions differ (1968 against 1976, every type and wavelength), and
how the spread of the measured points compares with the gap.

**What is already in hand.** Williamson & Hollins's figshare dataset
(DOI 10.6084/m9.figshare.20290782, Version 3, Open Government Licence
v3.0) keeps every step of their processing. Three of its files, not read
until now, hold what the averaged IOPs hide (each downloaded and checked
against figshare's MD5 on 2026-11-16):

- `op_STEP_5_k.csv`: the Kd of each of the 2,710 measurement campaigns
  they kept, over the upper 10 m, each with the Jerlov type it was given
  (nearest Jerlov 1976 Kd by mean absolute percentage error over the
  campaign's own wavelengths, within 25 percent; their section 2.E);
- `op_STEP_5_a.csv` and `op_STEP_5_b.csv`: a and b of each campaign that
  went into the averages, with its type;
- `op_STEP_7_kab.csv`: a, b and Kd measured in the same campaign at the
  same wavelength, 412, 510, 532 and 555 nm (their section 2.H).

A look at them before this plan was written (and so, in the spirit of
section 92, recorded here rather than hidden): the campaigns typed 1C and
3C have measured Kd at 410 to 430 nm of about 0.53 to 0.59 times Jerlov's
(1976), the same as the IOPs give, while the campaigns typed IB have
measured Kd close to Jerlov's in the blue; and of the six campaigns behind
IB's averaged a, in two the a at 412 or 440 nm is about equal to or above
the Kd measured in the same campaign. The tests below were chosen after
that look; what they will count as an answer is fixed here, before they
are run.

**The parts** (`tools/blue_end.py`, which reads the three files from
`sources/20290782/` and writes `examples/data/blue_end/`; a new part of
`closure_with_jerlov_kd.py` prints every figure):

1. *The two editions.* Jerlov (1968) over Jerlov (1976), at the
   wavelengths both printed, for the ten types. Recorded.
2. *The Kd each type's waters measured.* For every campaign kept by
   Williamson & Hollins, its measured Kd over Jerlov's at the same
   wavelength (the 1 nm tables, which interpolate linearly between the
   printed values), grouped by type and by the nearest of Jerlov's printed
   wavelengths within 12.5 nm: median, quartiles and count, against both
   editions.
3. *The IOPs against the Kd of the same campaign.* For each entry of the
   matched set, the Monte Carlo's Kd from the campaign's own a and b
   (section 94's options: pure water's share by Williamson & Hollins's
   own Eq. 8a, the sky of Gregg & Carder at an aerosol of 0.2; the sun at
   30 degrees, which the data do not record, 0 and 60 as a factor;
   NUC 2240's phase function, HAOCE 11's and AUTEC 8's, the lowest and
   highest bb/b of the stations, as a factor), over the Kd measured in it.
   Kd over the first penetration depth. Where the campaign's a is not
   positive, or b is below Eq. 8a's bw, the entry is recorded and not run.
4. *A against Kd within a campaign.* For every campaign with a and Kd at
   the same wavelength (the matched set, and the IOP campaigns of each
   type whose Kd campaign has the wavelength within 3 nm), whether the
   measured a is at or above the measured Kd. No radiative transfer
   calculation returns Kd below a (Gershun's law, a = mu K_E with mu at
   most 1; every Monte Carlo run of sections 92 and 94 has Kd/a of at
   least 1.012), so such an entry cannot be closed by any phase function,
   sun or sky.
5. *The spread.* For each blue cell of section 94 beyond the reach, the
   change in a that would close it (by the Monte Carlo, b held), in units
   of the standard deviation of the type's measured points and of the
   standard error (SD over the square root of the campaign count); and the
   difference between neighbouring types' measured a and b in units of
   their pooled SD.

**What will be read off, decided now.**

- Coastal types: if, at 425 nm, the median measured Kd of the campaigns
  typed 1C, 3C and 5C over Jerlov (1976) lies within 0.10 of what their
  averaged IOPs give (section 94: 0.59, 0.53, 0.66), and part 3's median
  for those types at 412 nm lies within 0.85 to 1.15, the documents say
  that the coastal blue gap is between the waters typed and Jerlov's 1976
  values, not in the IOPs or the calculation; and say against the 1968
  edition how much of it remains.
- IB: if the campaigns typed IB measured Kd within 0.90 to 1.15 of Jerlov
  (1976) at 425 to 475 nm, the IB gap is in the averaged IOPs, not in
  Jerlov's Kd; parts 4 and 5 then say whether it is within their spread
  and whether some campaigns' a cannot be closed at all. Which campaigns
  are right is not something this package can settle.
- Otherwise the documents say what was found, as it is.

None of this decides why Jerlov's 1976 coastal blue values are what they
are: Jerlov (1976) is not in hand, and its text is the only place that
could say.

**The data shipped.** `examples/data/blue_end/` holds what the parts read,
reduced from the three files (the campaign, its type, the wavelength and
the value; for `op_STEP_7_kab.csv`, the file as it is), with the
licence's attribution; not in the wheel. `sources/README.md` lists the
three files.

**Documents.** `OPEN_QUESTIONS.md`'s third question; DATA.md section 41;
the example's new part; NEXT_STEPS's items 5, 7 and 9 of section 0d.

**Version.** 1.15.7.

**Differences from the plan.**

- Part 2 grouped the campaigns by the nearest of Jerlov's printed
  wavelengths within 12.5 nm. Run, that put the many measurements at
  412 nm with 400 nm (12 nm away) and left 425 nm all but empty. Before
  any figure was read off, the grouping was changed to the bands the
  measurement wavelengths cluster in (410-414, 440-445, 486-491, 508-512
  and 550-560 nm, named 412, 443, 490, 510 and 555), each campaign against
  Jerlov's 1 nm table at its own wavelength, and only 310 to 700 nm, which
  both editions cover. The coastal criterion's "at 425 nm" is therefore
  read at 412 nm, and IB's "425 to 475 nm" at 412, 443 and 490 nm.
- No matched entry had a not positive or b below pure water's: none was
  left unrun.
- The closing a converged to a residual below 1e-4 in the logarithm of
  Kd but for IB at 475 nm, 4e-4, after eight secant steps; recorded in
  `closing_a.csv`.
- Part 3's "factor" is reported as how far the sun and the stations move
  the median of each type, not the range over single entries, which spans
  the entries' own spread (0.51 to 3.01 at 412 nm for the coastal types)
  and says nothing about the conditions.

**What was found** (2026-11-16).

- Coastal types: the campaigns typed 1C, 3C and 5C measured Kd at 412 nm
  of a median 0.59, 0.53 and 0.56 of Jerlov (1976), within 0.10 of their
  averaged IOPs' 0.59, 0.53 and 0.66; part 3's median at 412 nm is 0.90,
  0.93 and 1.06. The criterion is met: the coastal blue gap is between the
  waters typed and Jerlov's 1976 values. Against 1968 the measured Kd are
  0.85, 0.66 and 0.62.
- IB: the campaigns typed IB measured Kd of 1.02, 1.12 and 1.03 of Jerlov
  (1976) at 412, 443 and 490 nm. The criterion is met: the IB gap is in
  the averaged IOPs. Of its six IOP campaigns, two have a at or above
  their own Kd and two have a at 412 nm a third of it; closing the blue
  cells needs a 1.0 to 1.8 SD lower.
- a at or above Kd in the matched set: IB 3 of 11, II 9 of 88, III 30 of
  211, 1C 0 of 68, 3C 3 of 79, 5C 3 of 12.

## 96. What the literature says of the coastal blue, and what rests on the extension below 0.1 degree (1.15.8): the plan

Two things, agreed with the user on 2026-11-16.

**1. Why Jerlov's coastal blue is what it is: the literature.** Section 95
found that the waters Williamson & Hollins typed 1C, 3C and 5C measured
blue Kd of about half Jerlov's (1976), and that his 1968 values are lower
than his 1976 ones there. The user supplied chapter 10 of both editions.
Read, with the page numbers checked page by page (1976: book page = PDF
page + 126):

- Jerlov (1976), p. 133: the changes from 1968 that he states are at
  600 nm (higher for I, IA, IB and II) and for type III (lower at 550 and
  575, somewhat higher around 425 nm). No change to the coastal types is
  stated.
- Jerlov (1976), p. 137: the coastal types "are derived from observations
  along the coast of Scandinavia and western North America. These northern
  water masses are characterized by a relatively high amount of yellow
  substance. Some recent material (Aas, 1967, 1969 and Højerslev, 1974a)
  has substantially fortified the basis for this special classification."
- Jerlov (1968), pp. 122 and 124: the same origin, with "evidence that
  coastal waters which contain a variable amount of terrigeneous material
  show divergent behaviour in the shortwave part of the spectrum", and no
  mention of yellow substance.
- Aas, Højerslev, Høkedal and Sørensen (2013), Oceanologia 55(2), 471-482,
  doi:10.5697/oc.55-2.471, p. 477: in the open Nordic Seas "coastal types
  from 1 to 5 occur frequently. These coastal types are not real coastal
  waters with high contents of yellow substance and inorganic particles;
  they are caused by algal blooms"; p. 472: Jerlov (1978) reduced the
  coastal types to 1, 3 and 5.
- Aas & Højerslev (2001), Oceanologia 43(2), 139-168, p. 146: Jerlov's
  classification rests on linear relations between Kd at a wavelength and
  at 465 nm, whose constants "may change from one oceanic area to
  another" and are "valid only for the type of water from which they were
  obtained".

Not obtained: Jerlov (1978), Rep. Dept. Phys. Oceanogr. 36, Univ.
Copenhagen; Aas (1969), Rep. 6 of the same series; Højerslev's 1974
reports (numbered 1974a and 1974b differently by different authors); and
whatever Jerlov meant by "Aas, 1967" (perhaps Aas 1971, Sarsia 46,
"Irradiance in Hardangerfjorden 1967").

What the documents will say: Jerlov states no reason for the 1976 coastal
blue; he describes the coastal types as a special classification of
northern waters rich in yellow substance, fortified by new data in 1976.
That, and Aas et al.'s remark that waters of coastal Kd at 465 or 475 nm
need not be yellow-substance-rich, is consistent with section 95's
finding, since Williamson & Hollins typed campaigns by matching Kd over
all wavelengths. It is not shown to be the cause: the yellow substance of
the campaigns is not in the data. A regional split of the campaigns by
latitude and longitude was looked at (2026-11-16) and is not used: the
boxes were the author's, the northern European groups had 4 to 8
campaigns, and it was not planned.

Documents: DATA.md section 41 and `OPEN_QUESTIONS.md`'s third question;
NEXT_STEPS's item 13 of section 0d.

**2. What rests on the extension below 0.1 degree** (`OPEN_QUESTIONS.md`'s
second question). Petzold's report extends each vsf below 0.1 degree by a
power law and counts it in s, 3.4 to 14.5 percent at the eight stations
(DATA.md section 21), and `ScatteringFunction.mean_cosine` counts it at a
cosine of 1. Without it, the phase function is renormalised over 0.1 to
180 degrees and b becomes b (1 - f), f the share below 0.1 degree. From
the public API: the mean cosine (g - f) / (1 - f), the backscatter ratio
B / (1 - f), and the Henyey-Greenstein g for each of
`henyey_greenstein_fit`'s two methods (for the backscatter ratio, the HG
g whose backscatter is B / (1 - f), solved by bisection on HG's closed
form). And Kd, by the Monte Carlo: `petzold_sampler` gains an option to
start at 0.1 degree, off by default (when it draws the same numbers as
before; checked on a stored run). For each station, a = 0.1 per m, b/a of
0.5, 1, 3 and 10, the sun at 30 degrees, no sky: Kd over the first
penetration depth (i) as shipped, (ii) without the extension and b (1 - f)
(the light below 0.1 degree treated as unscattered), (iii) without it and
b kept (that light spread over 0.1 to 180 degrees). The same seed for the
three of each case.

What will be read off, decided now: the shift in mean cosine, B/S and the
HG g at each station; and, if (ii) moves Kd by less than 1 percent in
every case, the documents say Kd does not rest on the extension while the
mean cosine and g do; otherwise by how much it does.

Documents: `OPEN_QUESTIONS.md`'s second question; DATA.md section 21; the
example `phase_function_choice.py` gains a part (it is the example for
the reader who chooses a phase function); NEXT_STEPS's item 6 of section
0d.

**Version.** 1.15.8. Nothing shipped changes.

**Differences from the plan.**

- The plan quoted Aas & Højerslev (2001, p. 146) as saying that the
  relations on which Jerlov's classification rests are "valid only for the
  type of water from which they were obtained". On the page, that sentence
  is about their own relations for the Norwegian Sea (their Eqs. 9 and 10);
  of the relations behind the classification they say that the constants
  "may change from one oceanic area to another". DATA.md section 41 quotes
  each for what it is.
- `phase_function_choice.py` did not read `examples/data/` before; part 3
  does, and prints a note instead of the Kd when the runs are not there.
  The READMEs say so.

**What was found** (2026-11-16).

- Without the extension, the mean cosine falls by 0.004 to 0.015, B/S
  rises by 3.5 to 17.0 percent and the HG g of the backscatter fit falls by
  0.004 to 0.016 at the eight stations.
- Kd, by Monte Carlo over 32 cases: treating the light below 0.1 degree as
  unscattered moves it by -0.63 to +0.13 percent, under the 1 percent of
  the plan, so the documents say Kd does not rest on the extension;
  spreading that light over 0.1 to 180 degrees, b kept, moves it by +0.11
  to +4.40 percent.
- The example's first wording said the mean cosine and g rest on the
  extension "only in the third figure"; AUTEC 7's mean cosine goes from
  0.914 to 0.900, a change in the second. It now gives the size of the
  change.

**Added after the PR was opened** (2026-11-16). The user obtained and
supplied seven papers: Højerslev (1978), Højerslev & Aas (1991), Aas et
al. (2013) and Aas & Højerslev (2001) (the last two already read), and,
as possibly related, Topliss, Hunter & Simpson (1980), Kampa (1970) and
Jorde & Klavestad (1963). Read with the pages checked:

- Højerslev (1978), Limnol. Oceanogr. 23(5), 1076-1079,
  doi:10.4319/lo.1978.23.5.1076, p. 1078: "Jerlov's classification of
  coastal waters (Jerlov 1976) was selected for the purpose because it
  takes into consideration average optical conditions for coastal waters
  rich in yellow substance"; p. 1079: a daylight spectrum measured where
  the Baltic meets the Kattegat "is intermediate to and conforms with
  Jerlov's coastal types 3 and 5".
- Højerslev & Aas (1991), J. Geophys. Res. 96(C9), 17003-17005,
  doi:10.1029/91JC01822, pp. 17,003-17,004: the classification's values
  at 310 nm "seem to be based on six stations from the western Pacific and
  the Indonesian seas and one from the Mediterranean. These values were
  omitted in his last work [Jerlov, 1978], which may indicate that he
  doubted their representativity"; the Baltic, Kattegat, Skagerrak,
  German Bight and North Sea "are characterized by high contents of
  yellow substance".
- Topliss, Hunter & Simpson (1980), Mar. Environ. Res. 4, 65-79, p. 78:
  at one near-shore site in North Wales "all classes of coastal optical
  water type were present at some time of the year".
- Kampa (1970) is about the oceanic types in the eastern North Atlantic,
  and Jorde & Klavestad (1963) is part 4 of the Hardangerfjord series, on
  benthic algae, not Aas (1971), which is part 9; neither is used.

They add a contemporary of Jerlov's, from his institute, describing the
1976 coastal types as average conditions for coastal waters rich in
yellow substance, and the record that Jerlov dropped values he may have
doubted in 1978. They still state no reason for the coastal blue of 1976.
DATA.md section 41 and `OPEN_QUESTIONS.md`'s third question say so.

## 97. What the choice of pure water absorption does to the colour of the clearest water (1.15.9): the plan

`OPEN_QUESTIONS.md`'s first question puts numbers on how far the published
absorption spectra of pure water disagree (Pope & Fry over Mason et al.,
7.95 at 380 nm) and on what that does to a Jerlov type's absorption. It
does not say what it does to anything measured from above. The user chose
on 2026-11-16 to put it into the remote sensing reflectance of the
clearest water, which is the quantity Lee et al. (2015) inverted to get
theirs.

**The spectra.** The five the package ships: `pure_water_absorption_table`
with `pope1997`, `smith1981`, `mason2016` and `lee2015`, and
`pure_water_absorption()`, the aw Williamson & Hollins built their a on.
At 380, 400, 412, 443, 490, 510 and 550 nm, inside every one's range.

**Two waters**, so that the answer does not rest on one guess:

- (A) Pure seawater and nothing else: a = aw, bb = bbw = bw / 2, bw from
  Williamson & Hollins's Eq. 8a constants (0.00583 (400 / lambda)^4.322,
  `Water.source.scattering`). No particle is assumed. 380 to 550 nm.
- (B) Williamson & Hollins's IB, its contents on each aw: a = a_IB -
  aw_WH + aw, bb = bw / 2 + r (b - bw), as `Water.bb(particle_backscatter_
  ratio=r)` builds it. r is not known for any Jerlov type (DATA.md section
  10); all eight of Petzold's measured B/S, 0.013 to 0.044, are used. 412
  to 550 nm, where IB's a and b were measured (section 95 found IB's
  averaged a high in the blue; it is used as published).

**Rrs.** `lee2011_rrs` with the nadir coefficients (0, 0, 0); and, as a
second relation, `subsurface_rrs` with Gordon et al.'s (1988)
coefficients and `above_surface_rrs`. Warnings (Lee et al.'s fitted range
of bb / (a + bb)) are caught by type and reported.

**What will be read off, decided now.**

1. At each wavelength, the largest over the smallest Rrs among the five
   spectra, for (A) and, for each r, for (B).
2. For (B), the largest over the smallest Rrs among the eight r with Pope &
   Fry's aw. At each wavelength the documents say the choice of pure water
   moves Rrs more than the particles' backscatter ratio if the ratio of 1
   exceeds that of 2 for every r, less if it falls below it for every r,
   and otherwise that it depends on r.
3. The band ratios Rrs(443)/Rrs(550) and Rrs(412)/Rrs(550), which
   chlorophyll algorithms read: their range among the five spectra, for (A)
   and (B).
4. Whether the two Rrs relations agree on 1 to 3 within 10 percent; the
   documents use Lee et al.'s and say if they do not.

Nothing here says which spectrum is right.

**Documents.** `OPEN_QUESTIONS.md`'s first question; DATA.md section 29;
a part 8 of `examples/ocean_colour_and_secchi.py`; the figures in
`tests/test_quoted_figures.py`. No Monte Carlo: every number comes from the
package's own functions.

**Version.** 1.15.9.

**What was found** (2026-11-16), as read off in the plan:

1. Pure sea water: the five spectra give Rrs up to 6.85 times apart at 380
   nm, 4.90 at 400, 4.28 at 412, 2.62 at 443, 1.47 at 490, 1.18 at 510 and
   1.13 at 550. IB: 1.12 to 1.34 times, about the same for every r.
2. IB with Pope & Fry's water: the eight B/S move Rrs by 1.88 to 2.61
   times. At every wavelength from 412 to 550 nm the particles' ratio moves
   Rrs more than the choice of pure water, for every r.
3. Rrs(443)/Rrs(550): 10.73 to 24.75 in pure sea water, 2.03 to 2.84 in IB
   over all eight B/S; Rrs(412)/Rrs(550): 13.13 to 49.56 and 1.95 to 3.21.
4. Not within 10 percent everywhere. Gordon et al.'s relation gives IB's
   spreads within 3.3 percent and the same verdict at every wavelength,
   and pure sea water's within 5.7 percent from 443 nm; at 380 to 412 nm
   they differ by up to 26.4 percent. There pure sea water lies outside the
   bb / (a + bb) Lee et al. fitted (above 0.37) for Mason et al.'s and Lee
   et al.'s spectra at 380 to 412 nm and Williamson & Hollins's at 380 nm,
   and the package warns. The documents use Lee et al.'s relation and say
   so.

**Caught before the commit, by reading the output.** The example's first
wording said the violet figures "rest on an extrapolation of either
relation"; the package gives no fitted range for Gordon et al.'s, so it
now says only that they rest on Lee et al.'s outside its data, where the
two part.

## 98. Kd of the visible and of the whole shortwave from a and bb, and the euphotic depth (1.16.0): the plan

The user chose (2026-11-16) NEXT_STEPS's item 10 of section 0b, and then to
put it in the package, infrared and shortwave included. The papers, which
the user supplied, were read from their page images:

- Lee, Du, Arnone, Liew and Penta (2005), "Penetration of solar radiation
  in the upper ocean: A numerical model for oceanic and coastal waters",
  J. Geophys. Res. 110, C09019, doi:10.1029/2004JC002780. Not the Lee, Du
  & Arnone (2005) of `lee2005_kd` (C02016), which Lee et al. (2007) call
  2005a; this one they call 2005b.
- Lee, Weidemann, Kindle, Arnone, Carder and Davis (2007), "Euphotic zone
  depth: Its derivation and implication to ocean-color remote sensing",
  J. Geophys. Res. 112, C03009, doi:10.1029/2006JC003802.

**What they give.** With z the depth in metres and theta the sun's zenith
angle above the surface:

- Visible, 350-700 nm, energy, downwelling planar irradiance (2005, Eq. 7
  p. 5; Eq. 9 p. 6; Table 2 p. 7): K_VIS(z) = K1 + K2 / (1 + z)^0.5, the
  mean attenuation from 0 to z, with K1 = [chi0 + chi1 a(490)^0.5 + chi2
  bb(490)] (1 + alpha0 sin theta), K2 = [zeta0 + zeta1 a(490) + zeta2
  bb(490)] (alpha1 + alpha2 cos theta); chi = -0.057, 0.482, 4.221; zeta
  = 0.183, 0.702, -2.567; alpha = 0.090, 1.465, -0.667. Fitted to 300
  HydroLight runs: Pope & Fry's pure water, Petzold's average phase
  function, Gregg & Carder's sky, wind 5 m/s, the sun at 10, 30 and 60
  degrees (pp. 4-5); K_VIS 0.04-1.6 per m (p. 5); T_VIS 0.001-0.8, average
  error 9 percent above 0.003 (p. 7).
- Infrared, 700-2500 nm (Eq. 4 p. 3): K_IR(z) = [0.560 + 2.304 / (0.001 +
  z)^0.65] (1 + 0.002 theta), theta in degrees, fitted over 0.01-3 m and
  the sun 0-60 degrees, independent of the water.
- Shortwave (Eq. 11 p. 7): T(z) = F_VIS exp(-K_VIS z) + (1 - F_VIS)
  exp(-K_IR z), F_VIS the visible share of the shortwave just below the
  surface, which Lee et al. take as 0.424 from Mobley (1994).
- The depth where E_VIS is a fraction f of its surface value (2007,
  Eqs. 5-9 p. 3): with tau = -ln f, the smaller positive root of z^3 + y1
  z^2 + y2 z + y3 = 0, y1 = (K1^2 - K2^2 - 2 tau K1) / K1^2, y2 = (tau^2 - 2
  tau K1) / K1^2, y3 = tau^2 / K1^2. (Squaring K_VIS(z) z = tau gives
  exactly this cubic; checked by hand before the plan.) The paper takes
  E_VIS's depths for PAR's: different band, units and kind of irradiance,
  "less than 10%" apart in z (p. 4).

**The functions** (public; with no defaults; 1.16.0, a minor version):

- `lee2005_kvis(a490, bb490, depth_m, /, *, sun_zenith_deg)` -> K_VIS;
- `lee2005_kir(depth_m, /, *, sun_zenith_deg)` -> K_IR;
- `lee2005_shortwave_transmittance(a490, bb490, depth_m, /, *,
  sun_zenith_deg, visible_fraction)` -> T; `visible_fraction` has no
  default (Lee et al.'s 0.424 is Mobley's, and the share changes with the
  sky and the sun);
- `lee2007_depth_of_fraction(a490, bb490, /, *, sun_zenith_deg, fraction)`
  -> z; the euphotic depth is `fraction=0.01`.

They refuse what is not a number, inf and negative input, a fraction not
in (0, 1), and a sun not in [0, 90). Where K1 or K2 come out negative (K1
does for very small a: chi0 is negative) K_VIS can fall to or below zero
and the depth has no root; that is refused, not clipped. ProvenanceWarning
(the paper's own ranges): the sun outside 10-60 degrees (VIS) or 0-60
(IR); K_VIS outside 0.04-1.6 per m; T_VIS below 0.001; K_IR at depths
outside 0.01-3 m.

Tests: the coefficients against Table 2; the cubic's root put back into
K_VIS(z) z = tau; K_VIS at the surface and at depth from K1 and K2 by hand;
Eq. 4 at the surface; the refusals and warnings; scalars and arrays.

**Against what is shipped.** Solonenko & Mobley's (2015) a and b for all
ten types (inverted from Jerlov 1968, the edition of Table XXI), and
Williamson & Hollins's for IB-5C; bb = bw / 2 + r (b - bw) from each of
Petzold's eight B/S, since no source gives r for a type.

1. Jerlov (1977) quanta, 350-700 nm, 7 types: the depths of 30, 10, 3 and
   1 percent against `lee2007_depth_of_fraction`, the sun at 15 degrees
   for the oceanic types and 45 for the coastal (Solonenko & Mobley's
   Eq. 3 convention; Jerlov 1977's own sun is not recorded) and 0 to 60 as
   a factor. Read off: the ratio of the computed to the measured depth,
   and whether Jerlov's depth lies within what r and the sun make.
2. Jerlov (1968) Table XXI, the shortwave fraction against depth
   (`jerlov1968_solar_fraction`), the sun at the zenith for the oceanic
   types and 45 degrees for the coastal, as its footnote says, against
   `lee2005_shortwave_transmittance` with F_VIS = 0.424 (Lee et al.'s) and
   0.40 and 0.45 as a factor; and Paulson & Simpson's fit
   (`shortwave_parameters`) on the oceanic types. Read off: the ratio at
   each tabulated depth; at each depth, whether Lee et al.'s model or
   Paulson & Simpson's misses Table XXI by less, median over the oceanic
   types.
3. `par_profile`'s 1 percent depth (400-700 nm, Jerlov 1976 Kd, D65 as in
   `euphotic_zone.py`) beside both.

The 300-350 nm in Table XXI and not in Lee et al.'s 350-2500 nm is about 1
percent of the shortwave (Lee et al., p. 7); it is noted, not corrected.

**Where.** The VIS and euphotic functions in `jerlov/ocean_colour.py`
beside `lee2005_kd`; the IR and shortwave in `jerlov/shortwave.py`; parts
in `euphotic_zone.py` (1) and `solar_heating.py` (2); DATA.md section 42;
README, `docs/api.rst`, the CHANGELOG.

**Version.** 1.16.0: four public names.

**Differences from the plan.**

- 490 nm is not one of Solonenko & Mobley's or Williamson & Hollins's
  wavelengths; a(490) and b(490) are read between the tabulated ones, as
  `water(...).a(490)` does. The plan did not say how.
- E_VIS is called Ed (downwelling irradiance) in the 2005 paper and the
  "downwelling vector irradiance" in 2007; the docstrings give both, not
  the "planar" the plan said.
- Text that NumPy reads as a number ("0.1") is accepted for a490, bb490,
  depth_m, the sun and the fraction, as `lee2005_kd` already accepts it;
  only `visible_fraction` refuses it, with the check `_single` uses. The
  plan said non-numbers are refused; the shared helpers were not changed
  for this.
- The shortwave function warns of K_IR's fitted depths only above 0.01 m
  (not at 0, where T is 1 whatever K_IR is), and not below 3 m, where the
  paper says E_IR "is negligible" (p. 3). `lee2005_kir` warns at both.
- Comparison 2 reads off, besides the plan's ratios, how much F_VIS and r
  each move T. The F_VIS factor and the eight r were run; the sun was held
  at Table XXI's footnote, as planned.
- Comparison 3 (PAR's 1 percent depth from Jerlov's 1976 Kd) is printed
  in `euphotic_zone.py` part 7 for the 1 percent level only.

**What was found** (DATA.md section 42).

- Jerlov's (1977) quanta levels: Lee et al.'s depths are a median 1.13 of
  his with Solonenko & Mobley's a and b, and 0.91 with Williamson &
  Hollins's; r and the sun together move a depth by up to 2.4 times, and
  his depth lies within that in 38 of 48 cells. Outside: with Solonenko &
  Mobley's IOPs, the 1 percent level of IA and IB (too deep); with
  Williamson & Hollins's, every level of IB and II (too shallow). For I
  and IA the model from a and bb is nearer his 1 percent depth than PAR
  from his own (1976) Kd and D65 (1.23 and 1.28 against 1.62 and 1.43).
- Table XXI: at 1 m Lee et al.'s T is 0.91 to 1.08 of the table over the
  ten types, against Paulson & Simpson's 0.98 to 1.46 over the oceanic
  five; the model misses less than the fit in 3 or 4 of the five oceanic
  types at 1 to 10 m, and in at most 1 below. F_VIS of 0.40 and 0.45 moves
  T by 4.3 to 6.1 percent; r moves it more, for the turbid types from 2 m.
- Solonenko & Mobley's b(490) of I and IA rests on values flagged suspect
  and warns; with their I and IA, the model's K_VIS falls below 0.04 per m
  at the deeper levels, outside its fit, and warns.

## 99. The sea surface's reflectance factor rho, and Rrs from above-water radiances (1.17.0): the plan

The user chose (2026-11-16) NEXT_STEPS's item 8 of section 0b, supplied
both papers, and chose to ship both tables and how to read between their
points:

- Mobley (1999), "Estimation of the remote-sensing reflectance from
  above-surface measurements", Appl. Opt. 38, 7442-7455,
  doi:10.1364/AO.38.007442.
- Mobley (2015), "Polarized reflectance and transmittance properties of
  windblown sea surfaces", Appl. Opt. 54, 4828-4849,
  doi:10.1364/AO.54.004828.

**What they give.** Rrs = Lw / Ed (Eq. 1), and Lw is estimated as Lt -
rho Ls, Lt the radiance the radiometer sees looking at the sea and Ls the
sky radiance in the mirror direction (Eq. 4); with Ed from a grey plaque,
Rrs = (Lt - rho Ls) / (pi Lg / Rg) (Eq. 6). rho is "not an IOP of the sea
surface": it depends on the sun, the viewing direction, the wind, the sky
and the wavelength. The 1999 paper recommends viewing 40 degrees from the
nadir and 135 from the sun, and says rho = 0.028 there is acceptable only
below 5 m/s. The 2015 paper redoes rho with surfaces from wave spectra and
polarised ray tracing, for a single-scattering Rayleigh sky, and finds a
factor of two spread where the 1999 method gave less than 20 percent.

**The tables.** Neither paper prints its table. Both are on the Ocean
Optics Web Book ("Surface Reflectance Factors", page updated 2021-02-11;
the site is under a Creative Commons Attribution licence), downloaded
2026-11-16:

- `rhoTable_AO1999.txt` (MD5 aefcb0da753be57f5e84cdd6951ba76a): 550 nm,
  Cox-Munk surfaces, unpolarised, the Harrison & Coombes clear sky; wind
  0-14 m/s every 2, sun 0-80 degrees every 10; 118 viewing directions
  (nadir angle 0, 10, ..., 80 and 87.5; azimuth from the sun 0-180 every
  15), each the mean over a 10 by 15 degree quad. Its Theta is the
  direction of travel of the reflected photons from the zenith, which is
  the radiometer's angle from the nadir, and its Phi-view the azimuth from
  the sun. 8496 values.
- `rhoTable_AO2015.txt` (MD5 b24599f57b205435eaf95c161d624cf9): FFT
  surfaces, polarised ray tracing, Rayleigh single-scattering sky at 550
  nm, fully developed sea, the sun's rays along the wind; wind 0, 2, 4, 5,
  6, 8, 10, 12, 14 and 15 m/s, sun 0-80 every 10 and 87.5; the same 118
  directions. 11800 values. Its header calls it "a preliminary table for
  use during review" whose "final table will be placed online once the
  above paper has been accepted"; the page offers it as the 2015 paper's
  revised table. That is recorded, not resolved.

Checks made before the plan: the 2015 table gives 0.0179-0.0411 at 5 m/s
for the conditions of the paper's Fig. 18 (sun 30 and 60, azimuth 90 and
135, nadir 40), as the paper's text says, and 0.0449 at 10 m/s, sun 40,
(40, 135), the paper's 0.045; at 10 m/s it gives 0.0199-0.0457 where the
text says 0.0195-0.0458. The 1999 table gives 0.0336 at 10 m/s, sun 30,
(40, 135), where the paper's Table 1 prints 0.0337 for its clear sky; the
paper's runs were at 0, 2, 5, 10 and 15 m/s, the table's at 0 to 14 every
2.

**Shipped** as `jerlov/data/mobley1999_rho.csv` and
`mobley2015_rho.csv` (wind_speed, sun_zenith_deg, view_nadir_deg,
view_azimuth_deg, rho, every value as printed), written by
`tools/build_mobley_rho.py` from `sources/mobley_rho/`, which checks the
MD5s and the counts above. NOTICE and DATA.md give the source and the
licence; the files themselves are not in version control (sources/).

**The functions** (public, 1.17.0):

- `mobley_rho(*, source, wind_speed, sun_zenith_deg, view_nadir_deg,
  view_azimuth_deg)`: rho from one table, `source` "mobley1999" or
  "mobley2015" with no default. Wind and sun are interpolated linearly
  between the table's points; the viewing direction must be one of the
  table's (each value is a mean over its quad, so a value between quads
  would mix two fields of view); at nadir 0 the azimuth is not used.
  Outside the table's wind and sun, refused. Numbers or arrays that
  broadcast. The 550 nm and the sky each table assumes are in the
  docstring. The 2015 table gives a ProvenanceWarning, as its own header
  calls it preliminary; the 1999 table does not.
- `rrs_from_above_water(lt, lsky, ed, /, *, rho)`: (Lt - rho Lsky) / Ed,
  Eq. (1) with Eq. (4); rho has no default; negative results are kept
  (they say the rho was too large) and NaN passes. Mobley's Eq. 7 (taking
  off Rrs at 750 nm) is not applied; the docstring says so.

**Tests.** The counts, grids and MD5-checked values above; the checks
above against the papers; interpolation equal to the table at its points
and between two points linear; refusals (direction not on the grid, wind
or sun outside, no source, unknown source); the Rrs arithmetic.

**Example.** A part of `ocean_colour_and_secchi.py`: for Jerlov IB with
section 97's IOPs, Lt / Ed made from its Rrs plus rho Lsky / Ed, with
Lsky / Ed that of a uniform sky carrying Gregg & Carder's diffuse
irradiance (Lsky = Ed,diffuse / pi; a stand-in, said as such), then Rrs
recovered with rho from the 1999 table, the 2015 table and 0.028, at
(40, 135) and at (30, 90), and what QAA makes of each. Read off: the
error in Rrs at 443, 555 and 670 nm and in QAA's a(443).

**Documents.** DATA.md section 43; README; docs/api.rst; NOTICE;
sources/README.md; .zenodo.json; CHANGELOG. Version 1.17.0: two public
names.

**Differences from the plan.**

- A viewing azimuth outside 0-180 degrees is refused, not folded: the
  tables give 0-180 only, and neither paper says the field is symmetric
  about the sun's plane for every case (the 2015 one has the wind along
  the sun's rays).
- The wind, sun and viewing angles refuse NaN (they are conditions, not
  spectra); `rrs_from_above_water` lets NaN through as a gap, as the
  package does for spectra.
- The 1999 file lists its azimuths from 180 down; the build checks that
  every grid point is there once rather than their order.
- The example's 5 m/s lies between the 1999 table's 4 and 6 m/s and is
  interpolated. Recovering with the 2015 rho what the 1999 rho made gives
  a negative Rrs(670), which QAA refuses; the example prints that rather
  than an a(443). Its atmosphere repeats that of `sunlight_and_d65.py`,
  with tools/sm_closure.py's aerosol, as an example may not import a tool.

**What was found** (DATA.md section 43).

- The 2015 table reproduces the paper's 0.0179-0.0411 at 5 m/s and its
  0.045 of Fig. 19, but at 10 m/s gives 0.0199-0.0457 against the text's
  0.0195-0.0458; its header calls it preliminary.
- The 1999 table gives 0.0336 where the paper's Table 1 prints 0.0337, and
  its winds (0-14 every 2) are not the paper's runs (0, 2, 5, 10, 15).
- At (40, 135), sun 30, 5 m/s: 0.0283 and 0.0411. In Jerlov IB, with a
  uniform sky's Lsky / Ed, the choice of table moves Rrs by 16, 71 and 619
  percent at 443, 555 and 670 nm and QAA_v6's a(443) by 37 percent, or
  makes Rrs(670) negative; at (30, 90) the tables differ by 0.0018, and
  recovering with one what the other made is off by 2 to 88 percent.

## 100. Scatter correction of reflective-tube absorption measurements (1.18.0): the plan

The user chose (2026-11-16) all four of NEXT_STEPS section 0b's B items
still open; this is item 9. Read: Röttgers, McKee & Woźniak (2013),
"Evaluation of scatter corrections for ac-9 absorption measurements in
coastal waters", Methods in Oceanography 7, 21-39,
doi:10.1016/j.mio.2013.11.001, which states the methods as equations and
tests them against a PSICAM. Zaneveld, Kitchen & Moore (1994), "The
scattering error correction of reflecting-tube absorption meters", Proc.
SPIE 2258, 44-55, doi:10.1117/12.190095, the origin of the proportional
method, has been asked of the user; what it adds is recorded when it is
read.

**What Röttgers et al. give** (their Table 1 and Eqs. 1-5; am and cm the
absorption and attenuation the instrument reads after its temperature,
salinity and pure-water corrections; 715 the ac-9's reference channel):

- flat (Eq. 1): a = am - am715
- proportional (Eq. 2b; 2a with ec = 1): a = am - am715 [(1/ec) cm - am]
  / [(1/ec) cm715 - am715]
- flat+ (Eq. 3): a = am - (am715 - a715)
- proportional+ (Eq. 4): a = am - (am715 - a715) [(1/ec) cm - ac] /
  [(1/ec) cm715 - a715], ac "either am or a" (they found the difference
  negligible)
- a715 estimated from am715 (Eq. 5): a715 = 0.212 am715^1.135 (n = 85,
  r2 = 0.930, natural samples, cultures left out)
- ec: 1 (no correction of the attenuation) or 0.56, which they took from
  Boss et al. (2009) for turbid water and the ac-9's 0.93-degree
  acceptance angle.

Eq. 4 with a715 = 0 does not become Eq. 2b: the denominators differ by
am715. Each is implemented as printed, under its own name, and the
difference is recorded (DATA.md section 44).

**The functions** (public; no defaults):

- `rottgers2013_scatter_correction(am, cm, am_ref, cm_ref, /, *, method,
  ec=None, a_ref=None)`: method one of "flat", "proportional", "flat+",
  "proportional+"; ec required for the proportional methods and refused
  for the flat ones; a_ref (the true absorption at the reference
  wavelength) required for the "+" methods and refused for the others.
  In proportional+, ac is am (measurable). The reference wavelength is
  the caller's: am_ref and cm_ref are values.
- `rottgers2013_a715(am715, /)`: Eq. 5, with a ProvenanceWarning where
  am715 lies outside the range of their natural samples' fit (read from
  their Fig. 4: about 0.02 to 8 per m), since the fit is theirs and for
  715 nm on an ac-9.

Refused: inf, a negative or zero denominator; NaN passes as a gap.

**Tests.** Each equation by hand; ec = 1 makes Eq. 2b into Eq. 2a; a715 =
0 in Eq. 3 gives Eq. 1; Eq. 4 with a715 = 0 is not Eq. 2b (the recorded
difference); Eq. 5 at points; refusals.

**Example.** `from_one_measurement.py` gains a part: with a and b of
Jerlov types and each of Petzold's eight VSFs, am and cm made by losing
the light scattered beyond the reflective tube's angle (from Zaneveld et
al. 1994, once read) and gaining that within the c-meter's 0.93 degrees,
and a(715) of the type; then a recovered by each method. If Zaneveld et
al. cannot be had, the example is left out and that is said.

**Documents.** DATA.md section 44; README; docs/api.rst; CHANGELOG;
.zenodo.json. 1.18.0: two public names.

**Differences from the plan.**

- Zaneveld et al. (1994) arrived before the code was finished (the user
  supplied it with three other papers). Their Eq. (21) is Röttgers et
  al.'s Eq. (2a); they derive it with the reference at 712 nm.
- The example's tube is Zaneveld et al.'s: 0.25 m, a perfect reflector up
  to 41 degrees (the R = 100 percent case of their Eqs. 5-6, so no
  reflection counts are needed), a = 0.4 per m. The c-meter's 0.93
  degrees is Röttgers et al.'s, after Boss et al. (2009). The true a(715)
  is set to 0, 0.002 and 0.01 per m, not taken from a type: Williamson &
  Hollins's a(715) is itself a corrected measurement.
- The example integrates with its own trapezoid rule, as numpy.trapezoid
  is NumPy 2 only, and passes on any warning but Eq. (5)'s.

**What was found** (DATA.md section 44).

- With a(715) = 0, Eq. (4) is not Eq. (2b): the correction differs by
  (cm715 - am715) / cm715, and in the example proportional+ is then off by
  2.6 to 9.9 percent where proportional is exact.
- From Petzold's stations, ea is 5.7 to 12.5 percent; HAOCE 11's 5.7
  matches Zaneveld et al.'s "Coastal mixed", the others are not
  identified. ec within 0.93 degrees is 16 to 27 percent, larger than any
  of Zaneveld et al.'s Mie models at 0.9 degrees.
- With a(715) = 0.01 per m in Jerlov III, the flat and proportional
  methods fall 28 to 40 percent short at 555 and 676 nm.

## 101. Morel's (1988) Kd from the pigment concentration, as a second edition beside 2001 (1.19.0): the plan

NEXT_STEPS section 0b, B, item 11, chosen by the user with the rest of B
(2026-11-16); the paper supplied by the user: Morel, A. (1988), "Optical
modeling of the upper ocean in relation to its biogenous matter content
(case I waters)", J. Geophys. Res. 93(C9), 10749-10768,
doi:10.1029/JC093iC09p10749.

**What it gives.** K(lambda) = Kw(lambda) + chi(lambda) C^e(lambda) (Eq. 9,
p. 10,753), Kw = aw + bw/2 for pure sea water (Eq. 8), with Table 2 (p.
10,754): Kw, chi and e every 5 nm from 400 to 700 nm, 61 rows, from 176
K spectra. C is the pigment concentration, Chl a + Pheo a, mg m^-3,
averaged over the layer; Morel & Maritorena (2001) use Chl a (+ divinyl
Chl a) by HPLC. The paper runs the model from 0.03 to 30 mg m^-3 (Figs.
10, 12, 13). Beyond 650 nm "the chi and e values ... are only extracted
from the mesotrophic and eutrophic waters" (p. 10,755), and Fig. 6 shows
the number of spectra falling from about 170 to few there.

Table 2 was read from the page image and the text layer, which agree in
all 61 rows. Checked before the plan: Kw(450) = 0.0168 is the 0.0168 of
Fig. 7a's ordinate, K450 - 0.0168. And: Morel & Maritorena's (2001) chi
and e are the 1988 values exactly from 560 nm to 700 nm (29 rows), where
DATA.md section 27 says, after their p. 7168, "beyond 590-600 nm"; their
Kw differs at every wavelength. This also explains section 27's
unexplained rounding of chi and e from 560 nm.

**Shipped.** `jerlov/data/morel1988_kd.csv` (wavelength_nm, Kw_per_m,
chi_per_m, e_exponent, status, note), from literals in
`tools/build_morel1988.py`, which checks the Fig. 7a value and that 560-
700 nm equal the shipped `morel2001_kd.csv`'s chi and e. Rows above 650 nm
carry a note.

**Function.** `morel1988_kd(wavelengths, /, *, pigment_mg_m3)`: as
`morel2001_kd`, linear between the 5 nm points, 400-700 nm, refused
outside; the argument named for what it is (Chl a + Pheo a), no default;
a ProvenanceWarning outside 0.03-30 mg m^-3, and beyond 650 nm.

**Example.** A part of `ocean_colour_and_secchi.py`: the two editions'
Kd at 0.03, 0.3, 3 and 30 mg m^-3, at 412, 443, 490, 555 and 670 nm,
their ratio, and where the difference lies (Kw below 560 nm; chi and e
also below 560 nm; only Kw above). The nearest Jerlov type for each, as
part 4 does for 2001.

**Documents.** DATA.md section 45, and section 27 corrected (its "590-600"
and its rounding note) with a pointer; README; docs/api.rst; CHANGELOG;
.zenodo.json. 1.19.0: one public name.

**Differences from the plan.**

- The example's split of the change at 412 nm takes Kw as each function
  at a vanishing C (1e-12 mg m^-3), under a suppressed warning, rather
  than reading the tables; the difference is below 1e-8 per m.
- The example records the 1988 function's own warning beyond 650 nm and
  says it in its text rather than adding it to part 8's list, which is of
  the warnings the other parts report.

**What was found** (DATA.md section 45).

- Morel & Maritorena's (2001) chi and e equal Morel's (1988) from 560 nm,
  29 rows; section 27's "beyond 590-600 nm" was their text, not their
  table, and is corrected there with a pointer.
- At 0.03 mg m^-3, 2001's Kd is 0.69 of 1988's at 412 nm; the change in
  Kw is 1.23 times the whole change. At 0.3 and above the editions agree
  within 9 percent from 412 to 670 nm, and give the same nearest Jerlov
  type; at 0.03 they give IA (1988) and I (2001).

## 102. The clearest natural waters: Morel et al. (2007) (1.20.0): the plan

NEXT_STEPS section 0b, B, item 12; the paper supplied by the user: Morel,
Gentili, Claustre, Babin, Bricaud, Ras and Tièche (2007), "Optical
properties of the 'clearest' natural waters", Limnol. Oceanogr. 52(1),
217-229, doi:10.4319/lo.2007.52.1.0217. Measurements in the South Pacific
gyre (BIOSOPE, November 2004).

**What it gives in tables** (the Kd and R spectra are figures only):

- Table 1 (p. 220): eight stations, STB-4 to STB-15: position and date;
  [Chl] at 5 m and at 30-40 m; Zeu; the depth and [Chl] of the deep
  maximum; Kd at 420 and 310 nm; ap at 420 and 310 nm; Rmax and its
  wavelength; derived atot at 420 and 310 nm and ay1 and ay2 at 310 nm.
- Table 2 (p. 224): aw1, 300-500 nm every 5 (Buiteveld et al. 1994 from
  Boivin et al. 1986 below 366 nm, Pope & Fry 1997 from 420 nm, a smooth
  join between); aw2, 300-370 nm (from Quickenden & Irvin 1980, joined
  at 366 nm); bsw, 300-500 nm (Buiteveld et al. times 1.30 for salt);
  bbsw = bsw / 2. They call aw1 and aw2 a "tentative upper bound" for pure
  water from in situ data.

Checks made before the plan: ay2 - ay1 at 310 nm should be aw1(310) -
aw2(310) = 0.0183 for every station, since atot and ap are shared; it is
0.0182 for six and 0.0082 for GYR-5 and STB-14, so one of their ay values
is likely misprinted by 0.0100. The Fig. 5 caption gives Morel &
Maritorena's (2001) Kbio(420) = 0.1227 [Chl]^0.659, which is their Table
2's chi and e at 420 nm rounded. Table 2's aw from 420 nm should be Pope
& Fry's: to be checked against the shipped pope1997_aw.csv.

**Shipped.** `jerlov/data/morel2007_aw.csv` (wavelength_nm, aw1_per_m,
aw2_per_m, bsw_per_m, status, note) and `morel2007_stations.csv`
(station, then the quantities of Table 1, one column each, with status
and note), from literals in `tools/build_morel2007.py`, which runs the
checks above. The two ay2 values are `suspect`, kept as printed.

**Public.**

- `pure_water_absorption_table` gains `"morel2007"` (aw1, 300-500 nm)
  and `"morel2007_aw2"` (aw2, 300-370 nm); bsw is in the table, not
  returned.
- `morel2007_stations()` -> a tuple of `ClearWaterStation` (frozen
  dataclass, the quantities of Table 1 as attributes, with units in the
  names); a flagged value comes with a ProvenanceWarning when read
  through the function's records' `statuses`.

**Example.** A part of `ocean_colour_and_secchi.py`: each station's
Kd(420) beside Morel & Maritorena's (2001) and Morel's (1988) Kd at its
[Chl] at 5 m, Jerlov's (1976) type I, Austin & Petzold's (1986) type I
and pure sea water (aw + bsw / 2, from each pure water table that covers
420 nm). Read off: how much lower the clearest waters are than Jerlov I.

**Documents.** DATA.md section 46; README; docs/api.rst; CHANGELOG;
.zenodo.json. 1.20.0: two public names.

**Differences from the plan.**

- The caption's "the values beyond 420 nm are those of Pope and Fry" was
  checked and does not hold at 425, 435, 445 and 455 nm, where aw1 is the
  mean of Pope & Fry's neighbours; the build checks that instead.
- `morel2007_stations()` warns on every call while two rows are suspect,
  as `water()` does for flagged values, rather than through the records.
- The example's pure sea water is the paper's own aw1 + bsw / 2 at 420 nm,
  not every pure water table: bsw is theirs, and the others would mix
  scattering of another salinity.

**What was found** (DATA.md section 46).

- ay2 - ay1 at 310 nm is 0.0100 short at GYR-5 and STB-14: a likely
  misprint, flagged.
- aw1 is Pope & Fry's at every 10 nm from 420 nm, and the mean of their
  neighbours at 425-455 nm.
- The stations' Kd(420) is 0.52 to 0.99 of Jerlov's type I, below Austin
  & Petzold's pure sea water at seven of eight, and 0.71 to 0.97 of Morel
  & Maritorena's Kd at the same chlorophyll.

## 103. The f and Q factors for a nadir view: Morel et al. (2002), Appendix B (1.21.0): the plan

NEXT_STEPS section 0b, B, item 7; the paper supplied by the user: Morel,
Antoine & Gentili (2002), "Bidirectional reflectance of oceanic waters:
accounting for Raman emission and varying particle scattering phase
function", Appl. Opt. 41(30), 6289-6306, doi:10.1364/AO.41.006289.

**What can be had.** The full tables of f and f/Q (7 wavelengths, 6 sun
angles, 6 Chl, 17 nadir angles by 13 azimuths) are on an anonymous ftp
server (oceane.obs-vlfr.fr, Appendix A) that does not answer from here.
Appendix B prints, for the radiance from the nadir (theta' = 0) and with
Raman emission included, linear fits in (1 - cos theta_s):

- Eq. (B1), Table 1: f(theta_s) = f0 + Sf (1 - cos theta_s), "within
  this domain" 0 < theta_s < 60, departure from linearity "less than 0.5%
  when theta_s < 45 deg and may reach 2% in some cases (when theta_s =
  60 deg)";
- Eq. (B2), Table 2: Qn(theta_s) = Q0 + SQ (1 - cos theta_s), 0-60
  degrees, "the relative error always remains below 1%";
- Eq. (B4), Table 3: (f/Qn)(theta_s) = f0/Q0 + Sf/Q (1 - cos theta_s),
  acceptable "even as great as theta_s = 75 deg", relative errors "might
  reach +-3.4%";
- Eq. (B3): [Lw]N^ex = [Lw]N (f0/Q0) (f/Qn)^-1, the exact normalised
  water-leaving radiance for the in-water (nadir) method.

Each for 412.5, 442.5, 490, 510, 560, 620 and 660 nm and Chl 0.03, 0.1,
0.3, 1, 3 and 10 mg m^-3, case 1 water. f is that of R = Eu/Ed = f bb/a
(Eq. 11), Q = Eu/Lu (Eq. 10). The 252 numbers were read from the text
layer and checked against the page images (including the minus signs of
Sf/Q at 0.03 and 0.1 mg m^-3).

**Checks the paper allows.** Table 3's f0/Q0 against Table 1's f0 over
Table 2's Q0 (separate fits, so close, not equal); the paper's ranges:
f0/Q0 "0.08-0.12", in the blue "between 0.086 and 0.097", Q0 "from
approximately 3.1 to 4.4"; and its Eq. (17), Qn = 5.20 - 1.82 cos theta_s
from measurements at 490 nm and Chl 0.1 mg m^-3, which the paper says
agrees with its predictions over 0-45 degrees.

**Shipped.** `jerlov/data/morel2002_nadir_fq.csv` (quantity, chl_mg_m3,
wavelength_nm, value; 6 quantities x 6 x 7 = 252 rows), from literals in
`tools/build_morel2002.py`, which runs the checks.

**Public.** `morel2002_nadir_fq(wavelength_nm, /, *, chlorophyll_mg_m3,
sun_zenith_deg)` -> `NadirFQ` (frozen dataclass: f, q, f_over_q (B4), and
`correction` = (f0/Q0) / (f/Qn) of Eq. B3 from B4). The wavelength and the
Chl must be the table's own (the paper fitted each separately and gives
no rule between them); the sun 0 to 75 degrees, with f and q NaN above 60
(not fitted there) and a ProvenanceWarning from 60 on. Scalar inputs.

**Example.** A part of `ocean_colour_and_secchi.py`: the correction of Eq.
(B3) for the sun at 0-75 degrees and each Chl, at 412.5 and 560 nm;
Eq. (17) against Table 2 at 490 nm; Table 3 against Tables 1 and 2.

**Documents.** DATA.md section 47; README; docs/api.rst; CHANGELOG;
.zenodo.json. 1.21.0: two public names.

**Differences from the plan.**

- The text's "0.08 - 0.12" for f0/Q0 is rounded: the table goes to
  0.078632. The build checks the table's own range, and DATA.md section
  47 says so.
- Eq. (17) is Aas & Højerslev's from 465-474 nm; the paper compares it
  with its values at 490 nm and 0.1 mg m^-3, and so does the example.

**What was found** (DATA.md section 47).

- Table 3's f0/Q0 is within 1.37 percent of Table 1 over Table 2.
- Table 2 is within 2.6 percent of Eq. (17) at 0-45 degrees.
- The correction of Eq. (B3) is within 0.22 percent of 1 at 0.1 mg m^-3
  at 412.5 and 560 nm (0.52 percent at the worst wavelength),
  falls to 0.825 at 560 nm, 10 mg m^-3 and the sun at 75 degrees, and
  rises to 1.034 at 0.03 mg m^-3 there.

## 104. Morel et al.'s (2002) full f/Q tables, read from the user's own copy (1.22.0): the plan

Section 103 left the views other than the nadir out: their tables are on
the authors' anonymous ftp server, which did not answer from the
container. The user fetched them from their own machine (2026-11-16):
`ftp://oceane.obs-vlfr.fr/pub/gentili/AppliedOptics2002/`, two files,
`DISTRIB_fQ_with_Raman.tar.gz` (173,005 bytes, MD5
21c7afc6c6d3c1963311d6880456f7bc, dated 18 June 2003) and
`lin-approx.tar` (10,240 bytes, MD5 f003e7f20a5d464ebbda2dcf21690c68). The
second is also inside the first, byte for byte.

**What is in it.** README_FIRST, foQ.info, f.dat, D_foQ_pa/ (252 files,
foQ_<wavelength>_<sun>_<Chl>, each 17 nadir angles by 13 azimuths, values
to four decimals), rgoth_Ebuchi.dat (the surface factor, 91 nadir angles
0-90 for winds 00, 04, 06, 08, 16 and "xx", a flat ocean), lin-approx.tar,
a Fortran reader and its reference output. Only the tables with Raman
emission are distributed, though the paper describes two sets. Nadir
angles in water 1.078, 3.411, ..., 48.83 degrees; "the value for the
first nadir angle (1.078 deg) is to be used for theta' = 0" (paper,
Appendix A); azimuths 0-180 every 15, with the README's convention:
0 when the sensor and the sun are on opposite sides of the vertical, 180
on the same side.

**Licence.** No file states one; the README gives only a contact
address. The user chose (2026-11-16) not to ship the tables: the package
reads the user's own copy of the archive, checks its MD5, and refuses
another. `sources/README.md` and DATA.md say how to get it.

**Checks made before the plan.** The six tables of lin-approx.tar equal
the shipped `morel2002_nadir_fq.csv` (the paper's printed Appendix B) in
all 252 values. f.dat at theta_s = 0 is within 0.62 percent of Table 1's
f0, and the f/Q of the first nadir row at theta_s = 0 within 1.19 percent
of Table 3's f0/Q0: fits against the values they were fitted to. The
paper says the surface factor was given "for wind speeds W = 0, 4, 10,
and 16 m s^-1"; the file has 0, 4, 6, 8 and 16 and a flat surface, and
no 10.

**Public.** `morel2002_fq_tables(path, /)` -> `Morel2002FQTables`, which
reads the archive (no extraction) and offers:

- `f(wavelength_nm, *, sun_zenith_deg, chlorophyll_mg_m3)`;
- `f_over_q(wavelength_nm, *, sun_zenith_deg, chlorophyll_mg_m3,
  nadir_deg, azimuth_deg)`; nadir_deg one of the table's or 0, which
  takes the 1.078 row as the paper says;
- `surface_factor(*, wind, nadir_deg)`, the R-gothic of rgoth_Ebuchi.dat,
  wind one of "flat", 0, 4, 6, 8, 16.

Every argument must be one of the table's own values (the paper gives no
rule between them), no defaults. A wrong MD5 is refused with how to get
the right file.

**Tests.** The reading and the checks above, on a small archive of the
same layout built in the test with its MD5 patched in; and, where
`sources/morel2002/DISTRIB_fQ_with_Raman.tar.gz` exists (never in CI),
the real archive against the figures quoted.

**Documents.** DATA.md section 48; sources/README.md; README;
docs/api.rst; CHANGELOG; .zenodo.json. 1.22.0: two public names.

**Differences from the plan.**

- No example: the archive is not in CI, and an example that needs a file
  the reader must fetch would not run there. The README shows the call.
- The test of the real archive reads lin-approx.tar from inside the
  archive and compares it with the shipped Appendix B, value by value.

**What was found** (DATA.md section 48).

- The paper's printed Appendix B equals the distributed lin-approx.tar in
  all 252 values.
- f.dat at a zenith sun is within 0.62 percent of Table 1's f0, and the
  nadir row of f/Q within 1.19 percent of Table 3's f0/Q0.
- R-gothic is for winds 0, 4, 6, 8 and 16 m/s and a flat sea; the paper
  says 0, 4, 10 and 16.

## 105. A review after 1.22.0: small inconsistencies, and Eq. (B1) against the archive's own f (1.22.1): the plan

A review of the functions added in 1.16.0-1.22.0 (the review of section
80 went up to 1.10.1, that of section 88 to 1.15.0) found no wrong value.
It found the inconsistencies below, and one thing about the data. No
shipped value changes; 1.22.1 is a patch release.

**1. `morel2002_nadir_fq` is the one positional-only public function
without `_data.positional_only()`.** All the others (50, of which those
added since 1.0 by the practice of section 86's "Differences from the
plan") take a keyword for the positional argument with a FutureWarning;
this one raises TypeError. It gets the decorator. Only calls that failed
now work, with the warning.

**2. Its docstring still says the full tables are "on a server this
package could not reach".** Since 1.22.0 they are read by
`morel2002_fq_tables`; the docstring says so.

**3. Its arguments are checked with `float()`**, which takes text
("412.5") and gives a NaN a message about the table's wavelengths. It
takes the check every other function of one number uses: one finite
number, else ValueError. Text, which the docstring never offered, is
refused from 1.22.1. A refusal of an input that was never offered is
what section 81 did with infinity in a patch release.

**4. One check, three copies.** `sky._number`, `absorption_meter._number`
and `fq_tables._one` are the same function. They become one,
`_data.finite_number`, with the same message; `morel2002_nadir_fq` uses
it too. As before it accepts what NumPy counts as a number, a bool among
them; refusing bools everywhere is not this release's change.

**5. The flat methods of `rottgers2013_scatter_correction` keep a gap in
cm.** `cm` is not used by Eqs. (1) and (3), but the result is NaN where
cm is NaN. The behaviour stays (a patch changes no value): a gap at one
wavelength of the measurement is a gap in what the measurement gives
there, whatever the method. The docstring says it, and a test pins it.

**6. A NaN wavelength is refused with a message about the range.**
`morel2001_kd`, `morel1988_kd`, `bricaud1995_aph` and `morel2001_bbp`
say "wavelengths must lie within 350-700 nm" for a NaN. They say
"wavelengths must be numbers, not NaN" first, the words of
`water._require_number`. Still ValueError.

**7. Eq. (B1) against the archive's own f.dat, with the sun away from
the zenith.** Found during the review, before this plan: the paper says
Eq. (B1) departs from the values it was fitted to by "less than 0.5%
when theta_s < 45 deg" and up to 2 percent at 60; section 104 compared
f.dat with it at a zenith sun only (0.62 percent). Over the 42 cases of
each sun angle, Eq. (B1), whose coefficients equal the archive's
lin-approx.tar, departs from f.dat by up to 0.47 percent at 15 degrees,
1.10 at 30 (13 of 42 above 0.5), 2.70 at 45 (26 of 42 above 0.5, 2 above
2; 660 nm, 0.03 mg m^-3) and 1.29 at 60. The largest is at 45, not at
60: not the shape of a linear fit's error growing with 1 - cos theta_s.
The same comparison for Eq. (B4) against the first nadir row of the f/Q
tables is made after this plan and recorded as it comes out. Recorded in
DATA.md section 48 (a new bullet, no new section) and in the docstring
of `morel2002_nadir_fq`; why they differ is not known (the archive is
dated June 2003, the paper October 2002), and is not guessed at.

**Tests.** Every public function with a positional-only parameter is
wrapped by `positional_only` (a test over `jerlov.__all__`, so that the
next one cannot be missed); `morel2002_nadir_fq` by keyword gives the
same value with a FutureWarning, and refuses text and NaN; the flat
methods keep a gap in cm; a NaN wavelength in the four functions; the
figures of item 7 where the real archive exists (never in CI, as in
section 104).

**Documents.** CHANGELOG; DATA.md section 48. No new public name; the
README and the Zenodo description are unchanged.

**Differences from the plan, noted after the code was written.**

- Eq. (B4) against the first nadir row of the f/Q tables, over the 42
  cases by 13 azimuths, came out as: up to 1.20 percent at 0 degrees,
  0.74 at 15, 0.43 at 30, 3.34 at 45, 1.61 at 60, 1.66 at 75; within
  the paper's "+-3.4%", but largest at 45, as for Eq. (B1).
- Not in the plan: since both fits depart most at 45, f.dat at 45 was
  compared with the straight line in 1 - cos theta_s between its own 30
  and 60 degree values. It lies 3.44 percent below at 660 nm, 3.00 at
  620 and 2.25 at 560 (0.03 mg m^-3), more than 1 percent below in 7 of
  42 cases, and up to 1.22 percent above (412.5 nm, 10 mg m^-3). The
  fits are linear in 1 - cos theta_s and cannot follow that. Recorded in
  DATA.md section 48 and tested with the rest.
- The plan's item 7 cited the 45-degree figure against the paper's
  "less than 0.5% when theta_s < 45 deg"; the case that bound covers is
  30 degrees, where Eq. (B1) departs by up to 1.10 percent. CHANGELOG
  and DATA.md say it that way.
- The tests of items 1, 3, 4, 5 and 6 are in a file of their own,
  tests/test_third_review.py (as test_review_fixes.py and
  test_second_review.py for the earlier reviews); those of item 7 in
  tests/test_fq_tables.py beside section 104's.
- The three modules keep their local names for the check (`_number`,
  `_one`), imported from `_data`, so that their calls are unchanged.

## 106. The README as an introduction, its topics on the site, and a map of which function to use (1.22.2): the plan

Since 1.0.1 (section 63) the README has grown with every release to 782
lines. Most of it is a tour of the package by topic, which the site
already renders better and which PyPI shows as one long page. There is
also no place that says, for a quantity a reader wants, which of the
functions gives it: Kd alone comes from `Water.kd`, `kd_spectrum`,
`morel2001_kd`, `morel1988_kd`, `lee2005_kd`, `lee2013_kd` and
`gordon1989_kd`, each for a different starting point. The user chose
(2026-11-17) to settle the documents before adding functions, leaving
the JOSS paper for later. 1.22.2 changes documents and tests only; no
code, value or public name changes.

**1. The README becomes an introduction.** It keeps what a reader needs
before installing: what the package is, what it claims and what not,
installing and a first call, why the source is an argument, what it will
not do, provenance warnings, the table of sources, a list by topic of
what it covers with a link to each topic's page on the site, the
examples, where provenance and design are recorded, contributing,
licence and citation. Every other section moves, with its text as it
stands, to the site.

**2. The topics go to `docs/topics/`, six pages** in reStructuredText,
converted from the README's Markdown without rewriting the text:

- `seeing_through_water`: looking at something through water, looking
  up or down, the Akkaynak-Treibitz coefficients, what colour is that,
  how far apart two colours are to an eye;
- `measurements`: measured backscattering, Petzold's scattering
  functions, the USGS reflectances, which type a water is nearest, other
  entry points;
- `depth_and_light`: the type changing with depth, light for
  photosynthesis, Jerlov's quanta, Tyler's radiance, the fluctuations;
- `ocean_colour`: without a water type (chlorophyll, a and bb, f/Q, Rrs,
  the Secchi depth, QAA), and the light at the surface under a clear sky;
- `other_software`: water for a renderer, water for a radiative transfer
  code;
- `solar_heating`: the upper ocean's heating.

They differ from the guides (section 63): a guide is a worked
calculation whose every printed number is a doctest; a topic page shows
the calls with the reader's own inputs, as the README did, and is not
run. The index lists them under their own heading.

**3. A map of which function to use, `docs/choosing.rst`.** Tables by
what the reader wants (the IOPs of a type, Kd, the light at depth, PAR
and the euphotic zone, reflectance and ocean colour, from a measurement,
colour and vision, for other software, the surface, heating, data to
check against), each row: what you have, the function, the paper. It
says how the functions for one quantity differ, from their docstrings,
and gives no number of its own other than years, so that it states
nothing a test does not check. Each name links to the API reference.

**4. Tests follow the text.** A test that reads a figure from the README
reads it from the page the text moved to; the figure and the regular
expression stay the same, except where Markdown's `code` becomes
reStructuredText's ``code``. `test_the_README_names_only_what_exists`
keeps its check that every `jerlov.<name>` in the README exists and is
public; its requirement of more than 40 names and of seven named
functions moves to the map, where it becomes stronger: every public
function, and `Water` and `Scene`, is on the map, and every name the map
or a topic page links to exists and is public. The topic pages are all
in the index, and the site builds with `-W` as before.

**Not done here.** The README is not otherwise rewritten; the topics'
text is not revised; no example changes. The JOSS paper waits (NEXT_STEPS
section 1).

**Differences from the plan, noted after the pages were written.**

- One sentence of the topics' text was changed: the solar heating page
  said "nothing to do with the spectral quantities above", which on a
  page of its own pointed at nothing; it says "on the other pages".
  The rest is as the README had it, including sketches that use names
  the README had set earlier (`w`, `wl`, `surface`).
- The README's check of names also takes the names it writes in
  backticks without `jerlov.`, since the list of topics names functions
  that way; it needs more than 5, not 40.
- The map's rows were checked against each function's docstring before
  they were written. Two were narrowed: `Water.bb` is from the source's
  b and, with bbp/bp, Haltrin's term for pure water (not "Haltrin as
  each source uses it"); and a sentence saying the Kd of a type and of
  Morel's models are "spectral values of the water itself" was dropped,
  since no docstring says it.
- The README is 213 lines.

## 107. The attenuation of light kept within an angle: forward scattering from Petzold's measurements (1.23.0): the plan

Section 13 left forward scattering out: c counts every scattered photon
as lost to the beam, and a blurred image needs the whole phase function,
which no Jerlov type determines. Since then the package ships Petzold's
measured volume scattering functions (section 27), and section 96 looked
at their extension below 0.1 degree. An experiment outside the package
(the user's, 2026-11-17, NEXT_STEPS section 5) put Jerlov types into a
real-time renderer's single-scattering fog, which attenuates with c, and
the water lost the look of clarity; part of that is that light scattered
by a small angle still reaches the eye near where it came from. The user
chose (2026-11-18) to add the lightest of the three options recorded
then: the attenuation of light kept within a half-angle.

**The quantity.** For a beam and a receiver that accepts light within a
half-angle theta0 of the beam's direction, single scattering gives

    c_within(theta0) = c - b(< theta0),
    b(< theta0) = 2 pi integral from 0 to theta0 of vsf(theta) sin(theta)

It is what a transmissometer with that acceptance angle reads, and it
lies between c (theta0 = 0) and a (theta0 = 180 degrees). For an image it
is the light from a target that arrives within theta0 of the target's
direction after one scattering: blurred by up to theta0, not lost. That
reading is an assumption the documentation states; nothing here tests
it on images.

**From Petzold, not from a type.** The vsf is a station's, at 530 nm,
water and particles together. b(< theta0) = (the report's share below
0.1 degree) b + 2 pi times the integral of the printed vsf from 0.1
degree to theta0, a power law between samples as `ScatteringFunction`
already integrates it. theta0 below 0.1 degree is refused: nothing was
measured there. Every result rests on the report's extension below 0.1
degree (3.4 to 14.5 percent of b) and, at AUTEC 7-9 and HAOCE 5 and 11,
on its three extrapolated angles to 0.159 degree, so it always warns, as
`ScatteringFunction.mean_cosine` does.

**To a water's spectrum, by a choice the caller states.** The share
f(theta0) = b(< theta0) / b of one station, applied to a water's own b at
every wavelength: c(lambda) - f b(lambda). This assumes the station's
phase function holds for that water and does not change with wavelength.
Neither is known; the caller names the station, and there is no default.

**Public.** `forward_scatter(scattering, half_angle_deg)` ->
`ForwardScatter` (the station, the half-angle, the share f, the share of
b from the extension below 0.1 degree, and c_within at 530 nm for the
station itself); `attenuation_within(water, wavelengths, /, *, forward)`
-> c - f b on the wavelengths. The half-angle is one number from 0.1 to
180 degrees. Three public names (137 to 140).

**Checks, with their criteria set now.**

1. At 180 degrees, f = 1 to within 0.3 percent at every station (the
   report's integral against its printed b; 0.9976 to 0.9986, computed
   before this plan), and c_within = a to the same.
2. f rises with theta0, and c_within falls, at every station.
3. An independent Monte Carlo (tools/forward_scatter_mc.py, using
   tools/kd_monte_carlo.py's Petzold sampler): a collimated beam in an
   unbounded water, the weight crossing the plane at distance r moving
   within theta0 of the beam's direction. Stations AUTEC 8, HAOCE 11 and
   NUC 2200; theta0 0.5, 1, 5 and 20 degrees; b r 0.1, 0.5, 1 and 3.
   Against exp(-(c - b F) r) with F the sampler's own share within
   theta0, the criterion is agreement within 3 percent wherever b r <=
   0.5. Beyond that multiple small-angle scattering matters; how much is
   recorded as found, not judged. The sampler continues the vsf below 0.1
   degree with its own power law, which differs from the report's share;
   the difference between F and f is recorded too.

**Documents.** DATA.md section 49 (the figures quoted, the Monte Carlo);
the map; the topic page on seeing through water; docs/api.rst;
CHANGELOG; the Zenodo description. The Monte Carlo's results go to
examples/data/forward_scatter/ (not in the wheel), and the tests read
them. Not done: a point spread function, a blurred image, or a default
station (NEXT_STEPS section 5, options 2 and 3).

**Differences from the plan, noted after the code was written.**

- The share is not integrated from 0 degrees by the package alone: the
  report prints its own cumulative integral at every tabulated angle, so
  at those angles the share is the printed value, and between two of them
  it follows the power-law vsf, scaled to meet both printed values, which
  keeps it rising. Criterion 1 therefore holds exactly: the printed
  integral is 1.0000 at 180 degrees at every station. Integrating the
  printed vsf directly reproduces the printed integral within 0.33
  percent (0.325 at the worst, AUTEC 8; an earlier note said 0.32,
  rounded down, and was corrected before the commit).
- `ForwardScatter` holds numbers only, so it is a plain frozen dataclass.
- Criterion 3 was met: within 0.36 percent wherever b r <= 0.5. At b r =
  3, from 8.5 percent below (AUTEC 8, 20 degrees) to 3.1 percent above.
  The sampler's share within theta0 differs from the report's by up to
  1.1 percentage points (HAOCE 11, 0.5 degree).
- The first draft of the topic page said "most of the scattering turns
  light by less than a few degrees"; at AUTEC 8 the share within 5
  degrees is 45.8 percent, so it says "46 to 64 percent", and a test
  reads it.

## 108. Python 3.11 and NumPy 1.23.2 as the lowest supported (1.24.0): the plan

Python 3.10 reached its end of support in October 2026 (NEXT_STEPS
section 1). The user chose (2026-11-18) to raise the floor to 3.11. Under
section 61, raising a lower bound of Python or NumPy is a minor change.
This plan first put it into 1.23.0 with section 107, in the same pull
request; that pull request had been merged before these commits were
pushed, so it is 1.24.0, a release of its own.

**NumPy follows.** NumPy 1.22 has no wheels for Python 3.11; 1.23.2
(14 August 2022) is the first release that has them (checked on PyPI:
1.23.0 and 1.23.1 have none). A claim of numpy>=1.22 on a package that
needs Python 3.11 could not be tested, so the floor becomes
`numpy>=1.23.2`, and the CI job pinned to the oldest NumPy runs Python
3.11 with numpy==1.23.2 exactly, so that the floor claimed is the one
tested.

**Changes.** pyproject.toml (requires-python, the dependency, the
classifiers); the test and examples matrices in test.yml; CONTRIBUTING.md;
docs/index.rst; the bug report template; the comment in `jerlov._data`
on trapezoid. Nothing in the code relies on 3.10 or on NumPy before
1.23.2, so no code changes; nothing is removed that worked on 3.11.

**Checks.** The existing test that CI's matrix, the classifiers and
requires-python agree; the full suite under Python 3.11 with NumPy 1.23.2,
locally before the push.

**Result.** As planned; no code needed changing. The full suite, 1401
tests, passed under Python 3.11.18 with NumPy 1.23.2 before the push, as it
does under NumPy 2.4. The CHANGELOG of 1.24.0 says so under "Changed".

**After the first CI run.** The job for the oldest NumPy failed on two
figures of `examples/painted_sphere.py` (the grey sphere 11.4 times the
water from above where 14.5 is printed) on one runner, and passed with the
same code on the run before. The Monte Carlo's light field matched the
local run to every printed digit; the difference arises in the picture,
whose large matrix products NumPy hands to its bundled OpenBLAS. Locally,
with NumPy 1.23.2, it did not reproduce with AVX-512 disabled, under four
OpenBLAS core types, or with 1, 2 and 8 threads. Every test job now prints
the runner's CPU and NumPy's BLAS configuration before the tests, so that
the next failure names the machine. Neither a test nor a figure is changed
to make the job pass.

## 109. Two pages to look at: daylight on the way down, and where the sources disagree (1.24.1): the plan

The user asked (2026-11-20) for something enjoyable to do with the package
that would also bring outside readers to it, the direction of 2026-11-18
(more readers before more functions). Two pages were first made as private
drafts outside the repository, from the package's own values; the user
asked for both on the site, in one release. Nothing in the package changes.

**The first page: the colour of daylight on the way down.** The ten Jerlov
types side by side from 0 to 100 m, each coloured by the sunlight left at
that depth, with the surface sunlight as white. Picking a type and a depth
gives the luminance and the PAR photons left, as a share of the surface,
the depths where PAR falls to 10, 1 and 0.1 percent, the spectrum, and ten
of the USGS materials lit at that depth. Its inputs are taken from the
package and embedded in the page: Kd of Jerlov (1976) at 1 nm from 380 to
700 nm; the irradiance just below the surface of `gregg1990_irradiance`,
with the sun 30 degrees from the zenith and the sky of
`examples/sunlight_and_d65.py` (Table 5 of Gregg & Carder, 21 June, a
visibility of 10 km); the CIE 1931 observer; `usgs2017_reflectance`
interpolated onto the same grid. The page's script only multiplies and
integrates, by the trapezoid rule, as `spectrum_to_srgb` and `par_profile`
do.

Every choice the page makes is printed on it: Kd constant with depth (and
what `descend` would do to the 1 percent depth of type I, computed when the
page is made), Kd not changed for the sun, 380 to 700 nm only, colours as
a camera white-balanced at the surface would record them and clipped to
sRGB, no light scattered towards the viewer and nothing about how far
anything can be seen (section 17). The materials are shown with the
exposure raised until the white PVC is as bright as at the surface, and
the white balance left at the surface; the page says so.

**The second page: where the sources disagree.** The four questions of
OPEN_QUESTIONS.md, one figure each: the published absorption spectra of
pure water; Petzold's phase functions with the region below 0.1 degree
that nobody measured, and the share of b his extension puts there; the
Monte Carlo Kd from Williamson & Hollins's a and b over Jerlov's (1976), by
type and wavelength, with the cells outside what the unrecorded conditions
can reach outlined; Jerlov's 1976 Kd over his 1968; and c = a + b of the
same type from Williamson & Hollins and from Solonenko & Mobley. The
closure figure uses the runs with pure water's own scattering and a sky
(`examples/data/sm_closure/runs.csv`, section 94), the latest, and the reach
is computed from them as `examples/closure_with_jerlov_kd.py` computes it.
The few figures the page quotes rather than draws (the reflectances of
question 1, Kd without the extension in question 2, the comparison with
HydroLight in question 4) are copied from OPEN_QUESTIONS.md, where tests
already recompute them.

**How they are made.** `tools/site_pages.py` writes both pages into
`docs/pages/` from templates in `tools/site_pages/`, embedding the values
as JSON; every number in the prose that is not quoted from
OPEN_QUESTIONS.md is computed by the script or by the page from those
values. `docs/conf.py` copies `docs/pages/` to the site's root with
`html_extra_path`; the index and the open questions page link to them. The
pages load nothing from elsewhere: system fonts, no library, so a reader of
the site makes no request to another host. They follow the reader's light
or dark setting. Neither page is in the wheel.

**Checks, written before the code.**

- The pages in `docs/pages/` are byte for byte what `tools/site_pages.py`
  writes now (a source-tree test), so the values embedded are the
  package's current ones.
- The arithmetic the first page's script does, done again in NumPy on the
  embedded values, gives jerlov's own `spectrum_to_srgb` and `par_profile`
  within 1e-5 in each sRGB component and in the relative PAR, and the
  depths of 1 percent PAR within 1 mm, for four types at four depths. In
  the drafts, the script itself, run with node, agreed within 2e-6. Where
  node is present, the test runs the page's own script too.
- Each figure the second page quotes appears in OPEN_QUESTIONS.md.
- The cells the second page outlines are those OPEN_QUESTIONS.md names for
  the runs with water and sky: IB at 425 to 500 nm, 1C and 5C at 425 nm,
  3C at 425 and 450 nm.

A release of documents and a tool, 1.24.1: no shipped value, code or
public name changes.

**Result.** As planned. The arithmetic of the first page, redone in NumPy
and run as the page's own script with node, agrees with `spectrum_to_srgb`
and `par_profile` within the 1e-5 set above; the 1 percent PAR depth of
type I is 162 m with one Kd and 105 m through `descend`. The second page
outlines the eight cells OPEN_QUESTIONS.md names, and its reach, 0.79 to
1.44 times, is that document's. The comparison of the embedded numbers
allows one unit in their last printed digit, in case a value rounds the
other way on another machine; the rest of each page must match byte for
byte. The full suite, 1421 tests, passed before the push.

**Differences from the plan.** None in what the pages show. Drafting
found that a CSS variable in an SVG presentation attribute
(`fill="var(--muted)"`) is not read by every browser, so the pages set
those colours through `style` instead.

## 110. NumPy 1.24.0 as the lowest supported (1.25.0): the plan

Section 108 recorded that CI's job for the oldest NumPy (1.23.2) failed on
two figures of `examples/painted_sphere.py` on one runner and passed on
others, and set every job to print the machine and NumPy's BLAS so that the
next failure would name it. It came on 2026-11-20, in the run of 1.24.1 on
`dev` (tests #502), with the same figures as before: the grey sphere 11.4
times the water from above where 14.5 is printed, 0.59 from below where 0.42
is, and 2.83 and 3.15 under the overcast where 2.17 and 2.19 are. The same
commit passed on `main` (tests #501). The runner was an Intel Xeon 6975P-C
(Granite Rapids, with AVX-512 and AVX512_BF16); NumPy 1.23.2 carries OpenBLAS
0.3.20.

**Reproduced.** On the local Sapphire Rapids machine OpenBLAS 0.3.20 does
not recognise the processor and runs its generic Prescott kernels, which is
why section 108 could not reproduce the failure. Forced with
`OPENBLAS_CORETYPE` to each of its kernels in turn, `painted_sphere.main()`
under NumPy 1.23.2 gives 14.48, 0.416 and 2.173 (from above, from below,
overcast towards the sun) with Prescott, Core2, Penryn, Dunnington,
Nehalem, Sandybridge, Haswell, SkylakeX, Zen, Atom and Barcelona, and
11.37, 0.586 and 2.826, the failing runner's figures, with CooperLake
alone. (Bulldozer and Excavator printed nothing; neither is chosen on an
Intel processor.) With CooperLake forced:

| NumPy | OpenBLAS | From above | From below | Overcast |
|---|---|---|---|---|
| 1.23.2 | 0.3.20 | 11.37 | 0.586 | 2.826 |
| 1.23.5 | 0.3.20 | 11.37 | 0.586 | 2.826 |
| 1.24.0 | 0.3.21 | 14.48 | 0.416 | 2.173 |
| 1.24.4 | 0.3.21 | 14.48 | 0.416 | 2.173 |
| 1.25.2 | 0.3.23.dev | 14.48 | 0.416 | 2.173 |
| 1.26.4 | 0.3.23.dev | 14.48 | 0.416 | 2.173 |

So OpenBLAS 0.3.20's CooperLake kernels give a wrong product here, the
processors on which 0.3.20 chooses them are where the job failed, and
OpenBLAS 0.3.21, first carried by NumPy 1.24.0, gives the right one. Which
routine in OpenBLAS is at fault was not traced. The figure and the test
were right; the test found it.

**The decision.** The floor becomes `numpy>=1.24.0`. A package that claims
a NumPy under which its own example gives a wrong answer on current
processors should stop claiming it; that a user's own matrix products are
equally affected is not the package's to fix, but it should not invite
them. NumPy 1.24.0 has wheels for Python 3.11, so the Python floor stays.
Under section 61 raising a lower bound is a minor change: 1.25.0.

**Changes.** pyproject.toml; the job pinned to the oldest NumPy in
test.yml (tests and examples) and its comments; CONTRIBUTING.md; the
comment in `jerlov._data`; the bug report template. A new test checks that
the NumPy CI pins for the oldest job is the floor pyproject.toml declares,
as the existing one does for Python. NEXT_STEPS's item on the failure is
closed.

**Checks.** The full suite under Python 3.11 with NumPy 1.24.0 before the
push, with the generic kernels and with CooperLake forced on the sphere
example; the full suite under the current NumPy.

**Result.** As planned. Under Python 3.11 with NumPy 1.24.0 the full
suite, 1422 tests, passed with the kernels OpenBLAS chooses on the local
machine, and the four tests of the sphere example passed with CooperLake
forced; under the current NumPy the full suite passed too. The failing
runner itself was not available to run again before the push; CI's job for
the oldest NumPy will show it when it lands on such a processor.

## 111. The spectrum on the first site page says how much it is enlarged (1.25.1): the plan

The user, reading `dive.html` on 2026-11-20, found that at depth the
spectrum's solid line can stand higher than the surface's dashed line, and
asked whether light at depth can be stronger. It cannot: Ed(z) = Ed(0)
exp(-Kd z) and every Kd of Jerlov (1976) is positive. Each curve is scaled
to its own peak, which the caption said, but the person who knows the page
best read it the other way, and the page is meant for readers who do not.

**Changes.** On the chart, under the peak's wavelength, the factor by
which the solid line is enlarged against the surface's scale, the
surface's peak over this depth's peak (shown once it exceeds 1.05, as
"drawn x 2.9 x 10^14" with superscript digits). The caption: both curves
show shape only, each scaled to its own peak, so their heights cannot be
compared; how much light is left is in the numbers above. No number the
page computes changes; the pages are regenerated and the version is
1.25.1.

**Checks.** `tests/test_site_pages.py` as it stands (the page is what the
tool writes), and a test that the factor the page's script computes is the
surface's peak over the depth's, run with node where it is present. A look
at the page at 0 m, where no factor is shown, and at 9C, 58.5 m.

**Also recorded here: section 110 confirmed on the runner.** After 1.25.0
was pushed, CI's job for the oldest NumPy (now 1.24.0) ran once on an
Intel Xeon 6975P-C, the processor of the failure in section 110, and the
four tests of the sphere example passed there; the other run of that job
was on an AMD EPYC 9V74.

**Found while doing it.** The look at 0 m showed the "outside sRGB, shown
clipped" chip under a white swatch. Two faults, both in 1.24.1, both in
the page rather than in its numbers:

- The drafts ran inside a viewer that adds `[hidden] { display: none
  !important; }`; the site's standalone pages lacked it, and the chip's own
  `display: inline-block` won over the `hidden` attribute, so the chip
  showed at every depth on the site. Both pages now carry the rule, and a
  test checks it.
- The chip's test was absolute (a channel below -1e-9), while deep down
  every linear channel is tiny (the largest about 7e-16 for 9C at 58.5 m,
  where blue is -0.077 of it). It is now relative to the largest channel
  and lives in the page's script core, and the node test checks it against
  jerlov's own `spectrum_to_srgb` at the sixteen cases, which include
  colours both in and out of sRGB.

**Changed after the first look.** Both labels moved into a margin above the
plotted area, with a halo in the panel's colour: under the peak's
wavelength the factor overlapped the curve when the peak was mid-chart.

## 112. Letting search engines find the site (1.25.2): the plan

On 2026-11-21 Google returned nothing for `site:tishibashi-cpu.github.io/jerlov`,
while the Zenodo record came fourth for "jerlov". The user filled in the
repository's About (description, website, topics) and began to register the
site with Google Search Console, by the HTML file method. Nothing in the
package changes.

**Changes.**

- `docs/extra/google8846fd1b128ec3b7.html`, the file Search Console asked
  for, one line, copied to the site's root by `html_extra_path`. A folder of
  its own, because `docs/pages/` holds what `tools/site_pages.py` writes.
- `html_baseurl = "https://tishibashi-cpu.github.io/jerlov/"`, which gives
  every page a canonical link, and a `sitemap.xml` written at the end of
  each HTML build by a hook in `docs/conf.py`: every page of the site that
  Sphinx builds from a source file, and the two pages of section 109. No
  new dependency (a sitemap extension exists but would be one).
- A description for the index page (`.. meta::`), which search engines may
  show under the title; the two pages of section 109 have one already.
- `.zenodo.json`: the site as a related identifier, relation
  `isDocumentedBy`, scheme `url`, without a resource type, so that the
  record that ranks well links to the documentation. Added by a string
  replacement, as the file's other edits are.

`robots.txt` is not added: a crawler reads it only at the host's root, which
is the account's site, not this project's; and none is needed, since nothing
is excluded.

**Checks.** Tests that the verification file holds exactly Google's line
and is copied to the root; that the sitemap hook lists the built pages
under the base URL, run on a small Sphinx build of the real configuration
or checked on the site build; that the Zenodo record links the site. A
local build with `-W`, and the sitemap read back.

## 113. The remote sensing reflectance of shallow water, with the bottom in view: Lee et al. (1998, 1999) (1.26.0): the plan

Every reflectance in the package so far is for optically deep water
(section 66 and section 73: no bottom). NEXT_STEPS listed shallow water as
outside the range until the range was widened on purpose; the user chose
on 2026-11-21 to widen it, for people who work over reefs and seagrass,
where the bottom is in view. As in sections 19 and 66, the line moves on
whether a relation's provenance can be stated and checked, and here it
can: the model is printed with its constants and the conditions it was
fitted for.

**What moves into the range.** The forward relation only: from a, bb, the
depth of the bottom, its albedo and the sun to the reflectance just below
and just above the surface, straight down. Still out: the inverse (Lee et
al. 1999's optimization, deriving depth, bottom albedo, a and bb from a
measured spectrum). It needs the spectral shapes of phytoplankton and
gelbstoff absorption, of particle backscattering and of the bottom's
albedo (their Eqs. 16-22, a sand albedo shape among them) to be assumed;
those would be defaults the package does not set (section 4). Still out
too: bottoms that are not Lambertian, layered water, and views off nadir
(below).

**The source.** Lee, Z., Carder, K. L., Mobley, C. D., Steward, R. G. and
Patch, J. S. (1998), "Hyperspectral remote sensing for shallow waters. I.
A semianalytical model", Appl. Opt. 37(27), 6329-6338,
doi:10.1364/AO.37.006329; and (1999), "Hyperspectral remote sensing for
shallow waters: 2. Deriving bottom depths and water properties by
optimization", Appl. Opt. 38(18), 3831-3843, doi:10.1364/AO.38.003831.
Both read from the copies in the University of Maine's course readings
(misclab.umeoce.maine.edu, OO2015/Readings), complete (10 and 13 pages);
PDF page + 6328 and + 3830 are the journal pages. The equations and
constants below were read from page images.

The 1998 paper fitted, to HydroLight 3.0 runs (Table 1, p. 6331: sun 0,
30 and 60 degrees; Petzold's average particle phase function, bbp/bp 1.9
percent, with pure sea water as its own component; bottom albedo 0, 0.1,
0.3 and 1.0, flat in wavelength; H 0.5, 1, 3, 8, 16, 32 m and infinite;
400-700 nm; wind 5 m/s, n = 1.34):

    rrs = (g0 + g1 u^g2) u {1 - A0 exp[-(1/cos(theta_w) + D0 (1 + D1 u)^0.5) kappa H]}
          + A1 rho exp[-(1/cos(theta_w) + D0' (1 + D1' u)^0.5) kappa H]       (11)
    u = bb / (a + bb),  kappa = a + bb,  theta_w the sun's zenith below the surface
    Rrs = zeta rrs / (1 - Gamma rrs)                                             (24)

with g0 0.070, g1 0.155, g2 0.752 (Eq. 16, p. 6333), A0 1.03, A1 0.31, D0
1.2, D1 2.0, D0' 1.1, D1' 4.9 (Eqs. 19-21, p. 6334), zeta 0.518 and
Gamma 1.562 (Eq. 25, p. 6336). The 1999 paper, Appendix A (pp. 3841-3842),
repeats these and says that "with more Hydrolight-simulated data, and
correcting a calculation error in the earlier study", they were updated
to g0 0.084, g1 0.170, g2 = 1; A0 = 1, A1 = 1/pi; D0 1.03, D1 2.4; D0'
1.04, D1' 5.4 (Eqs. A6, A7), with zeta 0.5 and Gamma 1.5 (Eq. A9). It
does not say which calculation was wrong.

**Only the 1999 constants are used.** The authors themselves replaced the
1998 set as containing an error; shipping it beside the correction would
offer a value its source has withdrawn. The 1998 set is recorded in
DATA.md, and the Monte Carlo below is run against both, to see how much
the update matters; the result is recorded, not used to choose.

**The view is straight down.** The 1999 paper adapts the model to views
off nadir (Eqs. 9-11) with an empirical change to bb that it gives only
"to first order" for the plane 90 degrees from the sun, with errors of 6.1
percent on average and 15 percent at most. That is left out; a caller
wanting other views needs a radiative transfer code (section 86).

**The sun.** The model takes theta_w below the surface; the function takes
the sun's zenith angle in air, as every other function does, and refracts
it by Snell's law with n = 1.34, the refractive index of the paper's runs
(p. 6331). D_d = 1/cos(theta_w) treats the downwelling light as the sun's
beam; the runs had a sky, and the docstring says so.

**Public.** `lee1999_shallow_rrs(a, bb, /, *, depth_m, bottom_albedo,
sun_zenith_deg)` returning `ShallowRrs` (a frozen dataclass compared by
value): `rrs`, the total just below the surface; its two terms `column`
and `bottom` (rrs_C and rrs_B of the 1999 paper's Eq. 3); `deep`, rrs_dp,
the same water with no bottom; and `above_surface`, Rrs by Eq. (A9). Two
public names (140 to 142).

- a and bb as for `lee2011_rrs`: positive, NaN a gap. bottom_albedo
  rho in [0, 1], depth_m positive and finite (no bottom is `deep`, so
  infinity is refused as everywhere), the sun in [0, 90). None has a
  default. All broadcast together, so a spectrum, a map of depths or both
  can be given.
- A ProvenanceWarning, not a refusal, outside what the runs covered: the
  sun beyond 60 degrees; H outside 0.5-32 m (the 1998 runs; the 1999
  paper does not give the ranges of its further runs); u above 0.6 (bb/a
  up to 1.5, the 1998 abstract, and Fig. 9's range). The bottom albedo's
  range 0-1 is the runs' and the physical one, so outside it is refused.
- Not applied to the result: Raman scattering and fluorescence, which the
  model leaves out (1999, p. 3832).

**Checks, with their criteria set now.**

1. Limits from the equations: H large gives `deep`; H small gives rho/pi
   plus a vanishing column term; with u = 0, rho = 1 and H -> 0, Rrs =
   0.5/pi / (1 - 1.5/pi) = 0.3046, against the 1998 paper's own check
   with its constants, 0.31 for both rrs and Rrs (p. 6336). Hand calculations of every
   field at one point.
2. An independent Monte Carlo, `tools/shallow_rrs_mc.py`, built on
   `tools/kd_monte_carlo.py`: a flat surface with Fresnel's reflection of
   light from below (n = 1.34), a Lambertian bottom, the sun's beam only;
   particles with NUC 2240's phase function (the stand-in for the average
   particle since section 94; bb/b 0.018 against 0.019), pure water with
   its own. rrs straight up just below the surface by a collision
   estimator; Ed just below the surface including the light reflected
   back down. Its own check first: without scattering and without the
   surface's reflection, rrs = (rho/pi) exp(-a H / cos(theta_w)) exp(-a
   H) to 1 percent.
   Grid: a 0.05, 0.2 and 1.0 1/m; bp/a 0.3, 3 and 30; bw 0.002 1/m; H 1,
   4 and 16 m and no bottom; rho 0, 0.3 and 1.0; the sun 0, 30 and 60
   degrees (270 runs). Criterion, over the runs with u <= 0.6: the median
   of model/MC within 5 percent of 1, and 90 percent of runs within 10
   percent. Not the same as the paper's runs (its phase function, a
   windy surface and a sky, which this does not model), so a miss would
   be recorded with its pattern, not hidden. The 1998 constants against
   the same runs are recorded, not judged.
3. Out-of-tree tests skip what reads examples/data (section 50).

**Documents.** DATA.md section 50 (both sets of constants, the update,
the Monte Carlo's results); the map; the topic page on ocean colour;
docs/api.rst; a part of `examples/ocean_colour_and_secchi.py` (the depth
at which the bottom stops showing, for a few Jerlov types over a bottom
whose albedo the example states); CHANGELOG; the Zenodo description.

**Differences from the plan, noted after the code was written.**

- The Monte Carlo's collision estimator first scored every scattering
  with Petzold's phase function as sampled, down to 0.001 degree. Its
  variance has no bound there (the phase function grows faster than
  1/Theta), and a trial deep-water run with the sun overhead gave 0.10 +-
  0.054. Scattering by less than 1 degree is now counted as none (b
  reduced by that share, 22.9 percent at NUC 2240, the rest
  renormalised); changing the cut to 0.5 or 2 degrees moved four trial
  runs by amounts comparable to their noise. This was changed before the
  grid was run, after the trial runs.
- Criterion 2 was missed: model over Monte Carlo has a median of 0.999
  (met), but 87.4 percent of the runs are within 10 percent, not 90. The
  34 runs outside fall into three groups (DATA.md section 50): pure water
  carrying most of the backscattering (model low, to 0.818), a black
  bottom at 1 or 4 m in turbid water (model high, to 1.723), and a white
  bottom at 1 or 4 m with bp/a = 30. The function is shipped as planned,
  with the misses stated in its docstring and in DATA.md; the constants
  are the paper's and are not adjusted.
- The 1998 constants against the same runs: median 0.953, 70.7 percent
  within 10 percent.
- Text given as a depth (`depth_m="5"`) is read as the number, as in
  the package's other functions that take arrays; no refusal was added.

## 114. Why the shallow-water model misses two groups of the Monte Carlo's runs (1.26.1): the plan

Section 113's Monte Carlo found the model of Lee et al. (1999) outside 10
percent in 34 of 270 runs, in three groups (DATA.md section 50). The user
asked on 2026-11-21 for the causes of the two larger ones to be looked
into: where pure water carries most of the backscattering (16 runs, model
low, to 0.818), and a black bottom 1 or 4 m down in turbid water (13
runs, model high, to 1.723). As in section 91, the package does not settle
this: HydroLight, which the model was fitted to, is not available here.
What can be done is to say which of the differences between the paper's
runs and the Monte Carlo moves each group, and by how much, with every
figure recomputed by a test. No value or code of the package changes.

**Step 1. Where the paper's runs lay.** Their IOPs are rebuilt from the
1998 paper: Table 1's chlorophyll (0.4, 1, 2, 5), ag(440) (0.05, 0.1,
0.3) and B (0.3, 1, 5) at 400-700 nm every 20 nm; Eq. (12) with Table 2's
a0 and a1 (p. 6331, read from the page image, the 16 rows used) and Eq.
(13), af(440) = 0.06 [chl]^0.65; Eq. (14) for ag; Eq. (15), bp = B
[chl]^0.62 550/lambda; Pope & Fry's pure water absorption and Morel's
pure sea water scattering, as the paper says (pure sea water taken at 35
psu, a choice: the paper gives no salinity); bbp = 0.019 bp (the phase
function's 1.9 percent, p. 6332). From these: the range of u, of a, and of
pure water's share of bb, and, for each depth of Table 1, the range of
kappa H. Each Monte Carlo run of section 113 is then placed inside or
outside that set, by its water share and, at its u, its kappa H.
`tools/lee1998_runs.py` writes the 576 rebuilt IOP sets to
`examples/data/shallow_rrs_mc/lee1998_runs.csv`.

**Step 2. Pure water's share, alone.** Deep water and a black bottom at 4
m, the sun at 30 degrees, u held at 0.01, 0.025 and 0.07 with a = 0.05 and
0.2 1/m, and pure water's share of bb set to 0, 0.2, 0.4, 0.6, 0.8 and
0.95 (bw from the share, bp from the rest; 72 runs). If model over Monte
Carlo falls with the share, and is within 5 percent at shares up to the
paper's largest, the first group is put down to pure water's share of
the backscattering, and so to its phase function, which the model, fitted
to runs where particles carried most of it, does not separate.

**Step 3. The black bottom.** Three changes to the Monte Carlo, each
alone, on the group's 13 runs and on the same cells with the sun at the
other angles (24 runs each):

- (a) the particles' phase function: AUTEC 8 (bb/b 0.044) and HAOCE 11
  (0.014) in place of NUC 2240, a, bb and pure water's part held, so bp
  changes;
- (b) a sky: 30 percent of the irradiance just below the surface as
  diffuse light, uniform in radiance in the air
  (`kd_monte_carlo.sky_cosines`), since the paper's runs had a sky and
  the model takes D_d = 1/cos theta_w;
- (c) none to the Monte Carlo, but to the model: the column's term with
  the 1998 constants (A0 1.03, D0 1.2, D1 2.0) beside the 1999 ones,
  since the 1998 paper wrote that fixing A0 = 1 would need another form
  (pp. 6334-6335).

And from the existing runs, the column's attenuation the Monte Carlo
implies: with a black bottom, rrs(H)/rrs_dp = 1 - exp(-D kappa H) gives D
= -ln(1 - rrs(H)/rrs_dp) / (kappa H), both rrs from the Monte Carlo, to set
beside the model's 1/cos theta_w + 1.03 (1 + 2.4 u)^0.5.

A change is said to account for the group if it alone brings most of the
group's runs (at least 10 of 13) within 10 percent. If none does, that is
what is recorded.

**Documents.** OPEN_QUESTIONS.md section 5, in the five parts; DATA.md
section 50 extended; the site's open_questions page a line; a new example
`examples/shallow_water_closure.py`, the twenty-ninth, for those who
model or invert shallow-water reflectance, reading the runs from
`examples/data/shallow_rrs_mc/` and printing every figure the document
quotes (it needs the repository, as `closure_with_jerlov_kd.py` does).
The new runs are written by `tools/shallow_rrs_mc.py`, given options for
the share, the station and the sky, with the default runs unchanged
bit for bit. Version 1.26.1.

**Differences from the plan, noted after the runs.**

- Step 2's test was missed: model over Monte Carlo falls with pure
  water's share in all 12 cases, but up to a share of 0.4 it is 0.927 to
  1.157, not within 5 percent. Recorded as accounting for the direction of
  the first group's miss, not all of it.
- Step 3's test was missed by every change: HAOCE 11 brought 8 of the 13
  within 10 percent, AUTEC 8 and the sky 3, the 1998 constants 6. What is
  recorded is how far each change moves the ratio in the same cell.
- "Within what the paper's runs covered" was first judged by kappa H
  where u is above 0.3 only; the second group has runs at u of 0.055 and
  0.069 too. It is now judged run by run, against the paper's runs within
  20 percent of its u, at the depths of Table 1: all 13 are covered.
- The first drafts of the example said the first group "lies on this
  trend" and that the column was attenuated "in the first tenth of an
  attenuation length"; neither was computed. The example now reads the
  trend off at the group's shares (0.823 to 1.003, against the misses'
  0.818 to 0.893) and states D's ratio by kappa H.
- In one cell the Monte Carlo gives more for a black bottom at 4 m than
  for deep water, by 0.9 times the standard error of the difference; no D
  is taken there.

## 115. Would water and particles apart, or the phase function, close the shallow model's two groups? (1.26.2): the plan

Section 114 left two things open (OPEN_QUESTIONS.md question 5): whether
a form with pure water and particles apart, as Lee et al. (2011) wrote
for deep water, would close the first group, and whether a form with the
phase function in it would close the second. The user asked on
2026-11-21 for this to go on. HydroLight is still not available, and no
coefficient is fitted here: fitting a model to this package's own Monte
Carlo would be deriving coefficients (section 12, out of scope) and would
show only that the Monte Carlo agrees with itself. What can be done
without fitting:

**Step 1. Lee et al. (2011), as published, against pure water's share.**
`lee2011_rrs` with the coefficients for the sun at the zenith and a
nadir view, (0, 0, 0), keeps water and particles apart and needs no
fitting. It gives Rrs above the surface; the Monte Carlo gives rrs below.
They are put on one footing by Lee et al.'s (2002) Eq. (8), rrs = Rrs /
(0.52 + 1.7 Rrs), which the package already uses (`above_surface_rrs`
inverts it), and which is a stated assumption for these waters. New
Monte Carlo runs: deep water, the sun at the zenith, u 0.01, 0.025 and
0.07, pure water's share of bb 0, 0.2, 0.4, 0.6, 0.8 and 0.95 (18 runs;
a does not matter in deep water at fixed u, which section 114's runs
showed to the last digit). For each u, the spread of model over Monte
Carlo across the shares (largest over smallest) is set beside the same
spread for Lee et al. (1999)'s deep term. The separated form is said to
follow pure water's share if its spread is at most a third of the 1999
model's at every u. Its level is not judged, since the surface
conversion is assumed.

**Step 2. What orders the black-bottom miss.** Section 114 ran the 24
black-bottom cells with three of Petzold's phase functions (NUC 2240,
AUTEC 8, HAOCE 11), a, bb and pure water's part held. For each cell, is
model over Monte Carlo monotonic in the particles' bb/b (0.018, 0.044,
0.014 by the sampler), and in the same direction? If it is in at least 20
of the 24 cells, bb/b (equivalently b at fixed bb) is recorded as ordering
the miss, which a form with the phase function or b in it would have to
take; if not, that is recorded. No new runs.

**Documents.** OPEN_QUESTIONS.md question 5 extended (what was done, what
was found, what is not known); DATA.md section 50; a fourth part of
`examples/shallow_water_closure.py`; the runs to
`examples/data/shallow_rrs_mc/water_share_nadir.csv`; tests that recompute
every figure. No value or code of the package changes. Version 1.26.2.

**Differences from the plan, noted after the runs.**

- Step 1's test, "a spread at most a third of the 1999 model's", is read
  as the spread's excess over 1 (largest over smallest, less 1): the
  separated form's is 0.20 to 0.24 of the 1999 model's, so the test is
  met. Read literally, a third of 1.232 to 1.333 is below 1 and no spread
  could meet it; that reading was not meant.
- Step 2's test was missed: model over Monte Carlo rises with bb/b in 5
  of the 24 cells and falls in none. In 16 the middle station, NUC 2240,
  gives the highest.
- Added after step 2, before writing it up: the Monte Carlo's cut at 1
  degree had been checked at NUC 2240 only (section 113). Since the three
  stations lose different shares to it (0.343, 0.229 and 0.199 below 1
  degree at HAOCE 11, NUC 2240 and AUTEC 8), the cell a 0.05 1/m, bp/a 3,
  H 1 m, sun overhead was run at each station with cuts of 0.5, 1 and 2
  degrees (`--cut-check`, 9 runs): the ratio at any station moves by a
  factor of 1.027 at most. The first draft of the example called that cell
  the one where the stations differ most; it is not (1.72 there, 1.92 at
  a 0.2 1/m), and the text now gives both.

## 116. The dip in Morel et al.'s (2002) archive at a sun of 45 degrees, located (1.26.3): the plan

Section 105 found f.dat, in the authors' archive that
`morel2002_fq_tables` reads (section 104), lying below the straight line
in 1 - cos theta_s between its own values at 30 and 60 degrees by up to
3.44 percent at 45 degrees (660 nm, 0.03 mg m^-3), which the paper's
linear fits cannot follow, and left the reason open (NEXT_STEPS section 3).
The user asked on 2026-11-21 for it to be taken up. The archive is the
user's own copy and is not shipped (no licence is stated); everything
below reads it, and its tests run only where it is present.

**Step 1. Where the dip is.** For f, for f/Q in every one of the 17 x 13
directions, and for Q at the nadir (f over the nadir f/Q): the departure
at each interior sun angle (15, 30, 45 and 60 degrees) from the chord
between its neighbours, in 1 - cos theta_s, for all 42 (wavelength, Chl)
cases. The question is whether the dip belongs to one or a few
(Chl, sun) runs or runs through the table.

**Step 2. Against its neighbours in Chl.** f(theta_s)/f(0) at one Chl
divided by the same at the next Chl, at each wavelength: smooth in
theta_s where the runs are consistent with each other. A sun angle where
this ratio falls out of order (lower than at the next larger angle) marks
that run as out of line with the rest of the table.

**What would follow.** If the dip is confined to one Chl at one sun
angle, at every wavelength and every direction alike, and nowhere else
exceeds what the other Chl show at the same angle, those values are
recorded in DATA.md section 48 as suspect: out of line with the table
they belong to, kept as the archive has them. `morel2002_fq_tables` then
gives a `ProvenanceWarning` when `f` or `f_over_q` is asked for at that
Chl and sun angle, naming DATA.md section 48; no value changes. What made
them so is not known and is not guessed (the paper describes Raman
emission computed for every run; nothing here can separate it). If the
dip is not so confined, that is recorded instead and no warning is added.

**Documents.** OPEN_QUESTIONS.md question 6, in the five parts; DATA.md
section 48; a new example `examples/fq_at_45_degrees.py` (the thirtieth)
that reads the archive from a path given as `--archive PATH` and, without
one, says so and does nothing else, so that CI, which has no archive,
runs it; tests that recompute every figure where the archive is present
and are skipped elsewhere, as section 104's are. Version 1.26.3.

**Differences from the plan, noted after the analysis.**

- Step 1's measure for f/Q was first the range over all 221 directions.
  It is wide at every sun angle (at 15 degrees already -4.53 to +4.26
  percent), so it could not show where the dip lies; the example takes,
  for each case, the median over the directions, which does (-3.52 to
  -1.35 at the suspect run, -0.16 to +0.85 elsewhere).
- At 30 degrees Chl 0.03 alone lies above its chord; that chord has the
  low value at 45 as an end, so this follows from the run at 45 and is
  not a second finding.
- The example first took its archive with argparse; run as CI runs the
  examples (runpy from "python -c"), sys.argv carries the script's own
  path and argparse refused it. It now reads only an explicit
  `--archive PATH`, as `radiative_transfer_inputs.py` reads `--read`.
- The first draft of OPEN_QUESTIONS.md question 6 said the dip grows with
  the wavelength "as Raman emission's share does at low Chl"; that share
  was not computed. It now quotes what the paper says (p. 6298).
- The existing tests in tests/test_fq_tables.py read every run and so
  now meet the new warning; they ignore that one message.

## 117. The dip at 45 degrees against the authors' own later tables, distributed by NASA (1.26.4): a record

Section 116 located the dip in one run of Morel et al.'s archive (the sun
at 45 degrees, 0.03 mg m^-3) and left its cause open. The user asked on
2026-11-21 whether it could be looked into, and chose the first of the
ways offered: find another distribution of the same tables. **This
section is a record, not a plan written beforehand:** the comparison
below was made first, as a look at whether the files could be reached and
read, and turned out to answer the question; it is written down here
with the method as it was run, before anything goes into the repository.

**The files.** NASA's Ocean Biology Processing Group distributes, in the
`common` bundle of OCSSW (the processing code behind SeaDAS), four
Morel f/Q files, listed in
https://oceandata.sci.gsfc.nasa.gov/manifest/tags/V2026.6/common/manifest.json
and fetched from https://oceandata.sci.gsfc.nasa.gov/manifest/tags/<tag>/common/
on 2026-11-21:

| File | Tag | Bytes | SHA-256 as fetched | Manifest's SHA-256 |
|---|---|---|---|---|
| morel_fq.dat | initial | 389,844 | 5d6e942f... | the same |
| morel_fq.nc | initial | 235,227 | 865c7b29... | the same |
| morel_fq_hyperspectral.nc | T2024.24 | 1,142,785 | 109aca43... | eb4a4bba..., not the same |
| morel_fq_hyperspectral_2026.nc | T2026.2 | 4,249,565 | 4342cddd... | 35c776f7..., not the same |

The two hyperspectral files have the sizes the manifest gives but not its
checksums; why is not known. Both are HDF5 and read without error, and
their nadir f/Q agree with each other to the last digit.

- `morel_fq.nc` (created 2015, by a script named cre_morel_ncfile.py):
  f/Q at the archive's 7 wavelengths, 6 sun angles, 6 Chl, 17 nadir
  angles and 13 azimuths, the archive's tables in another format.
- `morel_fq_hyperspectral_2026.nc` (created 2026-02-09): "f and Q tables
  derived hyperspectrally by Bernard Gentili", one of the paper's authors,
  at 70 wavelengths from 352.5 to 697.5 nm every 5 nm, the same 6 sun
  angles and 6 Chl, and 5 aerosol optical thicknesses (its `foq` is the
  slice at 0.2, the paper's value). `morel_fq_hyperspectral.nc` (2024)
  holds the same nadir values.

**What was compared.** f/Q at the nadir (the first nadir row; it does not
depend on the azimuth in any of the files). The departure at 45 degrees
from the chord between 30 and 60 degrees, in 1 - cos theta_s, as in
section 116; and, to set the recomputation against the archive without
its overall differences, the ratio hyperspectral/archive at each
wavelength, sun angle and Chl (the hyperspectral values interpolated to
the archive's wavelengths, linearly between the 5 nm neighbours), taken
at 45 degrees against the chord of the same ratio at 30 and 60.

**What was found.**

- `morel_fq.nc` has the archive's dip unchanged: nadir f/Q at 45 degrees
  and 0.03 mg m^-3 is 1.35 to 3.54 percent below its chord.
- The hyperspectral tables have no dip: at 0.03 mg m^-3, -0.25 to -0.13
  percent from the chord over their 70 wavelengths, in line with 0.1 mg
  m^-3 (-0.34 to -0.14).
- They differ from the archive by up to about 5 percent in every run (the
  recomputation is not a copy), but along the sun angle they follow it
  except at the one run: the ratio at 45 degrees against its own chord is
  +1.23 to +3.47 percent at 0.03 mg m^-3, largest at 660 nm as the dip
  is, and -1.44 to +0.01 at every other Chl.

So the authors' own later computation does not have the dip: it is not a
feature of the physics their model computes, and the archive's run is out
of line. What went wrong in it is still not known.

**What goes into the repository.** No NASA file is shipped: the
hyperspectral tables are described as Gentili's, and section 104 did not
ship the archive for want of a stated licence; the same caution is kept.
The user's copies go to `sources/ocssw/` (ignored by git), and the tests
that read them are skipped without them, and without h5py, which the
package does not depend on. `examples/fq_at_45_degrees.py` gains
`--ocssw DIR`, which reads them with h5py if it is installed and only
then. OPEN_QUESTIONS.md question 6 and DATA.md section 48 record the
finding; the run stays suspect, and its warning now says that the
authors' recomputation does not have the dip. Version 1.26.4.

## 118. The dip at 45 degrees in the paper's own Fig. 13 (1.26.5): the plan

Sections 116 and 117 found the dip in one run of Morel et al.'s archive
(the sun at 45 degrees, 0.03 mg m^-3), absent from the authors' later
tables, and left open what went wrong. The user asked on 2026-11-21 for
any mention of it by the authors; none was found (Voss et al. 2007,
which compares Q ratios only and could not see it; MERIS ATBD 2.9, Morel
& Antoine 2011; Mobley et al. 2016, NASA/TM-2016-217551; D'Alimonte et
al. 2025 and Pitarch et al. 2025, Remote Sensing of Environment 321 and
329, which say that Gentili revised the tables, 350-700 nm, and extended
them to OLCI's bands, without a reason; NASA's orm_morel issues 1 and 2,
which concern NASA's own code). EUMETSAT's OLCI table could not yet be
obtained. On that search a look by eye at the paper's Fig. 13 (p. 6301:
f0/f against Chl, the sun at 0, 15, 30, 45 and 75 degrees, one symbol
per wavelength) suggested that its symbols at 45 degrees and 0.03 mg
m^-3 sit where the archive's values are. The user asked on 2026-11-22
for that to be recorded first, as 1.26.5. **The look came first; the
measurement below is planned here, before it is made.**

**The source.** The user's copy of the paper as Optica distributes it,
`sources/morel2002/Morel_Antoine_Gentili_2002_AO.pdf` (536,070 bytes, MD5
1daf887204a1cb949ec62b15544f082e); not shipped. Fig. 13 is embedded in
page 13 as a one-bit image at 300 pixels per inch.

**The reading.** A new tool, `tools/read_fig13.py PDF`, takes the image
out with poppler's `pdfimages` and, with numpy only:

- calibrates f0/f from the left axis's tick marks labelled 1.0 and 0.6,
  linearly in pixels, and the Chl columns from the bottom axis's ticks
  at 0.1, 1 and 10 (logarithmic), so that 0.03 sits where the
  logarithm puts it;
- finds the filled symbols (circles, triangles, diamonds, squares: every
  wavelength but 442.5 nm, which is a cross) as what survives an erosion
  that removes the one-pixel hatching, and keeps those whose centres
  fall within the columns at 0.03 and 0.1 mg m^-3;
- writes the f0/f of each centre to
  `examples/data/morel2002_fig13.csv`: numbers read from the figure,
  nothing else from the paper.

Symbols are not told apart by shape; only the set of values in each
column is used. The reading's accuracy is judged from the 0 degree row,
which must read 1, and from how far the readings stand from the nearest
archive value at the sun angles other than 45 degrees.

**What is compared.** The readings at 0.03 and 0.1 mg m^-3 against: (a)
the archive's f(0)/f(theta_s) at the five plotted sun angles and seven
wavelengths; (b) the same from the paper's own linear fits, Eq. (B1)
(`morel2002_nadir_fq`), at 45 degrees.

**What would follow.**

- If at 0.03 mg m^-3 the readings that belong to 45 degrees stand at the
  archive's values, within the reading's accuracy, and none where Eq.
  (B1) puts them, the values the paper plotted already had the dip: it
  was in the computation the paper reported (October 2002), not brought
  in when the archive was packed (June 2003), and the August 2002 fits
  smoothed it out. DATA.md section 48's "why the archive (June 2003) and
  the paper's fits (lin-approx.tar, August 2002) differ there is not
  known" is then answered in part: the fits differ from the computed
  values, which the paper's own figure shows.
- If they stand where Eq. (B1) puts them, the dip came after the paper,
  and that is recorded.
- If the reading cannot tell the two apart, that is recorded, and
  nothing more is claimed.

In every case the run stays suspect, no value or warning changes, and
what went wrong in the run stays not known.

**Documents.** OPEN_QUESTIONS.md question 6 and DATA.md section 48 record
the result; `sources/README.md` lists the paper's copy.
`examples/fq_at_45_degrees.py` gains a fourth part that sets the shipped
readings against the archive and the fits. Tests check that the readings
are what the tool writes (where the paper's copy and pdfimages are
present) and recompute every figure quoted (where the archive is
present); both are skipped in CI, as before. Version 1.26.5.

**What was found.** The filled symbols at 0.03 and 0.1 mg m^-3 hold all
60 of the archive's values there (six wavelengths by the five plotted sun
angles); a symbol on its own, at a sun angle other than 45 degrees, lies
within 0.0006 of its value, and the 0 degree symbol at 0.1 mg m^-3,
which stands on its own, reads 1.0000. At 0.03 mg m^-3 and 45 degrees,
where Eq. (B1) puts f(0)/f at 560, 620 and 660 nm (0.9135, 0.9038 and
0.8984), no symbol stands within 0.0110 to 0.0164, more than ten times
that accuracy; the archive's values there (0.9312, 0.9282 and 0.9265)
lie within a span of symbols. The first case above holds: the values the
paper plotted were the archive's, dip included.

**Differences from the plan, noted after the reading.**

- The readings are in `examples/data/fq_at_45_degrees/fig13.csv`, one
  folder per example as `examples/data/shallow_rrs_mc/` is, not
  `examples/data/morel2002_fig13.csv`.
- The bottom axis's tick labels survive the erosion; the reading drops
  everything from three pixels above the bottom frame line down, as it
  drops the legend's box.
- At 0.03 mg m^-3 the 0 degree symbols touch the 15 degree ones; the 0
  degree check is made at 0.1 mg m^-3, where that symbol stands alone.
- `morel2002_nadir_fq`'s Notes said of Eq. (B1)'s departure from the
  archive "why is not known"; they now say that the largest is at the
  suspect run, which the paper's figure plots. No value changes.

## 119. Questions 5 and 6 on the page "Where the sources disagree" (1.26.6): the plan

`docs/pages/disagree.html` (section 109) gives the first four questions of
OPEN_QUESTIONS.md a figure each; questions 5 (1.26.1) and 6 (1.26.3) came
after it and are not there. The user asked on 2026-11-22 for both to be
added, with figures, as 1.26.6. For question 6 the user chose figures made
only of values the repository holds: Morel et al.'s archive states no
licence and is not shipped (section 104), so nothing computed from it is
put on the page. The page, like the rest of the site, is written by
`tools/site_pages.py` from the package and the repository; no browser
request leaves the site.

**Question 5, two figures from `examples/data/shallow_rrs_mc/`.**

- The 270 Monte Carlo runs (`monte_carlo.csv`): the 1999 model over the
  Monte Carlo, log scale, against pure water's share of bb, (bw/2)/bb, with
  the band within 10 percent shaded and the two groups of misses coloured
  as `examples/shallow_water_closure.py` defines them (its `groups`, read
  through runpy, so that the two cannot drift apart). The highest share
  among the paper's 576 rebuilt waters (`lee1998_runs.csv`) is marked.
- Pure water's share alone (`water_share.csv`): the ratio against the
  share for each of the 12 cases with u and a held, one line each.

The prose quotes OPEN_QUESTIONS.md question 5. The counts and ranges it
states (270 runs, 87.4 percent within 10 percent, 16 and 13 runs, 0.818 to
0.893, to 1.723, a share of at most 0.46) are also computed from the
embedded values by the tool, and a test checks the two agree.

**Question 6, one figure from what the package ships.** f(0)/f against
the chlorophyll column of the paper's Fig. 13, at 0.03 and 0.1 mg m^-3:

- the spans of the figure's filled symbols, as `tools/read_fig13.py` read
  them (`examples/data/fq_at_45_degrees/fig13.csv`, section 118), drawn as
  bands;
- f(0)/f from the paper's own linear fits, Eq. (B1) of Appendix B
  (`morel2002_nadir_fq`, shipped since 1.21.0), at 15, 30 and 45 degrees,
  for the six wavelengths whose symbols are filled, drawn as dots in three
  lanes, one per sun angle.

A dot inside a band is where the paper drew a symbol; one outside is not.
The page computes how far the fits at 45 degrees and 0.03 mg m^-3 stand
from the nearest band at 560, 620 and 660 nm, and a test checks that this
is OPEN_QUESTIONS.md's "0.0110 to 0.0164". The archive's own values, the
chord's departures and the 60 matches are quoted from OPEN_QUESTIONS.md as
words, not drawn.

**Also.** The lede, the description and the footer say six questions and
name the new sources and repository folders; question 4, which has no
figure, keeps none. Nothing in the package changes. A release of documents
and the site, 1.26.6.

**Checks.** The page is what the tool writes (the existing test); each
figure quoted is in OPEN_QUESTIONS.md (the existing list, extended); the
counts above are recomputed; the page asks nothing of another host (the
existing test).

**Added to the plan before its code: question 4's figure.** While the
above was being written, the user asked whether question 4 has nothing
to draw. It has: section 109 left it without a figure, not for want of
values. `examples/data/sm_closure/runs.csv` holds, for the 143 cells,
the Monte Carlo's Kd to 10 percent of the surface light with pure
water's own scattering and a clear sky (`set` solonenko2015, `factor`
base) beside K_d^H. The page draws their ratio as question 3's is drawn,
by type and wavelength with the same diverging colours, and computes the
median and the share within 10 percent; a test checks these are
OPEN_QUESTIONS.md's 0.970 and 94.4 percent. The reach of the unprinted
conditions is quoted, not drawn.

**Result.** As planned, with question 4's figure added before its code.
The page computes the 270 runs, 87.4 percent within 10 percent, the
groups of 16 and 13 runs (0.818 to 0.893; to 1.723) and the shares 0.46,
0.48 and 0.79 of question 5; the median 0.970 and 94.4 percent of
question 4; and 0.0110 to 0.0164 for question 6. Tests find each in
OPEN_QUESTIONS.md. The pages were looked at in Chromium, light and dark,
at 1200 and 390 pixels wide; no script error, no sideways scroll of the
page.

**Differences from the plan, noted after the code.**

- Question 6's dots were first drawn as outside a band whenever they
  missed it at all; one fit at 30 degrees misses by 0.0006, the reading's
  own accuracy. A dot is now drawn as on a symbol when it lies within that
  accuracy (OPEN_QUESTIONS.md's 0.0006). The caption says so, and gives
  the largest misses the page computes: up to 0.0044 at 0.1 mg m^-3 and
  0.0164 at 0.03 mg m^-3 and 45 degrees. The fits at 0.1 mg m^-3 also
  miss a few symbols, which the plan did not foresee.
- Question 4's heat map has 15 wavelengths; its cells are narrower than
  question 3's (38 pixels against 46) so that it fits beside the text.
- Question 4's sentence on the reach of the unprinted conditions now
  quotes OPEN_QUESTIONS.md's figures (-12.7 to +26.0 percent for the
  stations, -12.7 to +21.5 for the sun); the median and the share within
  10 percent are computed rather than quoted, and leave the list of
  quoted figures.

## 120. More to look at on the site: a figure on the front page, a gallery of the examples, a third page, and a card for sharing (1.26.7): the plan

The user asked on 2026-11-23 for all four of the proposals made after
1.26.6 (NEXT_STEPS section 1), to bring readers to the package (the
direction of 2026-11-18). Nothing in the package changes. Every figure
is made from the package's own values by `tools/site_pages.py`, as the two
pages of section 109 are, and a test checks that what is committed is
what the tool writes now. No page loads anything from another host.

**1. A figure on the front page.** `docs/figures/kd_types.svg`: Kd of the
ten types from Jerlov (1976), 350 to 700 nm, log scale, one line per
type, labelled at the right; and the same ten as a colour strip of the
daylight left at 10 m (`spectrum_to_srgb` of the surface irradiance of
`dive.html`, section 109, times exp(-Kd 10 m), white-balanced at the
surface). Placed in `docs/index.rst` under the first paragraph, with a
caption naming the source and the choices (sun 30 degrees, Kd constant
with depth).

**2. A gallery of the examples.** `docs/examples.rst` gains, above its
table, six cards, each a small figure from the package and the examples
it leads to:

- the light at depth: PAR left with depth, ten types (`par_profile` with
  the surface spectrum of `dive.html`) — `light_at_depth.py`,
  `euphotic_zone.py`, `isolumes.py`, `seagrass_depth_limit.py`;
- why the source is an argument: Kd of type II from Jerlov (1968, 1976),
  Austin & Petzold (1986) and Solonenko & Mobley (2015) —
  `sources_disagree.py`;
- colours through water: the daylight left at 0, 5, 10 and 20 m in IB,
  1C and 5C, as swatches — `lure_colours.py`, `what_an_eye_sees.py`,
  `painted_sphere.py`, `fish_colour_differences.py`;
- heating the upper ocean: the fraction of solar irradiance left with
  depth (`solar_fraction`), ten types — `solar_heating.py`;
- from chlorophyll: Kd from `morel2001_kd` at 0.03 to 10 mg m^-3 —
  `ocean_colour_and_secchi.py`, `what_is_in_the_water.py`;
- scattering: Petzold's phase functions (`petzold_scattering`) —
  `measured_scattering.py`, `phase_function_choice.py`.

Each card is a static SVG in `docs/figures/`, drawn by the tool, with the
quantity, the source and the axes on it. The table of all thirty stays.

**3. A third page: the waters side by side.** `docs/pages/waters.html`,
in the style of `disagree.html`: pick a type, and see every source the
package has for it on one set of axes: a and b (Williamson & Hollins
2022, Solonenko & Mobley 2015), c = a + b, and Kd (Jerlov 1968 and 1976,
Austin & Petzold 1986, Solonenko & Mobley's HydroLight Kd); or pick a
quantity and a source and see all its types. Values outside what a
source gives are not drawn; the page names each source's caveats as the
package states them (`SOURCES`). Linked from the index, the other two
pages and the sitemap.

**4. A card for sharing.** `docs/extra/og.png`, 1200 by 630 pixels,
rendered by a new tool, `tools/og_image.py`, from the front page's figure
with Playwright's Chromium (a tool's need, not the package's; the PNG is
committed). Every page of the site gets Open Graph and Twitter card tags
(title, description, image, address): the Sphinx pages through a
`docs/_templates/layout.html` that extends the theme's, the three pages
in their templates.

**Checks.** The figures and pages are what the tool writes (the existing
test, extended); the front-page strip and the swatches are
`spectrum_to_srgb` of the stated spectra; the third page draws only what
`water()` returns (a test compares its embedded values); the card is a
PNG of 1200 by 630 and every page names it; no page asks anything of
another host (the existing test, extended). A release of documents and
the site, 1.26.7.

**Result.** As planned. The site was built with `sphinx-build -W` and
looked at in Chromium: the front page's figure, the six cards, the third
page in light and dark at 1200 and 390 pixels wide (no script error, no
sideways scroll of the page) in both of its modes, and the card. Tests
check that the figures and the three pages are what the tools write
now, that the swatches and the strip are `spectrum_to_srgb` of the stated
spectra, that the third page's values are `water()`'s and its caveats
`SOURCES`', and that the card is a PNG of 1200 by 630 named by every page.

**Differences from the plan, noted after the code.**

- The figures are drawn by a module of their own, `tools/site_figures.py`,
  which `tools/site_pages.py` loads and writes into `docs/figures/`; the
  pages stay in `site_pages.py`.
- `tools/og_image.py` renders the card with a headless Chromium's
  `--screenshot`, not through Playwright's Python package, which is not
  installed where the tool was written; it finds Playwright's Chromium,
  or another named by CHROME or on the PATH.
- On the third page Williamson & Hollins's lines start at 415 nm: they
  measured from 412 nm, and their source's caveat says the values below
  are a model's. "Values outside what a source gives are not drawn" is
  read so.
- `spectrum_to_srgb` warns that 380-700 nm leaves 0.2 percent of the
  observer out and that some colours are clipped to sRGB; the figures
  silence both, as `dive.html` does, and the front page's caption now says
  the colours are clipped.
- The docs workflow also checks that the sitemap names `waters.html` and
  that `og.png` is in the built site.

## 121. A fourth page: when the bottom shows through (1.26.8): the plan

The user chose on 2026-11-25, of the proposals after 1.26.7, a page for
the shallow-water reflectance of 1.26.0 (section 113). Nothing in the
package changes. As with the three pages of sections 109 and 120, every
value is taken from jerlov by `tools/site_pages.py` and embedded; the
page's script only evaluates the published model on it, and a test
checks that script against the package's own function.

**The page.** `docs/pages/shallow.html`, "When the bottom shows through".
The reader picks a type, a bottom depth (0.5 to 32 m, the depths of Lee
et al.'s 1998 runs), a bottom albedo (0 to 1, flat in wavelength, like
those of the runs), the sun (0, 30 or 60 degrees, the angles of the runs)
and the particles' bbp/bp (0.005, 0.0183 or 0.03, the three of
`examples/ocean_colour_and_secchi.py`; 0.0183 is that of Petzold's
average-particle phase function, which the runs used, and is selected
first). The controls stop at the runs' limits, so the model's
ProvenanceWarnings for the sun and the depth cannot arise; if u = bb/(a +
bb) passes 0.6 anywhere, the page says so, as the function warns.

- **The water's a and bb.** a from Solonenko & Mobley (2015), the only
  source with a and b for all ten types, every 5 nm from 400 to 700 nm
  (the runs' range) by `Water.a`; bb by `Water.bb(...,
  particle_backscatter_ratio=r)`, embedded for each of the three r. The
  source tabulates every 25 nm; between, the values are the package's
  linear interpolation, and the page says so.
- **Three figures.** (1) Rrs above the surface against wavelength: with
  the bottom, the same water with no bottom, and the bottom's part. (2)
  The bottom's share of rrs against depth at 450, 550 and 650 nm (the
  wavelengths of the example's part 13), the chosen depth marked, and the
  10 percent line at which that part counts the bottom out of sight. (3)
  Two swatches, the colour seen straight down with the bottom and without
  it: the reflectance pi Rrs under Gregg & Carder's (1990) sky of
  `dive.html` above the surface (at the chosen sun), through
  `spectrum_to_srgb` with that sky as white, both scaled by one factor
  the page prints. Reflection of the sky at the surface is not in Rrs and
  not in the swatches; the page says so.
- **What the model is.** The model's equations, its source (Lee et al.
  1998, 1999, with DOIs) and what it leaves out (oblique views, Raman,
  fluorescence, a sky that is not the sun's beam), as the docstring says.
  How it fares against the Monte Carlo of section 113 (the median ratio,
  the share within 10 percent, and the number of runs), computed by the
  tool from the data of question 5 and linked to `disagree.html`.

**The script.** The model is `tools/site_pages/shallow_core.js`; the
colour reuses `dive_core.js`'s `linear`. Both are embedded in the page.

**Links.** From the index, the other three pages' navigation, and the
sitemap (`_EXTRA_PAGES`), with the Open Graph tags of section 120.

**Checks.** The page is what the tool writes; it asks nothing of another
host; its embedded a and bb are `water()`'s; the script, run by node,
gives `lee1999_shallow_rrs`'s rrs, column, bottom, deep and above_surface
within 1e-5 (relative) over types, depths, albedos, suns and ratios, and
`spectrum_to_srgb`'s colours within 1e-5; the Monte Carlo figures it
quotes are in OPEN_QUESTIONS.md; the index, the nav and the sitemap name
it. The site is built with `sphinx-build -W` and looked at in Chromium in
light and dark, at 1200 and 390 pixels wide. A release of the site,
1.26.8.

**Result.** As planned, with the differences below. The page was looked
at in Chromium in light and dark at 1200 and 390 pixels wide (no script
error, no sideways scroll of the page). Tests check that the page is what
the tool writes, that its a, bb, the model's constants (and the
equations as printed) and the warnings it shows are the package's, that
its script, run by node, gives `lee1999_shallow_rrs`'s five quantities to
1e-12 over 20 cases and `spectrum_to_srgb`'s colours to 1e-5, that the
Monte Carlo figures are those of OPEN_QUESTIONS.md question 5 and DATA.md
section 50, and that the index, the sitemap and every page's navigation
name it.

**Differences from the plan, noted after the code.**

- Solonenko & Mobley's values carry flags the plan did not foresee: b of
  I and IA is suspect at every wavelength (Table 3's Bs or Bl does not fit
  the b column), and a is missing for 3C at 675-700 nm and for 5C at
  600-700 nm (Table 7's duplicated rows, DATA.md section 1). The page
  shows, beside the type, the ProvenanceWarnings the package gives for it
  (read by the tool, word for word); it draws nothing where a is missing
  (with the package's linear interpolation, 3C beyond 650 nm and 5C beyond
  575 nm), and gives no colour for those two types, since a colour needs
  the whole spectrum.
- `Water.bb` refuses a particles' ratio of 0, so bb is embedded for each
  of the three ratios rather than as bb(0) and bp.
- A further test sets the page's values against
  `examples/ocean_colour_and_secchi.py` part 13: the depths at which the
  bottom's share falls to 10 percent agree within 3.6 percent, the
  difference being pure water's backscattering (the example takes
  `pure_water_backscattering`, the page `Water.bb`, the source's own
  model).

## 122. The dip at 45 degrees against EUMETSAT's OLCI table (1.26.9): a record

NEXT_STEPS left one comparison for the dip of section 116: the f/Q table
of the OLCI processor, in the auxiliary file `OL_2_OCP_AX`,
which the user could not obtain from EUMETSAT or from the Copernicus
reprocessing service. **This section is a record, as section 117 was:**
the file turned up on 2026-11-26, was read and compared before anything
went into the repository, and is written down here with the method as it
was run. The user asked on 2026-11-26 for it to be recorded as 1.26.9.

**The file.** The user found that the new processing framework (EOPF)
names the file `S03_ADF_OLOCP` (its OLCI documentation, version 0.3.0,
https://s3.pages.eopf.copernicus.eu/OLCI/s3olci/0.3.0/pdfs/ADFS_S3_OLCI.myst.html,
which lists the name and gives no detail). The EOPF project's ADF
documentation (`docs/adfs/access.md` of the public repository
cpm/adf-auxiliary-data-file on gitlab.eopf.copernicus.eu) says that
"The common ADFs generated in the EOPF format are available in the common
public read-only buckets" at endpoint https://s3.sbg.perf.cloud.ovh.net/,
bucket `dpr-common`. Listed without credentials, the bucket's folder
`S3AOLCIdataset/` holds the legacy OLCI Level-2 files, among them

    S3A_OL_2_OCP_AX_20160216T000000_20991231T235959_20170609T120000___________________MPC_O_AL_003.SEN3.zip

4,095,096 bytes, MD5 2d080e4c1834281212e0583ad0f02e56 (the bucket's
ETag), SHA-256 f0289859027e33fc0846b5fb9d40834774b66ac952d6628d7ff8aaf008dd2ea8,
fetched 2026-11-25 (UTC). It holds `OL_2_OCP_AX.nc` (netCDF-4, dated
2017-07-05 in the zip) and a manifest. This is version AL_003 of
Sentinel-3A's file, the one the reprocessing baseline lists
(RRPP-TN-0007, AUXIP); EUMETSAT's product notice of 2019 names AL_004 as
operational, and NEXT_STEPS records EUM_O_AL_008 as the latest. No
Sentinel-3B file is in the bucket. Which of these differ in f/Q is not
known.

**What the file holds.** `f_over_q_LUT`, "LUT for the bidirectional
factor f_over_q (case1 waters)", over an aerosol optical thickness of 0.1
(one value), wind speeds 0, 5 and 10 m/s, 11 OLCI wavelengths (400 to
708.75 nm), the sun at 0 to 75 degrees every 15, 30 refracted nadir
angles from 1.0785 degrees (the archive's first 17 to within 0.0005), 13
azimuths and the archive's six Chl, as EUMETSAT's format specification
(EUM/RSP/DOC/23/1380745, Table 8) describes it. At the first nadir angle
it does not depend on the azimuth.

**What was compared.** As in section 117: f/Q at the first nadir angle;
the departure at 45 degrees from the chord between 30 and 60 degrees, in
1 - cos theta_s; and the ratio EUMETSAT/archive at the six wavelengths
both have (412.5 to 620 nm; the archive's 660 is not an OLCI band), at 45
degrees against the chord of the same ratio. Each wind speed separately,
since the archive has no wind.

**What was found.**

- It is not the archive: over all runs at the shared wavelengths it
  differs by -6.8 to +5.2 percent. Nor is it NASA's recomputation of
  section 117 read at the same aerosol optical thickness: they differ by
  0.6 to 5.2 percent at the nadir (their nadir rows are not at the same
  angle, and the NASA file has no wind), so this is not followed further.
- It has no dip: at 0.03 mg m^-3 its nadir f/Q at 45 degrees lies -0.31
  to -0.20 percent from the chord over all 11 wavelengths and three wind
  speeds, as 0.1 mg m^-3 does (-0.28 to -0.05); every Chl, -0.31 to
  +0.84.
- Along the sun angle it follows the archive except at the one run: the
  ratio stands +1.09 to +2.96 percent above its chord at 0.03 mg m^-3,
  largest at 620 nm, the reddest shared wavelength, and -0.64 to +0.29 at
  every other Chl.

So this version of the OLCI processor's table does not have the dip, as
the authors' later tables do not; the archive's run stays the one out of
line.

**What goes into the repository.** The file is not shipped, for the
reason of section 117 (no licence stated with it). The user's copy goes
to `sources/eumetsat_ocp/` (ignored by git). `examples/fq_at_45_degrees.py`
gains `--olci PATH` (the zip or the .nc in it), read with h5py if it is
installed and only then; the tests that read it are skipped without it.
OPEN_QUESTIONS.md question 6 and DATA.md section 48 record the finding.
Nothing in the package changes; the run stays suspect. Version 1.26.9.

## 123. An example on Snell's window (1.26.10): the plan

NEXT_STEPS (section 2, polarisation) kept one thing within reach without
solving radiative transfer: the geometry of Snell's window, "in an
example". The user asked for it on 2026-11-26. Nothing in the package
changes; the example is the 31st, `examples/snells_window.py`, for those
who look up from under water: divers, underwater photographers, and those
who study what animals see from below.

**What it computes.** Parts 1 to 5 are geometry and Fresnel's equations
at a flat surface, written in the example (the package has no public
Fresnel function, and examples use only the public API). Part 6 is
measured.

1. The window's half-angle, arcsin(1/n). The package carries no
   refractive index of sea water as a function; it uses 1.333 (Gordon
   1989, section 74) and 1.34 (Lee et al. 1998, section 113). The example
   gives the half-angle for n from 1.33 to 1.35, a range that covers
   fresh to sea water across the visible, and says the value moves with
   wavelength, salinity and temperature; it puts no number on that.
2. The squeeze. Where in the window an object at elevation e above the
   horizon appears (theta_w = arcsin(cos e / n) from the zenith), and the
   solid angle: the whole sky, 2 pi sr, fills a cone of
   2 pi (1 - cos theta_c).
3. How bright the window is across its radius, for a sky of uniform
   radiance: n^2 (1 - rho(theta_a)), rho Fresnel's reflectance for
   unpolarised light; the darkening towards the rim.
4. Outside the window: the reflectance of light from below, which rises
   to 1 at the critical angle; outside it the surface is a mirror of the
   water below.
5. The window on the surface: radius d tan(theta_c) for an eye at depth d.
6. Measured: Tyler's (1958) radiance distribution
   (`tyler1958_radiance`, Lake Pend Oreille, clear sky, sun at 56.6
   degrees altitude), tilts every 10 degrees, acceptance 6.6 degrees.

**Part 6's test, set before it is run.** Already seen while planning:
the columns at azimuths 90 and 180 degrees at 4.24, 10.4 and 29.0 m,
where at 4.24 m the step from 40 to 50 degrees looked the steepest and at
10.4 m it did not. The test: at each depth and at each tabulated azimuth
from 90 to 180 degrees from the sun's (away from the sun and its glitter),
take the ratio of radiance between neighbouring tilts, L(t)/L(t + 10),
for t from 0 to 80 degrees (looking up). The window's edge, at 47.8 to
48.8 degrees, lies in the 40-50 step; the edge counts as seen at a depth
and azimuth where that step has the largest ratio. The example reports
at which depths and azimuths it is, and nothing about why beyond what
the numbers show. Tyler's cells marked suspect are not used.

**Before you use any of this** (the example's closing list): a flat
surface (waves break the window into moving pieces); a uniform sky in
part 3; one refractive index for all wavelengths; no scattering in parts
1 to 5, which is what part 6 shows blurring the edge with depth;
Tyler's lake, one day, one sun.

**Checks.** Every number the documents quote is the example's own output
(a new test file); the geometry is checked against identities (the
window's half-angle at e = 0 is theta_c; reflectance 0.02 at normal
incidence for n = 1.333 to within 0.001; transmittance plus reflectance
equal 1); the example uses only the public API. README.md,
examples/README.md and docs/examples.rst count and list it. A release of
an example, 1.26.10.

**Result.** Parts 1 to 5 as planned: the half-angle is 48.3 degrees at n
= 1.34 (47.8 to 48.8 from 1.33 to 1.35); the lowest 20 degrees of sky
crowd into the outer 3.7 degrees of the window; an even sky is seen 1.76
times as bright at the window's centre, and the transmitted share falls
below a half 0.4 degrees inside the rim; the window is a circle 1.121
times the eye's depth in radius.

Part 6, by the test set beforehand: Tyler tabulated azimuths every 20
degrees, so the azimuths tested are 100 to 180. Of the 5 at each depth,
the 40-50 step is the steepest at 3 at 4.24 m, 1 at 10.4 m, 2 at 16.6 m,
3 at 29 m, and at none from 41.3 m down. At the other 26 the steepest step
is near the zenith (0-10 degrees, 7), at 30-40 (1), or below the edge
(50 to 80, 18). So the edge stands out in the measurements at some
azimuths down to 29 m and nowhere deeper; at 10 degree steps with a 6.6
degree field of view, that is all they can say.

**Differences from the plan, noted after the code.**

- What was seen before the test: the column printed as "azimuth 90" was
  in fact azimuth 80 (the tenth of the ten azimuths, 0 to 180 every 20,
  is 180; the fifth is 80), so what was looked at was azimuths 80 and
  180. At 4.24 m both showed the 40-50 step as the steepest of the steps
  from 30 to 60 degrees, which suggested the edge would be seen there at
  every azimuth; the full test, which also counts the 0-10 step, finds it
  at 3 of 5.
- The table of part 3 stops at 48.2 degrees, inside the window at n =
  1.34; the half-transmission angle is found on a fine grid, not from the
  table's rows.

## 124. The refractive index of sea water: Quan & Fry (1995) (1.27.0): the plan

The package carries no refractive index of water as a function: two
functions hold the index their papers used (1.333 for Gordon 1989,
section 74; 1.34 for Lee et al. 1998, section 113), and the Snell's-window
example (section 123) had to take a range, 1.33 to 1.35, as a choice. The
user asked on 2026-11-26 for a function, built on Quan & Fry (1995).

**The source.** Quan, X. and Fry, E. S. (1995), "Empirical equation for
the index of refraction of seawater", Appl. Opt. 34(18), 3477-3480,
doi:10.1364/AO.34.003477 (the DOI resolves to this paper; the PDF read is
a copy on a university site, not shipped). Their Eq. (3), at atmospheric
pressure:

    n(S, T, l) = n0 + (n1 + n2 T + n3 T^2) S + n4 T^2
                 + (n5 + n6 S + n7 T) / l + n8 / l^2 + n9 / l^3

with S in per mil, T in degrees Celsius, l in nm, and n0 = 1.31405, n1 =
1.779e-4, n2 = -1.05e-6, n3 = 1.6e-8, n4 = -2.02e-6, n5 = 15.868, n6 =
0.01155, n7 = -0.00423, n8 = -4382, n9 = 1.1455e6 (p. 3479, read from the
page image: the text layer garbles the minus signs). "The ranges of
validity are 0 < T < 30 C, 0 < S < 35 per mil, and 400 nm < l < 700 nm."
The equation is a fit to Austin & Halikas's (1976, SIO Ref. 76-1) selected
data, reprinted as the paper's Table 1: 11 wavelengths (404.7 to 700 nm),
S = 0 and 34.998, T = 1 to 30 C, 154 values, measured by Mehu &
Johannin-Gilles (stated accuracy 3e-5), except those at 700 nm, which
"are extrapolations from the experimental data that were made by A&H".
The paper gives the fit's rms deviation from Table 1 as 1.5e-5; computed
here from the transcription, 1.56e-5 (seen while planning).

**The function.** `quan1995_refractive_index(wavelength_nm, /, *,
salinity_psu, temperature_c)`, in a new module `jerlov/refraction.py`.
Public names 142 -> 143.

- Salinity and temperature have no default (the package's rule: what the
  water does not fix is the caller's). The keyword is `salinity_psu`, as
  everywhere in the package; the paper's S is in per mil, from
  Copenhagen standard water, and the difference between that and
  practical salinity is not modelled; the docstring says so.
- The three inputs broadcast. Outside 400-700 nm, 0-35 and 0-30 C (the
  ends included, as Table 1 has them) is refused with ValueError, not
  extrapolated; inf is refused; NaN in the wavelength gives NaN.
- Above 643.8 nm the fit rests on the 700 nm values, which are Austin &
  Halikas's extrapolations, not measurements: a ProvenanceWarning there,
  as the package warns wherever a source extrapolated.
- Pressure is left out. The paper's own estimate (p. 3477): at 100 m the
  index rises by less than 1.37e-4; the docstring quotes it and adds
  nothing.
- Nothing else changes: Gordon's 1.333 and Lee's 1.34 are their papers'
  values and stay.

**Tests.** Table 1 transcribed into the test file as numbers written out
(checked against the page image), with the paper's own check: the rms
deviation of the function from it, 1.5e-5 to the digit the paper prints;
every value within 5e-5. The coefficients and range as printed; the
refusals; NaN; broadcasting; the warning only above 643.8 nm; the
caller's arrays not modified.

**Where it is used.** `examples/snells_window.py` part 1 takes its range
of indices from the function (fresh to sea water, 0 to 30 C, 400 to 700
nm) instead of the stated 1.33 to 1.35, and gives the half-angle at its
extremes; the rest of the example keeps n = 1.34, which the function
gives for sea water in the green (to be stated with the number it
gives). DATA.md gains section 51; docs/api.rst and docs/choosing.rst
list the function; `.zenodo.json` gains a line. A release with a new
public function, 1.27.0.

**Result.** As planned. The function reproduces Table 1 within 5e-5 at
every value; the index runs from 1.3291 to 1.3515 over the equation's
range, and sea water at 35, 20 C and 550 nm has 1.3408.
`examples/snells_window.py` part 1 now shows four waters from the
function and its extremes over the range (half-angle 47.7 to 48.8
degrees, against 47.8 to 48.8 from the fixed indices of 1.26.10); parts 2
to 6 keep n = 1.34, 0.04 degrees from sea water at 550 nm.

**Differences from the plan, noted after the code.**

- The plan expected the rms deviation from Table 1 to round to the
  paper's 1.5e-5. Over all 154 values it is 1.56e-5, which does not; over
  the 140 measured ones, without the 14 extrapolated at 700 nm, it is
  1.47e-5, which does. Why the paper's figure is the lower one is not
  known; the test checks both numbers and that the paper's lies within
  0.1e-5 of them.
- The example's part 1 shows the index at 700 nm, which warns; the
  example catches that warning by type and says why it shows the value
  all the same (it is the lowest the equation gives).

## 125. The uncertainties of the published pure water absorption spectra (1.28.0): the plan

Since 1.4.0 (section 70) the CSVs of `pure_water_absorption_table` carry
each paper's uncertainty column, transcribed and checked, but the function
does not return them (NEXT_STEPS section 6). The user asked on 2026-11-26
for them to be returned.

**What the columns are, by each paper's own words.** They are not the same
quantity, and the package does not make them one.

- Pope & Fry (1997), Table 3: sigma, "the statistical standard
  deviation", and a percent error that adds it "in quadrature with the
  error in the absolute value of the absorption coefficient for the
  calibration reference samples (estimated at 2%) ... rounding up to an
  integer percentage" (p. 8719, as quoted in `tools/build_pure_water_aw.py`,
  which checks all 140 rows against that rule).
- Mason, Cone & Fry (2016), Table 2: sigma, printed with every value in
  units of 1e-3 1/m; the abstract gives the minimum as 0.000811 +/-
  0.000227 1/m (DATA.md section 29). The paper was read for 1.4.0; it is
  not openly available and was not read again for this.
- Lee et al. (2015), Table 1: Delta aw, "the estimated uncertainty of
  aw_D, which is derived from the absorption properties of the gyre waters
  following the error propagation scheme", their Eq. (17), assuming "a 15%
  uncertainty for each component" (pp. 554-555, read from the PDF on
  2026-11-26). An estimate from a propagation with an assumed input, not a
  measured spread.
- Smith & Baker (1981) and Morel et al. (2007) print none.

**The function.** A new one, so that `pure_water_absorption_table` and
what it returns stay as they are (the 1.0 promise):
`pure_water_absorption_uncertainty(wavelength_nm, /, *, source)` returns
`PureWaterAbsorptionUncertainty`: `wavelengths_nm`, `aw` (as
`pure_water_absorption_table` gives it there), `uncertainty` (1/m, the
paper's column as printed), `percent_error` (Pope & Fry's printed
percent; None for the others), `meaning` (one sentence: which quantity
the column is, from the list above) and `source`. Public names 143 -> 145.

- **Only at the printed wavelengths.** Between them the package
  interpolates aw linearly, but an uncertainty is not a quantity whose
  value between two independent estimates is known; asking at another
  wavelength is refused with ValueError naming the nearest printed ones.
- **Sources without one** (`smith1981`, `morel2007`, `morel2007_aw2`):
  MissingQuantityError, the package's error for what the data do not
  give.
- **`lee2015_smoothed`**: the table prints one Delta aw per row, for
  aw_D; at the five wavelengths where the smoothed value replaces it, the
  Delta aw is returned with a ProvenanceWarning that it was not given for
  the smoothed value.
- Flagged rows warn as they do in `pure_water_absorption_table`.
- Scalars in, floats out; arrays in, arrays out (copies).

**Docs.** `pure_water_absorption_table`'s docstring points to the new
function; DATA.md section 29's "Not used" paragraph says what is now
returned (no new DATA section); docs/api.rst and docs/choosing.rst list
both names.

**Tests.** The values equal the CSV columns at every printed wavelength;
Pope & Fry's percent is returned as printed and follows from sigma and
2 percent (the build script's rule, recomputed); off-grid and
out-of-range wavelengths and the three sources without a column are
refused; the warning for `lee2015_smoothed` at exactly its five
wavelengths; scalar and array forms; the caller's array is not modified;
`pure_water_absorption_table` returns what it did. A release with new
public names, 1.28.0.

**Result.** As planned. The function returns each paper's column as
printed at all of its printed wavelengths (140 for Pope & Fry, 131 for
Mason et al., 41 for Lee et al.); Pope & Fry's percent error follows from
sigma and 2 percent at every row, as the build script already checks;
`lee2015_smoothed` warns at 360, 370, 385, 395 and 400 nm and nowhere
else; `pure_water_absorption_table` returns what it did.

**Difference from the plan.** The plan gave the page of Lee et al.'s
words as 556; they are on pp. 554 ("the estimated uncertainty") and 555
("a 15% uncertainty"), corrected before the code.

## 126. A review after 1.28.0, and what every public input must be (1.29.0): the plan

The user asked on 2026-11-26 for a review of the whole package, for bugs,
inconsistencies and what could be better, and with it two items of
NEXT_STEPS section 6: (1) one number's check accepts a bool, which section
105 left as it was; (2) the flat methods of
`rottgers2013_scatter_correction` keep a gap in cm, which section 105
made the documented behaviour.

**How the review was made.** Not every value was derived again: the
earlier reviews (sections 80, 88 and 105) and the tests against the
papers stand for that. This one (a) called every one of the 84 public
functions from a valid call, then with each numeric argument in turn
replaced by a bool, NaN, inf, numeric text ("1.0"), a negative value and
an empty array, recording what each did, and checked that no call
changed the caller's arrays; (b) checked that every warning points at
the caller (`caller_stacklevel`), that no module integrates with
`np.trapz` directly, that the parameters a docstring documents exist,
and that a single number in gives a float out; (c) read the code added
since section 105: `forward_scatter`, `attenuation_within` (1.23.0),
`lee1999_shallow_rrs` (1.26.0), the suspect-run warning of
`morel2002_fq_tables` (1.26.3), `quan1995_refractive_index` (1.27.0) and
`pure_water_absorption_uncertainty` (1.28.0). The harness is a script
kept out of the repository; what it found is below.

**Found.** No wrong value, no input modified, no warning pointing inside
the package, no documented parameter that does not exist.

- **A. A bool is taken as a number almost everywhere** (item 1): by 101
  of the numeric arguments probed (all but those that already refuse it
  through a range check), in arrays as well as alone, and by the
  methods (`Water.a(True)` is refused only because 1 nm is out of range).
- **B. Numeric text is taken as a number in many places**: 42 numeric
  arguments of functions, and methods such as `Water.a("500")`, convert
  "1.0" with `np.asarray(..., dtype=float)`. Since 1.22.1
  `_data.finite_number` refuses text (section 105, item 3); the rest of
  the package does not. The same input is refused in one function and
  read in the next.
- **C. `solar_fraction` takes an infinite depth** and returns 0 with a
  ProvenanceWarning, where the package's rule is that inf is refused.
- **D. IndexError where a ValueError is meant**:
  `pure_water_absorption_uncertainty` with an empty array (added in
  1.28.0; `pure_water_absorption_table` returns an empty array), and
  `par_profile` with no wavelengths, `xyz_to_srgb` with a single number
  and `integrate_response` with a single number for the spectrum, which
  fail inside the computation instead of saying what is wrong.
- **E. Item 2.**

**What changes.**

- **A and B, in one place.** Every public function and every public
  method of a public class (33 methods: `Water.a`, `Scene.observe`,
  `ParProfile.depth_of_fraction`, ...) checks its arguments on entry: a
  bool, alone or as an element of an array, list, tuple or dict's
  values, is refused with ValueError unless the parameter is a switch
  (annotated `bool`: `clip`, `beta`, `include_sparse`,
  `include_non_types`); text is refused the same way unless the
  parameter names something (annotated `str`, or one of the unannotated
  names that take a name: `source`, `method`, `colour_space`,
  `station`, `water_type`, `types`, `material`, `text`, `path`, ...).
  The check wraps the package's public names once, in
  `jerlov/__init__.py`, both where the package exports them and in the
  module that defines them, so that it cannot be missed by a new
  function, and a test calls every public function and method with a
  bool and with text in each numeric argument. `_data.finite_number`
  also refuses a bool itself. These are refusals of inputs no docstring
  offered, as in sections 81 and 105.
- **C.** `solar_fraction` (and `ShortwaveParameters.fraction_at`)
  refuse an infinite depth.
- **D.** `pure_water_absorption_uncertainty` returns empty arrays for an
  empty request, as `pure_water_absorption_table` does; the other three
  refuse with a ValueError naming what is wrong.
- **E.** The flat methods stop carrying cm's NaN into the result: they do
  not use cm, so a gap in cm says nothing about the result there. cm must
  still broadcast with am, and the result keeps the broadcast shape. This
  changes returned values (NaN becomes a number where only cm has a gap),
  so the docstring, the test of section 105 and the CHANGELOG say so.

Because values change (E) and inputs that were read are refused (A, B,
C), the release is 1.29.0, not a patch. Nothing a docstring documents
stops working.

**Tests.** A table of valid calls to every public function and method,
and with each numeric argument made a bool or text: refused, with the
parameter's name in the message; switches and names still accepted; the
public names are all wrapped (so a new one cannot escape); C, D and E as
above; the whole suite and the examples unchanged otherwise.

**Result.** As planned. The harness run again after the change: a bool or
text is refused at every numeric argument of every function it calls (it
was read at 101 and 42), no caller's array is modified, and every
function's valid call still works. The 31 examples run unchanged with
ProvenanceWarning as an error. The check costs nothing measurable:
`Water.a` over 301 wavelengths took 443 microseconds wrapped against 524
unwrapped, in one timing on one machine (within its noise).

**Differences from the plan, noted after the code.**

- A switch is recognised by its annotation alone (`bool`), not by name:
  `bb_from_vsf`'s first argument is also called `beta`, a number, and a
  list of switch names let a bool through there. The names that take
  text stay a list, since several are not annotated.
- The list also has `water` and `scattering`, which take a `Water` or a
  `ScatteringFunction` and already answer a name with their own
  `TypeError` (tests/test_rendering.py checks it), and `wind`, which
  `Morel2002FQTables.surface_factor` takes as "flat" or a speed. A bool
  is still refused at all three. Found when the tests were run outside
  the source tree, not by the harness, which passed numbers only.
- Two older tests asserted the error for text at a numeric argument:
  `tyler1958_radiance("abc")` gave a `KeyError` and
  `morel2002_nadir_fq("412.5", ...)` the message of `finite_number`. Both
  now get the check's `ValueError`, and the tests say so.
- `integrate_response` now asks for a one-dimensional spectrum and
  wavelengths in so many words, as its docstring describes them (one
  value per wavelength).
- The test of section 105 that pinned the flat methods' NaN
  (`test_the_flat_methods_keep_a_gap_in_cm`) is rewritten to the new
  behaviour and renamed, as the plan said it would be.

## 127. The Fournier-Forand phase function (1.30.0): the plan

Section 13 left out forward-scatter blur because it needs the whole phase
function, and section 27 shipped Petzold's eight stations as measured,
without the "average particle" phase function HydroLight users know.
Since then three things have needed a phase function the caller can set
by its backscatter ratio: the shallow-water closure (section 115, where
the phase function alone moved the model against the Monte Carlo by up
to 1.92 times), `lee2011_rrs`, whose coefficients were fitted to
HydroLight runs with a blend of Petzold's average and a Fournier-Forand
of bb/b = 1 percent (section 73), and the forward-scatter candidates of
NEXT_STEPS section 5. The user chose this on 2026-11-26.

**The sources.** The form used is the one Mobley, Sundman & Boss (2002),
"Phase function effects on oceanic light fields", Appl. Opt. 41(6),
1035-1050, doi:10.1364/AO.41.001035, print as Eqs. (1) and (2), p. 1037,
calling it the "latest form" of Fournier & Forand's phase function, from
Fournier & Jonasz (1999), "Computer-based underwater imaging analysis",
Proc. SPIE 3761, 62-70, doi:10.1117/12.366488:

    beta(psi) = 1 / (4 pi (1 - d)^2 d^nu)
                  [nu (1 - d) - (1 - d^nu)
                   + (d (1 - d^nu) - nu (1 - d)) sin^-2(psi / 2)]
              + (1 - d180^nu) / (16 pi (d180 - 1) d180^nu) (3 cos^2 psi - 1)

    nu = (3 - mu) / 2,  d = 4 / (3 (n - 1)^2) sin^2(psi / 2)

with n the particles' real index of refraction relative to water, mu the
slope of the hyperbolic (Junge) size distribution and d180 the d at 180
degrees; and Eq. (3), the backscatter fraction:

    B = 1 - (1 - d90^(nu + 1) - 0.5 (1 - d90^nu)) / ((1 - d90) d90^nu).

Neither 1999 paper nor Fournier & Forand (1994, Proc. SPIE 2258,
194-201) was obtained; the equations are read from Mobley et al.'s page
image (the PDF read is a copy on the University of Maine's course site,
misclab.umeoce.maine.edu, not shipped), and the docstring says they were
read there. Mobley's Ocean Optics Web Book page on the function
(oceanopticsbook.info, updated 2021-10-13) prints the same three
equations.

**What a backscatter ratio does not fix.** B depends on n and mu
together, and Mobley et al. say so (p. 1042: "there is no unique pair of
n and mu values corresponding to a given Bp"). For HydroLight they chose
a line, "for simplicity", through n = 1.01 at the smallest mu (3) and
their fit to Petzold's average (n = 1.10, mu = 3.5835):

    n = 1.01 + 0.1542 (mu - 3),               Eq. (7)
    2 / (3 d90) = (0.01 - 0.3084 nu)^2,       Eq. (8), the same line.

It is a choice, not a law: the Web Book's own Table 1 gives five (n, mu)
pairs for B = 0.0001 to 0.4, and none lies on it (at B = 0.4, n = 1.15
where the line gives 1.299). Seen while planning, with Eq. (3): those
five pairs give B = 0.000103, 0.00100, 0.0100, 0.1001 and 0.4005, the
printed values to their digits.

**The functions.** A new module `jerlov/fournier_forand.py`. Public names
145 -> 148.

1. `fournier_forand(*, refractive_index, junge_slope)` -> `FournierForand`:
   the phase function of a given n and mu, both required, no default.
2. `mobley2002_fournier_forand(backscatter_ratio, /)` -> `FournierForand`:
   n and mu on Mobley et al.'s line, Eq. (8) solved with Eq. (3) for nu
   (by bisection; B rises with mu along the line, to be checked by a
   test). The line is in the name, so that whoever calls it has chosen
   it, as with `qaa_v6` or `lee2011_rrs`.
3. `FournierForand`, a frozen result with `refractive_index`,
   `junge_slope`, `nu`, `backscatter_ratio` (Eq. 3), `relation` (None, or
   the line's citation when made by 2), and three methods:
   - `phase_function(angle_deg)`, 1/sr, Eq. (1). Refuses 0 degrees,
     where it is infinite, and anything outside (0, 180].
   - `cumulative(angle_deg)`: the share of scattering within angle_deg,
     2 pi integral from 0 of beta sin. Mobley et al. say a closed form
     exists in Fournier & Jonasz, which was not obtained. Derived here
     from Eq. (1), with s = sin^2(psi / 2):

         F(psi) = (1 - d^(nu + 1) - (1 - d^nu) s) / ((1 - d) d^nu)
                + (1 - d180^nu) / (8 (d180 - 1) d180^nu) cos(psi) sin^2(psi).

     F(0) = 0, F(90) = 1 - B of Eq. (3), F(180) = 1; seen while
     planning: its derivative matches 2 pi beta sin(psi) to 5e-7 at the
     Petzold fit. The same quantity as `ForwardScatter.fraction`, for
     this phase function.
   - `mean_cosine()`: -1 + integral from 0 to pi of F(psi) sin(psi), by
     the trapezoid on a fine grid (F is bounded, beta is not).

   Where d^nu would lose digits (nu near 0), 1 - d^nu is computed as
   -expm1(nu log d).

**The range accepted.** The form is for 3 < mu <= 5, the range the Web
Book gives for oceanic Junge slopes and Mobley et al.'s Fig. 2 axis: at
mu = 3 (nu = 0) it is 0/0, and at mu = 5 it is symmetric, B = 0.5 for any
n. n must exceed 1, and d180 must exceed 1 (n < 1 + 2/sqrt(3) = 2.155),
or the form divides by zero within 0-180 degrees. Seen while planning:
on a 120 x 120 grid over that region the function is positive at every
angle tried. Mobley et al.'s Fig. 2 shows n only to 1.20 and the Web
Book's pairs to 1.175; the line reaches 1.318 at B = 0.5. Values between
are accepted without a warning: the form is a formula, not a table, and
nothing is extrapolated from data (the docstring states where the
published pairs lie). For `mobley2002_fournier_forand`, B from 0.0001 to
0.5, the range of HydroLight's library of these functions (Mobley & Sundman, HydroLight 5.1
Technical Documentation, p. 22) and of the line within 3 < mu <= 5.

What is refused, as elsewhere: NaN and inf (one number each, so no gap
to mark), a bool or text (section 126), angles outside (0, 180], arrays
of angles of more than one dimension. The caller's array is not
modified.

**Not done here.** `forward_scatter`, `attenuation_within`,
`henyey_greenstein_fit` and `osoaa_phase_function` take a Petzold
`ScatteringFunction` only, and stay so; letting them take a
`FournierForand` is a later decision, with its own section. No average
Petzold phase function is added (section 27 stands). No example changes.

**Tests (the criteria).**
- Eq. (1) over the sphere integrates to 1 within 1e-6, numerically in
  log angle, at five (n, mu) pairs with mu >= 3.3 (nearer 3 the forward
  peak is too narrow for a numerical integral, and F is checked instead).
- `cumulative`: F(180) = 1 within 1e-12; 1 - F(90) equals Eq. (3) within
  1e-12; the central difference of F equals 2 pi beta sin within 1e-5
  relative at angles from 0.1 to 179 degrees.
- Eq. (3) equals the numerical integral over 90-180 degrees within 1e-6.
- Mobley et al.'s Petzold fit: n = 1.10, mu = 3.5835 gives B = 0.0183
  to the printed digits; `mobley2002_fournier_forand(0.0183)` gives
  mu = 3.5835 and n = 1.10 to the printed digits; Eqs. (7) and (8) agree.
- The Web Book's five pairs give its five B to the printed digits.
- Along the line B rises with mu; mu = 5 gives B = 0.5.
- The function is positive at every angle on a grid of (n, mu).
- The refusals; arrays and numbers; the caller's array untouched.

DATA.md gains section 52; docs/api.rst, docs/choosing.rst and the topic
page on measurements and scattering list the functions; `.zenodo.json`
gains a line. A release with new public functions, 1.30.0.

**Result.** As planned in the functions and their range. Eq. (1)
integrates to one and Eq. (3) is its integral over the back hemisphere,
both within 1e-6; the closed-form cumulative share meets 1 at 180 degrees
and 1 - B at 90 within 1e-12, and its derivative is Eq. (1) times 2 pi
sin within 1e-5. Mobley et al.'s fit to Petzold's average gives B =
0.018313. Along their line B rises with mu, from n = 1.021 at B = 0.0001
to n = 1.318 at 0.5. The function is positive at every angle tried over
the accepted (n, mu). Its mean cosine at the Petzold fit is 0.9300.

**Differences from the plan, noted after the code.**

- The plan said none of the Web Book's five (n, mu) pairs lies on
  Mobley et al.'s line. That was written from a glance at the numbers,
  not computed, and is wrong: four lie within 0.005 of it in n (at their
  mu the line gives 1.0214, 1.0410, 1.0845 and 1.1742 against 1.021,
  1.040, 1.08 and 1.175); only the one for B = 0.4 (n = 1.15, mu = 4.874,
  where the line gives 1.299) is far from it. The point the plan made
  stands on that one pair: the line is a choice, not what every author
  uses. The docstring, DATA.md section 52 and a test say it this way.
- The plan expected `mobley2002_fournier_forand(0.0183)` to give mu =
  3.5835 to the printed digits. It gives 3.5834: the fit (n = 1.10, mu =
  3.5835) lies just off the line (n = 1.099976 at that mu), and its B is
  0.018313, not 0.0183 exactly. From the fit's own B the line gives mu
  within 1e-4 of 3.5835, and the test checks that.
- The integral of Eq. (1) over the sphere could not be taken numerically
  right up to 0 degrees: below 1e-9 degree the forward peak is too narrow
  to sample, and at n = 1.05, mu = 3.3 that part is 0.12 percent of the
  whole. The tests take that part from the closed form (checked under 0.2
  percent) and the rest numerically, for the sphere and the mean cosine
  alike.
- `MOBLEY2002_RELATION` stayed private; the text of the line is in the
  result's `relation`.

## 128. Why the colour changes on the first site page, and forward scattering with a Fournier-Forand phase function (1.31.0): the plan

Two pieces of work, one release, as the user asked on 2026-11-27.

### A. The first site page says why the colour moves from blue to orange

The user, looking at `dive.html`, asked why the columns turn from blue
in type I to orange in 9C, and whether research explains it. The page
shows the colour but not the reason. It gains a panel, "Why the colour
changes", between the readouts and the materials.

**What it shows.** A chart of Kd against wavelength, 380-700 nm, on a
log scale: the ten types' Kd (Jerlov 1976, the values the page already
embeds) as thin lines, the selected type drawn heavily, with a dot at the
printed wavelength where its Kd is least; and pure water's absorption,
Pope & Fry (1997), dashed, from `pure_water_absorption_table(...,
source="pope1997")`, as the floor no water can go below at the red end.
It follows the type the reader picks.

**What it says,** every number computed by tools/site_pages.py from the
package and filled into the page, so that tests/test_site_pages.py checks
it, as the page's other figures are:

1. The window. Among the wavelengths Jerlov printed (400 to 700 nm,
   every 25 nm), Kd is least at 475 nm for I, IA, IB and II, at 500 nm
   for III, at 550 nm for 1C to 7C and at 575 nm for 9C (seen while
   planning). The window is where the light that is left lies, so its
   colour follows it.
2. The red end. At 650 nm pure water alone absorbs 0.34 /m (Pope & Fry),
   and Kd is 0.36 to 0.76 /m over the ten types: in the clearest water,
   almost all the red that is lost is lost to the water itself.
3. The blue end. At 400 nm Kd is 0.028 /m in I and 2.4 /m in 9C, 86 times
   as much; at 650 nm only 2.1 times. What is added to the water absorbs
   most in the blue.
4. What is in it, in the sources' own words. Jerlov (1976, *Marine
   Optics*, p. 137), quoted in DATA.md section 41 (read for 1.15.8): the
   coastal types "are derived from observations along the coast of
   Scandinavia and western North America. These northern water masses
   are characterized by a relatively high amount of yellow substance."
   And the model Williamson & Hollins (2022) fitted to the types IB to 5C:
   what their a holds beyond pure water's (a - aw, with the aw they used,
   DATA.md section 20) is 5.4 times as large at 412 nm as at 550 nm in IB
   and 4.3 times in 5C.
5. What is not known: which part of each type's blue loss is dissolved
   matter, which phytoplankton and which other particles was not recorded
   with the types, and the page says so. Nothing is said of what any one
   substance absorbs beyond what these sources print.

The colours themselves are already qualified on the page ("Many of them
lie outside sRGB and are clipped"); the panel adds that a narrow window
makes nearly monochromatic light, which is why the deeper colours are
the ones clipped. Sources: Pope & Fry (1997) and Williamson & Hollins
(2022) join the page's list.

**Tests.** The page is what the tool writes (as now); the windows, the
red and blue figures and the ratios are recomputed from the package in
tests/test_site_pages.py and found on the page; the quotation is found in
DATA.md as well as on the page; the page still asks nothing of another
host.

### B. Forward scattering with a Fournier-Forand phase function

1.30.0 added `FournierForand` and left `forward_scatter` and
`attenuation_within` taking Petzold's stations only (section 127, "Not
done here"). This lets them take a Fournier-Forand too.

**The difference that matters.** A Petzold station is the whole water,
pure water and particles. A Fournier-Forand phase function is the
particles' alone, so applying its share to a water's whole b would give
pure water the particles' forward peak. Pure water scatters almost
nothing forward of small angles: with the shape `pure_water_vsf` uses
(Morel's, depolarisation ratio 0.09), its share within 5 degrees is
0.27 percent and within 20 degrees 4.2 percent (seen while planning;
closed form below), against 56 and 84 percent for the Fournier-Forand of
Mobley et al.'s Petzold fit.

**The changes.**

1. `forward_scatter(scattering, half_angle_deg)` takes a
   `FournierForand` as well as a `ScatteringFunction`. For it, the share
   is `cumulative(half_angle_deg)`, exact, so there is no warning; the
   half-angle may be 0 to 180 degrees. The result is a `ForwardScatter`
   whose `station` names the phase function (n and mu), whose
   `extension_fraction` is 0, and whose `wavelength_nm`, `c` and
   `c_within` are NaN: the phase function has no water and no c of its
   own. A new field `particles_only` (default False, added at the end so
   existing constructions are unchanged) is True for it.
2. `attenuation_within(water, wavelengths, /, *, forward,
   pure_water_b=None)`. With a Petzold `forward`, as before, and
   `pure_water_b` must be left out (given, it is refused: the station
   already holds its water). With a particles-only `forward`,
   `pure_water_b` is required (`MissingQuantityError` without it, as the
   package does for what the data do not fix): the pure water scattering
   the water's b was built on, 1/m, one number or one per wavelength;
   for example `pure_water_scattering(wl, salinity_psu=...)`. Then

       c_within = c - F_p (b - b_w) - F_w b_w

   with F_p the Fournier-Forand share and F_w pure water's share within
   the same half-angle, from the shape of `pure_water_vsf`:

       F_w(theta0) = [(1 - cos theta0) + r (1 - cos^3 theta0) / 3]
                     / [2 (1 + r / 3)],   r = (1 - 0.09) / (1 + 0.09).

   Where b_w exceeds b, refused; NaN in the water stays NaN.

No new public name; one new keyword and one new field. The Petzold path
gives the same numbers as before, to the bit.

**Tests.** The Petzold path unchanged (its existing tests); for a
Fournier-Forand: the share equals `cumulative` and at 180 degrees
c_within = a; F_w against a numerical integral of `pure_water_vsf`
within 1e-8 at 1, 5, 20, 90 and 180 degrees; the formula against a
direct computation on a water; the refusals (pure_water_b missing,
given with Petzold, larger than b, a bool or text); the caller's array
not modified.

**For the record,** computed in the result, not judged: the share within
1, 5 and 20 degrees of the Fournier-Forand of Mobley et al.'s Petzold fit
against Petzold's stations with a similar B/S.

**Documents.** The topic page on seeing through water and the map gain
the Fournier-Forand path; CHANGELOG; the Zenodo description. A release
with a new keyword and a new page section, 1.31.0.

**Result.** As planned, for both parts.

A. The panel is on the page, between the readouts and the materials, and
follows the chosen type; it was looked at in Chromium at 1280 and 390 px
wide, in both themes, with no script error and no sideways scroll. Its
figures are the planned ones (windows 475, 500, 550 and 575 nm; 0.34 /m
of pure water at 650 nm against Kd 0.36 to 0.76; 86 and 2.1 times; 5.4
and 4.3 times), each recomputed by a test.

B. `forward_scatter` and `attenuation_within` take a Fournier-Forand as
planned; the Petzold path's tests pass unchanged. Pure water's share
within the half-angle meets a numerical integral of `pure_water_vsf`
within 1e-8. For the record, the share within 1, 5 and 20 degrees: 25, 56
and 84 percent for the Fournier-Forand of Mobley et al.'s Petzold fit (n
= 1.10, mu = 3.5835, particles alone), and 23, 51 and 82 percent for
NUC 2240 (B/S 0.018, water and particles together, with the report's
extension below 0.1 degree).

**Differences from the plan, noted after the code.**

- The panel's caption first called pure water's absorption the floor "no
  water can go below". Computed before the commit, that is not true of
  Jerlov's table: at 675 and 700 nm the Kd he printed for types I to II
  lies below Pope & Fry's absorption of pure water, by up to 10 percent
  (type I at 700 nm). The caption now says so and does not reconcile the
  two; a test finds the types and wavelengths. Why is not looked into
  here (NEXT_STEPS records it as a question).
- The red-end sentence first said "almost all the red that is lost is
  lost to the water"; Kd is not an absorption, so it now says that in the
  clearest water Kd at 650 nm is little more than what the water alone
  absorbs.
- The chart's lower limit is 0.003 /m, not 0.005, so that Pope & Fry's
  minimum (0.0044 /m at 417 nm) is drawn.
- Two equal `ForwardScatter`s of a Fournier-Forand compare equal. The
  first commit made their NaN fields one object, which works where a
  dataclass compares its fields as a tuple (identity first), up to Python
  3.12; from 3.13 it compares them one by one, NaN != NaN, and CI on 3.13
  failed (PR #110). `ForwardScatter` now takes `_data.compared_by_value`
  (section 81), which counts NaN equal to NaN on every version and gives
  the station results the answer the generated `==` gave them.

## 129. A correction to section 128: Jerlov's Kd below pure water was known (1.31.1): the plan

Section 128 recorded, as found while drawing the new panel of the first
site page, that at 675 and 700 nm the Kd Jerlov (1976) printed for types
I to II lies below Pope & Fry's absorption of pure water, by up to 10
percent, and said the cause was "not looked into here". The page said
"this page does not reconcile the two", and NEXT_STEPS listed it as a new
question, not recorded in DATA.md.

That was wrong. It has been known since Austin & Petzold (1986, Opt. Eng.
25(3), 471-479, section 7), who wrote that "at some wavelengths the values
given by Jerlov for K are less than the values of absorption alone
published by Morel and Prieur" and recommended replacing them; DATA.md
section 3 records it ("Jerlov's Kd falls below pure sea water (confirmed,
documented in 1986)"), the source 'jerlov1976' carries it as a caveat,
and the package ships Austin & Petzold's replacement as the source
'austin1986'. The search before section 128 was for "below pure", which
the heading's "falls below pure sea water" does not contain.

**The changes.** No value and no code change.

- The panel's caption keeps its computed figures and says instead that
  Austin & Petzold (1986) pointed this out and recommended replacing
  Jerlov's Kd, which jerlov ships as the source 'austin1986' (DATA.md
  section 3). Austin & Petzold join the page's list of sources. A test
  finds the quoted sentence in DATA.md and the citation on the page.
- This section corrects section 128, which stays as written (the file is
  appended to only).
- What is left open is why Jerlov's values lie there; that is the next
  release's work (OPEN_QUESTIONS.md, a seventh question), not this one.

A patch release, 1.31.1.

**Result.** As planned. The caption cites Austin & Petzold (1986) and
DATA.md section 3; the test that finds the figures also finds their
sentence in DATA.md (block quote markers taken out) and the DOI on the
page. The merged description of PR #110 cannot be changed; this section
and CHANGELOG 1.31.1 are the correction of record.

## 130. Why Jerlov's Kd lies below pure water's absorption: a seventh open question (1.31.2): the plan

DATA.md section 3 records, after Austin & Petzold (1986), that Jerlov's
type I Kd falls below the attenuation of pure sea water at several
wavelengths; section 129 corrected 1.31.0, which had taken it for new.
What DATA.md does not record is why. The user chose (2026-11-27) to make
it the seventh open question, and obtained Marshall & Smith (1990), the
paper that names the mechanisms.

**The sources, read for this.**

- Marshall, B. R. and Smith, R. C. (1990), "Raman scattering and in-water
  ocean optical properties", Appl. Opt. 29(1), 71-84,
  doi:10.1364/AO.29.000071 (the user's copy, not shipped). Raman
  scattering "along with excessive filter bandwidths in irradiance
  measurements accounts for observations of anomalous diffuse attenuation
  coefficients" (p. 71). Of Raman scattering: "deep in the water column
  Raman scattering causes the effective attenuation coefficient to
  decrease significantly below the value expected without Raman
  scattering, while near the surface, Raman scattering has relatively
  little effect on K" (p. 77), and "near surface effects on reflectance
  and attenuation coefficients, at most ~20%" (p. 83). Of filters: their
  Eq. (37) (p. 79), the attenuation a detector sees through a filter of
  transmission h,

      Ks(z) = integral K h exp(-K z) dl / integral h exp(-K z) dl,

  and "finite filter width can contribute a large portion of the decrease
  in attenuation coefficient which is observed at this wavelength"
  (589 nm, p. 79); their own Kd(589) lies below Smith & Baker's "due to
  the 10-nm filters used" (p. 81). They name "attenuation coefficients
  less than those of pure water" among the anomalies (p. 82). They do not
  discuss Jerlov's tables.
- Jerlov (1976), *Marine Optics*, chapter 10 (read for 1.15.8): "Most
  data result from sporadic observations with one to three colour
  filters having a broad band width" (p. 128); the types describe "the
  upper layers, 0-10 m" (p. 133); Table XXVII is Kd (0-10 m). His filters'
  widths are not given.

**What will be done.** An example, `examples/jerlov_kd_below_pure_water.py`,
prints every figure; no package code changes.

1. Where, and by how much: Jerlov's Kd (both editions, types I to II,
   at the 13 printed wavelengths from 400 to 700 nm) over the two pure
   water absorptions the package carries that reach the red, Smith &
   Baker (1981) and Pope & Fry (1997). Seen while planning, for type I:
   against Smith & Baker the 1968 edition's least ratio is 0.666 (600
   nm), the 1976 edition's 0.862 (700 nm); against Pope & Fry, 0.731 and
   0.897.
2. Whether rounding could do it: Kd is -ln of a transmittance per metre
   printed to two or three figures (57 percent at 700 nm for type I);
   the interval half a printed unit gives.
3. How much a broad filter alone can do: Eq. (37) as printed (no source
   spectrum, i.e. a flat one), with K = Smith & Baker's pure water
   absorption (to 800 nm, so a wide filter at 700 nm stays inside its
   table; Pope & Fry stops at 727.5), averaged over 0-10 m (the mean of
   Ks over the layer, which is -ln[E(10)/E(0)]/10), for Gaussian filters
   of 2, 10, 20, 40 and 60 nm full width at half maximum, at 600, 675 and
   700 nm. Seen while planning: at 700 nm 0.974, 0.921, 0.852, 0.798 of
   the absorption for 10, 20, 40, 60 nm; at 600 nm 0.954 to 0.759; 2 nm
   changes nothing.
4. What would follow, written now. If filters of a few tens of nm bring
   the apparent attenuation of pure water down by as much as Jerlov's
   values lie below it, broad filters are enough to account for the size
   of the deficit, which is all that can be said without his filters'
   widths. Where even 60 nm does not reach a deficit (to be computed),
   the filter alone cannot account for it there. Raman scattering is not
   computed: it needs the light field at the exciting wavelengths, which
   is a radiative transfer calculation with an inelastic source; its size
   is quoted from Marshall & Smith only.

**Documents.** OPEN_QUESTIONS.md gains question 7 (question, what was
done, found, not known, where); docs/open_questions.rst its line; the
page "Where the sources disagree" a figure (Jerlov's ratio and the
filter's at each width, for the three wavelengths); DATA.md section 3 a
paragraph pointing there; the example lists (thirty-two scripts).
Every figure recomputed by a test from the example's output. A release
with an example and no code change, 1.31.2.

**Result.** As planned in what was computed. Type I lies below Smith &
Baker's absorption at 7 of the 13 printed wavelengths in both editions,
least 0.666 (600 nm, 1968) and 0.862 (700 nm, 1976); below Pope & Fry's
at 4 and 2, least 0.731 and 0.897. Rounding moves Kd by at most 1.1
percent (1976) and 3.6 percent (1968) from 600 to 700 nm. Through
Gaussian filters, pure water over 0-10 m appears at 0.974, 0.922, 0.853
and 0.799 of its absorption at 700 nm for 10, 20, 40 and 60 nm (Smith &
Baker), and 0.954 to 0.706 at 600 nm. By the criterion written in the
plan: filters of 10 and 40 nm reach the 1976 deficits at 600 and 700 nm;
no filter up to 60 nm reaches either edition's value at 675 nm, nor the
1968 value at 600 nm against Smith & Baker (against Pope & Fry, 60 nm
does). The page "Where the sources disagree" draws it, from the example's
own output.

**Differences from the plan, noted after the code.**

- The plan's figures at 600 nm (0.954 to 0.759) came from a table that
  started at 560 nm, which cut a wide filter's short-wavelength tail. The
  example cuts each Gaussian at three standard deviations, and 60 nm then
  gives 0.706. The light that reaches 10 m through a filter comes mostly
  from that tail, where water absorbs less, so where it is cut moves the
  result; the example says so and quotes Marshall & Smith that real
  filters' tails are longer than a Gaussian's (p. 78).
- With Pope & Fry, whose table ends at 727.5 nm, filters wider than 40 nm
  at 675 nm and 20 nm at 700 nm leave the table and are not computed; the
  example says which widths were tried. At 675 nm their absorption makes
  the narrow filters' apparent attenuation slightly larger than the
  absorption (1.004 to 1.009), not smaller.
- A wide filter at 700 nm reaches Smith & Baker's 710 nm value, which the
  package marks suspect; the example catches that warning by type and
  reports it.
- The first draft of question 7 said the 2 nm filters stay "within 0.6
  percent"; the largest departure is 0.64 percent, and the test found it.
  It says 0.7. It also said that at 675 nm "the absorption of water
  changes little with wavelength", which was not shown (Smith & Baker's
  rises from 0.35 to 0.65 per metre between 650 and 700 nm); that clause
  was taken out before the commit.

## 131. Raman scattering in question 7, by Marshall & Smith's own model (1.31.3): the plan

Section 130 quoted Raman scattering as the second mechanism Marshall &
Smith (1990) name for an anomalously low Kd, and did not compute it. The
user asked (2026-11-27) whether it could be computed; it can, with the
paper's own model, which needs no radiative transfer code.

**The model, read from the page images (pp. 73-77).** A two-stream model
with a Raman source, for a homogeneous water. The total downward
irradiance at the emission wavelength l, Eq. (33) (the same as 21b):

    Ed(z) = Ed_solar(0) exp(-K z)
            + (b_r / 4) E0(l', 0) [ G- exp(-K' z) / (K_r + K')
                                   + G+ (exp(-K' z) - exp(-K_r z)) / (K_r - K') ]

with K and K' the diffuse attenuation at l and at the exciting wavelength
l', E0(l', 0) the scalar irradiance at l' just below the surface, b_r the
Raman scattering coefficient, a_r = 1.5 a (Table II, p. 74),
G+- = 1/2 [(1 + 2 b_b / a_r)^(1/2) +- 1] and K_r / a_r = (1 + 2 b_b /
a_r)^(1/2) (Eq. 17, p. 74). The shift is 3400 per cm (p. 72): 700 nm is
excited from 565.4 nm, 675 from 549.0, 600 from 498.3. b_r = 2.6e-4 per
m, from their cross section measured with excitation at 488 nm (Eq. 7,
p. 73); a second method of theirs gave a cross section about 35 percent
higher (p. 73). Their worked case at 589 nm (Eqs. 31-32 and 36, pp.
76-77) uses B = 4 Ed_solar(l, 0) / (b_r E0(l', 0)) of about 1.3e4.

**What will be computed,** in part 5 of
`examples/jerlov_kd_below_pure_water.py`: the Kd over 0-10 m,
-ln[Ed(10)/Ed(0)]/10, at 600, 675 and 700 nm, for pure water (K = a +
b_b, Eq. 14's K ~ a + b_b, p. 74, the absorption Smith & Baker's or Pope
& Fry's and b_b the package's pure water backscattering at 35), with the
surface light from Gregg & Carder (the site's sky: sun 30 degrees,
visibility 10 km) and E0(l', 0) = Ed(l', 0), as the paper takes the
light as nearly collimated (D ~ 1, p. 74). Pure water at the exciting
wavelength is the clearest case, so the most Raman light; any water
attenuates more there. As a check, B at 589 nm against the paper's 1.3e4.
The figures moved by: b_r 35 percent higher; a flat surface spectrum; the
layer to 20 and 30 m.

**What would follow, written now.** Seen while planning: over 0-10 m the
Raman light lowers Kd by about 0.1 to 0.4 percent at 675 and 700 nm. If
the computed reduction is under 1 percent at 675 and 700 nm with every
variation above, Raman scattering, in this model, cannot account for
deficits of 5 to 14 percent in Jerlov's 0-10 m values there; it would
need a deeper layer than his. If it reaches the deficits, it can. The
model's own assumptions (homogeneous water, isotropic Raman emission,
a_r = 1.5 a, two streams, one exciting wavelength per emitted one, b_r at
488 nm used at 498 to 565 nm) are listed, not tested.

**Documents.** OPEN_QUESTIONS.md question 7's findings and what is not
known; the site's line and the page "Where the sources disagree" (its
prose); CHANGELOG. Every figure recomputed by a test. A patch, 1.31.3.

**Result.** As planned. The paper's B at 589 nm comes out at 1.38e4
(about 1.3e4 in the paper). Over 0-10 m the Raman light lowers the Kd of
pure water by at most 0.59 percent at 675 and 700 nm, with b_r 35
percent higher or a flat sun, against type I's deficits there of 4.5 to
18.8 percent; by the criterion written above, in this model it cannot
account for them. Over 0-20 m it reaches 17.7 percent at 700 nm and over
0-30 m 40.7 percent (Smith & Baker's absorption).

**Differences from the plan, noted after the code.**

- The plan, and the first draft of CHANGELOG 1.31.3, gave the deficits
  as "5 to 14 percent", taken from the figures at hand rather than
  computed over both editions and both pure waters; they are 4.5 to 18.8
  (type I, 675 and 700 nm). Found before the commit; the example now
  prints the range and a test checks it.
- Gregg & Carder's table is given at whole nanometres only, so the
  surface ratio E0(l', 0)/Ed(l, 0) is interpolated from the table's own
  rows, as the package asks.
- Question 7's first update dropped the two quotations on near-surface
  Raman effects; the test of the quotations found it, and they are back,
  now beside the computed result they agree with.

## 132. A Fournier-Forand for a renderer's g and for OSOAA (1.32.0): the plan

Section 127 left four functions taking Petzold's stations only; section
128 opened `forward_scatter` and `attenuation_within` to a
`FournierForand`. This opens the other two, `henyey_greenstein_fit` and
`osoaa_phase_function`, as the user asked (2026-11-27). After it, every
public function that takes a phase function takes either.

**What differs from a station.** A Fournier-Forand is the particles'
phase function alone, has no c, b or wavelength, and is known in closed
form at every angle above 0 (section 127). The two functions handle each
of these as follows.

**`henyey_greenstein_fit(scattering, /, *, method)`.**

- `"backscatter_ratio"`: g whose HG scatters the Fournier-Forand's own
  backscatter ratio (Eq. 3) beyond 90 degrees, by the same bisection.
- `"mean_cosine"`: g = `FournierForand.mean_cosine()`, which rests on no
  extension and does not warn.
- `log_ratio` is ln(p_HG / p_FF) at Petzold's 55 angles, 0.1 to 180
  degrees (all eight stations share them), so that a Fournier-Forand's
  fit reads like a station's.
- The result: `station` names the Fournier-Forand (n and mu), as
  `ForwardScatter` does; `wavelength_nm` is NaN; `measured_backscatter_
  ratio` is the Fournier-Forand's own; a new field `particles_only`
  (default False, added at the end) is True; `as_dict` gives the
  Fournier-Forand's citation as its source and the new field. The g is
  the particles' g: pure water's scattering, which a renderer may add
  as its own medium, is not in it, and the docstring says so.

**`osoaa_phase_function(scattering, /, *, minus_f12_over_f11,
f22_over_f11, f33_over_f11)`.**

- F11 = 4 pi times the Fournier-Forand's phase function at Petzold's 55
  angles, from 180 degrees down, as for a station; the ratios as before
  (a number, or 55 values).
- Below 0.1 degree the spline is OSOAA's, as for a station; the share of
  the Fournier-Forand there is known exactly, `cumulative(0.1)` (6.83
  percent for Mobley et al.'s Petzold fit, seen while planning), and the
  docstring says the file's F11 integrates to 4 pi times one less it.
- OSOAA's hydrosols under `-HYD.Model 3` are the particles, with its own
  pure water added (section 86): a particles-only phase function is what
  that model describes, where a station's includes pure water.
- The two cross-section lines: a Fournier-Forand has no c or b, and
  `-HYD.Model 3` does not read them (section 86: two runs differing only
  in them gave byte-identical results). They are written as 1 and 1, and
  the comment line says they are placeholders, not read under that model.
- No warning: nothing in it is extrapolated from data.

**Checks, set now.**

1. The HG g from `"backscatter_ratio"` returns the Fournier-Forand's B
   within 1e-9; from `"mean_cosine"`, g equals its mean cosine.
2. `log_ratio` equals ln(HG / FF) recomputed at the 55 angles.
3. The OSOAA file has 55 rows from 180 down; F11 / 4 pi equals the
   phase function there; the cross-section lines are 1 and 1 and the
   comment says why.
4. A station gives byte-identical files and identical fits to 1.31.3.
5. OSOAA itself (the build of section 86, by hand, not in CI): a run of
   Jerlov III at 440 nm with the Fournier-Forand of Mobley et al.'s
   Petzold fit runs to the end; its truncation coefficient and Kd are
   recorded beside the same run with NUC 2240's phase function, as a
   record, not judged.

**Documents.** The map, docs/topics/other_software.rst and
seeing_through_water.rst where they name these functions, CHANGELOG, the
Zenodo description. A release with new behaviour of public functions,
1.32.0.

**Result.** As planned. Checks 1 to 4 hold (a station's files and fits
are byte-identical to 1.31.3's, `as_dict` aside, which gains
`particles_only`). For the Fournier-Forand on Mobley et al.'s line at a
backscatter ratio of 0.0183, the HG g is 0.91858; the paper (p. 1038)
says "a value of g = 0.9185 gives Bp = 0.0183", and a test holds both.
Check 5, OSOAA by hand (the build of section 86; one run each, Jerlov III
at 440 nm, the base conditions of tools/osoaa_closure.py): the
Fournier-Forand file was read and the run went to the end. Its
truncation coefficient was 1.40009 against 1.30648 with NUC 2240, and Kd
over 0-10 m 0.15594 against 0.15697 per metre, 0.66 percent lower
(Jerlov's own, 0.145). The share of the Fournier-Forand below 0.1 degree,
left to OSOAA's spline, is 6.83 percent. Recorded, not judged; the runs
are not kept in the repository, so CHANGELOG does not quote their
figures.

## 133. A Fournier-Forand in the example on choosing a phase function, and the record of question 7 in DATA.md (1.32.1): the plan

Two pieces, one release, as the user asked on 2026-11-27.

### A. `phase_function_choice.py` gains part 4: a Fournier-Forand

The example shows what Henyey-Greenstein does against Petzold's eight
stations. Since 1.30.0 the package has a second analytic choice, the
Fournier-Forand, and since 1.32.0 every function that takes a phase
function takes it. Part 4 sets it beside the stations.

**Against what.** A Fournier-Forand is the particles' phase function
alone (sections 127 and 128); a station is water and particles. So part
4 compares it with each station's particles: Petzold's vsf less pure
water's (`pure_water_vsf`), over b less pure water's
(`pure_water_scattering`), as `painted_sphere.py` already does. The
particles' backscatter ratio is

    Bp = (B/S b - bw / 2) / (b - bw),

B/S and b as printed (the extension below 0.1 degree counted, as in
parts 1 and 2), bw at 530 nm. Pure water's salinity is the example's
choice, 35, stated at the top; part 4 also prints how much Bp moves
between 0 and 37 (at the two clear Bahamas stations it is large: seen
while planning, Bp is 0.0152 at 35 and 0.0219 fresh at AUTEC 8).

**What is compared.** For each station, the Fournier-Forand on Mobley et
al.'s line at that Bp (`mobley2002_fournier_forand`, the HydroLight
choice), and, for the same Bp, the HG of `henyey_greenstein_fit(...,
method="backscatter_ratio")` on that Fournier-Forand:

1. the ratio to the particles' phase function at the angles of part 1;
2. the share within 1, 10 and 90 degrees of forward (the particles'
   share is the station's less pure water's, by the closed form section
   128 uses).

Seen while planning: within 1 degree the Fournier-Forand gives 0.95 to
1.13 of the particles' phase function and HG 0.27 to 1.10; within 1
degree of forward the particles scatter 0.21 to 0.38 of their light, the
Fournier-Forand 0.25 to 0.40 and HG 0.02 to 0.09; straight back the
Fournier-Forand gives 0.31 to 1.02 of it, least at the clear stations.
Every figure the documents quote is the example's own result, recomputed
by the tests.

**Not done.** No new public name; the example's own helpers. No fit of n
and mu to each station (one Bp does not fix them; the line is one choice,
as the docstring of `mobley2002_fournier_forand` says).

### B. DATA.md section 3 records the whole of question 7

NEXT_STEPS listed "why Jerlov's Kd lies below pure water's absorption" as
open in DATA.md's list. Question 7 (1.31.2, 1.31.3) is the record of it,
but DATA.md section 3's paragraph "Why, as far as it can be said" still
reads as of 1.31.2: broad filters only. It gains Raman scattering (1.31.3)
and what remains unexplained (675 nm in both editions, and 600 nm in 1968
against Smith & Baker), each figure the example's, checked by
tests/test_kd_below_pure_water.py as the others are.

**Documents.** examples/README.md and the site's list of examples where
they describe the example; CHANGELOG; the Zenodo description. An example
and a record, no change to the package's behaviour: 1.32.1.

## 134. The black-bottom miss with Fournier-Forand phase functions: the shape apart from bb/b (1.32.2): the plan

Section 115 found that over a black bottom the shallow model's miss is
not ordered by the particles' bb/b (OPEN_QUESTIONS.md question 5): with
a, bb and pure water's part held, Petzold's three stations (NUC 2240,
AUTEC 8, HAOCE 11) gave ratios that rise with bb/b in 5 of the 24 cells
and fall in none. But the stations differ in bb/b and in shape at once,
so the two could not be told apart. A Fournier-Forand can: at a given
bb/b it is one smooth shape, and on Mobley et al.'s line it changes
smoothly with bb/b. The user asked on 2026-11-27 for this to go on.

**The runs.** `tools/shallow_rrs_mc.py --fournier-forand OUT.csv`: the
same 24 black-bottom cells (a 0.05 and 0.2 1/m, bp/a 3 and 30 at NUC
2240, depth 1 and 4 m, the sun at 0, 30 and 60 degrees), and for each of
the three stations the Fournier-Forand on Mobley et al.'s line
(`mobley2002_fournier_forand`) whose backscatter share equals the
station's sampler's, with the same bp, so a, b, bb and pure water's part
are the station's run's and only the shape beyond bb/b differs. 72 runs,
the same photons, batches and seed, and the same cut at 1 degree, taken
from the Fournier-Forand's own closed-form cumulative share. The stations'
runs are the ones kept (monte_carlo.csv, black_bottom.csv). The sampler
is rebuilt from `FournierForand.cumulative` and `phase_function`; a
check: its backscatter share equals the station's within 1e-6, and a
station's run is reproduced bit for bit by the tool (it is not changed).

**Questions, with the measures set now.**

1. Does bb/b fix the rrs? For each of the 72 pairs, the Fournier-Forand's
   rrs over the station's. bb/b is said to fix it if at least 54 of the
   72 (three quarters) are within 5 percent or within three combined
   standard errors.
2. Within one smooth family, does bb/b order the miss? Model over Monte
   Carlo for the three Fournier-Forands, in order of bb/b: monotonic in
   at least 20 of the 24 cells.
3. What does order it? Seen while planning, in the cell a 0.05, bp/a 3,
   1 m, sun overhead: the Fournier-Forand's rrs is 0.96, 0.69 and 0.51
   of NUC 2240's, AUTEC 8's and HAOCE 11's, and its phase function at
   180 degrees is 0.97, 0.50 and 0.41 of theirs. So the measure: for
   each cell, the six phase functions (three stations, three
   Fournier-Forands) are ranked by the phase function per steradian at
   the angle of single scattering from the refracted sun to straight up
   (180 degrees less the sun's refracted angle), and by the Monte
   Carlo's rrs; the backward phase function is said to order the
   black-bottom rrs if Spearman's rank correlation is at least 0.9 in at
   least 20 of the 24 cells.

Every answer is recorded as found, whichever way.

**Documents.** OPEN_QUESTIONS.md question 5 (what was done, found, not
known); DATA.md section 50; a fifth part of
`examples/shallow_water_closure.py`, reading the runs from
`examples/data/shallow_rrs_mc/fournier_forand.csv`; tests that recompute
every quoted figure and reproduce a stored run. No value or code of the
package changes: 1.32.2.

**Result.** The 72 runs took about a minute. The check holds: each
Fournier-Forand's backscatter share is the station's to the digits
stored, and the station's run is the stored one. None of the three
measures is met.

1. 43 of the 72 pairs are within 5 percent or 3 standard errors (54
   needed): bb/b does not fix the rrs over a black bottom. The
   Fournier-Forand's rrs is 0.49 to 1.09 of the station's.
2. Within the Fournier-Forands, model over Monte Carlo rises with bb/b in
   8 cells and falls in 4 (20 needed).
3. A rank correlation of at least 0.9 in 1 of the 24 cells (20 needed).

Seen after the runs, recorded as such and not as measures: the three
Fournier-Forands in a cell differ by a factor of 1.11 in the median cell
(1.20 at most), about the size of their standard errors (up to 10
percent), so measure 2 cannot be read either way; the stations differ by
1.21. In the 12 cells with bp/a 3, the station's rrs over the
Fournier-Forand's follows the ratio of their phase functions at the angle
of single scattering, in logarithms, with a correlation of 0.96 with the
sun overhead, 0.91 at 30 degrees and 0.44 at 60. That fits the cell seen
while planning, and is a lead for the second group, not a finding: the
measure set for it (3) was not met over all 24 cells.

## 135. The black-bottom miss: the backward and forward halves of the phase function apart (1.32.3): the plan

Section 134 found, after its runs and not as a measure, a lead: in the
cells with less scattering the station's rrs over the Fournier-Forand's
followed the ratio of their phase functions at the angle of single
scattering. NEXT_STEPS proposed testing it with Fournier-Forands off
Mobley et al.'s line, the same bb/b with another backward shape. The
user asked on 2026-11-27 for this to go on.

**Why not that.** Seen while planning: at a fixed backscatter ratio a
Fournier-Forand's backward shape hardly moves with n and mu. For the
three stations' ratios, over every mu from 3.05 to 4.6 that has an n
(1 < n < 2.155), the phase function at 180 degrees spans a factor of
1.25 at most (0.0021 to 0.0026 per sr at 0.0136), where the stations'
own are 2.0 and 2.4 times the Fournier-Forand's at AUTEC 8 and HAOCE 11.
Another Fournier-Forand cannot make the stations' backward peak, so it
cannot test the lead.

**What instead: the halves exchanged.** For each station and its
Fournier-Forand of section 134 (the same backscatter share B), two
hybrids, each a proper phase function with the same B:

- H1: the station's phase function below 90 degrees, the
  Fournier-Forand's above. Its cumulative share is the station's up to
  90 degrees and the Fournier-Forand's beyond; both are 1 - B there.
- H2: the Fournier-Forand's below 90 degrees, the station's above.

The Monte Carlo's cut at 1 degree is taken from the forward half's
owner. With the station (S) and the Fournier-Forand (F) already run,
the four make a two-by-two design: the forward half from S or F, the
backward half from S or F. In each of the 72 (cell, station) pairs:

    backward effect = [ln(S / H1) + ln(H2 / F)] / 2
    forward effect  = [ln(S / H2) + ln(H1 / F)] / 2

144 new runs (`tools/shallow_rrs_mc.py --halves OUT.csv`), the same
cells, photons, batches and seed; a, b, bb and pure water's part as in
section 134.

**Measures, set now.**

1. The backward half is said to carry the difference if |backward
   effect| exceeds |forward effect| in at least 54 of the 72 pairs.
2. The lead itself, on these new runs: in the cells with bp/a 3 and the
   sun at 0 or 30 degrees (8 cells, 24 pairs), the backward effect
   against ln(p_S / p_F) at the angle of single scattering (above 90
   degrees, so in the backward half) has a correlation of at least 0.9.

Recorded, not judged: the interaction, ln S - ln H1 - ln H2 + ln F, which
is 0 where the two halves act separately; the effects by sun and bp/a.

**Checks.** Each hybrid's sampled share beyond 90 degrees is B within
0.002 (400 000 draws); its tabulated phase function integrates to 1
within 1e-3; the tool's station and Fournier-Forand runs still reproduce
their stored values bit for bit (the station's table is built by a
function shared with `petzold_phase`, which must not change it).

**Documents.** OPEN_QUESTIONS.md question 5; DATA.md section 50; part 5
of `examples/shallow_water_closure.py` extended; the runs in
`examples/data/shallow_rrs_mc/halves.csv`; tests that recompute every
quoted figure and reproduce a stored run. No value or code of the
package changes: 1.32.3.

**Result.** The 144 runs took about two minutes. The checks hold: each
hybrid integrates to 1 within 1e-5 and its share beyond 90 degrees is
B; the stored station and Fournier-Forand runs are reproduced bit for
bit with `petzold_phase` built on the shared table. One difference from
the plan's wording: the sampler draws only beyond the 1 degree cut, so
the sampled share beyond 90 degrees is B / (1 - f), f the share below
the cut, and the check is made against that.

1. The backward half's effect is the larger in 49 of the 72 pairs (54
   needed): not met.
2. In the 8 cells with bp/a 3 and the sun at 0 or 30 degrees, the
   backward half's effect against ln(p_S / p_F) at the angle of single
   scattering has a correlation of 0.977 (0.9 needed): met. The lead of
   section 134 holds on new runs, made to test it.

Seen after the runs, recorded as such: the 23 pairs that miss measure 1
are mostly NUC 2240's, whose backward half is close to its
Fournier-Forand's (their ratio at the angle of single scattering is 0.89
to 1.03), so neither half moves its rrs beyond the noise. Without it the
backward half's effect is the larger in 41 of 48 pairs. For AUTEC 8 and
HAOCE 11 the backward half raises the rrs by a median factor of 1.53
with the sun overhead, 1.21 at 30 degrees and 1.06 at 60; the forward
half moves ln rrs by a median of 0.043, 0.033 and 0.054. The interaction
is 0.035 in the median pair (0.171 at most).

## 136. Petzold's average-particle phase function, built from the three San Diego Harbor stations, in the shallow-water closure (1.32.4): the plan

Question 5 is left at this: which backward shape HydroLight's runs had is
not known, since the "average particle" phase function HydroLight uses
was not in hand (sections 27, 113). The user obtained the Ocean Optics
Web Book's page on Petzold's measurements, its data file
`Petzold_data.txt` (CC BY, "Data taken from Petzold (1972) and Light and
Water, Table 3.10"), and Mobley et al. (2002), and asked on 2026-11-27 to
go on as follows.

**What the sources say.** Mobley et al. (2002, p. 1037): the average
particle phase function "is derived from three measurements of the VSF
in San Diego Harbor; tabulated values are given in Mobley et al. [1993]
and Mobley [1994]", and "When numerically integrated over 90 <= psi <=
180 deg, this phase function gives a particle backscatter fraction of Bp
= 0.0183". The Web Book: subtract the pure sea water VSF at 514 nm from
each of the three, divide by each one's particle b, and average at each
angle; it is normalised with psi^-m below 0.1 degree, m = 1.346 "from the
two smallest measured scattering angles".

**Seen while planning (the file read whole, 55 rows).** The three NUC
stations shipped here (NUC 2040, 2200, 2240), each less `pure_water_vsf`
at 514 nm with salinity 35 and divided by b less `pure_water_scattering`,
averaged, give the file's `avg-part PF` within 0.43 percent at all 55
angles (median 0.34 percent; fresh water 1.1 percent at most). The
file's other columns are AUTEC 8, HAOCE 11 and NUC 2040 within 0.5
percent. Integrated with log-log interpolation and the power law below
0.1 degree, the file's function gives 0.9937 over the sphere and 0.01818
beyond 90 degrees.

**What is done.** Section 27 stands: nothing is shipped under Petzold's
name, and the package does not change. The tool builds the function from
the package's own stations, as the sources describe, so no table is
copied: `tools/shallow_rrs_mc.py`, `average_particle_table()` (the
salinity 35 a stated choice; the Web Book does not give one), and an
`average_particle_phase()` sampler on the same grid as `petzold_phase`,
normalised by its own integral, scattering below 1 degree counted as
none as for the stations. The Web Book's file is not added to the
repository; a test holds the reconstruction against twelve of its
values, transcribed with the citation (CC BY 2.0 asks for attribution).

**The runs.** `--average-particle OUT.csv`: the 24 black-bottom cells of
section 114, a, bb and pure water's part held, bp = (bb - bw/2) / B with
B the sampler's backscatter share. 24 runs, the same photons, batches
and seed; `examples/data/shallow_rrs_mc/average_particle.csv`.

**Measure, set now.** Section 114's: the model within 10 percent of the
Monte Carlo in at least 10 of the 13 runs of the black-bottom group. If
met, the second group is recorded as accounted for by HydroLight's own
phase function; if not, as not. Recorded beside it, not judged: the
average particle's rrs over NUC 2240's in each cell, and its phase
function at the angle of single scattering over NUC 2240's.

**Checks.** The reconstruction against the transcribed values within 0.5
percent; the sampler's backscatter share against 0.0183 (reported, with
the 0.6 percent the log-log integral of the file leaves); a stored run
reproduced bit for bit.

**Documents.** OPEN_QUESTIONS.md question 5; DATA.md sections 21 and 50
(what the average particle is, and where it was checked); a part 6 of
`examples/shallow_water_closure.py`; CHANGELOG. No value or code of the
package changes: 1.32.4.

**Result.** The 24 runs took about 20 seconds. The checks hold: the
reconstruction is the Web Book's table within 0.42 percent at the twelve
angles transcribed in the example; the sampler's backscatter share is
0.01825, the paper's 0.0183 to three figures (the function is
normalised by its own integral, which takes out the 0.9937 the file's
values gave over the sphere). The measure is not met: the
model is within 10 percent of the Monte Carlo in 1 of the group's 13
runs (0 with NUC 2240), and in 11 of the 24 cells; model over Monte
Carlo 0.895 to 1.593. The average particle's phase function at the angle
of single scattering is 0.96 to 1.06 times NUC 2240's, and its rrs 0.94
to 1.24 times. So NUC 2240 was a close stand-in for HydroLight's phase
function in the black-bottom cells, and the second group is not the
Monte Carlo's choice of phase function. No HydroLight output is in hand:
the comparison is between the model, fitted to HydroLight runs that
were not published, and this Monte Carlo. What remains cannot be told
apart here: either the model misses HydroLight in these cells (its fit
was judged on all runs together, and the 1998 paper wrote that fixing
A0 = 1 and A1 = 1/pi would need a negative D1 or a more complicated
form, pp. 6334-6335), or the Monte Carlo differs from those runs in what
it leaves out (waves at 5 m/s; a sky, which section 114 added at 30
percent without closing the group; scattering below 1 degree).

## 137. HydroLight's angular quads in the Monte Carlo: the nadir cap and the sun's quad (1.32.4): the plan

Section 136 left two candidates for the black-bottom group that cannot
be told apart here: the model missing HydroLight in those cells, or the
Monte Carlo leaving out something HydroLight's runs had. The user
obtained two documents on HydroLight, the Ocean Optics Web Book's page
and J. Hedley's IOCCG summer class lecture (2022), and asked on
2026-11-27 for one such difference to be tried in the same release.

**What the lecture says.** "HydroLight standard discretisation:
Resolution is 10 x 15 [degrees]. Full sphere of directions 18 x 24 quads
plus end-caps = 434 entries. Work with quad averaged radiances"; one band
is centred at 87.5 degrees; "The solar disc is smaller than one quad. So
one consequence is that the direct solar radiance is spread over the
quad." Eighteen bands of polar angle with an end-cap at each pole and a
band centred at 87.5 degrees fit polar caps of half-angle 5 degrees,
bands 10 degrees wide from 5 to 85, and 85 to 90 (inferred, not printed
in these documents). So HydroLight's radiance "straight up" is the mean
over the polar cap within 5 degrees of the nadir, and its sun is spread
over the quad that holds it. The Monte Carlo scores one direction and
starts every photon along one.

Section 135 found the black-bottom rrs with a high sun follows the phase
function near the angle of single scattering; averaging over a cap and a
quad smooths exactly that.

**What changes.** `rrs()` in `tools/shallow_rrs_mc.py` gains two options,
off by default, and off it draws exactly the same random numbers (stored
runs reproduced bit for bit):

- `cap_deg`: each score is for one direction drawn uniformly in solid
  angle within `cap_deg` of straight up (an unbiased estimate of the
  cap's mean radiance): the scattering angle to it, and the path to the
  surface z / mu along it; the bottom's term likewise exp(-c H / mu).
- `sun_quad`: each photon's direction in air is drawn uniformly in solid
  angle over HydroLight's quad holding the sun (the cap within 5 degrees
  for a sun at 0; 10 degrees of polar angle and 15 of azimuth centred on
  it for 30 and 60), then refracted.

**The runs.** `--quads OUT.csv`: the 24 black-bottom cells with the
average particle of section 136, both options on (cap 5 degrees), else
as in `average_particle.csv`. 24 runs.

**Measure, set now.** Section 114's: the model within 10 percent in at
least 10 of the group's 13 runs. Recorded beside it: the quad runs' rrs
over the point runs' in each cell.

**Checks.** With the options on and no scattering, the bottom term
against its closed form averaged over the cap and the sun's quad
(computed by quadrature) within three standard errors; with them off, a
stored run reproduced bit for bit.

**Documents.** As section 136's, in the same release (part 6 of the
example, question 5, DATA.md section 50, CHANGELOG).

**Result.** The 24 runs took about half a minute. The check holds: with
no scattering, the bottom term over the cap and the sun's quad is the
quadrature's within 0.9 standard errors in each of three cases; with the
options off the stored runs are reproduced bit for bit. The measure is
not met: the model is within 10 percent in 4 of the group's 13 runs (1
with a single direction), and in 14 of the 24 cells; model over Monte
Carlo 0.981 to 1.680. The quads move the rrs by 0.91 to 1.11 times, with
standard errors up to 9.2 percent. So the way HydroLight averages over
directions is not what sets the group apart either. Of the differences
named in section 136, waves remain untried; the model's own fit to
HydroLight in these cells cannot be tried without HydroLight's output.

## 138. A Monte Carlo light field in the package: the scope amended, and the plan (1.33.0)

Section 12 put solving the radiative transfer equation out of scope, and
section 38 rejected moving the example's Monte Carlo into the package:
"It would make every figure it returns rest on choices the Jerlov type
does not fix, the phase function above all, and would answer them with a
default." Since then the inputs such a solver needs have all become
public objects (Petzold's stations, a `FournierForand`, pure water's
scattering), and `examples/radiance_distribution.py`'s Monte Carlo has
been checked against the exact isotropic solution (section 40), Gershun's
law, Jerlov's Kd and Tyler's lake. The user asked on 2026-11-27 to make
it a public function, before an adjoint solver (planned after this), and
settled the name, the cut and the example.

### The scope, amended

Section 12 is amended, not dropped: the package may compute a light field
by this one method, where **every choice that sets the result is a
required argument**: the phase function, the scattering below which a
particle is taken to go straight on, the pure water inside b and its
salinity, the refractive index, the sun or an overcast sky, the depth and
the bottom, where and how finely the field is reported, the photons, the
batches and the seed. Nothing is defaulted; `MissingQuantityError` for a
choice left out. That meets section 38's objection rather than overruling
it. Out still: an atmosphere, waves, polarisation, inelastic scattering,
water that varies with depth; the result lists them.

### The function

    jerlov.monte_carlo_light_field(
        a, b, /, *, wavelength_nm, pure_water_b, salinity_psu,
        phase_function, cut_deg, refractive_index, sun_zenith_deg,
        depth_m, bottom_albedo, depths_m, slab_m,
        zenith_step_deg, azimuth_step_deg, photons, batches, seed)

- `a`, `b`: 1/m at `wavelength_nm`, b including `pure_water_b`.
- `phase_function`: a Petzold `ScatteringFunction` (water and particles:
  its vsf less `pure_water_vsf` at its own wavelength and `salinity_psu`
  is the particles', as the example does) or a `FournierForand` (the
  particles' alone). Pure water turns light by the shape of
  `pure_water_vsf`.
- `cut_deg`: the particles' scattering below it goes straight on. For a
  station it may not be below its first measured angle (below lies the
  report's extension, DATA.md section 21).
- `sun_zenith_deg`: in air, or None for an overcast sky of uniform
  radiance.
- `depth_m`: `math.inf` for no bottom, with `bottom_albedo` None; or a
  Lambertian bottom of `bottom_albedo` at that depth.
- `depths_m`, `slab_m`: where Ed, Eu, Eo and the radiance are reported,
  each over a slab of that thickness; `zenith_step_deg`,
  `azimuth_step_deg`: the radiance's cells.
- `photons` per batch, `batches`, `seed` (batch i uses seed + i).

It returns a `MonteCarloLightField` (frozen, compared by value): per
batch, Ed, Eu, Eo and the radiance at `depths_m`, and rrs straight up just
below the surface (a collision estimator, as tools/shallow_rrs_mc.py);
their means and standard errors, Kd between consecutive depths, the mean
cosine, Eu / Ed and Eo / Ed; every input; and what the method leaves out.
Everything is per unit planar irradiance just above the surface.

### What it is built from

`examples/radiance_distribution.py`'s `simulate` (sections 38 to 40),
moved, with two additions that draw no random number unless used: a
Lambertian bottom (reflection drawn only when the depth is finite) and
the rrs collision estimator (no draws). So with no bottom the package
gives the example's numbers bit for bit, and the example is rewritten to
call the package (the user's choice), keeping every figure it prints and
the tests hold. `painted_sphere.py` keeps its own copy, so that it stands
alone; the test that held the copies' sources equal now holds the copy's
results equal to the package's.

### Checks, set before writing it

1. The example's figures, unchanged: its tests pass as they are.
2. The exact isotropic solution (section 40's test), now on the package.
3. No scattering: Ed by Beer's law within three standard errors; with a
   bottom, rrs against the bottom term's closed form (section 113's
   check) within three standard errors.
4. With a bottom, rrs against `tools/shallow_rrs_mc.py`'s stored runs with
   the same water, phase function and sun, within the two standard
   errors combined (the transports differ in Fresnel thinning at entry
   and in the cut, said where they differ).
5. Every refusal: a required argument missing, NaN, a bool, text, out of
   range; a phase function of the wrong kind; a cut below a station's
   first measured angle; `bottom_albedo` with no bottom or without one.
6. CI time: the docstring's example runs in seconds.

### Documents

API reference; a section in the topic page on seeing through water (what
it computes, what it leaves out, and that OSOAA or HydroLight are the
codes for more); the map; `examples/radiance_distribution.py` rewritten;
CHANGELOG; the Zenodo description. A new public function and an amended
scope: 1.33.0.

### Result

**Differences from the plan.** The example's lake runs take pure sea
water out of Petzold's station at salinity 37 and give the lake's own
water salinity 0, so one salinity could not serve both: the function
gained `station_salinity_psu`, required with a Petzold station and
refused with a Fournier-Forand. The wavelength is the third positional
argument, `monte_carlo_light_field(a, b, wavelength_nm, /, ...)`, as the
package's other functions take wavelengths, not a keyword (a test keeps
`wavelength_nm=` out of the topic pages, where it was once an old way of
calling another function). The topic page that gained the section
is the one on depth and light, where Tyler's tables are, not the one on
seeing through water.

**The rrs estimator, corrected before release.** Written first with
exp(-c z) along the line of sight, it gave rrs up to 21 percent below the
shallow-water tool's. Scattering below the cut goes straight on, so it
does not turn light out of the line of sight; along it the attenuation
is c less that share, as the tool has it. Corrected; the module's
docstring says so.

**Checks.**

1. The example's figures are unchanged, and its tests pass as they were:
   with no bottom the package gives the example's former engine's Ed,
   Eu, Eo and radiance bit for bit, for the sun and for the overcast
   (checked while moving it, and held for painted_sphere.py's copy by a
   test).
2. The exact isotropic solution: met, as before (tests/test_monte_carlo.py).
3. Closed forms: met. Without scattering Ed follows Beer's law, and with
   a bottom rrs is the bottom's geometric series between bottom and
   surface, within three standard errors.
4. Against the tool's 243 runs with a bottom (tools/monte_carlo_check.py,
   examples/data/monte_carlo/against_shallow_tool.csv): **not met as set**.
   The package's rrs is 0.836 to 1.021 of the tool's, median 0.977;
   42.4 percent within 1 combined standard error, 71.2 percent within 2
   and 88.1 percent within 3. The cause is not the transport but an input
   the plan did not name: the tool turns particles by NUC 2240's whole
   vsf, which holds pure water's scattering as well, and adds pure water
   on its own, so it counts pure water twice; the package takes pure
   water out first. Its particles' backscatter ratio is then 0.0171
   against the whole station's 0.0180. With the tool's convention in the
   package's engine (`--same-phase`), the rrs is 0.887 to 1.131 of the
   tool's, median 0.999; 56.0 percent within 1 combined standard error,
   89.7 percent within 2 and 98.4 percent within 3, somewhat wider than
   two independent normal estimates would be (68, 95, 99.7), which ten
   batches' standard errors and the samplers' differing tables below 1
   degree may account for. The package's convention is kept: it is the
   one the example used, and the one the particles are.
5. Refusals: met (tests/test_monte_carlo.py).
6. CI time: the topic page's call takes under two seconds.

## 139. Waves in the Monte Carlo light field: Cox and Munk's isotropic slopes (1.34.0): the plan

1.33.0's `monte_carlo_light_field` has a flat surface. Waves are the one
condition of Lee et al.'s HydroLight runs (wind 5 m/s) that question 5
has not tried for the black-bottom group (sections 114 to 137), and a
wind-blown surface is what OSOAA (Chami et al. 2015, Opt. Express 23,
27829, the user's copy, not shipped) and HydroLight both model. The user
asked on 2026-11-27 for this next.

### The surface

Cox and Munk (1954), the isotropic, clean-surface form, as OSOAA uses it
(Chami et al. 2015, section 2.2.1) and as `examples/wave_focusing.py`
already cites: the facets' slopes are Gaussian in each direction with a
mean square slope (both directions together)

    sigma^2 = 0.003 + 5.12e-3 W,   W in m/s at 12.5 m (41 ft),

Cox & Munk's equation (42), p. 221, as transcribed in wave_focusing.py.

At each crossing of the surface (the sun's or sky's light entering, and
light from below reaching it), a facet is drawn from the slope
distribution and weighted by the share of the beam it intercepts,
|d . n| / (n_z |d_z|), facets facing away rejected and redrawn; Fresnel's
reflectance at the local angle decides the weight reflected and
transmitted, and the direction is reflected or refracted about the
facet's normal. Light reflected at the surface that still travels the
wrong way (from below: upward after reflection) is taken as having left;
a second interaction with another facet is not followed, as in OSOAA
(Chami et al. 2015, section 3.2, which puts the loss below 1 percent).
Light reflected away from the sea is lost, as now.

### The argument, and what it does to existing calls

`wind`: `"flat"`, or the wind speed in m/s at 12.5 m. It will have no
default, as every other choice; but 1.33.0 was released without it, so,
as section 33 did for the face irradiance ratio, leaving it out takes the
surface as flat, as 1.33.0 did, with a `FutureWarning` naming the
argument, and a later release makes it required (section 34). With
`"flat"` the transport is 1.33.0's, the same random numbers, bit for bit.
The result's `inputs` gain `wind`, and `left_out` says which wave effects
are not modelled (wind direction, whitecaps and foam, multiple facet
interactions).

### Checks, set now

1. `wind="flat"` and an omitted `wind` (with its warning) give 1.33.0's
   numbers bit for bit (the example's figures and the stored check runs).
2. The slopes: the sampled facets' mean square slope, over a million
   draws without the projection weight, within 1 percent of sigma^2.
3. Energy at the surface, Chami et al.'s check (section 3.2, Eq. 31):
   transparent water (b and a tiny), no bottom, the sun at 30 degrees,
   wind 7 m/s: Ed(0-) + Eu(0+) = Ed(0+) within 0.5 percent (OSOAA: 0.01
   percent); at 60 degrees within 1 percent (OSOAA: "less than 1%"). The
   result gains Eu(0+), the light reflected at the surface, to make it.
4. The surface's reflectance of the sun's beam, Eu(0+) / Ed(0+), against
   the same integral over the slope distribution by quadrature, within
   three standard errors, at 30 and 60 degrees and winds 2, 7 and 14 m/s.
5. Against OSOAA with wind, if a build of OSOAA (section 86) is at hand
   in the session; if not, recorded as not done.

### Question 5

The 13 runs of the black-bottom group (section 114) with the package's
function, NUC 2240 (the stand-in that section 136 found close to
HydroLight's average particle), flat and with wind 5 m/s, a, bb and pure
water's part as in section 114. Measure, as before: the model within 10
percent in at least 10 of the 13 with wind. Recorded beside it: the
count with the flat surface in the same function (its convention, water
taken out, differs from the tool's, section 138), and the ratio wind over
flat in each run.

### Documents

API reference (the new argument); the topic page; CHANGELOG; the Zenodo
description; question 5 and DATA.md section 50; an example part or a
tool for the question 5 runs, kept in examples/data/. A new argument and
a new field: 1.34.0.

### Result

Differences from the plan: the result gained four fields, not one,
`reflected_at_surface` and `transmitted_at_surface` with their standard
errors, so that check 3 is Eq. (31) term by term and check 4 has a
standard error; light that a facet refracts into the water upwards (a
second facet would be needed) is dropped, as light reflected the wrong
way is. Every call in the repository now passes `wind`.

1. Met: `wind="flat"` and an omitted `wind` give the same field, and the
   example's figures and the stored check runs are unchanged.
2. Met: the mean square slope of a million facets drawn for light
   straight down is sigma^2 within 1 percent, and their mean weight 1
   within 0.1 percent.
3. Met: transparent water, wind 7 m/s: transmitted plus reflected
   exceeds 1 by 0.008 percent at a sun of 30 degrees and 0.025 percent
   at 60 (200 000 photons in each of four batches, the test's runs). It
   rises to 0.186 percent at 60 degrees and 14 m/s, where facets turned
   away from the sun, which are drawn again, are no longer rare.
4. Met: the sun's reflectance against the quadrature over the slopes, at
   30 and 60 degrees and 2, 7 and 14 m/s, within three standard errors;
   0.0224 to 0.0238 at 30 degrees, 0.0633 to 0.0707 at 60, where a flat
   surface gives 0.0222 and 0.0610.
5. Not done: no build of OSOAA is in this session.

Question 5 (`tools/monte_carlo_check.py --waves`,
`examples/data/monte_carlo/waves_black_bottom.csv`): the model is within
10 percent of the Monte Carlo in 1 of the group's 13 runs with waves at
5 m/s, 0 with the same function's flat surface; the measure is not met.
Waves move the rrs by 0.900 to 1.029 times. Every difference between
this Monte Carlo and Lee et al.'s runs that sections 114 to 137 named has
now been tried; what is left is the model's own fit to HydroLight in
those cells, which needs HydroLight's output.

## 140. The Monte Carlo against Mobley et al.'s (1993) canonical problems (1.34.1): the plan

The user obtained Mobley, Gentili, Gordon, Jin, Kattawar, Morel,
Reinersman, Stamnes and Stavn (1993), "Comparison of numerical models for
computing underwater light fields", Appl. Opt. 32, 7484-7504,
doi:10.1364/AO.32.007484 (not shipped), in which seven codes, HydroLight
("II", invariant imbedding) among them, solved the same canonical
problems; and Tynes et al. (2001), Appl. Opt. 40, 400-412, the same
comparison with polarisation, kept for later. Section 139's notes asked
for a comparison with published HydroLight results whose inputs are
complete; these are, and Table 5 gives each quantity's mean over the
models and their spread. The user asked on 2026-11-27 for this.

### What is compared

Table 5 (p. 7496, read from the page image): the mean over the models
(N = 3 to 7) of Ed, Eou and Lu (the radiance seen looking straight
down) at optical depths 1, 5 and 10, and s/x, the models' sample standard
deviation over their mean, for problems 1 to 6. Problems this engine can
pose exactly:

- 1: a Rayleigh phase function, 3 (1 + cos^2 psi) / (16 pi), Eq. (3);
  omega0 = 0.9 and 0.2.
- 2: Table 2's particle phase function; omega0 = 0.9 and 0.2.
- 5: problem 2 with omega0 = 0.9 under a wind-blown surface of slope
  standard deviation 0.2 (sigma^2 = 0.04), the sun at 80 degrees.
- 6: problem 2 with omega0 = 0.2 over a Lambertian bottom of irradiance
  reflectance 0.5 at optical depth 5 (Ed, Eou, Lu at 1 and 5).

Common to all: flat surface (except 5), n = 1.340, no sky, the sun at 60
degrees (except 5), E = 1 W m-2 nm-1 on a plane normal to the sun, so
Ed(0+) = cos(sun). With c = 1 per metre, optical depth is metres.

Not posed: problem 3 (stratified water; the engine has one layer),
problem 4 (an atmosphere, "a more detailed specification ... is not
made"), problem 7 (Raman scattering).

### The phase function of problem 2, and a misprint

Table 2 (p. 7491, read from the page image) gives the particle phase
function at 55 angles. Against the Ocean Optics Web Book's table of the
same function (section 136), 54 of the 55 stand in one ratio, 0.9969 to
0.9972; at 0.50119 degree Table 2 prints 2.18839+2, 1.084 times the Web
Book's 2.018+2 and above the line through its neighbours, so it is taken
as a misprint, and the value used is the log-log interpolation between
its neighbours (recorded in DATA.md as a new entry, with the evidence).
Between the angles the paper prescribes linear interpolation, and below
0.12589 degree beta ~ psi^-1.346; the table is so used here, normalised
by its own integral.

### How

`tools/mobley1993_benchmark.py`, on the package's engine
(`jerlov.monte_carlo._simulate`, which takes a tabulated phase function;
the public function takes only Petzold's stations and Fournier-Forands),
writing `examples/data/mobley1993/runs.csv` with each quantity, its
standard error and Table 5's mean and s/x. Eou is the engine's scalar
irradiance of upward-travelling light, which `_simulate` gains (no new
random number, so every stored run repeats); Lu the mean radiance within
5 degrees of straight up (HydroLight's polar cap, section 137). The
values are scaled by cos(sun) for E on a plane normal to the beam.

### The measure, set now

An entry agrees if |x - mean| <= 2 s + 3 SE + 0.005 mean, s from Table
5's s/x, SE the engine's standard error, 0.005 for Table 5's three
figures. The engine is said to reproduce the published solutions if at
least 90 percent of the entries posed agree. Every entry is recorded,
agreeing or not.

### Documents

DATA.md (the misprint, and the result); OPEN_QUESTIONS.md is not
involved; a test that every quoted figure is the run's; the topic page
and `monte_carlo_light_field`'s docstring may say what it was checked
against; CHANGELOG. No public behaviour changes: 1.34.1.

### Result

**The measure is met: 46 of the 51 entries posed agree** (90.2 percent,
46 needed). Problems 1 and 2 with omega0 = 0.9 and problem 6 agree in
every entry. The five that do not:

- Lu at optical depth 10 in problems 1 and 2 with omega0 = 0.2: 0.044 and
  0.126 of the mean, with standard errors above 90 percent. Too few
  photons come back from there, even with 10 million per problem for
  the absorbing cases (`PHOTONS_ABSORBING`, a choice made after the first
  run gave none); three of the 1993 Monte Carlo codes had none either
  (p. 7495). The engine has no variance reduction for depth.
- Ed in problem 5 at optical depths 1, 5 and 10: 0.962, 0.970 and 0.976
  of the mean (Eou and Lu agree). The engine meets one facet per
  crossing, and light that a facet reflects the wrong way is dropped;
  the 1993 Monte Carlo codes followed repeated interactions with the
  surface (p. 7490). With the sun 80 degrees from the zenith that is the
  likely cause; it is not tested here.

**A fault in 1.34.0, found by problem 5 and corrected.** The first run
put problem 5's Ed 13 to 14 percent above the mean. 1.34.0 drew facets
from the slope distribution, redrew those facing away from the light,
and weighted each by the share of the beam it intercepts; the mean of
that weight over the facets facing the light exceeds 1 when the light
is low (1.164 at 80 degrees and sigma^2 = 0.04, by quadrature), so light
was created at the surface. Facets turned away are in shadow, and the
light that reaches the surface must equal what crosses a horizontal
plane; the weight is now divided by that mean, tabulated against the
cosine of the light's direction for each slope variance
(`_front_share_table`). Below 60 degrees the mean is within 0.002 of 1,
so section 139's checks at 30 and 60 degrees hardly move: transmitted
plus reflected now exceeds 1 by 0.008 percent at 30 degrees, 0.023 at 60
and 0.028 at 60 degrees and 14 m/s, and falls short of it by 0.345
percent at 80 degrees and 7 m/s; the sun's reflectance is 0.0224 to
0.0238 at 30 degrees and 0.0633 to 0.0706 at 60 against the slopes'
integral with each facet weighted by the share it intercepts, within
three standard errors. Question 5's runs with waves were made again:
still 1 of the 13 within 10 percent, the waves moving the rrs by 0.893
to 1.028 times.

Table 2's misprint at 0.50119 degree is DATA.md section 53.

## 141. Light that meets the wavy surface more than once (1.35.0): the plan

Section 140 left problem 5 of Mobley et al. (1993), the sun at 80
degrees over a surface of slope variance 0.04, with Ed 0.962, 0.970 and
0.976 of the models' mean at optical depths 1, 5 and 10, and named the
likely cause without testing it: the engine meets one facet per crossing
of the surface, and light that a facet sends the wrong way is dropped
(section 139 chose this, as OSOAA does, Chami et al. 2015, section 3.2).
The 1993 Monte Carlo codes followed repeated interactions (p. 7490). The
user chose on 2026-11-28 to test it next and, asked, to make it a choice
the caller states rather than a change of behaviour.

### Seen before the plan

A probe of the surface alone (`_facets` and `_fresnel_cos`, 400 000
beams, not kept): of the sun's beam at 80 degrees and slope variance
0.04, facets reflect 0.253, of which 0.031 travels downwards after the
reflection, towards the sea, and is now counted as reflected to the sky;
at 60 degrees 0.0039, at 30 degrees none. Light that a facet refracts
into the water upwards was none in the probe. If most of the 0.031
enters the water at a second facet, Ed below the surface rises by about
0.031 / 0.746, 4 percent, the size of problem 5's shortfall. That is
why this is expected to work; it is not yet a result.

### The surface, followed

At a crossing, a facet is drawn as now (section 139, with section 140's
shadowing). Each branch, reflected and refracted, either leaves the
surface (into the water travelling down, or into the air travelling up)
or meets the surface again (reflected light from the air still
travelling down; refracted light from the air travelling up; reflected
light from below still travelling up; refracted light from below
travelling down). When one branch leaves to the air and the other stays,
the weight is multiplied by the staying branch's share, as now; when
both stay (or both enter the water), one is chosen with its Fresnel
share as the probability and the weight is kept. A branch that meets the
surface again draws a new facet, independently of the last, for its own
direction. This repeats until the light leaves; after 50 interactions
what is left is dropped (it is not expected to happen).

What is still left out: the surface's shape between one facet and the
next (the facets are independent), so a ray's path along a real wave is
not traced.

### The argument

`surface_facets`: `"one"` (section 139's surface, as OSOAA: light that
would meet a second facet is dropped) or `"all"` (followed as above).
With `wind="flat"` it must be None (a flat surface sends nothing the
wrong way). With a wind, it will be required; as section 139 did for
`wind`, leaving it out with a wind takes `"one"`, as 1.34 did, with a
`FutureWarning` naming the argument, and a later release requires it.
`inputs` gain `surface_facets`; `left_out` says, for `"one"`, that light
meeting a second facet is dropped, and for `"all"`, that the facets are
independent. A new argument: 1.35.0.

### Checks, set now

1. `"one"` gives 1.34.1's numbers bit for bit: the stored waves runs and
   problem 5 in `examples/data/mobley1993/runs.csv` are reproduced, and
   an omitted `surface_facets` with a wind gives the same as `"one"`,
   with the warning. Flat is untouched.
2. Energy, transparent water: with `"all"`, transmitted plus reflected
   within 0.5 percent of 1 at the sun at 30, 60 and 80 degrees and winds
   7 and 14 m/s.
3. Problem 5 with `"all"`: the measure of section 140 met in all nine of
   its entries (Ed, Eou, Lu at optical depths 1, 5 and 10). Recorded with
   it: each ratio to the mean, beside `"one"`'s, and the count over the
   51 entries.
4. Recorded, not a measure: the share of the weight that met a second
   facet, entering and from below, at 30, 60 and 80 degrees; and question
   5's waves runs (section 139, wind 5 m/s, sun 0 to 60 degrees) again
   with `"all"`, the count within 10 percent and the ratio to `"one"`.

### Documents

API reference; the topic page; CHANGELOG; the Zenodo description; DATA.md
section 53 (problem 5's result); NEXT_STEPS. `tools/mobley1993_benchmark.py`
gains the choice, and its `"all"` run is kept beside the 1.34.1 run.

### Result

Differences from the plan: the share of the light that met a second
facet (check 4) is weighted by the light, not counted by photons; the
first version of the code counted photons, which at 80 degrees gives
0.139 (many facets that send the sun's light back down intercept little
of it), and was changed before any figure was recorded.

1. Met: with `"one"` problem 5's nine entries are those of 1.34.1's
   `runs.csv` digit for digit, the stored waves runs of question 5 are
   unchanged in every column they had, and an omitted `surface_facets`
   with a wind gives `"one"`'s field, with the warning (a test). A flat
   surface does not reach the new code.
2. Not met at one of the six points. Transmitted plus reflected, less 1,
   with `"all"` (with `"one"` beside it): at 7 m/s +0.008 percent at 30
   degrees (+0.008), +0.028 at 60 (+0.023), -0.086 at 80 (-0.345); at
   14 m/s +0.011 (+0.011), +0.043 (+0.028), and +0.689 at 80 (+0.469),
   above the 0.5 set. The light that enters with `"all"` is 1.0293 and
   1.0261 times `"one"`'s at 80 degrees and 7 and 14 m/s, 1.0027 and
   1.0093 at 60, and the same at 30.

   **Found: the cause is 1.34.1's shadowing table, not the following of
   the facets.** `"one"` misses by as much at 80 degrees, and facets
   alone show it: the mean weight of the facets drawn for the sun at 80
   degrees is 1 - 0.356 percent at 7 m/s and 1 + 0.475 percent at 14
   m/s (eight batches of 500 000, standard errors 0.04 percent), where
   section 140 meant it to be 1. `_front_share_table` gives 1.1620 and
   1.3454 at cos(80 degrees); the same quadrature at that cosine itself
   gives 1.1591 and 1.3574, and on a grid four times finer 1.1579 and
   1.3508. Both the interpolation between the table's cosines and the
   grid of slopes, which the edge between facets in light and in shadow
   crosses, are too coarse when the light is low. Up to 60 degrees the
   table is within 0.01 percent of the finer grid (winds 2 to 14 m/s,
   every 2.5 degrees). It is not corrected here: that changes
   every run with waves, and this release keeps `"one"` as 1.34.1 had
   it. It is the next item in NEXT_STEPS.
3. **Met: with `"all"` all nine of problem 5's entries agree.** Ed is
   0.992, 0.998 and 1.003 of the models' mean at optical depths 1, 5 and
   10 (with `"one"` 0.962, 0.970 and 0.976), Eou 0.985, 0.991 and 0.989
   (0.943, 0.963, 0.958), Lu 0.964, 0.896 and 0.941 (0.863, 0.955,
   0.970). With problem 5 so posed, 49 of the 51 entries agree; the two
   left are the radiance at optical depth 10 in absorbing water.
   (`examples/data/mobley1993/runs_all_facets.csv`; the other problems
   have a flat surface and their rows are 1.34.1's.) Section 140's
   likely cause is so confirmed as the cause of Ed's shortfall, within
   the models' spread.
4. Recorded. The share of the light that met a second facet, in problem
   5's water (omega0 = 0.9, Table 2, slope variance 0.04; four batches
   of 100 000): entering, none at 30 degrees, 0.0039 at 60 and 0.0310 at
   80; of the light reaching the surface from below, 0.0163, 0.0175 and
   0.0191. Question 5's waves runs with `"all"`
   (`examples/data/monte_carlo/waves_black_bottom.csv`, columns
   `all_facets`): the model is within 10 percent in 1 of the 13, as with
   `"one"`; `"all"` over `"one"` is 0.957 to 1.165, each within 2.7
   combined standard errors of 1. The waves still do not close question
   5.

Also fixed, found while writing the new warning: 1.34.0's
`FutureWarning` for a left-out `wind` was raised with `stacklevel=2`,
which through `_data.checked` pointed into `_data.py`; both warnings now
use `_data.caller_stacklevel()`, and a test checks that they name the
caller's file.

## 142. Publishing by itself after a merge (1.35.1): the plan

Until now a person started `publish.yml` from the Actions tab after each
merge (section 51). The user asked on 2026-11-28 that merges be done by
Claude once CI is green, and that publishing follow by itself, by a
change to the workflow rather than by a tag pushed from a session. Nothing
in the package changes.

### The trigger

`publish.yml` gains `workflow_run` on the `tests` workflow, `completed`,
on `main`. A first job, `decide`, runs only when that run's conclusion is
`success` and its event `push` (a merge; not the weekly schedule, not a
failure). It checks out the commit the tests passed on
(`workflow_run.head_sha`, not main's head when the workflow starts) and
reads the version from pyproject.toml; if that version is already tagged
it says so and publishes nothing, so a merge that does not raise the
version is harmless and a run by hand cannot be repeated by the merge.
Otherwise `build`, `publish` and `release` follow as before, on that
commit, and the Release's tag targets it. A run by hand and a pushed tag
work as before. `concurrency` keeps one publication at a time.

Trusted Publishing names the workflow file and the `pypi` environment,
both unchanged; `workflow_run` runs the workflow file on the default
branch, so the claims are main's.

### Checks, set now

1. Tests in `test_packaging.py`: the trigger names the `tests` workflow
   as `test.yml` names itself, on `main`; `decide` requires success and a
   push; an existing tag means no publication after a merge and an error
   by hand; `build` checks out `decide`'s commit; the Release targets it.
2. `decide`'s script, run here with each event's variables against this
   repository's tags: after a merge at 1.35.0 (tagged) it publishes
   nothing; at an untagged version it goes on; by hand on main at a
   tagged version it fails, on another branch it fails; a tag that does
   not match the version fails.
3. The first real test is this release: after its merge the workflow must
   publish 1.35.1 by itself (PyPI, Release, Zenodo). Recorded in the next
   section that touches this, with the run's number. If it fails, 1.35.1
   is published by hand and the cause recorded.

### Result

1. Met: `test_publishing_follows_a_merge_by_itself` checks each point by
   the workflow's text (PyYAML is not a dependency); breaking any of five
   of them by hand (the push condition, `go=false`, the Release's target,
   the branch, `build`'s checkout) makes it fail. The test that the
   Release needs PyPI first now names `decide` too.
2. Met: `decide`'s script, taken from the workflow and run with each
   event's variables against this repository's tags: after a merge at
   1.35.0 (tagged) `go=false` and exit 0; at 1.35.1 (untagged) `go=true`;
   by hand on main at 1.35.0 and on dev, and a tag v9.9.9, each fail;
   the tag v1.35.0 at 1.35.0 goes on.
3. Not yet: after this release's merge.

## 143. The facets' shadowing by its closed form (1.35.2): the plan

Section 141 found that `_front_share_table` (section 140) is too coarse
for a low sun: the mean weight of the facets drawn for the sun at 80
degrees is 1 - 0.356 percent at 7 m/s and 1 + 0.475 percent at 14 m/s,
where it should be 1, from the interpolation between its cosines and its
grid of slopes, which the edge between light and shadow crosses. The user
asked on 2026-11-28 for it to be corrected.

### Seen before the plan

The quantity has a closed form. With x along the light's horizontal
direction, light at zenith angle theta meets a facet of slopes (z_x, z_y)
with weight (-d . n) / (-n_z cos theta) = 1 - tan(theta) z_x, and the
facet faces the light when z_x < cot(theta), whatever z_y. With z_x
Gaussian of standard deviation s (s^2 = sigma^2 / 2), the mean over the
facets in light is the mean of a truncated Gaussian:

    share = 1 + tan(theta) s phi(a) / Phi(a),   a = cot(theta) / s,

phi and Phi the standard normal density and distribution. A probe (not
kept): the table's quadrature converges on it as its grid is refined; at
80 degrees and 14 m/s 1.35738 on 401 points (the table's), 1.35084 on
1601 and 1.35193 on 3201, the closed form 1.35193; at 85 degrees and 7
m/s 1.71596, 1.71212, 1.71022 against 1.70998. Tabulated on 2201 cosines
(geometric from 1e-4 to 0.3, linear to 1), interpolation is within 1e-5
of it up to 89.9 degrees, for slope variances 0.003 to 0.2.

### The change

`_front_share_table` tabulates the closed form on that grid (computed
with `math.erfc`; NumPy has no error function). The drawing of facets is
unchanged and draws the same random numbers, so every run with waves
changes only through the weights: a value change, a correction of a
fault (section 61), 1.35.2. `"one"` no longer gives 1.34.1's or 1.35.0's
numbers bit for bit; flat surfaces are untouched.

### Checks, set now

1. The table against the closed form within 1e-5 from 0 to 89.9 degrees
   and slope variances 0.003 to 0.2; the closed form against a quadrature
   on 3201 points within 0.05 percent at 30, 60, 80 and 85 degrees and 7
   and 14 m/s.
2. The mean weight of the facets drawn for the sun at 80 and 85 degrees,
   7 and 14 m/s (eight batches of 500 000), within three standard errors
   of 1.
3. Energy, transparent water: transmitted plus reflected within 0.1
   percent of 1 at 30, 60 and 80 degrees and 7 and 14 m/s, with `"one"`
   and with `"all"` (section 141's check 2, which `"all"` missed at 80
   degrees and 14 m/s by +0.689 percent, tightened from 0.5).
4. Problem 5 of Mobley et al. (1993) again, with `"one"` and `"all"`;
   recorded beside section 141's. Measure: with `"all"` all nine entries
   still agree.
5. Question 5's waves runs again (sun 0 to 60 degrees, where the table
   was within 0.01 percent): recorded, with the largest change in rrs.

### Documents

The stored runs (`examples/data/mobley1993/runs.csv` and
`runs_all_facets.csv`, `examples/data/monte_carlo/waves_black_bottom.csv`)
are made again with the corrected engine, and the tests that recomputed
sections 140's and 141's figures from the engine check this section's
instead; those sections stay as the record of what the code gave then.
CHANGELOG; DATA.md section 53 if problem 5's figures move; NEXT_STEPS.

### Result

1. Met. The table is within 7e-6 of the closed form from 0 to 89.9
   degrees for slope variances 0.003 to 0.2, and the closed form within
   0.044 percent of a quadrature on 3201 points at 30, 60, 80 and 85
   degrees and 7 and 14 m/s (the quadrature's own error: it moves by as
   much between 1601 and 3201 points).
2. Met. The mean weight of the facets drawn, less 1, at 80 and 85
   degrees and 7 and 14 m/s: -0.023 to -0.003 percent, each within three
   standard errors (0.04 percent) of 0; section 141 had -0.356 and +0.475
   at 80 degrees.
3. Met. Transmitted plus reflected less 1, transparent water, at 30, 60
   and 80 degrees and 7 and 14 m/s: `"one"` -0.018 to +0.032 percent,
   `"all"` -0.000 to +0.030 percent.
4. **Met: with `"all"` all nine of problem 5's entries agree**, Ed 0.990,
   0.996 and 1.001 of the models' mean at optical depths 1, 5 and 10,
   Eou 0.981, 0.982 and 0.983, Lu 0.919, 0.954 and 0.916 (section 141:
   Ed 0.992, 0.998, 1.003). With `"one"`, Ed is 0.962, 0.970 and 0.975,
   and the last now agrees: 47 of the 51 entries agree with `"one"`, 49
   with `"all"`, the two left the radiance at optical depth 10 in
   absorbing water. Only problem 5's rows changed. The radiances move by
   more than the table did (Lu with `"all"` at optical depth 5 from 0.896
   to 0.954): a weight changed by the correction changes which photons
   the roulette keeps, and the random numbers drawn after it, so the
   runs are new samples with the same spread.
5. Recorded. Question 5's waves runs again: with `"one"` the rrs moves by
   0.999893 to 1.000038 times, with `"all"` by 0.999925 to 1.003953; the
   flat runs are unchanged. The model is within 10 percent in 1 of the 13
   with either; waves over flat 0.893 to 1.028, `"all"` over `"one"` is
   0.958 to 1.165,
   each within 2.7 combined standard errors of 1. The share of the light
   that met a second facet in problem 5's water (section 141's check 4):
   entering, none at 30 degrees, 0.0039 at 60 and 0.0310 at 80; from
   below, 0.0162, 0.0175 and 0.0197.

## 144. The radiance looking straight down at depth by a collision estimator (1.36.0): the plan

Two of Mobley et al.'s (1993) values still do not agree (sections 140,
141 and 143): Lu at optical depth 10 in problems 1 and 2 with omega0 =
0.2, where the engine's estimate, the path length photons spend in the
cell within 5 degrees of straight up, has standard errors above 90
percent because almost no photon comes back up from there. The user
asked on 2026-11-28 for this next.

### The estimator

The engine already estimates the radiance travelling straight up just
below the surface without waiting for photons to arrive there (section
138): each scattering adds its weight times the phase function towards
straight up times exp(-c' z), and each arrival at the bottom its weight
times albedo / pi times exp(-c' H), c' being c less the particles'
scattering that goes straight on. The same sum, started at a depth z_k
instead of the surface (each scattering deeper than z_k adding its
weight times the phase function towards straight up times
exp(-c' (z - z_k)), and the bottom exp(-c' (H - z_k))), is the radiance
travelling straight up at z_k, per unit planar irradiance just above the
surface. Every scattering below z_k contributes to it, not only the rare
photon that climbs back, so the error falls where the cell's estimate
fails. It draws no random number.

`monte_carlo_light_field`'s result gains `lu` and `lu_se` at `depths_m`,
and `batch_lu`, the radiance travelling straight up (seen looking straight
down) by this estimator. Nothing else in the result changes, bit for bit.
A new field: 1.36.0. The cells' radiance stays as it is.

### Checks, set now

1. Every existing field of every stored run and example is unchanged
   bit for bit (no random number is drawn).
2. Against the exact solution the engine is already checked with
   (isotropic scattering, `test_the_engine_against_isotropic_scattering`):
   where that test checks the radiance, the new estimate agrees within the
   same tolerance.
3. Against the cells: where many photons come back (problems 1 and 2
   with omega0 = 0.9 at optical depth 1), the new estimate and the mean
   over the cap within 5 degrees agree within three combined standard
   errors plus 1 percent (the cap's mean is not the value at its centre).
4. Mobley et al. (1993) Table 5, all problems posed, Lu now by the new
   estimator (Ed and Eou as before): the measure of section 140 met in
   every one of the 51 entries with `surface_facets="all"` for problem
   5. Recorded: each Lu's ratio to the mean and its standard error,
   beside the cap's; and the count with `"one"`.

### Documents

API reference (the new fields), the topic page, CHANGELOG, the Zenodo
description, DATA.md section 53, NEXT_STEPS. `tools/mobley1993_benchmark.py`
takes Lu from the new estimator; its stored runs are made again (Ed and
Eou unchanged digit for digit).

### Result

Differences from the plan: check 2 named a radiance check that the
isotropic test did not make (it checks K, the mean cosine and the
ratios); the exact asymptotic radiance, L ~ 1 / (1 - k mu) with mu the
cosine to straight down, so L straight up over E0 = 1 / ((1 + k) 2 pi
integral of 1 / (1 - k mu) over mu from -1 to 1), was added to that test
in its place, at its tolerances.

1. Met. The estimator draws no random number: every stored check run is
   reproduced, and in the canonical problems' runs made again every Ed
   and Eou is the previous one digit for digit and the cap's Lu, kept as
   `lu_cap`, is the previous Lu digit for digit.
2. Met. The new estimate over the exact value, at the isotropic test's
   depths: 0.970 to 0.979 at omega0 = 0.5 (tolerance 6 percent), 0.989
   to 0.992 at 0.72 and 0.990 to 0.997 at 0.9 (3 percent); the cells of
   10 degrees there give 0.969 to 1.340.
3. Met. Problems 1 and 2, omega0 = 0.9, optical depth 1: the new estimate
   over the cap's mean is 0.959 and 0.957, the difference 0.84 and 0.32
   of three combined standard errors plus 1 percent.
4. **Met: with `surface_facets="all"` all 51 entries agree.** The two
   that did not, Lu at optical depth 10 in problems 1 and 2 with omega0 =
   0.2, are 1.183 and 1.034 of the mean with standard errors of 10.6 and
   3.0 percent, where the cap gave 0.044 and 0.126 with 92 percent. With
   `"one"`, 49 agree; the two left are problem 5's Ed at optical depths 1
   and 5. Every Lu, as a ratio to the mean with its standard error (the
   cap's in brackets): problem 1, omega0 0.9, 1.006 (0.1 percent), 1.033
   (0.2), 0.964 (0.6) at optical depths 1, 5, 10 [cap 1.049, 0.999,
   1.074]; omega0 0.2, 0.991 (0.1), 0.946 (0.6), 1.183 (10.6) [0.968,
   0.711, 0.044]; problem 2, omega0 0.9, 0.924 (1.9), 0.907 (2.4), 0.957
   (5.7) [0.966, 1.018, 0.961]; omega0 0.2, 1.000 (1.5), 1.235 (2.8),
   1.034 (3.0) [0.949, 1.214, 0.126]; problem 5 with `"all"`, 0.907
   (3.5), 0.913 (3.5), 0.920 (2.8) [0.919, 0.954, 0.916]; problem 6 at
   optical depth 1, 1.014 (1.4) [0.930]. The new estimate is not always
   nearer the mean than the cap was (problem 2 with omega0 = 0.9 is
   lower), but it is everywhere within the models' spread, and its
   errors are smaller in 15 of the 16 Lu set against the cap.

## 145. Polarisation, first step: a vector Monte Carlo in tools, against Natraj et al.'s (2009) Rayleigh tables (1.36.1): the plan

Section 2 of NEXT_STEPS and earlier choices left polarisation out, since
nothing in the package could carry it without solving the radiative
transfer equation; the package now has a Monte Carlo engine (sections
138 to 144). The user asked on 2026-11-28 to go on to polarisation. It
is done in steps, each checked before the next: (1) a vector Monte Carlo
in `tools/`, checked against published tables of the Stokes parameters;
(2) the air-water interface's Fresnel matrices, pure water's
depolarisation and the particles' scattering matrix as stated inputs; (3)
whether and how it enters the package, which revisits the scope (section
12) and is planned separately, with the user. This section is step 1;
the package does not change.

### The reference

Natraj, Li and Yung (2009), "Rayleigh scattering in planetary atmospheres:
corrected tables through accurate computation of X and Y functions",
Astrophys. J. 691, 1909-1920, doi:10.1088/0004-637X/691/2/1909, read from
the author's copy in the Caltech repository (not shipped). Tables 1 to 6
(pp. 1912-1913) give I, Q and U, eight decimals, of the diffuse light
leaving the top (upwelling) and the bottom (downwelling) of a
homogeneous Rayleigh layer of optical thickness 0.5 over a black surface
(A = 0), the sun at mu0 = 0.2, for 16 values of mu and 7 relative
azimuths: 672 values. Depolarisation is zero (p. 1910). Their
conventions (p. 1909): Q = Ir - Il (Coulson et al. 1960; Hansen and
Travis use the opposite sign), the incident flux pi F0 across a plane
normal to the beam, the azimuth counterclockwise looking down from the
sun's. The tables' normalisation (F0 = 1) and the sign of U in this
engine's frame are to be fixed by single scattering before the
comparison, and said.

This problem the engine can pose exactly: refractive index 1 (no
interface), a = 0, b = 1, the depth 0.5, a bottom of albedo 0.

### The method

`tools/polarised_mc.py`. Each photon carries a Stokes vector (I, Q, U, V)
and a reference direction in the plane normal to its travel. It is
scattered by Rayleigh's matrix: the angle drawn from the phase function
for unpolarised light, the azimuth uniformly, and the Stokes vector
rotated into the scattering plane and multiplied by the reduced matrix
(the (1,1) element 1), so that its I carries the weight (Tynes et al.
2001, Appl. Opt. 40, 400, section 2, the user's copy). The light leaving
the layer is estimated at each scattering for every tabulated direction
(a next-event estimate: the phase matrix towards that direction, the
attenuation to the boundary, over the cosine), rotated into the
direction's meridian plane; the engine's free paths and its scalar
parts are those of `jerlov.monte_carlo`.

### Checks, set now

1. Single scattering: in an optically thin layer (0.001) the estimate
   equals the analytic singly scattered Stokes vector within three
   standard errors in every tabulated direction (this is where the
   normalisation and the sign of U are fixed).
2. The tables: 672 values; a value agrees if |x - t| <= 3 SE + 2e-4
   (the tables' values run from about 0.03 to 0.44 for I). The engine is
   said to reproduce them if at least 95 percent agree; every value is
   recorded, agreeing or not.
3. Recorded: the scalar estimate of I (the matrix replaced by its (1,1)
   element) beside the vector one, the error of neglecting polarisation
   in this problem.

### Documents

DECISIONS only, a test that the quoted figures are the stored run's
(`examples/data/polarisation/natraj2009.csv`), and the tables
transcribed into the tool (from the text layer, each checked against the
page image). CHANGELOG. No package change: 1.36.1.

### Result

Differences from the plan: check 1 compares only the first order of
scattering (the tool gained `orders`), since even at optical thickness
0.001 the second order moved Q by 2e-6 to 7e-6, 0.1 to 0.3 percent of I,
which near the neutral points was several standard errors; and straight
up and down (mu = 1) the tables refer Q and U to the plane of the
azimuth phi, the limit of the meridian plane, which the tool takes there
(its first version took +x and missed those 18 values).

1. Met. Light scattered once, against the exact singly scattered Stokes
   vector in every tabulated direction (twenty batches of 100 000): at
   most 1.51 standard errors from it at optical thickness 0.001 and 1.11
   at 0.5, in I, Q and U; V is zero throughout.
2. **Met: all 672 values agree** (ten batches of 400 000 photons,
   `examples/data/polarisation/natraj2009.csv`), with the tables'
   normalisation (F0 = 1, an incident flux of pi across the beam, so the
   engine's I times pi mu0), Q = Ir - Il, which is the engine's Q
   (I1 - I2, e1 in the meridian plane) with the opposite sign as the
   definitions say, and U with the opposite sign, a convention of the
   azimuth's handedness that the tables fix: with the same signs for U,
   33 of the 112 at each boundary agree. The largest difference is
   0.00105 in I at the top for mu = 0.02, where the standard error is
   0.00046.
3. Recorded. I computed with the scalar equation (the matrix replaced by
   its (1,1) element, other random numbers) over the vector I: 0.927 to
   1.113 at the top and 0.868 to 1.120 at the bottom, more than 5
   percent off in 52 and 66 of the 112 directions, with standard errors
   below 0.5 percent. Neglecting polarisation in this problem moves the
   radiance by up to 13 percent.

## 146. Polarisation, a second reference: Kokhanovsky et al.'s (2010) Rayleigh benchmark (1.36.2): the plan

The user obtained Kokhanovsky et al. (2010), "Benchmark results in vector
atmospheric radiative transfer", J. Quant. Spectrosc. Radiat. Transfer
111, 1931-1946, doi:10.1016/j.jqsrt.2010.03.005 (the open copy in DLR's
elib, not shipped), which this session could not download, and asked on
2026-11-28 for it to be used as section 145 proposed: a second,
independent check of `tools/polarised_mc.py` before step 2.

### The reference

Seven vector codes compared on a homogeneous non-absorbing layer over a
black surface, the sun at 60 degrees, relative azimuths 0, 90 and 180
degrees (180 the backscattering direction at the sun's zenith angle),
viewing zenith angles 0, 20, 40, 60, 80 and 89 degrees from the outer
normal of either boundary. The benchmark is SCIATRAN's, correct to at
least six digits (Table A1's caption). For Rayleigh scattering without
depolarisation, optical thickness 0.3262: Table A1 gives I and Q of the
reflected and the transmitted light (72 values), Tables A4 and A5 U at
90 degrees (12 values, two of them 0 straight up and down): 84 values.
Their conventions: Eq. (6), the Stokes vector times pi over mu0 F0, F0
the irradiance across the beam, so pi times this engine's values per
unit planar irradiance; Eq. (2), Q from the components parallel and
perpendicular to the meridional plane, this engine's Q. U's sign is a
matter of the azimuth's handedness and is fixed by the table, as in
section 145, and must be the same at both boundaries.

The aerosol and cloud cases need the particles' scattering matrices,
which the paper gives only in a figure and on a web page
(www.iup.physik.uni-bremen.de/~alexk) that neither the user nor this
session could reach on 2026-11-28; they are not posed.

The tables' text layer drops the minus signs of values and exponents;
every value is transcribed from the page images (pp. 1943-1945).

### Checks, set now

1. The tool's geometry becomes arguments (the sun, the optical
   thickness, the directions); with Natraj et al.'s, it gives section
   145's stored run bit for bit.
2. The 84 values: a value agrees if |x - t| <= 3 SE + 2e-4; the engine is
   said to reproduce them if at least 95 percent agree. Every value is
   recorded.
3. Recorded: the scalar I beside the vector one, as in section 145.

### Documents

DECISIONS; the stored run (`examples/data/polarisation/kokhanovsky2010.csv`)
and a test that every quoted figure is its; CHANGELOG; NEXT_STEPS. No
package change: 1.36.2.

### Result

Differences from the plan, and a finding. **The tables' Q has the
opposite sign of the paper's Eq. (2).** Eq. (2) (p. 1932, read from the
page image) defines Q = <E_par E_par* - E_perp E_perp*>, parallel to the
meridional plane; with that, this tool's Q would be the tables' as it is.
A first run (ten batches of 30 000, made to fix the signs) agreed in 35
of the 84 so, and in 80 with Q reversed. Single scattering decides it
without this tool: light from the sun at 60 degrees scattered straight up
by Rayleigh scattering is polarised across the plane of the sun, so in
the reference plane of azimuth 0, the plane of the sun, I_perp > I_par
and Eq. (2) gives Q < 0, where Table A1 gives +0.07253129 at a viewing
zenith angle of 0. The tables' Q is I_perp - I_par, Coulson's and Natraj
et al.'s sign. U, as in section 145, has the sign opposite to this
tool's. The four values that first run missed were I and Q at the top at
89 degrees, about 2 percent low with 30 000 photons a batch; with the
planned 400 000 they agree.

1. Met. With the geometry as arguments, Natraj et al.'s problem gives
   section 145's stored run bit for bit (made again in full; a batch of
   20 000 and the single scattering were compared first).
2. **Met: all 84 values agree** (ten batches of 400 000 photons,
   `examples/data/polarisation/kokhanovsky2010.csv`). The largest
   difference is 0.00275 in I at the top at 89 degrees and azimuth 180,
   where the standard error is 0.00129.
3. Recorded. The scalar I over the vector I: 0.936 to 1.083 at the top
   and 0.933 to 1.085 at the bottom.

## 147. Polarisation, second step: the wavy surface's Fresnel matrices and a body of pure water, against Chowdhary et al.'s (2020) testbed (1.36.3): the plan

Section 145's step 2 is the air-water interface's Fresnel matrices, pure
water's depolarisation and the particles' scattering matrix as stated
inputs. The user asked on 2026-11-28 for references to be found (the
user has no copies at hand). This section is the interface and a body of
pure water; the particles' matrix and depolarisation other than zero
are a later section. The package does not change.

### The reference

Chowdhary, Zhai, Xu, Frouin and Ramon (2020), "Testbed results
for scalar and vector radiative transfer computations of light in
atmosphere-ocean systems", J. Quant. Spectrosc. Radiat. Transfer 242,
106717, doi:10.1016/j.jqsrt.2019.106717. The accepted manuscript is open
on NASA's NTRS (20190034124); the tables are in the supplementary
material (Elsevier's mmc2.docx, the text of the tables, not images),
from which they are read by script. Deterministic and Monte Carlo
codes agree to 1e-6 (2e-6 marked in bold) on:

- AOS-I: a molecular atmosphere (Rayleigh, depolarisation zero, single
  scattering albedo 1, optical thickness 0.63031, 0.22111, 0.097069 and
  0.049188 at 350, 450, 550 and 650 nm) over a wavy surface, the ocean
  black (Tables S2a, S2b: just above the surface);
- AOS-II: no atmosphere; a wavy surface over 100 m of pure seawater,
  Rayleigh with depolarisation zero, single scattering albedos
  0.39644970, 0.32846715, 0.03253425 and 0.002932551 and optical
  thicknesses 3.38, 1.37, 5.84 and 34.1 (Table 2), over a black bottom
  (Tables S3a, S3b: just above the surface).

The surface for both (Table 4, section 3.2): Cox and Munk's isotropic
Gaussian slopes, mean square slope 0.03884 (about 7 m/s), refractive
index 1.34; no shadowing, no second facet, no foam, and no
renormalisation of the reflection and transmission. The sun at 30 and
60 degrees; viewing zenith angles 0 to 60 degrees in steps of 5; relative
azimuths 0 (towards the glint), 180, 60 and 240. Each table gives
R = pi L / (mu0 S0) for I computed without polarisation and for I, Q and
U with it: 4 wavelengths x 2 suns x 50 directions (straight up once for
each pair of azimuths, Q and U in the plane of 0 or 60) x 3 = 1200
vector values for each model, and 400 scalar ones.

### The method

`tools/polarised_ocean.py`, on `tools/polarised_mc.py`'s photons
(Stokes vectors carried with a reference axis, Rayleigh's matrix). The
surface: a facet drawn for each photon as `jerlov.monte_carlo._facets`
does, the slopes Gaussian and the facet facing the light, with its weight
the share of the beam it intercepts (cos i / (mu_n mu)), not divided by
the mean share (no renormalisation, as the testbed). On the facet the
Stokes vector is turned into the plane of incidence (e1 = s x d, e2 = s,
s normal to that plane) and multiplied by Fresnel's reflection or
transmission matrix (the transmission's in power, so that I is the flux),
and the weight takes the branch's share; light the testbed has no
kernel for (reflected or refracted the wrong way for one facet) is
dropped.

The light just above the surface in each tabulated direction v is
estimated at every scattering, by reciprocity: a facet is drawn for the
light travelling against v, and the light the scattering sends along
the reversed path (reflected for AOS-I, refracted, with 1 / m^2 on the
radiance, for AOS-II) is estimated as in section 145 and carried
through that facet's matrix into v's meridian plane. The direct glint,
the sun reflected once, is added from its closed form,
pi p(n) R(n) / (4 mu mu0 mu_n^4) with the Fresnel matrix R and the
sun's attenuation through the atmosphere. The conventions (the
normalisation, the signs of Q and U) are fixed by that glint and by the
tables, and said.

### Checks, set now

1. Fresnel's matrices: reflection plus transmission conserve the flux
   of any polarised beam (the transmission in power), on 10 000 random
   facets and Stokes vectors, to 1e-12, from either side.
2. The glint by itself: at 650 nm in AOS-II (single scattering albedo
   0.003) the closed form alone is within 2 percent of the tables where
   it is more than 90 percent of them.
3. The tables, 2400 vector values (AOS-I and AOS-II): a value agrees if
   |x - t| <= 3 SE + 1e-5. The tool is said to reproduce them if at
   least 95 percent agree, for each model. Every value is recorded.
4. The 800 scalar values of I the same way, against the tool run with
   every matrix replaced by its (1,1) element.
5. Recorded: the scalar over the vector I, as in sections 145 and 146.

### Documents

DECISIONS; the tables read from the supplement
(`examples/data/polarisation/chowdhary2020_tables.csv`, with how they
were read), the stored run (`examples/data/polarisation/chowdhary2020.csv`)
and a test that every quoted figure is its; CHANGELOG; NEXT_STEPS. No
package change: 1.36.3.

### Result

Differences from the plan, and a finding. **A misprint in the
supplement: in Table S3b (AOS-II, the sun at 60 degrees) the 450 nm
column's R_U in the principal plane (azimuths 0 and 180, 25 values)
repeats R_I,Vector.** There U is zero by symmetry, as in every other
column of that plane in Tables S2 and S3; those 25 are left out, so
AOS-II has 1175 vector values. U's sign is the tables' as this tool
gives it (the glint fixes it: at azimuth 60 its U, from the plane of
incidence turned into the meridian plane, agrees with the tables' only
so; the first draft of `TO_TESTBED` had it reversed, as for sections 145
and 146, and missed all of U off the principal plane). The sign was
checked against a coherency matrix built in three dimensions for the
glint and for Rayleigh scattering, independent of the tool's frames.

1. Met. Reflection plus transmission keeps the flux of 10 000 random
   polarised beams on random facets, from either side (6658 of those
   from the water totally reflected), to 6.7e-16.
2. **Not met as set: 32 of 40.** At 650 nm in AOS-II the tables exceed
   the closed-form glint by 1.6e-4 to 3.0e-4 wherever the glint is more
   than 90 percent of them: the water's own light, of about that size
   everywhere. Where the glint is small (0.002 to 0.015) that is more than
   2 percent. The check should have bounded the remainder absolutely; the
   glint's own size and polarisation are checked by check 3.
3. **Met: AOS-I 1198 of 1200 values, AOS-II all 1175** (ten batches of
   100 000 photons, `examples/data/polarisation/chowdhary2020.csv`). The
   two AOS-I values that do not agree are I and Q of the glint's peak, at
   650 nm with the sun at 60 degrees, azimuth 0 and 60 degrees viewing,
   1.4322 and -1.3315, off by 1.4e-4 and 0.9e-4 (4.5 and 4.0 standard
   errors). The largest difference is 0.00016 in I for AOS-I at 450 nm,
   the sun at 60 degrees, azimuth 180 and 60 degrees viewing, where the
   standard error is 0.00006; for AOS-II 0.00010 in I at 350 nm, the sun
   at 30 degrees, azimuth 180 and 60 degrees viewing, where it is
   0.00004.
4. **Met: AOS-I 398 of 400, AOS-II all 400.** The two are at 450 nm with
   the sun at 60 degrees: 0.72806 for 0.72815 at the glint (azimuth 0,
   55 degrees) and 0.00519 for 0.00523 (azimuth 240, 45 degrees).
5. Recorded. The scalar I over the vector I: 0.595 to 1.462 for AOS-I,
   more than 5 percent off in 187 of its 400 directions, and 0.938 to 1.047 for AOS-II, off by more than
   5 percent in 22 of 400. The tables' own ratios agree (0.595 and 0.938
   at the same directions).

## 148. Polarisation, second step continued: a particle scattering matrix, depolarisation, and the coupled atmosphere and ocean, against Chowdhary et al.'s (2020) AOS-III and AOS-IV (1.36.4): the plan

Section 147 checked the wavy surface's Fresnel matrices and a body of
pure water. This section finishes section 145's step 2: the particles'
scattering matrix and pure water's depolarisation as stated inputs, and
the atmosphere and the ocean coupled, so that light crosses the surface
both ways as often as it happens to. The user asked on 2026-11-28 to go
on. The package does not change.

### The reference

The same testbed (section 147), its two remaining models:

- AOS-III: section 147's molecular atmosphere (Table 5a) over its wavy
  surface over section 147's pure seawater (Table 2), a black bottom at
  100 m;
- AOS-IV: the same with marine particles in the water. Table 2 gives
  b_w, b_p, a_blk, the single scattering albedo (0.72114137, 0.72519084,
  0.88340267, 0.68034101) and the optical thickness (7.71, 5.24, 91.34,
  118.47) at 350, 450, 550 and 650 nm; the bulk matrix is
  (b_w F_w + b_p F_p) / (b_w + b_p) (Eq. 3), F_w Rayleigh's with
  depolarisation zero. F_p, a mixture of detritus and phytoplankton
  computed by Mie theory, is tabulated in Tables S1a ([Chl] 0.03 mg m^-3,
  for 350 and 450 nm) and S1b (3 mg m^-3, for 550 and 650 nm): F11, F21,
  F33 and F43 over 4 pi at 271 angles (every 0.1 degree, then every
  degree), with F22 = F11, F44 = F33, F34 = -F43; asymmetry parameters
  0.95 and 0.97 (section 3.1.1), backscattering ratios 0.0108 and 0.0058
  (Table 3).

Tables S4a to S4d (AOS-III) and S5a to S5d (AOS-IV) give R for I without
polarisation and I, Q and U with it, just above the surface (SRF) and at
the top of the atmosphere (TOA), in section 147's 50 directions for the
two suns: 1200 vector values and 400 scalar ones for each model and
level. Tables S2c and S2d give AOS-I at the top of the atmosphere, which
section 147 did not pose. The stated accuracy is 1e-6 for AOS-I to
AOS-III and 1e-5 for AOS-IV.

### The method

`tools/polarised_ocean.py` follows the light through the atmosphere, the
surface and the water in one path: at the surface a facet as in section
147, then reflection or transmission drawn with the probability of each
branch's flux for that Stokes vector, so the light crosses as many times
as it does. Just above the surface the light is estimated as in section
147 (the sky's light reflected, at each scattering in the air; the
water's light refracted, at each scattering in the water; the glint
attenuated through the atmosphere). At the top: the light each
scattering in the air sends straight out (section 145's estimate), and
the light just above the surface attenuated along v through the
atmosphere.

The particles: the angle drawn from F11 interpolated linearly in the log
over the angle and normalised on a fine grid, the other elements as
ratios to F11 interpolated linearly; in the water the scatterer is drawn
as a molecule with probability b_w / (b_w + b_p), and the estimates use
the mixed matrix. Rayleigh's matrix takes a depolarisation ratio delta
(the ratio of the two intensities scattered at 90 degrees), in Hansen
and Travis's (1974, Space Sci. Rev. 16, 527) form: P11 = 3/4 D (1 +
cos^2) + 1 - D, P12 = -3/4 D sin^2, P22 = 3/4 D (1 + cos^2), P33 = 3/2 D
cos, P44 = 3/2 D D' cos, with D = (1 - delta) / (1 + delta / 2) and D' =
(1 - 2 delta) / (1 - delta); zero for the testbed; `tools/polarised_mc.py`
gains the same argument.

### Checks, set now

1. Table S1 as read: 271 angles in each; the phase function, so
   interpolated, integrates to 1 within 0.1 percent; asymmetry parameters
   0.95 and 0.97 and backscattering ratios 0.0108 and 0.0058 to the
   digits printed; for every angle F21^2 + F33^2 + F43^2 <= F11^2 (to the
   tables' rounding).
2. Depolarisation: for unpolarised light scattered at 90 degrees the
   degree of polarisation is (1 - delta) / (1 + delta), to 1e-12, for
   delta 0, 0.039, 0.09; with delta zero `tools/polarised_mc.py` gives
   section 145's stored run bit for bit on its first batch; with delta
   0.09 its singly scattered light equals the exact singly scattered
   Stokes vector within three standard errors in every direction of
   section 145.
3. The coupled tool posed as AOS-I and AOS-II (no water, no atmosphere)
   meets section 147's checks 3 and 4 again (at least 95 percent), and
   AOS-I at the top of the atmosphere (Tables S2c, S2d) likewise.
4. AOS-III and AOS-IV, each level: a value agrees if |x - t| <= 3 SE +
   1e-5 (AOS-III) or 3 SE + 2e-5 (AOS-IV, whose tables are good to
   1e-5); the tool is said to reproduce a model at a level if at least 95
   percent of its vector values agree, and the same for the scalar I.
   Every value is recorded.
5. Recorded: the scalar over the vector I, and anything in the tables
   that cannot be right, as in section 147.

### Documents

DECISIONS; the tables read from the supplement (the reader extended,
`examples/data/polarisation/chowdhary2020_tables.csv` and
`chowdhary2020_particles.csv`), the stored runs and a test that every
quoted figure is theirs; CHANGELOG; DATA section 54 if the tables need
it; NEXT_STEPS. No package change: 1.36.4.

### Result

Differences from the plan, and findings. **Two more copying errors in
the supplement** (with section 147's, three; DATA.md section 54): in
Table S2d (AOS-I at the top, the sun at 60 degrees, azimuths 60 and 240)
the 650 nm column R_I,Scalar (25 values, 0.000692 straight up) is Table
S2b's column just above the surface, row for row, where R_I,Vector
beside it is 0.027554 and this tool's scalar I 0.02655; and in Table S4a
(AOS-III just above the surface, the sun at 30 degrees, azimuths 60 and
240) the 450 nm columns R_I, R_Q and R_U (75 values) are the 350 nm
columns beside them, row for row (R_I,Scalar is not, and its ratio to
that R_I falls to 0.71, where at 350 nm it is 0.92 to 0.99); 73 of the 75
are off this tool's 450 nm values by up to 487 standard errors. A search
of every column of 25 against every other found no further copy. Those
25 and 75 are left out. Table S1a prints one decimal comma (F43 at 25
degrees, "-0,00197102"), read as a point.

The method changed in four ways, none of them in what is computed:

- the facets are drawn with the probability of the share of the beam
  each intercepts, so that each carries the mean share as its weight
  (Phi(c) + phi(c) / c, c = cot(theta) / s) where section 147's carried
  the share itself. The expectation is the same (on 400 000 facets at
  cosines 1, 0.8, 0.3 and 0.05, either side, the mean of w cos_i^2 agrees
  to 0.7 percent, within its scatter), but the facets' own spread made
  the light at the top heavy-tailed: a first run gave I and Q at the top
  of AOS-I 4 standard errors off in whole rows of directions, by turns
  high and low, and batches of 50 000 photons up to 0.0087 apart (I at
  the top straight up, AOS-I, 350 nm, the sun at 30 degrees, standard
  error 0.00045 over twenty batches); with the new facets the standard
  error is 0.00026 and the batches lie within 0.0038;
- the estimates just above the surface pick their facet from a pool of
  10 000 drawn for each direction once a batch (so the pool's scatter is
  in the batches' spread), and the particles' matrix is read from a table
  every 0.001 degree, which the tabulated angles are multiples of: the
  run is three times faster;
- in the water the photons are also played off by Russian roulette on
  their weight times exp(-0.1 z), which is unbiased and ends light deep
  down sooner (AOS-IV is 91 and 118 optical depths deep at 550 and
  650 nm);
- the run is made in four parts (the seeds depend only on the model, the
  wavelength and the sun) and joined
  (`examples/data/polarisation/chowdhary2020_coupled.csv`).

1. **Partly met.** 271 angles in each table; the interpolated phase
   function integrates to 1.00043 (S1a) and 1.00044 (S1b) before it is
   normalised; asymmetry parameters 0.951 and 0.970 (0.95 and 0.97);
   F21^2 + F33^2 + F43^2 <= F11^2 at every angle, equal straight ahead.
   The backscattering ratio is 0.00578 for S1b (0.0058), but 0.01087 for
   S1a, which rounds to 0.0109, not the 0.0108 Table 3 gives (0.01085
   with F11 interpolated linearly): 0.6 percent, likely the tables'
   angular steps, against the authors' Mie computation.
2. **Met.** For unpolarised light at 90 degrees the degree of
   polarisation is (1 - delta) / (1 + delta) to 2.2e-16 for delta 0,
   0.039 and 0.09, and the depolarised phase function integrates to 1
   to 1.1e-11. With delta zero `tools/polarised_mc.py` makes section
   145's stored run again byte for byte (the whole run, not only its
   first batch). With delta 0.09 its singly scattered light is at most
   1.51 and 1.11 standard errors from the exact (optical thickness 0.001
   and 0.5), the same as without depolarisation: light scattered once is
   the same function of where it scatters, so this check does not see
   the angle drawn. The angle was checked by itself instead: a million
   cosines drawn for each delta against the phase function's distribution
   by Kolmogorov and Smirnov, sqrt(n) D = 1.01, 0.89 and 0.87 for delta 0,
   0.039 and 0.09 (1.36 at 5 percent).
3. **Met.** The coupled tool posed as AOS-I just above the surface:
   1197 of 1200 vector values, all 400 scalar; AOS-II: all 1175 and all
   400; AOS-I at the top of the atmosphere: 1199 of 1200, and all 375
   scalar values left once the copied column is out.
4. **Met.** AOS-III just above the surface: 1119 of 1125 vector values
   (the copied 75 out), 399 of 400 scalar; at the top: 1196 of 1200 and
   390 of 400. AOS-IV just above the surface: 1179 of 1200 and 387 of
   400; at the top: 1185 of 1200 and 396 of 400. The values that do not
   agree are 3 to 5 standard errors off and lie in runs of neighbouring
   directions, which share their photons; in AOS-IV mostly below the
   tables, as a forward-peaked phase function's next-event estimates
   are, whose rare large contributions a batch of 100 000 photons can
   lack. The largest differences: 0.00121 in I for AOS-IV just above the
   surface (350 nm, the sun at 30 degrees, azimuth 180, 35 degrees
   viewing, standard error 0.00040), and 0.00143 at the top (350 nm, the
   sun at 60 degrees, azimuth 180, 60 degrees viewing, standard error
   0.00100).
5. Recorded. The scalar over the vector I: AOS-III 0.632 to 1.419 just
   above the surface and 0.909 to 1.094 at the top; AOS-IV 0.754 to 1.306
   and 0.908 to 1.096; AOS-I at the top 0.906 to 1.098.

## 149. Polarisation in the package, third step: monte_carlo_light_field carries Stokes vectors under a flat surface (1.37.0): the plan

Sections 145 to 148 checked a vector Monte Carlo in `tools/` against four
published references. Section 145's step 3 was whether polarisation
enters the package, which revisits section 12 (scope) and section 138
("out still: ... polarisation"). On 2026-12-01 the user was shown three
ways (leave it in tools; add it to `monte_carlo_light_field`; a second
function) and chose to add it to `monte_carlo_light_field` as a required
choice. It comes in steps; this one is the flat surface. Waves with
polarisation come in a later release and are refused until then.

### The scope, amended

Section 138's list of what is out loses polarisation, on its terms:
every choice that sets the result is a required argument. The choices
polarisation adds are two, and only one is new:

- **The particles' scattering matrix.** Petzold measured no
  polarisation, and a Fournier-Forand is a phase function only, so no
  water type fixes it. It is a required argument with no default: a
  new public type, `ScatteringMatrix`, holding the particles' reduced
  elements (F12, F22, F33, F34 and F44 over F11) at stated angles with
  their source. The phase function stays the one `phase_function`
  gives; the matrix supplies only the ratios, so the scalar light field
  is the same choice as before. The package ships no matrix in this
  release; a later one may, with its provenance in DATA.md.
- **Pure water's matrix** is not a new choice: `pure_water_vsf` already
  takes Morel's depolarisation ratio, 0.09 (`DEPOLARISATION_RATIO`), in
  its shape, 1 + 0.835 cos^2. Hansen and Travis's matrix with the same
  ratio (section 148) has that P11 exactly, so it is used, and a
  different ratio is not offered: it would change the scalar phase
  function too.
- **The surface** is Fresnel's matrices; nothing to choose.

Still out: an atmosphere (the sun's beam or the sky is unpolarised just
above the surface; skylight's polarisation is OSOAA's ground, section
12's division of 2026-11-27), waves with polarisation (this release),
inelastic scattering, water varying with depth.

### The function

`monte_carlo_light_field(..., polarisation=...)`: `None`, the scalar
equation as before, said in `left_out`; or a `ScatteringMatrix`, the
vector equation. Leaving it out takes `None` with a FutureWarning, as
`wind` and `surface_facets` did; a later release will require it. With
a matrix and a wind other than "flat": `NotImplementedError` naming the
later release. The result gains, with a matrix, the radiance's Q, U and
V in the same cells (each referred to the meridian plane of its own
direction, Q = I_par - I_perp; U and V of light in the half of azimuth
folded onto the other change sign before they are added, so that the
mirror symmetry about the sun's plane does not cancel them), and `lu`'s
Q and U (looking straight down, referred to the plane of azimuth 0, the
sun's), with their batches and standard errors; with `None`, these are
None. The engine: `tools/polarised_mc.py`'s photons (a Stokes vector,
a reference axis, the matrix divided by its (1,1) element so the weight
is I), in `_simulate`'s loop, scattering angles drawn as now.

### Checks, set now

1. `polarisation=None`, and left out, give 1.36.4's results bit for
   bit (the existing tests and stored figures unchanged; a run compared
   field by field), drawing no random number more.
2. Pure water's matrix: its P11 over its integral equals
   `pure_water_vsf`'s shape over its integral to 1e-12 at every angle.
3. `ScatteringMatrix` refuses what cannot be a scattering matrix: an
   element above 1 in size, F22 < |F12|, F33^2 + F34^2 > 1, angles not
   increasing from 0 to 180, a missing source; and its elements are
   interpolated linearly in the angle.
4. Against an independent implementation: `tools/polarised_coupled.py`
   given a flat surface and an estimate of `lu` (the same collision
   estimator) at depths, posed the same problem (a Fournier-Forand
   phase function with Table S1a's ratios as the matrix; pure water;
   the sun at 30 and 60 degrees; two waters, one clear and one turbid),
   the package's `lu` I, Q and U agree within |x - t| <= 3 SE (both
   standard errors combined) + 1e-4 t in at least 95 percent of the
   values. The tool's copy of the problem is checked first against its
   own testbed results (section 148).
5. Symmetry: with the sun in the plane of azimuth 0, `lu`'s U is 0
   within 3 standard errors at every depth; with an overcast sky, Q and
   U of the radiance in each zenith ring vary with azimuth within their
   standard errors.
6. Recorded: the vector over the scalar I (Ed, Eu, Eo, lu, rrs) for
   those problems, the error of the scalar equation under water.

### Documents

DECISIONS; the docstrings (`monte_carlo_light_field`, the module,
`ScatteringMatrix`); the reference pages that list the public names and
their count; CHANGELOG; NEXT_STEPS. A minor release, 1.37.0: a new public
type and argument.

### Result

Differences from the plan: none in the checks; in the method, the
radiance cells carry batch arrays for Q, U and V (`batch_radiance_q`,
`_u`, `_v`) as `batch_radiance` does for I, which check 5 needs for its
standard errors; and a text given as `polarisation` is refused by the
package's common check on text before the type check is reached
(ValueError, not TypeError).

1. **Met.** With `polarisation=None` two problems (a clear water with no
   bottom and a turbid one over a bottom of albedo 0.3) give every field
   of 1.36.4's result bit for bit, the batches' radiance and `lu`
   included, against the package as it was at 0204537; the only
   difference is the new key `polarisation` in `inputs`. Left out, it
   is the same with a FutureWarning. The existing tests and stored
   figures are unchanged.
2. **Met.** Pure water's P11, normalised, equals `pure_water_vsf`'s
   shape, normalised, to 4.4e-16 at every 0.1 degree.
3. **Met.** `ScatteringMatrix` refuses a ratio above 1, F22 below |F12|,
   F33^2 + F34^2 above 1, angles not increasing or not from 0 to 180, a
   value missing for an angle, and a blank source; it interpolates
   linearly. Fresnel's matrices keep the flux to 6.7e-16 from either
   side.
4. **Met: 47 of 48 values agree** (I, Q and U of `lu` at 1, 2, 5 and
   10 m, a clear water, a = 0.05 and b = 0.2 per metre, and a turbid one,
   a = 0.3 and b = 2, the sun at 30 and 60 degrees, a Fournier-Forand
   with n = 1.10 and mu = 3.8 and Table S1a's ratios, ten batches of
   100 000 photons each; `examples/data/polarisation/package_vs_tool.csv`).
   The one that does not is I in the clear water with the sun at 60
   degrees at 10 m, 3.4 standard errors apart.
5. **Met.** With the sun in the plane of azimuth 0, `lu`'s U is within
   2.1 standard errors of 0 at every depth of check 4; with an overcast
   sky Q and U in each zenith ring vary with azimuth within 3.5 standard
   errors (the test's own run).
6. Recorded, from the same problems with the scalar equation (other
   seeds, so the ratios carry both runs' noise): the vector over the
   scalar `lu` 0.965 to 1.074, rrs 1.002 to 1.085, Ed 0.999 to 1.016, Eu
   0.997 to 1.025, Eo 0.995 to 1.017. The light looking straight down is
   linearly polarised by 0.007 to 0.167. The scalar equation misses the
   radiance straight up by up to 7 percent here, the irradiances by
   about 2 percent or less.

## 150. Polarisation under waves (1.37.1): the plan

Section 149 put polarisation into `monte_carlo_light_field` under a flat
surface and refused it with a wind. The user asked on 2026-12-02 to go
on with waves. Nothing new is chosen: the surface's model is the one the
scalar engine has (sections 139, 141 and 143: Cox and Munk's isotropic
slopes, a facet drawn facing the light, weighted by the share of the beam
it intercepts over the mean share; with `surface_facets="one"` light a
facet sends towards the surface again is taken as gone, with "all" it
meets further facets until it leaves), and each facet acts by Fresnel's
matrices in its own plane of incidence.

### The method

At each facet the Stokes vector is turned into the facet's plane of
incidence (e1 = s x d, s normal to that plane) and multiplied by the
reflection or the transmission matrix, as `tools/polarised_ocean.py` does
(section 147). The weight is I, so where the scalar engine multiplies by
Fresnel's reflectance for unpolarised light it multiplies by the
reflected share of this photon's own Stokes vector; where it draws a
branch with the reflectance as the probability ("all"), it draws with
that share. Entering from the air the light is unpolarised, so the
weights there are the scalar engine's. With `polarisation=None` nothing
changes.

### Checks, set now

1. `polarisation=None` with a wind, "one" and "all", gives 1.37.0's
   results bit for bit.
2. At every facet reflection and transmission keep the flux of the
   photon's Stokes vector (section 149's check, now through the engine's
   own facets: on 10 000 facets drawn for random directions from either
   side and random states, the two shares add to 1 within 1e-12).
3. Against an independent implementation: `tools/polarised_underwater.py`
   given the same wave model in its own code (facets drawn facing the
   light and weighted by their share over the mean share, computed there
   by numerical integration, not by the package's closed form; "one" and
   "all") and posed section 149's two waters and two suns with a wind of
   10 m/s, I, Q and U of `lu` at its four depths agree within 3 combined
   standard errors + 1e-4 of the value in at least 95 percent, for each
   of "one" and "all".
4. Symmetry: with the sun in the plane of azimuth 0, `lu`'s U is 0
   within 3 standard errors at every depth of check 3.
5. Recorded: what the waves change in Q and in the degree of
   polarisation looking straight down, against section 149's flat
   surface, and the vector over the scalar I under waves.

### Documents

DECISIONS; the docstrings (`monte_carlo_light_field`'s `polarisation`
and `wind`, the module); CHANGELOG; NEXT_STEPS. 1.37.1: the refusal
lifted, no new argument.

### Result

Differences from the plan: none in the method or the checks. Check 4 was
not met as set, by one value, and that value was run again.

1. **Met.** With `polarisation=None`, a wind of 8 m/s, "one" and "all",
   the sun at 30 degrees and an overcast sky, over a bottom, every field
   of the result is 1.37.0's bit for bit (against the package at
   5c165d8).
2. **Met.** On 10 000 of the engine's own facets for random directions
   from either side, wind 10 m/s, and random Stokes vectors, the
   reflected and transmitted shares add to 1 within 1e-12.
3. **Met: 47 of 48 values agree for "one" and 47 of 48 for "all"**
   (section 149's waters, suns and depths, a wind of 10 m/s;
   `examples/data/polarisation/package_vs_tool_waves.csv`). The two that
   do not: Q for "one" in the clear water with the sun at 60 degrees at
   5 m, 3.5 standard errors apart, and U for "all" in the turbid water
   with the sun at 60 degrees at 1 m, 4.2 apart.
4. **Not met as set: 31 of 32.** `lu`'s U is within 1.94 standard errors
   of 0 at every depth for "one", and for "all" at every depth but one:
   the turbid water, the sun at 60 degrees, 1 m, -1.32e-4 with a
   standard error of 2.3e-5, 5.8 standard errors (where its neighbours'
   standard errors are about 5e-5, so this batch set's spread was
   small). The same run made again with two other seeds gives U 0.7 and
   -0.6 standard errors from 0 there; the tool gives 1.6. It is taken as
   a fluctuation with an underestimated standard error, not as a broken
   symmetry, which would show at every depth and in both waters.
5. Recorded. Under waves of 10 m/s the light looking straight down is
   polarised by 0.009 to 0.181 ("one") and 0.009 to 0.178 ("all"), from
   0.006 ("one") or 0.004 ("all") less to 0.019 more than under section
   149's flat surface at the same depth. The vector over the scalar I (other seeds): `lu` 1.007 to
   1.094 ("one") and 0.999 to 1.120 ("all"), rrs 1.015 to 1.073 and
   1.012 to 1.063, Ed 1.000 to 1.017 and 0.998 to 1.014.

## 151. A published scattering matrix for the particles: Voss and Fry's (1984) measurements and Kokhanovsky's (2003) fit (1.38.0): the plan

Section 149 made the particles' scattering matrix a required argument and
shipped none. The user asked on 2026-12-02 for a published one with its
provenance; the user supplied Kokhanovsky (2003), which this session
could not download.

### The sources

- K. J. Voss and E. S. Fry (1984), "Measurement of the Mueller matrix
  for ocean water", Appl. Opt. 23, 4427-4439, doi:10.1364/AO.23.004427
  (the authors' copy on K. J. Voss's pages at the University of Miami,
  a scan with a text layer; not shipped). Table VI (p. 4439): the
  average non-zero elements over the ensemble of samples (Atlantic,
  Pacific, Gulf of Mexico; more than sixty in the Pacific and Atlantic
  average of their Fig. 1(a)), S12 = S21, S22 and S33 = S44 over S11,
  with standard deviations, at 10 to 155 degrees in steps of 5, at
  488 nm (an argon-ion laser, p. 4428). S34 and the off-diagonal blocks
  are near zero (Tables I to IV).
- A. A. Kokhanovsky (2003), "Parameterization of the Mueller matrix of
  oceanic waters", J. Geophys. Res. 108(C6), 3175,
  doi:10.1029/2001JC001222 (the user's copy, not shipped). Eqs. (7),
  (10) and (11), read from the page images (the text layer drops the
  minus signs): p12 = -p(90) sin^2 t / (1 + p(90) cos^2 t); p22 =
  [p(90)(1 + cos^2(t - t0)) + xi exp(-alpha t)] / [1 + p(90) cos^2(t -
  t0) + xi exp(-alpha t)]; p33 = p44 = [2 p(90) cos t + xi exp(-alpha
  t)] / [1 + p(90) cos^2 t + xi exp(-alpha t)]; p(90) = 0.66, t0 =
  0.25 rad, alpha = 4 per rad, xi = 25.6 (paragraphs 9 and 13); the
  other elements zero.

### What is a choice, and what is not

The measurements stop at 10 and 155 degrees and the package's matrix
runs from 0 to 180; Kokhanovsky's equations are defined over the whole
range, so his fit, not an extension of the package's own, fills the
gaps, and says so. **The matrix is the whole water's, not the
particles'.** Voss and Fry measured sea water, its molecules included;
`monte_carlo_light_field` adds pure water's matrix to the particles'.
Given as the particles' matrix, it counts pure water's polarisation in
twice, by as much as pure water's share of the scattering at each angle,
which is small where the particles dominate (turbid water, small angles)
and not small near 90 degrees in clear water. This is said in the
function's docstring and its `source`, and measured (check 4); it is
not corrected, since the samples' particle and water shares are not
published.

### The functions

- `voss1984_scattering_matrix()`: the measured table, a new result type
  `MeasuredScatteringMatrix` (angles, the three elements and their
  standard deviations, the wavelength, the source), not a
  `ScatteringMatrix`, since it does not cover 0 to 180 degrees.
- `kokhanovsky2003_scattering_matrix()`: a `ScatteringMatrix` from
  Kokhanovsky's equations every 0.1 degree, its `source` naming both
  papers and the caveat above.

### Checks, set now

1. The table as shipped (`jerlov/data/voss1984_mueller.csv`, 30 rows)
   is the text layer's, every row checked against the page image; the
   standard deviations are positive.
2. Kokhanovsky's equations against Table VI: the fit within one
   standard deviation of the measurement in at least 90 percent of the
   90 values, and his Fig. 6's description recorded against the table
   (errors "typically in the range [-5%, 5%]", larger where an element
   approaches zero): the share within 5 percent and the largest
   relative errors, with their angles.
3. The fit is a scattering matrix at every 0.1 degree: the package's
   `ScatteringMatrix` accepts it; the smallest p22 - |p12| and the
   largest p33^2 recorded; at 0 degrees it is near the identity (p22
   and p33 recorded) and at 180 degrees p33 near -p22 (recorded).
4. The double count: for section 149's two waters (a Fournier-Forand
   with n = 1.10 and mu = 3.8, pure water at 450 nm), the bulk p12 that
   single scattering by the package's pure water and these particles
   gives at 90 degrees, against the fit's -0.66; and a run of
   `monte_carlo_light_field` with the matrix, recorded (lu's Q / I).

### Documents

DECISIONS; DATA.md section 55 (the table's provenance and the caveat);
the data file; the docstrings; the reference pages (public names, now
three more); README and `.zenodo.json` (fifty-five entries); CHANGELOG;
NEXT_STEPS. 1.38.0: new public functions and a type.

### Result

Differences from the plan: none.

1. **Met.** Table VI, 30 rows (`jerlov/data/voss1984_mueller.csv`), was
   read from the page image (p. 4439); the 22 rows the text layer gives
   whole agree with it digit for digit, the other 8 (the text layer
   breaks them) are the image's. Every standard deviation is positive.
2. **Met: 89 of 90 values within one standard deviation** (the one
   outside is p12 at 155 degrees). 72 of the 90 are within 5 percent,
   as Kokhanovsky's Fig. 6 says (typically within 5 percent, more where
   an element approaches zero): the largest relative errors are p12 at
   10 degrees (-0.012 for -0.02, 39 percent), p33 at 95 degrees (-0.078
   for -0.05, 57 percent) and p22 at 60 degrees (0.801 for 0.85, 5.7
   percent).
3. **Met.** The package's `ScatteringMatrix` accepts the fit at every
   0.1 degree. The smallest p22 - |p12| is 0.023, at 93.2 degrees; the
   largest p33^2 is 0.975. At 0 degrees p22 = p33 = 0.988, near the
   identity; at 180 degrees p22 = 0.790 and p33 = -0.795, near -p22.
4. **Recorded.** At 90 degrees pure water is 16.7 percent of the
   scattering in section 149's clear water and 1.9 percent in its turbid
   one (the Fournier-Forand with n = 1.10 and mu = 3.8 above a 1 degree
   cut, pure water at 450 nm); with this matrix as the particles' the
   bulk p12 single scattering gives is -0.689 and -0.663, against the
   fit's -0.66: the double count makes clear water 4 percent too
   polarising at 90 degrees and turbid water 0.5 percent. With the sun at
   30 degrees `lu`'s Q / I is -0.037 and -0.032 at 1 and 5 m in the
   clear water and -0.030 and -0.016 in the turbid one (ten batches of
   50 000 photons; standard errors 0.002 to 0.005).

## 152. An example of polarisation under water (1.38.1): the plan

The user asked on 2026-12-02 for an example of `monte_carlo_light_field`
with `polarisation` (sections 149 to 151). The package does not change.

### The example

`examples/polarised_light.py`, for those who look at the polarisation of
underwater light (polarisation-sensitive animals and cameras, divers):

1. Looking horizontally at 5 m, the sun at 40 degrees, in a clear water
   and a turbid one: the degree of linear polarisation and the angle of
   its plane (from the vertical) by the azimuth one looks in, from
   towards the sun to away from it, from the radiance's cells (zenith
   80 to 100 degrees, azimuth every 30).
2. What the scalar equation misses there: the vector over the scalar
   Ed, Eu, `lu` and rrs, from runs with `polarisation=None` (other
   seeds).
3. The caveat of section 151 for these waters: pure water's share of the
   scattering at 90 degrees, and the bulk p12 there with Kokhanovsky's
   matrix given as the particles'.

The waters: a Fournier-Forand with n = 1.10 and mu = 3.8 above a 1 degree
cut, pure water at 480 nm and salinity 35, a = 0.03 and b = 0.10 per
metre (clear) and a = 0.3 and b = 2.0 (turbid), a flat surface,
Kokhanovsky's matrix, ten batches of 20 000 photons (about a minute).

### Checks, set now

1. The example runs as CI runs it (FutureWarning and ProvenanceWarning
   errors).
2. In the cells the degree of polarisation is at most 1; in the sun's
   plane (the cells of azimuth 0 to 30 and 150 to 180 are not wholly in
   it, so the check is on `lu`, which is) U is 0 within 3 standard
   errors.
3. Every figure the documents quote (CHANGELOG, `docs/examples.rst`,
   this section's result) is the example's output, checked by a test
   that runs it.

### Documents

The example; its test; `docs/examples.rst` and the README's list of
examples; CHANGELOG; NEXT_STEPS. 1.38.1.

### Result

Differences from the plan: none.

1. **Met.** The example runs under CI's filters in about 40 seconds.
2. **Met.** The degree of polarisation is at most 0.49 in any cell of
   the clear water and 0.19 in the turbid one; `lu`'s U is 0.5 and -1.3
   standard errors from 0.
3. **Met** (`tests/test_polarised_light.py`). The example's figures:
   looking horizontally at 5 m in the clear water the light is linearly
   polarised by 0.31 to 0.48, most looking 60 to 90 degrees from the
   sun, its plane 61 to 81 degrees from the vertical; in the turbid
   water by 0.12 to 0.18. The vector over the scalar result there: Ed
   1.000 and 0.999, Eu 1.025 and 1.012, the radiance straight up 1.047
   and 0.995, rrs 1.043 and 1.073. With Kokhanovsky's matrix as the
   particles' pure water is 23.4 percent of the scattering at 90 degrees
   in the clear water (1.5 in the turbid), and p12(90) of the water as
   computed is -0.701 (-0.663) against the matrix's -0.66.

## 153. Raman scattering in a Monte Carlo, first step: Mobley et al.'s (1993) problem 7 in tools (1.38.2): the plan

Section 131 computed question 7's Raman light with Marshall & Smith's
(1990) two-stream model, and found it lowers Kd at 700 nm by 0.59
percent over 0-10 m but by 17.7 percent over 0-20 m and 40.7 over 0-30
m. Whether that holds when the light is solved for, not modelled by two
streams, needs a radiative transfer with inelastic scattering; the notes
(NEXT_STEPS section 5) named Raman scattering as the one of HydroLight's
features that suits this package best. The user chose it on 2026-12-02,
to be tried in `tools/` first, as polarisation was (section 145), and
whether it enters the package decided after it is checked.

### The reference

Mobley et al. (1993), Appl. Opt. 32, 7484-7504, doi:10.1364/AO.32.007484
(not shipped; section 140), problem 7 (p. 7493, read from the page
image): pure sea water, excited at 417 nm, all Raman-scattered light
shifted to 486 nm; a flat surface, n = 1.340, a black sky, the sun at
60 degrees with 1 W m-2 nm-1 on a plane normal to it at 417 nm and none
at 486 nm; elastic scattering by the Rayleigh phase function, Eq. (3);
Raman scattering by Eq. (9),

    beta_Ram(psi) = 3/(16 pi) (1 + 3 rho)/(1 + 2 rho)
                    [1 + (1 - rho)/(1 + 3 rho) cos^2 psi],

rho = 0.17, and b_Ram = b_w; a_w(417) = 0.0156, b_w(417) = 0.0063,
a_w(486) = 0.0188, b_w(486) = 0.0032 per metre (Smith & Baker). As
Smith and Baker inferred a_w from irradiances, b_Ram is taken to be
within a_w, so c = a_w + b_w at each wavelength (Table 3's albedos 0.29
and 0.15 confirm it). Table 6 (p. 7497, read from the page image) gives
four Monte Carlo codes' Ed and Eu at 486 nm at 0, 50 and 100 m.

Two readings the paper leaves to the code, taken now: b_Ram is b_w at
the exciting wavelength, 0.0063 per metre, since that is where the
Raman scattering happens; and a photon keeps its weight when it is
shifted (no factor for the photon's energy, 417/486, or for the width of
the band, (417/486)^2), as "all light that is Raman scattered ... is
assumed to shift" and the appendix's source function (A4) has none.
Either other reading would move every value by 14 percent or more, which
the table's spread (0.1 to 1 percent except one entry) can tell.

### How

`tools/raman_mc.py`, written for this, numpy only, independent of the
package's engine: photons at 417 nm enter through the flat surface with
Fresnel's transmittance; at each collision (c = a + b) a Raman photon
of weight w b_Ram / c is started there at 486 nm, its direction drawn
from Eq. (9) about the incoming one, and the 417 nm photon goes on with
weight w b / c in a direction drawn from the Rayleigh phase function.
Light reaching the surface from below is split by Fresnel's reflectance
(total internal reflection included). The 486 nm photons are followed
the same way without further shifting (Raman scattering out of 486 nm
is within a_w(486)). Plane irradiances are tallied where a path crosses
0 (just below the surface), 50 and 100 m. Russian roulette below a
weight of 1e-4. Ten batches, a standard error from them.

### The measures, set now

1. **The excitation light, against the package's engine.** The tool's
   Ed and E0 at 417 nm at 50 and 100 m and the package's
   `monte_carlo._simulate` for the same water (Rayleigh, as in
   `tools/mobley1993_benchmark.py`): all four within three combined
   standard errors.
2. **Table 6.** For each of the six entries, with m and s the mean and
   sample standard deviation of the four codes, the tool's x agrees if
   |x - m| <= 2 s + 3 SE + 0.005 m (section 140's measure). The tool is
   said to reproduce problem 7 if at least 90 percent agree, so all six.
   Every entry is recorded.

### What would follow

If both are met, the next step (a version of its own) takes question 7's
case (pure water at 700 nm excited from 565.4 nm, Gregg & Carder's sun at
30 degrees) through the same tool to 10, 20 and 30 m and sets it beside
section 131's two-stream figures. If not, the cause is found first.

### Documents

`tools/raman_mc.py`; its output `examples/data/mobley1993/raman.csv`; a
test that re-reads the CSV and recomputes the count; DATA.md's section
53 notes problem 7 is now posed; CHANGELOG; NEXT_STEPS. The package does
not change: 1.38.2.

### Result

Differences from the plan: none. The run (`python tools/raman_mc.py`,
ten batches of 400,000 photons, about 75 seconds) wrote
`examples/data/mobley1993/raman.csv`.

1. **Met.** The 417 nm light agrees with the package's engine in all
   four: Ed at 50 and 100 m 0.9996 and 0.9989 of the engine's, E0 1.0009
   and 0.9985, each within three combined standard errors.
2. **Met: all six entries of Table 6 agree**, x over the four codes'
   mean: 1.017, 1.003, 1.007, 1.001, 1.002, 1.015 (Ed at 0, 50 and 100
   m, then Eu). Ed just below the surface is 0.998 of MC1, MC2 and MC5,
   which agree within 0.1 percent; MC3's is 7 percent lower, and the
   mean with it. Neither reading not taken would pass: with the photon's
   energy (417/486) or b_Ram at 486 nm, no entry agrees (a test checks
   both).

So a Monte Carlo that starts a shifted photon at each collision, as here,
reproduces the published Raman solutions. Next, as written above:
question 7's case to 10, 20 and 30 m beside section 131's two-stream
figures.

## 154. Raman scattering in a Monte Carlo, second step: question 7's case beside Marshall & Smith's two streams (1.38.3): the plan

Section 153's tool reproduced Mobley et al.'s (1993) problem 7. Question 7
(OPEN_QUESTIONS.md) says of section 131's result that Marshall & Smith's
two-stream model "is not checked against a radiative transfer code
here". The user asked on 2026-12-03 for this step: the same case, solved
by the Monte Carlo, beside the two-stream figures.

### The case, as section 131 posed it

Pure sea water, homogeneous and deep; the emitted wavelengths 600, 675
and 700 nm, each excited from 1/(1/l + 3.4e-4) nm (498.3, 549.0, 565.4);
a_w from Smith & Baker and from Pope & Fry (the package's tables); the
Raman coefficient b_r = 2.6e-4 per metre at every exciting wavelength,
and 35 percent higher as a variation; the ratio of Gregg & Carder's
irradiance below the surface at l' to that at l (the site's sky, sun 30
degrees), taken as a beam from the sun. The two-stream figures are those
of `examples/jerlov_kd_below_pure_water.py` (`raman_kd`), called from
the tool, not copied.

What the Monte Carlo adds, and the two-stream model leaves out: a sun at
30 degrees refracted through a flat surface (n = 1.34, Fresnel's
reflectance at both wavelengths), so the beam's path is longer than the
depth; pure water's scattering b = 2 b_b (the package's
`pure_water_backscattering` at 35, as the example's b_b) with the
phase function of `pure_water_vsf`'s shape (depolarisation ratio 0.09);
Raman light emitted by Eq. (9) of Mobley et al. with rho = 0.17 (the
two-stream model emits it evenly); internal reflection at the surface.
Raman scattering out of a wavelength is within a_w, as in section 153 (the
two-stream K = a + b_b has no separate Raman loss either).

### How

`tools/raman_mc.py` gains a second mode. The red light is absorbed too
strongly for photons drawn by c to reach 30 m (at 700 nm, c is 0.65 per
metre), so the paths are drawn by a collision rate sigma <= c and the
weight carries exp(-(c - sigma) s) between collisions; with sigma = c
nothing changes, and problem 7's CSV must come out byte for byte the
same. At the emitted wavelength sigma = b (each path then ends only by
roulette, or below 60 m, where nothing comes back to 30 m that the
weights would show); at the exciting one sigma = c. The Raman part of
Ed is tallied apart from the sun's own, so b_r 35 percent higher is the
same run scaled. Kd over 0-z is -ln(Ed(z)/Ed(0-))/z, with and without
the Raman part, each batch, at z = 10, 20 and 30 m; the reduction is 1
minus their ratio, as the example's is 1 minus Kd with Raman over its
own K.

### The measures, set now

1. **Problem 7 unchanged.** `examples/data/mobley1993/raman.csv` written
   again is byte for byte the same.
2. **Question 7's conclusion over 0-10 m.** In the Monte Carlo the Raman
   light lowers Kd over 0-10 m at 675 and 700 nm by under 1 percent in
   all eight cases (two absorptions, b_r and b_r + 35 percent): then
   section 131's conclusion, that Raman light cannot account for type
   I's deficits of 4.5 to 18.8 percent there, holds without the two
   streams. Otherwise it is withdrawn in OPEN_QUESTIONS.md.
3. **The two streams against the Monte Carlo.** For each of the 18 cases
   with b_r (two absorptions, three wavelengths, three depths), the
   two-stream reduction r2 and the Monte Carlo's r agree if |r - r2| <=
   0.2 r2 + 3 SE. The two-stream model is said to hold for this case if
   at least 90 percent agree (17 of 18). Every case is recorded, and
   where they differ the direction is said, not explained beyond what is
   computed.

### Documents

The tool's output `examples/data/raman_question7/runs.csv`; a test that
re-reads it and recomputes the measures and every quoted figure;
OPEN_QUESTIONS.md question 7 ("What was done", "What was found", "What
is not known") and its summary in `docs/open_questions.rst`; DATA.md
section 3's paragraph on question 7; CHANGELOG; NEXT_STEPS. The package
does not change: 1.38.3.

### Result

The run (`python tools/raman_mc.py --question7`, ten batches of 400,000
photons for each of the six cases, about two minutes) wrote
`examples/data/raman_question7/runs.csv`.

1. **Met.** Problem 7's CSV written again is byte for byte the same.
2. **Not met.** Over 0-10 m the Monte Carlo's Raman light lowers Kd at
   675 nm by 0.27 to 0.41 percent but at 700 nm by 1.01 to 1.46 percent
   (Pope & Fry's and Smith & Baker's absorption, b_r and b_r + 35
   percent): four of the eight cases are 1 percent or more. So, as set
   above, section 131's conclusion is withdrawn as it was stated ("at most
   0.59 percent", "cannot do it over 0-10 m") and question 7 now gives
   the Monte Carlo's figures. Computed, not a measure set beforehand: the
   largest of them, 1.46 percent, is below type I's smallest deficit
   there, 4.5 percent.
3. **Not met: 2 of the 18 cases agree.** The Monte Carlo's reduction is
   1.15 to 2.55 times the two-stream model's, larger in every case: at
   700 nm with Smith & Baker's absorption 1.09, 26.3 and 46.8 percent over
   0-10, 0-20 and 0-30 m against 0.44, 17.7 and 40.7; at 675 nm 0.27, 6.0
   and 26.7 against 0.13, 2.4 and 18.4; at 600 nm 0.14, 0.79 and 4.7
   against 0.07, 0.34 and 1.9. The two that agree are 700 nm over 0-30 m
   (1.15 and 1.16 times). Why the two streams give less is not computed
   here.

**A check found after the first run, not set beforehand.** As the Monte
Carlo's figures were about twice the two-stream ones, the Raman light's
Ed over the sun's was computed a third way (`q7_once` in the tool): the
light emitted by Eq. (9) where the refracted beam's scalar irradiance
excites it, reaching the depth unscattered, with no surface. The Monte
Carlo is 1.019 to 1.112 times it in every case, above it as it carries
what the check leaves out (the elastic scattering of both lights and the
surface's reflection of the Raman light going up). A first form of the
check with the Raman light emitted evenly gave 8 to 10 percent less at
675 and 700 nm; Eq. (9)'s weight towards the beam's direction accounts
for that.

**Differences from the plan.** The paths at the emitted wavelength are
not cut at 60 m: with sigma = b a path's first collision is mostly far
below, where the weight exp(-(c - sigma) s) is 0, so roulette ends it.
The site's second page quoted section 131's conclusion and is changed
with question 7; the example and its README, which print Marshall &
Smith's model's own figures, are not.

## 155. Why Marshall & Smith's two streams give about half the Monte Carlo's Raman effect (1.38.4): the plan

Section 154 found the Monte Carlo's Raman reduction of Kd 1.15 to 2.55
times the two-stream model's and did not say why. The user asked on
2026-12-03 for the difference to be taken apart, and for the examples'
README to say what the Monte Carlo gives beside the model's 0.59 percent.

### The steps, set now

Between the Monte Carlo and the two-stream model lie these differences,
each removed in turn by a computation in `tools/raman_mc.py`
(`q7_chain`), cumulative, each the step before with one thing changed:

- S0, the Monte Carlo (section 154's CSV).
- S1, `q7_once`: no elastic scattering of either light, no surface, the
  Raman light emitted by Mobley et al.'s Eq. (9) about the refracted beam
  (mu_w = 0.961) and reaching the depth unscattered (an exponential
  integral over directions); the sun's own light exp(-c z / mu_w).
- S2: the Raman light emitted evenly in all directions.
- S3: the beams as the model takes them (p. 74, "D ~ 1"): straight down,
  the exciting light's scalar irradiance equal to its plane irradiance
  and attenuated by K' = a' + b_b', the sun's by K = a + b_b.
- S4: the Raman light attenuated as the model's diffuse stream,
  exp(-a_r (z - z')) with a_r = 1.5 a (p. 74), instead of over its
  directions.
- S5: the source as the model writes it, Eq. (15a) (p. 74, read from the
  page image), mu_r b_r E0 / 2 with mu_r = 1/2 "the average cosine for
  the Raman scattering process", instead of b_r E0 / 2, the power an
  even emission sends into the lower hemisphere. (Integrating the
  transfer equation over the lower hemisphere gives the source of Ed
  without a cosine; whether the model's factor is meant otherwise is
  not said on the page.)
- S6, the two-stream model (the example's `raman_kd`), which differs from
  S5 only by the backscattering terms (G+-, K_r, and the Raman light
  scattered up and back, Eq. 20b).

For each step and each of section 154's 18 cases (b_r as measured), the
reduction 1 - Kd with Raman over Kd without, over 0-10, 0-20 and 0-30 m,
as section 154 took it.

### The measures, set now

1. **The chain closes.** S5 is within 3 percent (relative) of S6 in all
   18 cases; otherwise the chain is said to miss something, and what is
   left is recorded.
2. **Each step's share.** For every step, the factor by which it moves
   the reduction, across the 18 cases (least and greatest). The step
   that moves it most, by the median of its factors' distance from 1, is
   named as the main cause of the difference; if two are within 10
   percent of each other, both are named.

### Documents

`examples/data/raman_question7/chain.csv`; a test that re-reads it,
recomputes the measures and checks the quoted figures, and recomputes
the semi-analytic steps for two cases; OPEN_QUESTIONS.md question 7
("What is not known" loses or keeps the question as the result says);
DATA.md section 3, a sentence; `examples/README.md`, the sentence the
user asked for beside the 0.59 percent; CHANGELOG; NEXT_STEPS. If S5's
factor is the main cause, it is recorded as a reading of Eq. (15a), not
as a confirmed misprint, since the paper's derivation of mu_r is not
given. The package does not change: 1.38.4.

### Result

`python tools/raman_mc.py --question7-chain` (about 20 seconds) wrote
`examples/data/raman_question7/chain.csv`.

**Changed after the first run.** In the first run S3's change (the beams
straight down) was put at the wrong step, so S3 came out equal to S2 in
every case; the factor of exactly 1 showed it. It was fixed before
anything was recorded, and the run made again.

1. **Met: the chain closes.** S5 is within 0.03 percent of the two-stream
   model in all 18 cases (1.000007 to 1.000246 times): the
   backscattering terms of Eq. (20b) do not matter here.
2. **The main cause is S5, the factor mu_r = 1/2 that Eq. (15a) puts on
   the source.** Each step's factor on the reduction across the 18 cases,
   and the median of its distance from 1:
   - S0 to S1 (scattering and the surface left out): 0.910 to 0.997,
     0.018;
   - S1 to S2 (even emission for Eq. 9): 0.940 to 0.994, 0.053;
   - S2 to S3 (the beams straight down, E0 = Ed, K = a + b_b): 0.628 to
     0.923, 0.257;
   - S3 to S4 (the diffuse stream at 1.5 a): 1.034 to 1.358, 0.306;
   - S4 to S5 (mu_r = 1/2): 0.500 to 0.920, 0.473;
   - S5 to S6 (the backscattering terms): 1.000 to 1.000, 0.000.
   S5 halves the Raman light; its factor on the reduction is 0.500 where
   the Raman light is small and nearer 1 where it dominates and the
   logarithm saturates. S3 and S4 move the reduction in opposite
   directions and partly cancel. As the plan says, this is recorded as a
   reading of Eq. (15a): the page gives mu_r as "the average cosine for
   the Raman scattering process" without deriving it, and the transfer
   equation integrated over the lower hemisphere has no cosine on the
   source.

## 156. Raman scattering in the package: monte_carlo_raman_light_field (1.39.0): the plan

Sections 153 to 155 checked Raman scattering in `tools/raman_mc.py`
against Mobley et al.'s (1993) problem 7 and took open question 7's
case apart. On 2026-12-03 the user was shown three ways (leave it in
tools; add `raman=` to `monte_carlo_light_field`; a function of its own)
and chose a function of its own, after the literature on the Raman
coefficient was read. Adding it to `monte_carlo_light_field` would have
put a new required argument, and a FutureWarning, on every caller, and
needs a second water passed whole.

### What the literature gives (read from the papers)

- Bartlett, Voss, Sathyendranath and Vodacek (1998), Appl. Opt. 37,
  3324-3332, doi:10.1364/AO.37.003324 (the authors' copy at the
  University of Miami; not shipped): b_r at 488 nm (2.7 +- 0.2)e-4 per
  metre (Table 2, p. 3329); in units of energy b_r varies as the
  exciting wavelength to the power -5.5 +- 0.4 (photons: -5.3 +- 0.3)
  (abstract and p. 3330); seawater and pure water do not differ
  significantly. Their Table 2 takes water's depolarisation ratio 0.17
  from Marshall & Smith.
- Desiderio (2000), Appl. Opt. 39, 1893-1894, doi:10.1364/AO.39.001893
  (the user's copy; not shipped): b_r at 488 nm 2.4e-4 per metre after
  two corrections to Bartlett et al.'s; b_r is in units of energy, and
  where quanta are counted b_r,q = (nu_0 / nu_s) b_r (Eq. 3); the
  attenuation of the exciting light is c = a + b + b_r,q (Eq. 4).
- Marshall & Smith (1990), p. 72: b_r 2.6e-4 per metre at 488 nm;
  water's depolarisation ratio 0.17, from their refs. 26 to 28.
- Porto (1966), J. Opt. Soc. Am. 56, 1585-1589, doi:10.1364/JOSA.56.001585
  (the user's copy; not shipped), which Mobley et al. (1993) cite for
  Eq. (9): the angular dependence for a line of depolarisation ratio
  rho, 1 + (1 - rho)/(1 + 3 rho) cos^2. Water is not among its liquids;
  its 0.17 is nitrobenzene's 1347 per cm line (p. 1588). So the form is
  Porto's and water's 0.17 is Marshall & Smith's references'.

The three values at 488 nm span 2.4 to 2.7e-4 (12 percent); whether a
given absorption already counts the Raman loss depends on how it was
measured (Mobley et al. take Smith & Baker's to include it). Neither is
fixed by a water type, so both stay with the caller.

### The scope, amended

Section 138's "out still" list loses Raman scattering, on its terms;
fluorescence stays out. Every choice is a required argument with no
default.

### The function

`monte_carlo_raman_light_field(a, b, wavelength_nm, /, *, ...)`, the
light at ``wavelength_nm`` from the sun's own light there and from Raman
scattering of light at a shorter ``excitation_nm``:

- the water at ``wavelength_nm``, as `monte_carlo_light_field` takes it
  (`pure_water_b`, `salinity_psu`, `phase_function`,
  `station_salinity_psu`, `cut_deg`), and at the exciting wavelength
  `excitation_nm`, `excitation_a`, `excitation_b`,
  `excitation_pure_water_b` (the same particles' phase function);
- `excitation_ratio`: the planar irradiance just above the surface at
  ``excitation_nm`` over that at ``wavelength_nm``, from the sun or sky
  the caller chooses (the shift sets no band width: all of the exciting
  light's band goes to one band at ``wavelength_nm``, as in Mobley et
  al.'s problem 7 and Marshall & Smith; said in `left_out`);
- `raman_b`: b_r at ``excitation_nm``, 1/m, in units of energy, from the
  caller (the docstring lists the three values above and Bartlett et
  al.'s exponent);
- `raman_depolarisation`: rho in Eq. (9);
- `raman_units`: "energy" or "quanta"; with "quanta" the Raman light is
  b_r,q = (nu_0 / nu_s) b_r = (wavelength_nm / excitation_nm) b_r
  (Desiderio's Eq. 3);
- `raman_in_absorption`: True if ``excitation_a`` already counts the
  Raman loss; False adds b_r,q to the exciting light's absorption
  (Desiderio's Eq. 4);
- the surface, the bottom, the depths, the cells, photons, batches and
  seed, as `monte_carlo_light_field` takes them, all required (no
  FutureWarning: a new function has no older calls).
Refused for now: `polarisation` (not an argument; the Raman light is
taken as unpolarised and said so).

The engine: `_simulate` gains (a) `start`, photons started in the water
at given depths, directions and weights instead of at the surface, and
(b) `emit`, which at each collision records a Raman photon (its depth,
a direction drawn from Eq. (9) about the photon's own by a separate
random generator, and its weight times b_emit / c); and it returns the
light arriving at the surface from below and going down from it, which
it adds up without drawing a random number. With neither, nothing
changes. Per batch k: the sun's light at ``wavelength_nm`` exactly as
`monte_carlo_light_field` with seed + k; the exciting light with seed
(seed + k, 1); the Raman photons, started at their birth weights over
b_emit / c (a constant, put back on every tally, so that "energy" and
"quanta" differ only by that constant), with seed (seed + k, 2).

The result, `MonteCarloRamanLightField`: `sun`, the
`MonteCarloLightField` of the sun's own light; the Raman light's Ed, Eu,
Eo, `lu` and radiance with batches and standard errors; the total's Ed
and Kd with standard errors, and rrs; `inputs`; `left_out`.

### Checks, set now

1. `sun` is bit for bit `monte_carlo_light_field` with the same
   arguments and `polarisation=None`.
2. Problem 7, through the engine (Rayleigh phase functions as in
   `tools/mobley1993_benchmark.py`; b_Ram = b_w(417), in absorption,
   energy, rho = 0.17): all six of Table 6's entries by section 140's
   measure, the 0 m entries from the light arriving at and going down
   from the surface.
3. Question 7's case through the public function (pure water, flat, sun
   30 degrees, Smith & Baker, b_r 2.6e-4): the reduction of Kd over 0-10
   m at 600, 675 and 700 nm within three combined standard errors of
   section 154's run. (The engine draws paths by c, so the sun's own red
   light reaches 20 and 30 m too rarely to compare there; this is said in
   the docstring.)
4. "quanta" gives the Raman light exactly (wavelength_nm / excitation_nm)
   times "energy" (to 1e-12); `raman_in_absorption=False` lowers the
   Raman light at the deepest depth.
5. Every refusal: each required argument missing, NaN, a bool, text, out
   of range; `excitation_nm` not below ``wavelength_nm``; the public
   input tests (`CALLS`).

### Documents

API page, `docs/choosing.rst`, the Monte Carlo topic page if it lists
what is out; DATA.md a new section (the three values of b_r and the
depolarisation ratio's source; a note, not a defect); README and
`.zenodo.json` (public names 154 to 156, DATA sections 55 to 56);
CHANGELOG; NEXT_STEPS. A new public function: 1.39.0.

### Result

`python tools/raman_package_check.py examples/data/raman_package`
(about 75 seconds) wrote `problem7.csv` and `question7.csv`.

1. **Met.** `sun` is bit for bit `monte_carlo_light_field` (a test, with
   waves and every facet). The engine's new tallies draw no random number,
   and `monte_carlo_light_field`'s results with and without the change
   were compared and are the same.
2. **Met: all six entries of Table 6 agree**, x over the four codes'
   mean: 1.020, 1.001, 1.000, 1.002, 1.003, 1.011 (Ed at 0, 50 and 100 m,
   then Eu; ten batches of 200,000 photons).
3. **Met.** The reduction of Kd over 0-10 m, percent, the public function
   against section 154's run: 0.14 against 0.14; 0.27 against 0.27; 1.14
   against 1.09 (600, 675, 700 nm), each within three combined standard
   errors.
4. **Met, one part changed.** "quanta" is "energy" times
   wavelength_nm / excitation_nm to 1e-12. With b_r as measured, adding
   it to the exciting light's absorption lowers the Raman light at 10 m
   by about 0.3 percent, inside the noise of a test-sized run (a first
   run with three batches showed it 0.8 percent higher, 4 of its standard
   errors, which three batches do not estimate well); the test takes b_r
   = 0.05 per metre, where the direction is clear.
5. **Met.** Each argument missing, NaN, out of range, text or a bool is
   refused; `excitation_nm` at or above `wavelength_nm` is refused; the
   function is in `tests/test_public_inputs.py`'s CALLS.

**Differences from the plan.** The result also gives each batch's Ed just
below the surface of the sun's and the Raman light
(`sun_batch_ed_surface`, `raman_batch_ed_surface`), needed for check 3's
Kd from the surface, and the exciting light as `excitation`. Bools and
text where a number is meant are refused with the package's ValueError
(section 126), not a TypeError. The refactoring of
`monte_carlo_light_field` (its checks and the assembly of its result,
now shared) changes nothing it returns.

## 157. A correction to 1.39.0: the Raman light's radiance straight up (1.39.1): the plan

While planning polarisation for `monte_carlo_raman_light_field`
(2026-12-03), a fault in 1.39.0 was found. `lu`, the radiance travelling
straight up, is a collision estimator (section 144): each scattering
adds the light it sends straight up, attenuated to the depth. The Raman
light's `lu` (`raman_lu`) and its part of `rrs` were fed only by the
Raman photons' elastic scatterings after their birth, not by the Raman
scattering that makes them. In clear red water nearly all the Raman
light going up is from that first scattering, so they came out far too
small: at 700 nm (a = 0.65, sun 30 degrees, 2 m) `raman_lu` was 7.7e-8
against 4.0e-5 for the Raman radiance in the cell from 170 to 180
degrees. Ed, Eu, Eo and the radiance in cells count paths and crossings
and are not affected; neither is `sun`, nor anything of
`monte_carlo_light_field`.

### The correction

At each Raman birth in the exciting light's run, the light it sends
straight up is added: the exciting photon's weight times Eq. (9) per
steradian at the angle between its direction and straight up, attenuated
to the surface (for `rrs`) and to each depth above (for `lu`) by the
emitted wavelength's c less the particles' straight-on share (as section
138's `c_sight`), and scaled as the Raman light is. The Raman photons'
own runs keep feeding the estimator from their elastic scatterings.

### Checks, set now

1. The Raman `lu` agrees with the Raman radiance in the cell nearest
   straight up (zenith 175 to 180 degrees of travel, one azimuth cell),
   within 5 percent plus three combined standard errors, at 2 and 5 m,
   for open question 7's three waters (pure water, 600, 675, 700 nm,
   Smith & Baker): six entries, all.
2. Everything else the function returns is the same as 1.39.0's bit for
   bit with the same arguments (the new tallies draw no random number).
3. A test that a Raman birth's estimate uses the emitted wavelength's
   attenuation: with the exciting light's absorption raised and nothing
   else changed, the ratio of `raman_lu` at 5 m to 2 m stays within
   noise of the emitted light's own attenuation pattern (not set; just
   recorded if it fails).

### Documents

CHANGELOG (**Fixed.**, saying which fields were wrong and by how much in
this case); DATA.md is not involved; the docstring. A value correction:
1.39.1.

### Result

`python tools/raman_package_check.py examples/data/raman_package lu.csv`
(about 25 seconds) wrote `lu.csv`.

1. **Met: all six agree.** The Raman `lu` over the Raman radiance in the
   cell from 175 to 180 degrees: 0.941, 0.972, 0.997, 1.053, 0.992,
   1.106 (600, 675, 700 nm, each at 2 and 5 m; ten batches of 100,000
   photons). The cell's standard errors are 3 to 9 percent, the
   estimator's 0.2 to 0.3.
2. **Met.** With the same arguments everything but `raman_lu` and `rrs`
   is the same as 1.39.0's bit for bit (every field of `as_dict` but
   those compared, with waves and every facet).
3. Not run: it was written as no measure, and checks 1 and 2 settle the
   correction.

In the case that found it (700 nm, a = 0.65, sun 30 degrees, 2 m)
1.39.0's `raman_lu` was 7.7e-8 and is now about 4.1e-5 per unit
irradiance, so 1.39.0's Raman `lu` and `rrs` should not be used.

## 158. Raman scattering with polarisation (1.40.0): the plan

1.39 carries the Raman light as a scalar. On 2026-12-03 the user asked
for polarisation with it, chose to add `polarisation` to
`monte_carlo_raman_light_field` (leaving it out: None with a
FutureWarning, added to the list for 2.0.0), and provided the two papers
below.

### The Raman scattering matrix (read from the papers)

Kattawar & Xu (1994), "Detecting Raman scattering in the ocean by use of
polarimetry", Proc. SPIE 2258, doi:10.1117/12.190066, Eq. (1), derive the
reduced Mueller matrix of Raman scattering; Zhai, Hu, Winker, Franz &
Boss (2015), Opt. Express 23, 23582-23596, doi:10.1364/OE.23.023582, Eq.
(21), use the same, citing them (both the user's copies; not shipped).
With c = cos(Theta) and D = (1 + c^2) + (3 - c^2) rho: m12 = m21 = (1 -
rho)(c^2 - 1)/D, m22 = (1 - rho)(c^2 + 1)/D, m33 = 2(1 - rho)c/D, m44 =
2(1 - 3 rho)c/D, the rest 0; rho is "the depolarization ratio for
incoming linearly polarized light which is polarized perpendicular to the
scattering plane" (Kattawar & Xu), 0.17 for Raman scattering in the
ocean. Its (1,1) element is Eq. (9) of Mobley et al. (1993) (Zhai et al.'s
Eq. 20).

Computed while planning: the package's pure water matrix,
`polarisation.water_ratios(theta, delta)` (Hansen and Travis's form,
section 149), with delta = 2 rho / (1 + rho) equals this matrix in all
five ratios to 2e-16 over 0 to 180 degrees, and its (1,1) shape equals
Eq. (9). (Kattawar & Xu's rho for water's elastic scattering, 0.047,
gives delta 0.0898, the package's 0.09.) So the Raman matrix is
`water_ratios(theta, 2 rho / (1 + rho))` with the `raman_depolarisation`
the function already takes; no new choice.

Zhai et al.'s results are figures of a coupled atmosphere and ocean with
a bio-optical model and four Raman bands; their inputs do not pin down a
case this function can pose, so they are not a reference here. Both
papers report that Raman scattering lowers the degree of linear
polarisation in the water; that is recorded below as what is seen, not
as a check.

### The function

`monte_carlo_raman_light_field(..., polarisation=...)`: None, the scalar
equation as 1.39; or the particles' `ScatteringMatrix`, used at both
wavelengths (no water type fixes how it changes between them; said in
`left_out`), for the vector equation at both. At each Raman birth the
exciting photon's Stokes vector is turned into the scattering plane and
multiplied by the Raman matrix over its (1,1) element, the weight by
that factor, as an elastic scattering is (section 149); the light each
birth sends straight up (section 157) carries its Q and U too. The
result adds the Raman light's radiance Q, U and V in the cells and
`lu`'s Q and U, with batches and standard errors; `sun` and
`excitation` carry theirs as `MonteCarloLightField` does.

### Checks, set now

1. `polarisation=None`, and left out (with the FutureWarning), give
   1.39.1's results bit for bit.
2. With a matrix, `sun` is bit for bit `monte_carlo_light_field` with
   the same matrix.
3. **Single scattering, against a closed form.** With almost no elastic
   scattering at either wavelength (b = 1e-6 per metre, all pure water),
   flat surface, sun 30 and 60 degrees: the Raman light travelling
   straight up at 2 and 5 m is all from the refracted beam's first Raman
   scattering, in the sun's plane, so U = 0 and Q/I = (m12 + m22 q_t) /
   (1 + m12 q_t) at cos(Theta) = -mu_w, with q_t the transmitted beam's
   Q/I from Fresnel's amplitudes, written here from the equations, not
   the package's code. `lu_q / lu` within 0.002 of it, and `lu_u / lu`
   within 0.002 of 0, at both depths and both suns (8 entries).
4. **An independent implementation.** `tools/polarised_raman.py`, built
   from the parts of `tools/polarised_coupled.py`,
   `tools/polarised_ocean.py` and `tools/polarised_mc.py` that sections
   145 to 148 checked, carries Stokes vectors through both wavelengths in
   its own code, its Raman matrix written from Kattawar & Xu's Eq. (1)
   (not from `water_ratios`). Two waters and two suns, the Raman light's
   I, Q and U looking straight down at 1, 2, 5 and 10 m: 48 entries; an
   entry agrees if |x - y| <= 3 combined SE + 0.002 |I|; at least 90
   percent (44) must.
5. Every refusal: `polarisation` not None or a `ScatteringMatrix`; the
   public input tests.

### Documents

The docstring; CHANGELOG; `docs/topics/depth_and_light.rst`; NEXT_STEPS's
list for 2.0.0 gains `monte_carlo_raman_light_field`'s `polarisation`;
`tools/polarised_raman.py` and its CSV in `examples/data/raman_package/`.
A new argument: 1.40.0.

### Result (1.40.0)

1. `polarisation=None`, and left out (with the FutureWarning), give
   1.39.1's results bit for bit; only the new keys (all None) are added.
2. With Table S1a's matrix, `sun` is bit for bit `monte_carlo_light_field`
   with the same matrix.
3. Single scattering (`tools/raman_package_check.py`, `single.csv`): the
   closed form gives Q/I = -0.045028 for the sun at 30 degrees and
   -0.135502 at 60; the package gives -0.045028 and -0.135501 at both 2
   and 5 m, and U/I = 0. All 8 entries within 0.002 (within 1e-6).
4. The independent implementation (`tools/polarised_raman.py`,
   `polarised.csv`): 48 of the 48 entries agree. The largest gaps are in
   Q and U where they are near zero (turbid water at 10 m), all inside
   three standard errors.
5. Every refusal and the public input tests pass.

What is seen, not a check: the Raman light straight up is less polarised
than the sun's own light at the same depth, as both papers report. -Q/I
is 0.034 against 0.079 (clear water, sun 30 degrees, 1 m) and 0.097
against 0.222 (sun 60 degrees). Both fall with depth, and the Raman
light's is below the sun's in all 16 rows of `polarised.csv`.

The independent tool takes about 30 minutes per case in clear water and
75 in turbid; the package's part of a case holds up to about 6 GB, so the
tool runs at most two cases at once (`--case` runs one, `--merge` joins
them).

## 159. The Ocean Optics Web Book's HydroLight runs (1.40.1): the plan

NEXT_STEPS's list of published HydroLight results to check against has
Mobley et al. (1993) done (section 140) and the Ocean Optics Web Book's
runs second. The user chose this on 2026-12-04. The package does not
change: a tool, `tools/webbook_check.py`, and its CSVs in
`examples/data/webbook/`.

### The source and what in it can be used

C. D. Mobley, Ocean Optics Web Book, https://www.oceanopticsbook.info,
read 2026-12-04; each page says its contents are under the Creative
Commons Attribution licence (2.0). Mobley wrote HydroLight. Pages with
HydroLight runs were read for inputs stated in full and results given as
numbers:

- "K functions" (inherent-and-apparent-optical-properties/k-functions,
  updated 2021-04-05): homogeneous, infinitely deep water with a = 0.2,
  b = 0.8 per metre ("highly scattering") and a = 0.8, b = 0.2 ("highly
  absorbing"), the "average-particle" (Petzold) phase function, a clear
  sky, the sun at 40 degrees over a flat surface; K_inf = 0.3082 and
  0.8681 per metre; "Kd is within 0.2% of K_inf by 30 m depth". K_inf
  depends only on the IOPs, so the sky model and the wavelength the page
  does not state do not matter for it. Used.
- "Energy Conservation" (radiative-transfer-theory/level-2/
  energy-conservation, 2021-05-05), Table 2: a = 0.1, b = 0, the sun at
  60 degrees in a black sky, a flat surface, n = 1.34, Ed = 1 in air:
  Eu in air 0.063209, Eou in air 0.12690, Ed just below 0.93693, Eod
  just below 1.2277. Used.
- Not used, and why: the same page's Table 1 and "Gershun's Law" (a =
  0.1, b = 0.4, the average-particle phase function, sun 60 degrees, wind
  5 m/s: the irradiances depend on HydroLight's clear-sky model, which
  the page does not give); its Tables 3 and 4 ("heavily overcast", not
  given); "The Asymptotic Radiance Distribution" (a and b from the Case 1
  model, the phase function not named); "The Single-Scattering
  Approximation" and "The Quasi-Single-Scattering Approximation" (only
  the albedo given, results as figures); "Reflectances" (the Case 1
  model, figures).

The average-particle phase function is taken as Mobley et al.'s (1993)
Table 2, as section 140 read it (`tools/mobley1993_benchmark.py`), for
all of b, as their problem 2 did; the page does not say whether
HydroLight's run split b into water and particles. Normalised as section
140 prescribes, its backscattering fraction is 0.01782; the value usually
quoted for it is 0.0183.

### Computed while planning

The package's engine (`_simulate`, as section 140's tool calls it), sun
40 degrees, flat, 10 batches of 500,000 photons: in the highly scattering
water Kd over each 5 m from 5 to 50 m is 0.3025 to 0.3057 (standard
errors 0.0001 to 0.0024), flat with depth; 1.0 to 1.8 percent below the
page's 0.3082, by about 10 standard errors from 20 to 40 m. In the highly
absorbing water the direct beam still dominates where photons remain
(Kd 0.93 to 0.96 from 2 to 10 m), and beyond about 12 m too few are left,
so the Monte Carlo cannot reach K_inf there.

So K_inf was also computed without photons: the asymptotic radiance
L(mu) e^(-K z) solves (c - b P W) L = K mu L, with P the azimuth-averaged
phase function on N Gauss points in mu and K_inf the smallest positive
eigenvalue. The forward peak is too narrow for any N tried (100 to 800
points: 0.269 to 0.294, not converging), so scattering by less than an
angle theta_c is taken as going straight on (b reduced by its share):
theta_c = 10, 5, 3, 2 degrees give 0.3006, 0.3024, 0.3027, 0.3029 (N =
400) in the scattering water and 0.8573, 0.8607, 0.8613, 0.8616 in the
absorbing one, rising by less as theta_c falls. Both agree with the Monte
Carlo's plateau and differ from the page by +1.5 and +0.7 percent. With
the backscattering fraction raised to 0.0183 (the phase function beyond
theta_c scaled up, the straight-on part down) they are 0.3048 and 0.8628
(theta_c = 2): the gap shrinks to 1.1 and 0.6 percent. What is left may
be HydroLight's quads (10 by 15 degrees by default, the Web Book's
"HydroLight" page), which average the phase function over each; that is
not checked here.

The surface: Fresnel's reflectance at 60 degrees for n = 1.34 is
0.061005, and 1 minus it is 0.938995; HydroLight's Eu in air, 0.063209,
is 3.6 percent above it. Fresnel's reflectance averaged over solid angle
from 55 to 65 degrees (the quad around 60 that HydroLight spreads the sun
over) is 0.063214, within 0.01 percent of it.

### Checks, set now

1. The eigenvalue K_inf (`tools/webbook_check.py`, with the 1993 Table 2
   phase function as normalised) converges: from theta_c = 3 to 2 degrees
   and from N = 200 to 400 it changes by less than 0.3 percent; the value
   reported is theta_c = 2, N = 400.
2. **The Monte Carlo against it.** In the highly scattering water (sun
   40, flat, 10 batches of 500,000 photons, seed 159), Kd over 20-25,
   25-30, 30-35 and 35-40 m: each within 3 standard errors plus 0.5
   percent of check 1's K_inf (4 entries; all must).
3. **Against the page.** K_inf for both waters, from check 1, beside
   0.3082 and 0.8681; and with backscattering 0.0183. Reported as ratios,
   with no pass mark: the gaps above are the result, recorded in
   OPEN_QUESTIONS.md if they hold.
4. **The surface.** The engine with b = 0, a = 0.1, sun 60 degrees, flat,
   n = 1.34 (2 batches): Ed just below over Ed in air equals Fresnel's
   0.938995 to 1e-6 (the beam is not scattered, so the Monte Carlo has no
   noise here) and Eu in air its 0.061005. Fresnel averaged over 55 to 65
   degrees reproduces the page's Eu in air within 0.1 percent and Ed just
   below within 0.05 percent.

### Documents

DECISIONS (this section and its result), the tool and CSVs, CHANGELOG
1.40.1, OPEN_QUESTIONS.md (the K_inf gap, if it holds) and docs, and
NEXT_STEPS's list (the Web Book: done for what can be used). Tests read
the CSVs as section 140's do.

This version's author is Claude: the user's standing instruction of
2026-11-28 that an occasional version be Claude's (the last was 1.35.0).

### Result (1.40.1)

`tools/webbook_check.py`, `examples/data/webbook/` (`kinf.csv`,
`mc_kd.csv`, `surface.csv`).

1. The eigenvalue converges: from theta_c = 3 to 2 degrees (N = 400) it
   changes by 0.08 percent in the scattering water and 0.03 in the
   absorbing one, from N = 200 to 400 (theta_c = 2) by 0.08 and 0.02.
   Reported (theta_c = 2, N = 400): K_inf = 0.30292 and 0.86155 per metre.
   The tool integrates Table 2 by the trapezoid rule and gets a
   backscattering fraction of 0.01784 (0.01782 above was a coarser sum).
2. The Monte Carlo against it: Kd over 20-25, 25-30, 30-35 and 35-40 m is
   0.30391, 0.30338, 0.30202 and 0.30426 (standard errors 0.00038 to
   0.00098), 1.0033, 1.0015, 0.9970 and 1.0044 times K_inf: all 4 within
   3 standard errors plus 0.5 percent. (Not checked: at 10-15 m, 1.0077,
   outside it; Kd there is still settling, as the page's own figure
   shows.)
3. Against the page: K_inf is 0.9829 and 0.9925 times 0.3082 and 0.8681;
   with the backscattering fraction 0.0183, 0.30469 and 0.86270, 0.9886
   and 0.9938 times. The Monte Carlo's Kd from 20 to 40 m is 0.980 to
   0.987 times 0.3082. So the gap holds: from the same IOPs jerlov's
   K_inf is 1.7 percent below the page's in the scattering water and 0.8
   percent in the absorbing one, two independent methods agreeing; the
   backscattering fraction explains about a third of it. Recorded in
   OPEN_QUESTIONS.md, question 4.
4. The surface: the engine's light just below is 0.938995146 of Ed in air
   and the reflected 0.061004855, Fresnel's at 60 degrees to 1e-9. Fresnel
   averaged over solid angle from 55 to 65 degrees gives Eu in air
   0.063214 (1.00008 times the page's) and Ed just below 0.936786
   (0.99985 times). Seen too, not a check: dividing by the quads' mean
   cosines (0.49810 for 55 to 65 degrees in air, 0.76313 for 35 to 45 in
   water, where the refracted 40.26 degrees lies) gives Eou in air
   0.126912 and Eod just below 1.227558, 1.00009 and 0.99988 times the
   page's. HydroLight's surface values are Fresnel's averaged over the
   quad the sun is put in; jerlov's sun is a point, 3.6 percent less
   reflected at 60 degrees.

## 160. The Web Book's K_inf on HydroLight's own quads (1.40.2): the plan

Section 159 left open why the Web Book's K_inf is 1.7 and 0.8 percent
above what jerlov makes of the same IOPs: HydroLight's quads, or its
version of the average-particle phase function. Both can be posed
without HydroLight, so this version poses them. The package does not
change; `tools/webbook_check.py` gains a part.

### The method

The asymptotic radiance is taken as uniform within each band of zenith
angle (the azimuth does not matter for it), as HydroLight takes the
radiance uniform within each quad. Integrating the transfer equation over
band u gives (c - b P) L = K mu_u L, with mu_u the band's mean cosine
(over solid angle) and P[u, v] the share of light scattered from band v,
uniform over it, that goes into band u. P is computed without a grid in
azimuth: for an incoming mu' and a scattering angle Theta the outgoing mu
is mu' cos Theta + sin' sin Theta cos phi with phi uniform, so the share
with mu above t is arccos((t - mu' cos Theta) / (sin' sin Theta)) / pi,
exactly; it is summed over Theta with the phase function's weights and
over mu' within band v by Gauss-Legendre. The forward peak needs no
theta_c: scattering by a small angle simply stays in the band.

HydroLight's quads: the Web Book's "HydroLight" page gives M = 20, N =
24, "about 10 degrees in theta and 15 in phi"; the bands are taken as 0
to 5 (the cap), 5 to 15, ..., 75 to 85 and 85 to 90 degrees in each
hemisphere. Section 159 found the page's surface values to be Fresnel's
averaged over 55 to 65 degrees in air and 35 to 45 in water, which these
bands contain.

The phase functions: Mobley et al.'s (1993) Table 2 as in section 159;
and the Web Book's average-particle function, as section 136 rebuilt it
from the package's three NUC stations (`tools/shallow_rrs_mc.py`,
`average_particle_table`; within 0.43 percent of the Web Book's file),
log-log between its angles and its power law below 0.1 degree, its
backscattering fraction 0.0182.

### Computed while planning

Table 2, 1-degree bands: 0.30295 and 0.86171 per metre (the scattering and
absorbing waters), section 159's eigenvalue 0.30292 and 0.86155. On
HydroLight's quads: 0.30773 and 0.86832. The average-particle function on
HydroLight's quads: 0.30849 and 0.86832, 1.0009 and 1.0003 times the
page's 0.3082 and 0.8681; on 1-degree bands, 0.30374 and 0.86168.

### Checks, set now

1. The band method on 1-degree bands, with Table 2, gives section 159's
   K_inf (`kinf.csv`, theta_c = 2, N = 400) within 0.1 percent, in both
   waters: two discretisations of the same equation agree.
2. It converges in its own Gauss points: doubling them changes K_inf by
   less than 0.05 percent on HydroLight's quads and on 1-degree bands.
3. **The page.** With the average-particle function on HydroLight's
   quads, K_inf within 0.3 percent of 0.3082 and of 0.8681.
4. Reported, not a check: the ratio of K_inf on HydroLight's quads to
   that on 1-degree bands, for both phase functions, as the share of
   section 159's gap that is the quads; and the average-particle function
   against Table 2 on 1-degree bands, as the share that is the phase
   function.

If 3 holds, OPEN_QUESTIONS.md question 4 records the Web Book's gap as
explained, CHANGELOG 1.40.2, and NEXT_STEPS. The author is the default,
T. Ishibashi.

### Result (1.40.2)

`examples/data/webbook/bands.csv`.

1. On 1-degree bands with Table 2 the band method gives 0.30295 and
   0.86171, 1.0001 and 1.0002 times section 159's eigenvalue: within 0.1
   percent.
2. Doubling the Gauss points (60 to 120 on HydroLight's quads, 12 to 24 on
   1-degree bands) changes no K_inf in its fifth decimal.
3. The average-particle function on HydroLight's quads gives 0.30849 and
   0.86832, 1.0009 and 1.0003 times the page's 0.3082 and 0.8681: within
   0.3 percent. The page's K_inf is reproduced.
4. HydroLight's quads raise K_inf over 1-degree bands by a factor of
   1.0158 and 1.0077 with Table 2, 1.0156 and 1.0077 with the
   average-particle function; that function raises it over Table 2 by
   1.0026 and 1.0000 on 1-degree bands. So of section 159's gap (jerlov's
   K_inf 1.7 and 0.8 percent below the page's), the quads make 1.6 and 0.8
   percent and the phase function's version 0.26 and 0.00. jerlov's
   Monte Carlo and eigenvalue answer the continuous equation; the page's
   figure is HydroLight's answer on its default quads. OPEN_QUESTIONS.md
   question 4 records this.

## 161. Mobley et al.'s (2002) phase functions against one another (1.40.3): the plan

The third item on NEXT_STEPS's list of published HydroLight results:
Mobley, Sundman & Boss (2002), Appl. Opt. 41, 1035-1050 (DATA.md
section 52; the user's copy, not shipped). The package does not change;
`tools/mobley2002_check.py` and `examples/data/mobley2002/`.

### What in it can be used

- Section 3's light fields (Figs. 3 to 6: a/c = 0.8 and 0.1, sun 0 and 60
  degrees, wind 5 m/s, HydroLight's default clear sky at 550 nm): the
  sky is HydroLight's own model, not given, and the results are figures;
  the text gives ratios between phase functions only loosely ("within
  10%", "up to 19%"). Not used; listed.
- Section 2's Tables 1 to 3: rms percentage differences, Eq. (6),
  between six phase functions over 5-90, 90-180 and 5-180 degrees, with
  and without a sine. Three of the six are given in full by equations
  and printed parameters: Fournier-Forand (Eq. 1, n = 1.10, mu = 3.5835,
  the package's `fournier_forand`), one-term Henyey-Greenstein (Eq. 4, g
  = 0.9185) and Haltrin's two-term (Eq. 5 with g1 = 0.9809). Petzold's
  average-particle function is a table HydroLight fits with a cubic
  spline; "flat back" is "almost the same" below 90 degrees; ad hoc is
  not tabulated. Used: the three pairs of the three analytic functions,
  18 entries.

### Read while planning

- Eq. (5) with Haltrin's relation as printed gives g2 = +0.692, while the
  text says g2 "is given a negative value"; so written, the function's
  backscatter fraction is not 0.0183. With the second term at -g2,
  alpha HG(g1) + (1 - alpha) HG(-g2), it is 0.01834 and the function is
  7.3 times the Petzold table's at 180 degrees (the text: "seven
  times"). That reading is taken.
- Eq. (6): the tables are reproduced with the sine inside the squared
  brace, ((beta1 - beta2) / mean * sin psi)^2, as the equation is set,
  not with sin psi as a weight outside it: for FF against OTHG, 14.3 and
  13.0 against the printed 14.4 and 12.9 (outside: 18.6 and 17.2).
- With those readings the three pairs come within 0.2 of every printed
  value tried (5-90 and 5-180 degrees). Pairs with Petzold's table come
  within 2.4 (Mobley et al.'s 1993 Table 2 or the Web Book's table,
  linear or cubic in log-log); flat back against Petzold, identical by
  the stated definition below 90 degrees, is printed as 6.2 there.

### Checks, set now

1. The parameters give the printed backscatter fraction: FF 0.0183,
   OTHG by Eq. (4)'s closed form and numerically 0.0183, Haltrin (with -g2)
   0.0183, each to the printed digits; Haltrin's 180-degree value over
   the Petzold table's between 6.5 and 7.5.
2. **Tables 1 to 3**, the three analytic pairs: 18 entries (3 pairs, 3
   ranges, with and without the sine), each within 0.3 of the printed
   value (printed to 0.1).
3. Reported, no pass mark: the pairs with Petzold's table (both tables,
   linear and cubic in log-log) and flat back, beside the printed values.

### Documents

DATA.md section 52 gains the two readings; CHANGELOG 1.40.3; NEXT_STEPS.

### Result (1.40.3)

`tools/mobley2002_check.py`, `examples/data/mobley2002/rms.csv`.

1. The backscatter fractions: FF 0.018313 (its closed form), OTHG 0.018320
   (Eq. 4's closed form and numerically), Haltrin with -g2 0.018342: each
   0.0183 to the printed digits. Haltrin at 180 degrees is 7.22 times the
   1993 table's value. (As Eq. 5 is printed, with +g2, its fraction would
   be 0.0053.)
2. Tables 1 to 3, the three analytic pairs: 14 of the 18 entries are
   within 0.3 of the printed value; the check as set fails. The four
   outside are all Haltrin's pairs without the sine where backward angles
   count: 90-180 degrees, FF 86.98 against 87.9 and OTHG 101.33 against
   102.3; 5-180 degrees, 95.47 against 95.9 and 111.33 against 111.7 (all
   within 1.0, about 1 percent). Evaluating Eq. (6) on Petzold's 55 angles,
   or every 1 or 5 degrees, moves none by more than 0.3, so the grid is not
   the cause; what is (a rounded g2 or alpha, or another form of the
   function near 180 degrees) is not known. With the sine, all 9 are
   within 0.3; FF against OTHG, all 6. The planning note above that every
   value tried came within 0.2 was wrong: the two 5-180 degree entries
   were 0.4 off then too.
3. The pairs with Petzold's table (42 entries per version): the median
   difference is 0.68 with the 1993 Table 2 and 0.44 with the Web Book's
   table (log-log linear or cubic alike); 29 to 33 of the 42 are within 1.
   Flat back against Petzold matches over 90-180 degrees (15.54 and 12.16
   against 15.5 and 12.1) but is printed as 6.2 over 5-90 degrees, where
   by the stated definition the two are the same (0.00). The printed
   tables are consistent with themselves if flat back differs by about 6
   percent there: combining 6.2 over 5-90 and 15.5 over 90-180 by their
   widths gives 11.9 for 5-180, printed 11.7. So the flat back of the
   tables is not quite the one described.

DATA.md section 52 records the two readings of Eqs. (5) and (6) and the
flat back.

## 162. K_inf against Loisel et al.'s (2023) HydroLight database (1.40.4): the plan

The fourth item on NEXT_STEPS's list was a closure with measurements
(Tzortziou et al. 2006; Tonizzo et al. 2017). Both papers were read
(copies on the University of Maine's course site, not shipped): neither
prints its inputs (the IOP profiles and the measured reflectance), and
neither data set was found in SeaBASS, where Tzortziou's holdings start
in 2015 and Twardowski's are other cruises; only Tonizzo et al.'s VSFs
are public (Xiong et al. 2026, Zenodo 10.5281/zenodo.19447922). The user
chose on 2026-12-04 to look for the data, and then, with none found, to
use instead Loisel, Jorge, Reynolds & Stramski (2023), "A synthetic
optical database generated by radiative transfer simulations", Earth
Syst. Sci. Data 15, 3711-3731, doi:10.5194/essd-15-3711-2023, whose data
(doi:10.6076/D1630T, Zenodo record 8180786, CC0) give HydroLight 5.0's
output for 3320 sets of IOPs. The package does not change; a tool reads
the user's copy of the files (not shipped, 0.7 GB each).

### What the database states

Homogeneous, infinitely deep water; a, b and bb of pure seawater (Zhang
et al. 2009 scattering, 18 degrees C, 35), phytoplankton, non-algal
particles and CDOM at 350 to 750 nm by 5 nm, in the files; the particles'
phase functions Fournier-Forand with bb/b = 0.01 (phytoplankton) and
0.018 (non-algal), HydroLight's (the package's
`mobley2002_fournier_forand`); a clear sky and standard atmosphere of
HydroLight's own (not given), wind 5 m/s; sun 0, 30, 60 degrees; three
scenarios: no inelastic scattering (files 1YY), Raman (2YY), Raman and
chlorophyll fluorescence (4YY). Profiles of Ed and the rest at 61 depths
to 50 m.

### Found while planning: the profile files are not what they say

The three "no inelastic" profile files are Raman runs. `Hydrolight130_
profile.nc` and `Hydrolight230_profile.nc` are the same file (MD5
9a7a7624..., as Zenodo itself lists them), and so are 160 and 260
(256c795a...). `Hydrolight100_profile.nc` differs from 200's, but its Rrs
equals the Raman surface file `Hydrolight200.nc` at all 3315 cells with
values at each wavelength tried, and differs from `Hydrolight100.nc` by 7
to 22 percent. In all three, deep in the red Ed falls far more slowly
than absorption allows without a source (685 nm, a = 0.49: Ed(50 m) is
1.7e-6 of the surface's where exp(-a z) gives 2e-11; deep Kd below a in
107,021 of 268,509 cells of the sun-0 file). The surface files differ as
labelled (Raman raises Rrs by 5 to 14 percent). Recorded in DATA.md
(a new, confirmed entry).

### The comparison

With Raman in the profiles, only deep Kd that elastic light dominates can
be compared with an elastic K_inf. Raman light at a wavelength comes from
light at 1/(1/lambda + 3400 cm^-1) (HydroLight's default shift, the
nearest 5 nm in the files), and deep down decays with that light's K_inf.
Taken: cells of the sun-0 profile file (sun 0 is the only scenario whose
profiles are not a copy) where

- HydroLight's Kd from Ed over 40-45 and 45-50 m agree within 0.2 percent
  (it has settled), the exciting wavelength is in the files, and
- jerlov's K_inf at the exciting wavelength exceeds that at the cell by
  enough that over 40 m the Raman share falls by e^5: (K_exc - K) 40 m >=
  5. This uses only the files' IOPs.

jerlov's K_inf is section 160's band method with the mixture of the three
phase functions (pure water's with depolarisation 0.09; the two FF from
`mobley2002_fournier_forand`), b's parts from the files, on HydroLight's
quads and on 1-degree bands. Cells are drawn at random (seed 162) until
200 pass.

Computed while planning (30 cells, the same rules): K_inf on HydroLight's
quads over HydroLight's Kd (45-50 m) has a median 1.0042, 26 of 30 within
1 percent, all within 2; on 1-degree bands, a median 0.9906.

### Checks, set now

1. The duplicates: the MD5s of the profile files as Zenodo lists them
   (recorded in the tool) pair 130 with 230 and 160 with 260.
2. **K_inf against HydroLight's deep Kd**, 200 cells: the median ratio on
   HydroLight's quads between 0.995 and 1.010, and at least 80 percent
   of the cells within 1 percent.
3. Reported: the ratio on 1-degree bands (the quads' share, as in
   section 160).

### Documents

`tools/loisel2023_check.py` writes `examples/data/loisel2023/kinf.csv`
with each cell's IOPs, so the tests recompute K_inf from the CSV without
the database; DATA.md's new entry; CHANGELOG 1.40.4; NEXT_STEPS. The
author is the default, T. Ishibashi.

### Result (1.40.4)

`tools/loisel2023_check.py`, `examples/data/loisel2023/kinf.csv` (200 cells,
395 to 595 nm; 25,369 cells settled with an exciting wavelength in the
files, drawn until 200 passed the Raman rule).

1. The tool's MD5s pair 130 with 230 and 160 with 260, as Zenodo lists
   them (DATA.md section 57, confirmed).
2. K_inf on HydroLight's quads over HydroLight's Kd (45-50 m): median
   1.0039, 181 of the 200 (90.5 percent) within 1 percent, 195 within 2,
   all from 1.0006 to 1.0354 (5th to 95th percentile 1.0012 to 1.0146).
   Both parts of the check hold.
3. On 1-degree bands: median 0.9898 (5th to 95th percentile 0.9850 to
   1.0028); the quads raise K_inf by a median factor of 1.0144, as in
   section 160's two waters (1.0158 and 1.0077).

So in 200 waters of a published HydroLight database, from the IOPs the
files give and phase functions the paper names, jerlov's K_inf on
HydroLight's quads is within 1 percent of HydroLight's deep Kd in nine of
ten; the median 0.4 percent above it is not explained (the sky, which
does not reach K_inf, cannot be it; HydroLight's own FF tables and its
pure water phase function are candidates, not checked).

## 163. Raman light deep in Loisel et al.'s (2023) HydroLight runs (1.40.5): the plan, a report

Section 162 found the database's depth profiles to be Raman runs. The
user chose on 2026-12-04 to compare Raman light with them next; then,
with the result below, to record it as a report with no pass mark. The
package does not change.

### What can and cannot be posed

HydroLight's Raman defaults are stated for version 5.1.4 in its Technical
Note 10 (Mobley, the copy on the University of Maine's course site, not
shipped): b_R(488) = 2.6e-4 per metre, b_R(lambda') = b_R(488)(488 /
lambda')^5.5, and the wavenumber shift distributed as Walrafen's four
Gaussians (L&W Table 5.3: weights 0.41, 0.39, 0.10, 0.10; centres 3250,
3425, 3530, 3625 per cm; full widths 210, 175, 140, 140). The note says
5.1.4 was the first version to let the user choose the wavelength
dependence, "with a few other internal changes to improve the Raman
calculations"; the database used version 5.0, whose settings were not
found. And the sky is HydroLight's own. So the amount of Raman light is
not posed (not compared with `monte_carlo_raman_light_field`). Its decay
with depth is: deep in the red, where only Raman light is left (Kd below
a, which elastic light cannot reach), Ed decays as the light exciting it
does, which does not depend on b_R's size or the sky.

### The model

Raman light at lambda from the shift kappa comes from lambda' = 1/(1/lambda
+ kappa); deep down that light decays as exp(-K_inf(lambda') z), and the
Raman light it feeds as the same, weighted by f_R(kappa) b_R(lambda')
Ed(0+, lambda') / (K_inf(lambda) - K_inf(lambda')). Summed over kappa from
2900 to 4000 per cm in steps of 10, the predicted Kd over 45-50 m is
ln(R(45) / R(50)) / 5. K_inf is section 162's (HydroLight's quads), with
the IOPs interpolated linearly between the files' 5 nm. Ed(0+) is the
file's. b_R's size cancels.

### Computed while planning (25 cells, seed 163)

Cells of the sun-0 profile file where HydroLight's Kd over 40-45 and 45-50
m agree within 0.2 percent and is below 0.8 a: 660 to 715 nm.
HydroLight's Kd over the model's: median 0.950 (0.935 to 0.992), 1 of 25
within 1 percent; the exponent 4.8 instead of 5.5 changes the prediction
by less than 0.1 percent. HydroLight's Kd equals K_inf at a shift of a
median 3625 per cm (3430 to 3750), against Walrafen's mean 3384.

### What will be reported

`tools/loisel2023_raman.py` and `examples/data/loisel2023/raman.csv`: 100
cells drawn by the same rule (seed 163), with HydroLight's Kd, the model's,
K_inf at shifts 3250, 3384 and 3625, the smallest K_inf over the band, and
the shift at which K_inf equals HydroLight's Kd. No pass mark: what
HydroLight 5.0 did with Raman light is not stated. OPEN_QUESTIONS.md
question 4 gains the question. The tests check that the cells meet the
rule and that this section states the CSV's medians.

### Result (1.40.5), a report

`examples/data/loisel2023/raman.csv`: 100 cells, 660 to 750 nm.

- HydroLight's Kd over 45-50 m over the model's: median 0.9481 (5th to
  95th percentile 0.9343 to 0.9681; 0.8154 to 0.9963), 2 within 1
  percent. HydroLight's deep Raman light decays about 5 percent more
  slowly than Walrafen's distribution, b_R ~ lambda'^-5.5, the file's
  Ed(0+) and jerlov's K_inf predict.
- The shift at which K_inf equals HydroLight's Kd: median 3630 per cm
  (3080 to 3860) against Walrafen's mean 3384. In 7 cells (660 to 670
  nm) HydroLight's Kd is below K_inf at every shift from 2900 to 4000 per
  cm (by 0.3 to 3.3 percent), which no light in that band can do.
- Not settled here: whether HydroLight 5.0 used another distribution of
  the shift (or a wider band), or a source not in the model (Raman light
  scattered again, or excited by light beyond 4000 per cm). jerlov's
  K_inf at these exciting wavelengths, 395 to 595 nm, was itself checked
  against the same runs in section 162 (within 1 percent in 181 of 200).
  OPEN_QUESTIONS.md question 4 records it.

## 164. Stratified water: problem 3 of Mobley et al. (1993) by a Monte Carlo in tools (1.40.6): the plan

Section 140 left problem 3 (stratified water) of Mobley et al. (1993),
Appl. Opt. 32, 7484-7504, doi:10.1364/AO.32.007484, unposed, the
package's engine having one homogeneous water. Water that varies with
depth is the first item of the order NEXT_STEPS.md keeps for what
HydroLight and OSOAA do and jerlov does not (layers, Mie, the top of the
atmosphere, a deterministic solver). The user chose on 2026-12-04, of
three ways (a new argument of `monte_carlo_light_field`, a new function,
or a tool first), the tool first, as with Raman scattering (1.38.2 in
tools, 1.39.0 in the package): a Monte Carlo for water that varies with
depth in `tools/`, checked against problem 3. The package does not
change; whether and how the package takes layers is decided later, in a
section of its own, with this tool to check it against. The user gave
the paper again (not shipped).

### The problem, as posed (p. 7492, read from the page image)

The particles' absorption and scattering, Eq. (6): a_p = 0.04 C^0.602
and b_p = 0.33 C^0.620 per metre (C in mg m-3, at 500 nm). The pigment,
Eq. (7a): C(z) = C0 + h / (s sqrt(2 pi)) exp[-(1/2)((z - z_max) / s)^2],
with C0 = 0.2 mg m-3, s = 9 m, z_max = 17 m and h = 144 mg m-2, Eqs. (7b)
to (7e). Pure sea water, Eq. (8): a_w = 0.0257 and b_w = 0.0029 per
metre. The phase function, Eq. (5) (p. 7491), b_w / b times the
Rayleigh function of Eq. (3), 3 (1 + cos^2 psi) / (16 pi), plus b_p / b
times Table 2's particle function (section 140's table, its misprint at
0.50119 degree interpolated as there). Common to the problems (Table 3,
p. 7493): a flat surface, n = 1.340, no sky, the sun at 60 degrees,
infinitely deep water; Table 5 (p. 7496) gives the mean over six models
(N = 6) of Ed, Eou and Lu at 5, 25 and 60 m, per 1 W m-2 nm-1 on a
plane normal to the sun, with s/x:

- 5 m: 2.30e-1, 4.34e-2, 3.13e-3 (s/x 0.006, 0.025, 0.054)
- 25 m: 1.62e-3, 2.86e-4, 2.12e-5 (0.028, 0.038, 0.061)
- 60 m: 5.23e-5, 5.13e-6, 3.57e-7 (0.071, 0.036, 0.434)

The text (p. 7497) adds that "the 1% irradiance level is now at
approximately z = 21 m", read from Fig. 4.

### The method

`tools/mobley1993_stratified.py`. The profile is not cut into layers.
Free paths are drawn with the largest c anywhere (1.2145 per metre, near
17 m), and a path's end is a real collision with probability c(z) / c_max,
else the photon goes on unchanged: the null-collision (delta-tracking)
method, exact for any profile. At a real collision the weight is
multiplied by b(z) / c(z), and the phase function is the water's with
probability b_w / b(z), else the particles'. Ed counts the weight crossing
a depth downwards, Eou the path length of upward light within 0.1 m of
it, and Lu is a collision estimator, as in the engine (sections 140 and
144), its attenuation exp(-(tau(z) - tau(depth))) with the optical depth
tau tabulated on a 1 mm grid. The surface, the phase function tables,
the roulette and the turning are the engine's (`jerlov.monte_carlo`'s
private helpers); the transport loop is the tool's. 100 000 photons in
each of 10 batches, seed 1641.

### Checks and the measure, set now

1. The tool's own transport: on homogeneous water (h = 0, C = C0 at
   every depth) with c_max doubled, so that about half the collisions
   drawn are null, the tool's Ed, Eou and Lu at 5, 25 and 60 m agree with
   the package's engine on the same water and phase functions within
   three combined standard errors, in all 9 entries
   (`examples/data/mobley1993/stratified_check.csv`).
2. Problem 3, section 140's measure: an entry agrees if |x - mean| <=
   2 s + 3 SE + 0.005 mean, s from Table 5's s/x. The tool reproduces the
   published solution if at least 8 of the 9 entries agree (90 percent
   of 9 rounds to 8). Every entry is recorded, agreeing or not
   (`examples/data/mobley1993/stratified.csv`).
3. A report, no pass mark: the depth where Ed falls to 1 percent of Ed
   just below the surface, log-linear between 19 and 23 m, beside the
   paper's "approximately 21 m".

### Computed while planning

A trial of 10 000 photons in 3 batches, to see that the tool runs (2
seconds): problem 3's Ed at 60 m 5.85e-5 against Table 5's 5.23e-5 (1.12
times, within s/x 0.071 doubled); the other eight within 7 percent; the
1 percent level at 20.6 m. Check 1 with 20 000 photons in 4 batches:
every entry within 1.5 combined standard errors but Eou at 25 m
(2.2). These are not the results; the runs below are.

### Documents

CHANGELOG; `tools/mobley1993_benchmark.py`'s note on problem 3;
DATA.md section 53 gains a sentence (problem 3 now posed); NEXT_STEPS
(outside the repository). No shipped value changes: 1.40.6.

### Result (1.40.6)

1. Met. Check 1 (`examples/data/mobley1993/stratified_check.csv`): all
   9 entries within three combined standard errors, the largest 1.95
   (Eou at 60 m); the tool over the engine 0.9688 to 1.0820, the widest
   being Lu, whose standard errors are 3 to 10 percent.
2. Met: **all 9 entries of problem 3 agree**
   (`examples/data/mobley1993/stratified.csv`). Over Table 5's means, Ed
   is 1.0069, 1.0500 and 1.0632 at 5, 25 and 60 m, Eou 0.9784, 1.0260
   and 1.0390, and Lu 0.8956, 0.8292 and 1.1839. Ed at 25 and 60 m is
   above the models' mean by 1.8 and 0.9 times its s; Lu at 5 and 25 m
   below it by 1.9 and 2.8 times its s: at 5 m within the doubled s, at
   25 m only with the tool's three standard errors (5.8 percent each)
   added. Lu at 60 m, s/x 0.434, decides nothing.
3. Report: Ed falls to 1 percent of Ed just below the surface at 20.61
   m, beside the paper's "approximately z = 21 m".

So a Monte Carlo with water that varies continuously with depth,
drawing free paths with the largest c and rejecting the excess
(null collisions), reproduces the 1993 models' solution of problem 3 by
the measure section 140 set; the package's engine is unchanged.
Whether the package should take layers, and how (an argument of
`monte_carlo_light_field`, or a function of its own), is left to a later
section; this tool and its two CSVs are what to check it against.

## 165. Layers in the package: `monte_carlo_layered_light_field` and `WaterLayer` (1.41.0): the plan

Section 164 checked a Monte Carlo for water that varies with depth in
`tools/` against problem 3 of Mobley et al. (1993). Shown three ways of
taking layers into the package (a new function; an argument of
`monte_carlo_light_field`; not yet), the user chose on 2026-12-05 a new
function, with the particles' scattering matrix given layer by layer,
and Raman scattering in layered water left for the next release.

This widens section 138, which let the package's Monte Carlo solve one
homogeneous water: it may now solve a stack of homogeneous layers. Its
condition stands: every choice that sets the result is a required
argument, layer by layer, with no default. No water type fixes a
profile; the caller states each layer.

### The public names (156 to 158)

- `WaterLayer(top_m, a, b, pure_water_b, phase_function,
  station_salinity_psu, polarisation)`, a frozen value type, every field
  required: the depth of the layer's top in metres; a, b (b includes
  pure water's) and pure water's b in 1/m at the run's wavelength; the
  particles' phase function (a Petzold `ScatteringFunction` or a
  `FournierForand`, as in `monte_carlo_light_field`); the station's
  salinity for a Petzold station, None for a Fournier-Forand; and None or
  the particles' `ScatteringMatrix`. It refuses what
  `monte_carlo_light_field` refuses for the same quantities, and a bool
  or text where a number is meant.
- `monte_carlo_layered_light_field(layers, wavelength_nm, /, *,
  salinity_psu, cut_deg, refractive_index, sun_zenith_deg, depth_m,
  bottom_albedo, depths_m, slab_m, zenith_step_deg, azimuth_step_deg,
  photons, batches, seed, wind, surface_facets)`. The layers' tops start
  at 0 and increase; the last reaches the bottom (`depth_m`, or no
  bottom). Either every layer has a matrix or none does. Wavelength,
  salinity (pure water's phase function and matrix), `cut_deg` and the
  rest are the run's. Every argument is required: there is no
  FutureWarning to carry, `wind` and `surface_facets` included
  (`surface_facets` None with `wind="flat"`). It returns a
  `MonteCarloLightField`, the same fields as `monte_carlo_light_field`;
  `inputs["layers"]` holds each layer's values, and `left_out` says the
  water is homogeneous within each layer.

### The method

One layer is the existing engine: the function passes it to the engine
as `monte_carlo_light_field` does, so that the two give the same result
bit for bit. With more than one layer, free paths are drawn with the
largest c of the layers, and a path's end is a real collision with
probability c / c_max of the layer it ends in, else the photon goes on
unchanged (null collisions, section 164; exact for layers). At a real
collision the weight is multiplied by b / c, and the scatterer, the
angle and (with polarisation) the matrix are those of that layer. The
collision estimators (`lu`, rrs) attenuate by exp(-(tau'(z) - tau'(z_k)))
with tau' the piecewise-linear optical depth of each layer's c' (c less
the particles' scattering that goes straight on). The surface, the
bottom, the slabs and the roulette are unchanged. Raman scattering is not
offered with layers (the next release).

### Checks, set now

1. One layer: the result equals `monte_carlo_light_field`'s field for
   field, bit for bit, in a clear water with no bottom, a turbid one over
   a bottom, under waves, and with a matrix (the only difference being
   `inputs` and `left_out`).
2. The null collisions: two identical layers, run by the engine with
   c_max doubled (a private argument for the test), against one layer:
   Ed, Eu, Eo and `lu` at four depths and rrs, with the scalar equation
   and with a matrix (Q and U of `lu` too), agree within three combined
   standard errors in at least 95 percent of the values and within four
   in all.
3. Problem 3 (section 164) on the engine in layers 0.1 m thick to 100 m
   (each with the profile's mean a and b over it and Table 2's phase
   function, through the engine as section 140 runs it) and C0's water
   below: at least 8 of Table 5's 9 entries agree by section 140's
   measure, and every entry is within four combined standard errors of
   `tools/mobley1993_stratified.py`'s continuous profile
   (`examples/data/mobley1993/stratified.csv`), at least 8 within three.
4. Against an independent implementation: `tools/polarised_underwater.py`
   gains layers, transporting in optical depth, in which free paths do
   not depend on the layer (its own code). Two waters of two layers each
   (a clear layer of 4 m over a turbid one, and the reverse), each
   layer with its own Fournier-Forand and its own matrix (Table S1a's
   ratios, and Kokhanovsky's 2003 matrix), the sun at 30 and 60 degrees:
   the package's `lu` I, Q and U at 1, 2, 5 and 10 m agree within |x -
   t| <= 3 SE (combined) + 1e-4 t in at least 95 percent of the values,
   and the scalar `lu` (both run with no matrix) in at least 95 percent
   too.
5. The inputs: `WaterLayer` and the function refuse each wrong input
   (a missing field, negative a, b not above pure water's b, tops not
   starting at 0 or not increasing, a top below the bottom, matrices in
   some layers only, a Petzold station without its salinity, a bool or
   text for a number), and the existing tests of public inputs run the
   new names.

### Documents

The module's docstring and both new names'; `docs/api.rst`,
`docs/choosing.rst` (the map), `docs/topics/depth_and_light.rst`;
`tests/test_public_inputs.py`'s calls; the public names' count (158);
`.zenodo.json`; CHANGELOG; NEXT_STEPS. A minor release, 1.41.0: two new
public names, and no existing result changes.

### Result (1.41.0)

Differences from the plan: none in the checks. In the method, check 4's
tool takes the layers by a new `--layers` and gives its old problems'
figures bit for bit (a run of four of them compared with the tool as it
was at 502b583).

1. **Met.** One layer gives `monte_carlo_light_field`'s result field for
   field, bit for bit, in a clear water with no bottom, a turbid Petzold
   water over a bottom, under waves with every facet, and with a matrix
   over a bottom (`tests/test_layered_light_field.py`). And
   `monte_carlo_light_field` itself, after the engine gained layers,
   gives 1.40.6's result bit for bit in five problems (the same four and
   one under waves with a matrix), against the package as it was at
   502b583.
2. **Met: 42 of the 42 values** within three combined standard errors,
   the largest 2.78 (U of `lu` at 1 m with the matrix)
   (`examples/data/layers/nulls.csv`; two identical layers split at 3
   m with c_max doubled, against one layer; a = 0.1 and b = 0.5 per
   metre, a Fournier-Forand with n = 1.10 and mu = 3.8, 450 nm, the sun
   at 30 degrees, ten batches of 100 000 photons).
3. **Met: 9 of Table 5's 9 entries agree** (`examples/data/layers/
   problem3.csv`; 1000 layers 0.1 m thick to 100 m and C0's water
   below): Ed 1.0078, 1.0579 and 1.0660 of the models' mean at 5, 25 and
   60 m, Eou 0.9763, 1.0365 and 1.0343, Lu 0.9726, 0.9736 and 1.6098 (Lu
   at 60 m with a 27 percent standard error, from ten batches). Against
   section 164's continuous profile every entry is within three combined
   standard errors, the largest 1.65 combined standard errors.
4. **Met: 48 of the 48 values** of `lu`'s I, Q and U agree with the
   independent implementation, the largest 1.81 standard errors, and
   **16 of the 16** scalar values, the largest 2.23
   (`examples/data/layers/polarised_layers.csv`; a clear layer, a = 0.05
   and b = 0.2, a Fournier-Forand with n = 1.10 and mu = 3.8 and Table
   S1a's ratios, 4 m over a turbid one, a = 0.3 and b = 2, n = 1.05 and
   mu = 3.5 and Kokhanovsky's 2003 matrix, and the reverse; the sun at
   30 and 60 degrees; lu at 1, 2, 5 and 10 m).
5. **Met.** `WaterLayer` and the function refuse each wrong input listed,
   and the tests of public inputs run the new names (158).

## 166. Raman scattering in layers: `monte_carlo_layered_raman_light_field` (1.42.0): the plan

Section 165 left Raman scattering out of water in layers. Shown three
ways of giving each layer its water at the exciting wavelength (two
lists of `WaterLayer`; a new layer type holding both wavelengths; more
fields in `WaterLayer`, which would break 1.41.0's calls), the user chose
on 2026-12-05 two lists of `WaterLayer`, with polarisation in the first
version.

### The public name (158 to 159)

`monte_carlo_layered_raman_light_field(layers, excitation_layers,
wavelength_nm, /, *, salinity_psu, cut_deg, excitation_nm,
excitation_ratio, raman_b, raman_depolarisation, raman_units,
raman_in_absorption, refractive_index, sun_zenith_deg, depth_m,
bottom_albedo, depths_m, slab_m, zenith_step_deg, azimuth_step_deg,
photons, batches, seed, wind, surface_facets)`.

- `layers` is the water at `wavelength_nm`, `excitation_layers` the
  same water at `excitation_nm`, each a list of `WaterLayer` (section
  165) from the top down. The two lists must have the same number of
  layers and, layer by layer, the same top, the same particles' phase
  function (the same object, equal values, or for a Petzold station the
  same station at the same wavelength), the same station salinity and
  the same matrix or None, as `monte_carlo_raman_light_field` uses one
  phase function and one matrix at both wavelengths. Either every layer
  has a matrix (the vector equation, the Raman matrix of section 158) or
  none does.
- `raman_b`, `raman_depolarisation`, `excitation_ratio`, `raman_units`
  and `raman_in_absorption` are the run's, as in
  `monte_carlo_raman_light_field`: Raman scattering is the water's own,
  and no source gives it layer by layer. With `raman_in_absorption`
  False, each layer's absorption at the exciting wavelength gains the
  same Raman loss.
- Every argument is required, `wind`, `surface_facets` and the Raman
  arguments included, with no FutureWarning. It returns a
  `MonteCarloRamanLightField`, its `sun` and `excitation` fields
  `MonteCarloLightField`s, with the layers of both lists in `inputs`.

### The method

One layer is `monte_carlo_raman_light_field`'s engine, called as it calls
it, so that the two give the same result bit for bit. With more than one
layer, the sun's light and the exciting light are run as section 165
runs layers; at each real collision of the exciting light a Raman photon
is born as now, its weight the exciting photon's divided by the c at the
exciting wavelength of the layer it is born in (times the run's Raman b
and irradiance ratio); the light it sends straight up is attenuated
through each layer by its c' at the emitted wavelength; the Raman
photons are then run in the layers at the emitted wavelength, starting
where they were born. The engine's `start` and `emit` work with layers
for this.

### Checks, set now

1. One layer: the result equals `monte_carlo_raman_light_field`'s field
   for field, bit for bit (its `sun` and `excitation` too), with the
   scalar equation and with a matrix, under a flat surface and over a
   bottom, and under waves. And `monte_carlo_raman_light_field`,
   `monte_carlo_light_field` and `monte_carlo_layered_light_field` give
   1.41.0's results bit for bit (against the package at 733de4f).
2. The null collisions: two identical layers, with c_max doubled at both
   wavelengths (the engine's private argument), against one layer: the
   Raman light's Ed, Eu, Eo and `lu` at four depths and its Ed just
   below the surface, with the scalar equation and with a matrix (Q and
   U of `lu` too), within three combined standard errors in at least 95
   percent of the values and within four in all.
3. Against an independent implementation: `tools/polarised_raman.py`
   gains layers. It tracks the light exactly through them (a free path
   in optical depth, turned into the depth where the vertical optical
   depth reaches it), not by null collisions, at both wavelengths, the
   Raman photons in the layers at the emitted wavelength from where they
   were born. Two waters of two layers each (a clear layer of 3 m over a
   turbid one, and the reverse, each layer with its own Fournier-Forand
   and matrix, Table S1a's ratios and Kokhanovsky's 2003 matrix), the sun
   at 30 and 60 degrees: the package's Raman `lu` I, Q and U at 1, 2, 5
   and 10 m agree within |x - t| <= 3 SE (combined) + 1e-4 t in at least
   95 percent of the values, and the scalar Raman `lu` (both with no
   matrix) in at least 95 percent too.
4. The inputs: the function refuses lists of different lengths, tops,
   phase functions, station salinities or matrices that differ between
   the lists, matrices in some layers only, a layer list that is not a
   list of `WaterLayer`, and each Raman argument missing or out of
   range as `monte_carlo_raman_light_field` does; the tests of public
   inputs run the new name.

### Documents

The module's docstring and the function's; `docs/api.rst`,
`docs/choosing.rst`, `docs/topics/depth_and_light.rst`; the public
inputs' calls; the public names' count (159); `.zenodo.json`; CHANGELOG;
NEXT_STEPS. A minor release, 1.42.0: one new public name, and no
existing result changes.

### Result (1.42.0)

Differences from the plan: none in the checks. In the method, check 2's
runs are twenty batches of 50 000 photons rather than ten of 100 000:
the Raman births of a batch of 100 000 took more memory than the machine
had beside another run. Check 3's tool takes the layers by new
`--layers-case` and `--layers-merge` options and runs its old problems as
before.

1. **Met.** One layer gives `monte_carlo_raman_light_field`'s result
   field for field, bit for bit, its `sun` and `excitation` too, with the
   scalar equation and with a matrix, a Petzold water over a bottom, and
   under waves with every facet (`tests/test_layered_raman.py`). And
   `monte_carlo_light_field`, `monte_carlo_raman_light_field` and
   `monte_carlo_layered_light_field` give 1.41.0's results bit for bit in
   three problems each, against the package as it was at 733de4f.
2. **Met: 42 of the 42 values** within three combined standard errors,
   the largest 1.90 (U of the Raman `lu` at 10 m with the matrix)
   (`examples/data/layers/raman_nulls.csv`; two identical layers split
   at 3 m with c_max doubled at both wavelengths, against one layer; a =
   0.25 and b = 0.2 per metre at 600 nm, a = 0.03 and b = 0.25 at the
   exciting wavelength, a Fournier-Forand with n = 1.10 and mu = 3.8, the
   sun at 30 degrees; the Raman light's Ed, Eu, Eo and `lu` at 1, 2, 5
   and 10 m and its Ed just below the surface, and Q and U of `lu` with
   Kokhanovsky's 2003 matrix).
3. **Met: 48 of the 48 values** of the Raman `lu`'s I, Q and U agree with
   the independent implementation, the largest 2.86 standard errors (Q
   at 1 m in the clear layer over the turbid one, the sun at 30 degrees),
   and **16 of the 16** scalar values, the largest 2.89 (10 m in the
   turbid layer over the clear one, the sun at 60 degrees)
   (`examples/data/layers/raman_layers.csv`; a clear layer, a = 0.25 and
   b = 0.2 at 600 nm, a = 0.03 and b = 0.25 at the exciting wavelength,
   a Fournier-Forand with n = 1.10 and mu = 3.8 and Table S1a's ratios,
   3 m over a turbid one, a = 0.5 and b = 2 at 600 nm, a = 0.3 and b =
   2.2 at the exciting wavelength, n = 1.05 and mu = 3.5 and Kokhanovsky's
   2003 matrix, and the reverse; the sun at 30 and 60 degrees; `lu` at 1,
   2, 5 and 10 m; the tool's ten batches of 20 000 photons and the
   package's ten of 100 000).
4. **Met.** The function refuses each wrong input listed, and the tests
   of public inputs run the new name (159).

## 167. Mie scattering in tools: `tools/mie.py` (1.42.1): the plan

NEXT_STEPS.md keeps an order for what HydroLight and OSOAA do and jerlov
does not: layers (sections 164 to 166), then Mie theory, then the top of
the atmosphere, then a deterministic solver. Section 151 ships two
measured matrices and section 127 the Fournier-Forand function from
anomalous diffraction; nothing in the repository computes the scattering
of spheres from their sizes and refractive index. Shown three ways (a
tool first, a public function at once, an example only, which is what
NEXT_STEPS.md section 7 had kept), the user chose on 2026-12-05 the tool
first, as with layers (1.40.6) and Raman scattering (1.38.2). The
package does not change; whether and how it takes Mie theory is decided
later, in a section of its own, and would revisit section 7's line.

### The tool

`tools/mie.py`, written from the formulas of Wiscombe (1979, below), not
from any code:

- One sphere of size parameter x = 2 pi r / lambda and relative
  refractive index m = m' - i m'' (the sign of Wiscombe and OSOAA): the
  coefficients a_n and b_n through the logarithmic derivative A_n(mx)
  by downward recurrence, the number of terms by his Eq. (50) (x +
  4 x^(1/3) + 1 up to x = 8, x + 4.05 x^(1/3) + 2 up to 4200, x + 4
  x^(1/3) + 2 above), Q_ext, Q_sca, Q_abs = Q_ext - Q_sca, the
  asymmetry factor g, and S1 and S2 at any angles.
- The Mueller elements, F11 = (|S2|^2 +
  |S1|^2) / 2, F12 = (|S2|^2 - |S1|^2) / 2, F33 = Re(S2 S1*), F34 =
  Im(S2 S1*), F22 = F11 and F44 = F33.
- Integration over a size distribution given by the caller: Junge's
  law (zero below r_min, r^-nu from r_min to r_max, as OSOAA's Eq. 11
  for hydrosols) and the log-normal law (OSOAA's Eq. 12), weighting each
  sphere's F by its scattering cross section, and the cross sections
  per particle.
- A `jerlov.ScatteringMatrix` from the result, the way
  `tools/polarised_raman.py` builds one from a table, so that the
  package's Monte Carlo can take a Mie matrix; and the normalised phase
  function as a table.

### Checks, set now

1. **Wiscombe (1979).** W. J. Wiscombe, "Mie Scattering Calculations:
   Advances in Technique and Fast, Vector-Speed Computer Codes", NCAR
   Technical Note NCAR/TN-140+STR, June 1979, doi:10.5065/D6ZP4414
   (given by the user, not shipped), Appendix III, pp. A22 to A29: eight
   cases, x = 10, 100, 1000 and 5000 with m = 1.5 and 1.5 - 0.1i; for
   each, Q_ext, Q_sca, Q_abs and g, and at 0 to 180 degrees every 5
   degrees Re and Im of S1 and S2, the intensity (|S1|^2 + |S2|^2) / 2
   and the degree of polarisation (|S2|^2 - |S1|^2) / (|S2|^2 +
   |S1|^2), printed to six significant digits (four decimals for the
   degree of polarisation). Read from the page images into
   `examples/data/mie/wiscombe1979.csv`; before any use, each row's
   printed intensity and degree of polarisation are recomputed from
   its transcribed S1 and S2 (within one unit of their last printed
   digit plus the rounding of S1 and S2), and every row that fails is
   read again from the image. The tool agrees with each printed value
   within one unit of its last printed digit in at least 99 percent of
   the values, and within ten units in all, apart from misprints, which
   are listed. The user also gave Wiscombe's (1980) paper, Appl. Opt.
   19, 1505-1509, doi:10.1364/AO.19.001505, which prints no values; the
   report's revision of August 1996 could not be had, so the values are
   the 1979 edition's.
2. **OSOAA, one sphere.** OSOAA (section 86's build, commit 8e4914f,
   rebuilt here with gfortran 13.3) writes, for each size parameter of
   its grid (steps of 0.0001 up to 0.1, rising to 1 above 100), Q_ext,
   Q_sca, g and its phase functions I, Q and U (the formulas of its
   `SOS_MIE`, stored in single precision) at its Gauss angles. Two
   refractive indices, 1.05 (its phytoplankton) and 1.20 - 0.01i, to
   x = 1000 at least, with 40 Gauss angles and with 150: Q_ext, Q_sca
   and g within 1e-5 relative, and I, Q and U within 1e-5 of the value
   plus 1e-7 of the largest I at that x, in at least 99.9 percent of the
   values and within 1e-3 relative in all.
3. **OSOAA, a size distribution.** OSOAA's hydrosol cross sections per
   particle and asymmetry factor (its `PM_PHYTO.txt`) for Junge's law
   with nu = 3.5, 4.0 and 4.5 (r_min 0.01 and r_max 200 micrometres, m
   = 1.05, 0.44 micrometre) and a log-normal law: the tool, summing on
   OSOAA's grid by OSOAA's rectangle rule (as its
   `OSOAA_PARTICLES_RAD.F` sums, read for this), agrees within 1e-4
   relative; the difference between that rule and the tool's own fine
   quadrature is reported, with no criterion.
4. **Limits and identities.** With no absorption Q_ext = Q_sca within
   1e-12 relative; S1(0) = S2(0); the phase function integrates to one
   within 1e-6 and its mean cosine is g within 1e-6; for x = 0.001
   Q_sca is (8/3) x^4 |(m^2 - 1)/(m^2 + 2)|^2 and F12/F11 is -sin^2 /
   (1 + cos^2) within 1e-5; for x = 5000 and m = 1.5, Q_ext is within
   0.5 percent of 2; F12^2 + F33^2 + F34^2 = F11^2 within 1e-10 for a
   sphere; and the `ScatteringMatrix` built from a distribution passes
   the package's own checks.

### Documents

The tool's docstring; the data in `examples/data/mie/` and a paragraph
in DATA.md; tests in `tests/test_mie_tool.py` recomputing checks 1 to 3
from the stored values and running check 4; CHANGELOG; NEXT_STEPS. A
patch release, 1.42.1: tools and data only, no public name, and no
shipped value changes.

### Addendum to the plan (2026-12-05, before any result)

The user found Wiscombe's codes in a public repository,
github.com/cfinch/Mie_scattering (commit c1c5413, 2013; no licence file),
which holds his `MVTstNew.f`, the test program of the MIEV package
(whose `MIEV.doc` dates the revised report to August 1996; the report
itself is not there). Its BLOCK DATA `CHEKMI` holds the "correct
answers" of 19 test cases, obtained on a Cray with 14-digit precision
and written to seven significant digits. Only those numbers are used,
read into `examples/data/mie/wiscombe_mvtstnew.csv` by a small reader in
the tool; no code is copied or shipped. A check is added:

1b. **Wiscombe's MVTstNew.** The fifteen cases that are not perfectly
    conducting (cases 5 to 19: m = 0.75, 1.33 - 1e-5 i, 1.5 - 1.0 i and
    10 - 10 i, x from 0.055 to 10 000): Q_ext, Q_sca, g Q_sca, S(0) and
    S(180 degrees), and S1 and S2 at 0, 30, ..., 180 degrees, each
    real and imaginary part: within 1e-6 of the value plus 1e-7 of
    |S(0)| (for the amplitudes) in at least 99 percent of the values,
    and within 1e-4 relative in all. Its small sizes (x = 0.099, 0.055)
    were computed by Wiscombe's small-particle formulas, the tool sums
    the series; differences there are reported as such. The four
    perfectly conducting cases, the Legendre moments and the
    quantities TFORW and TBACK are not posed (the tool does not
    compute them).

### Second addendum to the plan (2026-12-05, before any result)

Reading OSOAA's code and a first run's outputs (formats only, no
comparison) shows that check 3 as written leans on the wrong file:
`PM_PHYTO.txt` prints the cross sections to five digits, and its
"asymmetry factor (no truncation)" is rebuilt from the truncated
Legendre expansion on the Gauss angles (`OSOAA_PARTICLES_RAD.F`, line
1672), not summed from each sphere's g. OSOAA's hydrosol trace
(`-HYD.Log`) prints, at full double precision, the summed extinction and
scattering, the number of particles and the cross sections per particle,
and to four digits the summed P11, P12 and P33 at the Gauss angles.
Check 3 therefore becomes:

3. **OSOAA, a size distribution.** From `-HYD.Log`, for the same Junge
   laws and a log-normal law (OSOAA's secondary mode alone, if it runs
   so): the tool, summing on OSOAA's grid by OSOAA's rule, gives the
   number of particles and the extinction and scattering cross sections
   per particle within 1e-4 relative, and P11, P12 and P33 at the Gauss
   angles within one unit of their fourth printed digit in at least 99
   percent of the values and within ten units in all. The asymmetry
   factor of `PM_PHYTO.txt` and the tool's fine-quadrature values are
   reported, with no criterion.

### Result (1.42.1)

Differences from the plan, all found before the checks were judged
except where said:

- The tool takes psi_n by downward recurrence (Wiscombe's scheme (c),
  p. 13), not upward: upward, psi_1 = sin x / x - cos x loses its digits
  for small x and the asymmetry factor below x = 0.006 was wrong (first
  runs of check 2). A_N starts from Lentz's continued fraction (his Eqs.
  23 to 35) rather than from zero above |mx|: started at |mx| + 16, case
  11 of check 1b (x = 10 000, m = 1.33 - 1e-5 i) was off by 2 percent.
- OSOAA's conventions, read from its code and fixed by its output: the
  value at angle index j lies at the scattering cosine RMU(j) (the
  forward peak is at index +N), U is 2 Re(S1 S2*), and index 0 is
  undefined for hydrosols (`OSOAA_HYDROSOLS.F` sets the cosines at +-1 ..
  N only) and is left out. Its file keeps the size parameter in single
  precision; the double-precision grid it computed at (steps written as
  single-precision literals) is reproduced exactly, every one of the
  13 000 stored values matching, and used. With the single-precision x,
  17 spheres of m = 1.05 near narrow resonances (x = 1447.0001 among
  them) differed by up to 8e-4; with OSOAA's own x none does.
- Check 1's transcription: 296 rows of S1, S2, intensity and degree of
  polarisation and eight rows of efficiencies. Every row's printed
  intensity and polarisation were recomputed from its S1 and S2; where a
  row failed, every single-digit reading of the row was tried, and a
  reading was taken only when it was the one that fits and the printed
  glyph allows it (a broken 0, 0 and 8, 3 and 9, 5 and 6); where several
  fit, the cells were left empty. Nineteen readings were taken that way
  (and, through broken glyphs, two efficiencies, each equal to what the
  other two give, and A29's asymmetry factor, read 0.950650), and twelve
  cells left empty (DATA.md section 58). One of those empty rows, A29
  at 40 degrees, was first left with only S1 empty and S2 as read; check
  1's first run disagreed with its S2 real part, and the rule, applied
  to the row as it should have been, emptied S2 too. That is the only
  change made after a check was run.

1. **Met: 1794 of the 1796 values** printed in Wiscombe's Appendix III
   agree with the tool within one unit of their last printed digit,
   and all but one within ten (`examples/data/mie/wiscombe1979.csv`,
   the transcription, and `wiscombe1979_check.csv`, the tool beside
   it). The other is 1.05 units (A27, Re S1 at 30 degrees). The one
   beyond ten is a misprint: A22 (x = 10, m = 1.5) prints Re S2 at 10
   degrees as 0.455224E+02, where its own intensity and degree of
   polarisation need 0.456224E+02 and the tool gives 45.62235.
1b. **Met: 524 of the 525 values** of Wiscombe's MVTstNew within 1e-6
   of the value plus 1e-7 of |S(0)|, and all within 1e-4 of the value
   plus the same (`examples/data/mie/mvtstnew.csv`). The one is g Q_sca
   for x = 0.099 and m = 0.75, 1.7e-6 relative, a size his code takes by
   its small-particle formulas.
2. **Met: 14 976 000 of the 14 976 000 values** of I, Q and U within
   1e-5 of the value plus 1e-7 of the largest I, the largest 0.31 of
   that, and Q_ext, Q_sca and g within 1e-5 relative in all 26 000
   spheres, the largest 9.3e-7 (`examples/data/mie/osoaa_sphere_*.csv`:
   m = 1.20 - 0.01 i to x = 1099 and m = 1.05 to x = 4299, 4900 and
   8100 spheres each, with 40 and with 150 Gauss angles).
3. **Met.** For Junge's law with nu = 3.5, 4.0 and 4.5 and a log-normal
   law (r_m 1 micrometre, sigma 0.5), m = 1.05, 0.44 micrometre in water
   of index 1.34: the number of particles agrees exactly, the cross
   sections per particle within 1.2e-9 relative, and P11, P12 and P33 at
   the Gauss angles in all 984 values within half a unit of the fourth
   printed digit (`examples/data/mie/osoaa_granu_*.csv`). Reported, with
   no criterion (`osoaa_granu_report.csv`): the tool's own quadrature
   gives cross sections 0.45, 0.52 and 0.58 percent below OSOAA's sum
   for the three Junge laws (its rectangle rule over r^-nu just above
   r_min) and 0.016 percent above for the log-normal; OSOAA's printed
   asymmetry factors (0.98346, 0.96487, 0.91320, 0.99383), rebuilt from
   its truncated expansion, lie 0.0033 to 0.0039 above the tool's
   (0.97998, 0.96099, 0.90951, 0.99057).
4. **Met.** Q_ext = Q_sca within 3.1e-16 relative with no absorption;
   S1(0) = S2(0) exactly; the phase function integrates to one within
   3e-11 and its mean cosine is g within 1.3e-12; at x = 0.001, Q_sca is
   Rayleigh's within 3.5e-7 and F12/F11 within 4.4e-8; at x = 5000 and m
   = 1.5, Q_ext is 2.0086, 0.43 percent above 2; F12^2 + F33^2 + F34^2
   = F11^2 within 8.8e-16; a `ScatteringMatrix` built from a Junge
   distribution is accepted by the package (`tests/test_mie_tool.py`).
   The sign of F34 is the tool's (Im(S2 S1*)), not checked against the
   package's measured matrices.

## 168. The Monte Carlo engine made faster, with the same results bit for bit (1.42.2): the plan

The checks of sections 165 and 166 took hours, and NEXT_STEPS.md kept a
note to make the checking tools faster. Measured on section 166's
layered Raman problem with the matrix (2026-12-05), the package's own
runs are about nine tenths of a check's time (about 3.2 ms a photon,
against 1.45 ms for `tools/polarised_raman.py`'s), and within them the
engine's own array work (`_simulate`, 15.5 of 35 s), table interpolation
(`numpy.interp`, 5.8 s) and cross products (3 s) lead. Shown that a
faster tool would save about 5 percent, the user chose on 2026-12-05 to
make the package's engine faster without changing its results, in numpy
(no new dependency).

### What may change

Only how `jerlov/monte_carlo.py` and `jerlov/polarisation.py` compute:
arrays not built twice, work not repeated for photons or quantities
that do not need it, the same values reused. No random draw is added,
removed or reordered, and no floating-point operation that sets a
result is reordered or replaced by another formula, so that every
result is the same to the last bit. No public name, argument, default
or document of behaviour changes.

### Checks, set now

1. **The same results.** For each of the four public Monte Carlo
   functions, problems covering their paths (the scalar equation and a
   matrix; a flat surface, waves with one facet and with all; a bottom
   and none; a Petzold station and a Fournier-Forand; one layer and
   several; Raman light homogeneous and in layers): every field of the
   result, `inputs` and `left_out` included, is equal bit for bit
   (`numpy.array_equal`, NaN equal to NaN) to the package's at b012b2d
   (1.42.1). Eleven problems at least.
2. **The tests.** The whole test suite and every example pass with no
   test or stored value changed.
3. **Faster.** Reported: the wall time of section 166's layered Raman
   problem with the matrix (5000 photons, two batches), of the scalar
   `monte_carlo_light_field` (one water, a flat surface) and of one with
   waves and all facets, before and after, on this machine. The release
   is made only if the first is at least 20 percent faster; otherwise
   the work is recorded here and not released.

### Documents

CHANGELOG; NEXT_STEPS. A patch release, 1.42.2: no result changes.

### Result (not released)

The changes: each phase function's logarithm taken once with its table
(`_log_table`; `_per_sr` still takes it itself for a table built
elsewhere); one water's or particles' table and matrix used directly
when there is one kind; in the loop over depths the photons' weights,
`abs(mu)`, the masks of up and down and each weight times path taken
once, and the radiance cells skipped when no photon is in them; cross
products built into one array without `numpy.stack`.

1. **Met.** All 883 fields of 13 problems (the scalar equation and the
   matrix; a flat surface, waves with one facet and with all; a bottom
   and none; a Petzold station and Fournier-Forands; an overcast sky;
   two and three layers; Raman light homogeneous and in two layers) are
   equal bit for bit to the package's at b012b2d.
2. Not run: the work is not released (below).
3. **Not met.** Section 166's layered Raman problem with the matrix took
   29.3, 29.2 and 27.9 s against 30.2 and 31.3 s before, about 7 percent
   faster, short of the 20 percent set; the two scalar problems moved
   within the scatter of repeated runs (2.3 to 2.7 s before and after).
   What is left of the time is in work the condition of bit-for-bit
   results leaves as it is: interpolating the matrices' tables (17
   percent), turning Stokes vectors from one plane to another, and
   drawing directions. Rewriting the interpolation with the same formula
   as `numpy.interp` was left out, as its rounding is numpy's own and the
   tests run on numpy from 1.24 on.

So 1.42.2 is not released. The changes stay on dev, whose results are
those of 1.42.1 bit for bit, for a later release to carry.

## 169. Mie scattering in the package: `mie_junge`, `mie_lognormal` and `MieScattering` (1.43.0): the plan

Section 167 put Mie theory in `tools/mie.py` and checked it against
Wiscombe (1979) and OSOAA. NEXT_STEPS.md section 7 had kept Mie theory
out of the package ("an example, with the particles' distribution given
by the user, no guessed default"). Shown two forms, the user chose on
2026-12-05 to put it in the package so that its result goes straight
into the Monte Carlo functions, as their phase function and as their
matrix, for Junge's law and the log-normal law. Section 7's line
becomes: Mie theory is in the package with the distribution, its
parameters and the refractive indices always given by the caller,
none of them defaulted.

### The public names (159 to 162)

- `mie_junge(wavelength_nm, /, *, slope, r_min_um, r_max_um,
  refractive_index, medium_refractive_index)`: Junge's law, the number
  of particles per radius r^-slope from r_min to r_max and none outside
  (OSOAA's hydrosols, its Eq. 11).
- `mie_lognormal(wavelength_nm, /, *, r_mode_um, sigma,
  refractive_index, medium_refractive_index)`: the log-normal law (its
  Eq. 12), summed over r_mode exp(+-6 sigma).
- `wavelength_nm` in vacuum; `medium_refractive_index` the water's, so
  that the size parameter is 2 pi r n_medium / lambda;
  `refractive_index` the particles' relative to the water, a complex
  number whose imaginary part, zero or positive, absorbs (n + ik; the
  engine uses Wiscombe's m = n - ik). Every argument is required and
  checked; none has a default.
- Both return a `MieScattering`, frozen: the cross sections per
  particle (extinction, scattering, absorption, in square
  micrometres), the single scattering albedo, the asymmetry factor, the
  backscatter ratio, the phase function on its table of angles (0 and
  600 angles from 0.001 to 180 degrees, spaced evenly in their
  logarithm), the matrix as a `ScatteringMatrix`, and `inputs`; and the
  methods `phase_function(angle_deg)` (per steradian, log-linear
  between the table's angles), `cumulative(angle_deg)` (the share
  scattered within the angle) and `mean_cosine()`, which the Monte
  Carlo functions use as they use a `FournierForand`'s.

### The method

`tools/mie.py`'s sphere (Lentz's A_N, psi by downward recurrence) moves
into a private module. A distribution is summed by Gauss-Legendre
quadrature in ln r, 200 nodes per factor e of radius (at least 64),
each sphere weighted by its number and, for the phase function and the
matrix, by its scattering cross section. The table's phase function is
normalised so that the trapezoid in angle of 2 pi p sin(theta) over
the table is one, and `cumulative` uses the same rule. The Monte Carlo
functions accept a `MieScattering` wherever they accept a
`FournierForand` (`phase_function`, `WaterLayer`), and its
`matrix` as `polarisation`; their engine does not change.

### Checks, set now

1. **One sphere**: the package's private sphere gives section 167's
   checks 1 and 1b again with the same criteria (Wiscombe's Appendix
   III and MVTstNew, from the stored transcriptions), and equals
   `tools/mie.py` to 1e-12 relative on them.
2. **Distributions**: summed on OSOAA's grid by OSOAA's rule, the
   package gives section 167's check 3 again with its criteria; its own
   quadrature agrees with one of twice as many nodes within 1e-4
   relative in the cross sections and the asymmetry factor and within
   1e-3 in the phase function at its table's angles above 0.1 degree,
   for the four distributions of that check and an absorbing one (m =
   1.20 + 0.01i).
3. **The table**: `cumulative(180)` is 1 and `mean_cosine()` is the
   series' asymmetry factor within 1e-3; the backscatter ratio from the
   table and the series' agree within 1e-3 relative; the ratios satisfy
   the `ScatteringMatrix`'s own checks.
4. **In the Monte Carlo, against an independent implementation**:
   `tools/polarised_underwater.py` given the same `MieScattering` (its
   `CutParticles` takes any object with `phase_function` and
   `cumulative`, and the matrix's table) and `monte_carlo_light_field`
   given it as `phase_function` and its matrix as `polarisation`, in a
   clear water and a turbid one, the sun at 30 and 60 degrees: `lu`'s
   I, Q and U at 1, 2, 5 and 10 m within 3 SE (combined) + 1e-4 of the
   value in at least 95 percent of the 48 values, and the scalar `lu`
   in at least 95 percent of the 16.
5. **The inputs**: each argument missing, of the wrong type or out of
   range (a slope that is not finite and positive; radii not positive,
   or r_min not below r_max; sigma not positive; the real part of the
   relative index not positive or its imaginary part negative; the
   medium's below 1) is refused; the tests of public inputs run the new names;
   the Monte Carlo functions refuse other objects as before.

### Documents

The module's docstring and the functions'; `docs/api.rst`,
`docs/choosing.rst`, the topic on phase functions; the public inputs'
calls; the public names' count (162); `.zenodo.json` (the new module
named); CHANGELOG (with section 168's change, which dev carries);
NEXT_STEPS (section 7's line). A minor release, 1.43.0.

### Result (1.43.0)

Differences from the plan, each found by a first run of checks 2 to 4
and the method changed before those checks were run again; the plan's
criteria stand:

- **The quadrature.** With 200 nodes per factor e of radius alone, the
  phase function of Junge's laws to 200 micrometres (x to 3800) moved
  by up to 7 percent above 0.1 degree when the nodes were doubled, and
  the table's backscatter ratio was 3.5 percent from the series': large
  spheres' side and back scattering oscillates with x and the nodes were
  about 19 apart in x. Above x = 100 the radii are now taken in x,
  Gauss-Legendre on panels of 2.5 with 10 nodes (about 0.25 apart), as
  OSOAA takes large spheres in x; below it as planned. Shown that
  accuracy and time could not both be had, the user chose accuracy
  (2026-12-05).
- **The table's angles.** Spaced evenly in their logarithm, they lay
  about 3 degrees apart near 150 degrees, and the backscatter ratio
  from the table was 0.3 percent below the series'. The table is now 0,
  300 angles from 0.001 to 10 degrees evenly in their logarithm, and
  every 0.5 degree from 10.5 to 180 (641 angles).
- **The series' backscatter ratio**, check 3's reference, divides the
  backward half (Gauss-Legendre, 400 nodes) by each sphere's exact
  total, x^2 Q_sca / 2: with Gauss-Legendre on the forward half too,
  the largest spheres' diffraction peak (some 0.015 degree wide) was
  missed and the reference itself was off (2.748e-3 against 2.6614e-3
  for Junge 3.5, which 1600 nodes moved to 2.674e-3).
- **Speed.** The sphere's recurrences run on Python floats and its sums
  over angles as real products of one stack: the same formulas, the
  package's values within 2.2e-15 of `tools/mie.py`'s (complex division
  rounds differently in Python and numpy). A call for Junge 4.0 to 200
  micrometres takes 34 s (16 162 spheres) where the first quadrature
  took 10 s and the finer one, before this, 3 minutes.
- At the user's request a step of 0.125 in x was tried for Junge 3.5:
  the largest change on halving it fell to 1.04e-3 at 164.5 degrees,
  7.6e-4 at 178.5 and 8.3e-3 at 180, for 81 s a call. Not met either,
  so the step stays 0.25 and the limit is stated (the user's choice:
  publish with the limit recorded).

1. **Met: 1794 of the 1796 values** of Wiscombe's Appendix III and
   **524 of the 525 values** of MVTstNew, as in section 167 (the same
   misprint and the same small-particle value apart); the package's
   sphere is within 2.2e-15 of `tools/mie.py`'s, far inside 1e-12.
2. **Partly met.** On OSOAA's grid by OSOAA's rule the package gives
   the number exactly, the cross sections within 1.2e-9 and all 984
   phase matrix values within half a unit of the fourth digit
   (`examples/data/mie/package_granu_*.csv`). Doubling the nodes
   (`package_sums.csv`) moves the cross sections and the asymmetry
   factor by at most 9.5e-7 in all five distributions, and the phase
   function above 0.1 degree by at most 7.0e-4 (Junge 4.5), 8.2e-7
   (log-normal) and 1.3e-7 (absorbing), but by 1.4e-02 for Junge 3.5
   and 7.4e-03 for Junge 4.0: **not met** for those two. For Junge 3.5
   the change is at most 1.4e-5 below 10 degrees, 1.94e-3 from 10 to
   170 (at 165.5), 2.5e-3 from 170 to 179 and 1.37e-2 at 180 itself,
   the glory of the largest spheres. `mie_junge`'s docstring says so.
3. **Met.** `cumulative(180)` is 1 exactly; the table's mean cosine is
   within 1.0e-5 of the series' asymmetry factor, and its backscatter
   ratio within 3.0e-4 of the series' (Junge 3.5; 1.4e-4, 9.6e-5,
   1.1e-4 and 2.3e-6 for the others); the matrix is a
   `ScatteringMatrix`, which checks itself.
4. **Met: 47 of the 48 values** of `lu`'s I, Q and U agree with
   `tools/polarised_underwater.py` given the same `MieScattering`, the
   largest 3.44 standard errors (I at 10 m, the clear water, the sun at
   60 degrees), and **16 of the 16** scalar values, the largest 2.19
   (`examples/data/mie/package_layers.csv`; Junge 4.0 from 0.05 to 20
   micrometres, m = 1.05 + 0.0005i, 450 nm; the tool's clear and turbid
   waters, the sun at 30 and 60 degrees). A run with the first
   quadrature had given 46 of 48 and 16 of 16.
5. **Met.** Each wrong input listed is refused (`tests/test_mie.py`),
   the public inputs' tests run the new names (162), and the Monte Carlo
   functions name a Mie result in `inputs`.

### Why the back of the wide Junge laws does not converge (two probes, not checks)

Asked by the user what physics might be missing, two probes were run
after the result; neither is a check of the plan.

- One sphere of m = 1.05, its F11 over x^2 Q_sca every 0.001 in x over
  five units: near x = 3000 its value at 180 degrees peaks at 24 times
  its median and half its sum lies in 13 percent of the samples (at 165
  degrees, 7.8 times and 25 percent); near x = 300, 2.3 times and 29
  percent. Large non-absorbing spheres' backscattering sits in narrow
  peaks in x (resonances, and the glory's interference), which a sum
  0.25 or 0.125 apart in x samples by chance.
- The same Junge law (slope 3.5, to 200 micrometres) with m = 1.05 +
  1e-4 i: doubling the nodes moves the phase function by at most
  2.4e-6 below 10 degrees, 7.8e-4 from 10 to 160, 7.7e-4 from 160 to
  179 and 5.7e-4 at 180, all within the plan's 1e-3, against 1.37e-2
  at 180 with no absorption. A little absorption damps the peaks.

Mie theory is exact for the spheres it describes; what fails to
converge is the sum over a law of ideal, non-absorbing spheres in the
very direction where their resonances and glory concentrate. Real
particles are neither spheres nor without absorption; their departure
from spheres is a candidate in NEXT_STEPS.md (the user added it on
2026-12-05).

## 170. Spheroids in tools: `tools/tmatrix.py` (1.43.1): the plan

Section 169 put Mie theory in the package and found that the back of
wide Junge laws of large non-absorbing spheres does not converge, because
the spheres' resonances and glory sit in narrow peaks in size; real
particles are not spheres. NEXT_STEPS.md (the user added it on
2026-12-05) puts the scattering of non-spherical particles next, with
randomly oriented spheroids by the T-matrix method as the first
candidate. Shown three ways (a tool first, a public function at once, a
report from the literature only), the user chose on 2026-12-09 the tool
first, as with Mie theory (1.42.1, section 167). The package does not
change; whether it takes spheroids is decided later, in a section of its
own.

### The sources

- M. I. Mishchenko, L. D. Travis and A. A. Lacis (2002), *Scattering,
  Absorption, and Emission of Light by Small Particles*, Cambridge
  University Press, which its first author makes free to read at
  www.giss.nasa.gov/staff/mmishchenko/books/ (`book_2.pdf`, read here;
  not shipped). Chapter 5 gives the T-matrix method for rotationally
  symmetric particles by the extended boundary condition method (EBCM,
  section 5.8), the analytical average over orientations (sections 5.4
  to 5.6, after Mishchenko 1991, J. Opt. Soc. Am. A 8, 871), the
  expansion of the scattering matrix in generalised spherical functions
  (section 4.11) and the code's practice (section 5.11), with benchmark
  tables.
- Mishchenko's double-precision code for randomly oriented, rotationally
  symmetric particles, `tmd.lp.f` with `lpd.f` and `tmd.par.f` (last
  update 08/06/2005), from www.giss.nasa.gov/staff/mmishchenko/tmatrix/.
  Its header says it "can be used without limitations in any
  not-for-profit scientific research". It is built here with gfortran
  13.3 as a reference to compare against, the way OSOAA was (section
  86); it is not copied, translated or shipped. Its outputs, and the
  numbers printed in its header, are data for the checks.

### The tool

`tools/tmatrix.py`, written from the book's formulas, not from the code:

- One spheroid with semi-axes a (horizontal) and b (along the axis of
  rotation), given by the axis ratio a/b (above 1 oblate, below 1
  prolate) and the radius of the sphere of equal volume or of equal
  surface, the wavelength in the medium and the relative refractive
  index m = n + ik with k >= 0 for absorption (the book's sign): the
  T matrix in the particle's frame, block by block in m, by the EBCM
  (Eqs. 5.180 to 5.209 and 5.265), with the spherical Bessel functions
  as in section 5.11.1, Gauss quadrature over the surface, and the
  book's convergence procedure (Eqs. 5.266 to 5.269, the accuracy DDELT
  and the multiplier NDGS as arguments). The inversion is LAPACK's LU
  with partial pivoting through NumPy, in double precision.
- Random orientation by the analytical average: the extinction and
  scattering cross sections (Eqs. 5.107, 5.141), the expansion
  coefficients alpha_1 to alpha_4 and beta_1, beta_2 (Eqs. 5.122 to
  5.137 and 4.109 to 4.114) with Clebsch-Gordan coefficients (Appendix
  D), and the normalised scattering matrix F11, F22, F33, F44, F12, F34
  at any angles (Eqs. 4.75 to 4.80).
- Averaging over sizes as in Eqs. (5.272) to (5.275): over radii and
  weights the caller gives, and, for the checks, over the power law of
  Hansen and Travis (Eq. 5.244, given r_eff and v_eff) on Gauss points.
- A `jerlov.ScatteringMatrix` from the result, as `tools/mie.py` builds
  one, so that the package's Monte Carlo can take a spheroid's matrix.

Its reach is the code's in double precision: the book's Table 5.6 gives,
for m = 1.311, surface-equivalent size parameters up to about 38 for
a/b = 2 with LU factorisation, fewer for flatter shapes. Ocean particles
of a few micrometres at visible wavelengths are beyond that; what the
tool can reach is recorded, not stretched.

### Checks, set now

1. **The code's header.** `tmd.lp.f` prints, as "produced by the code
   in its current setting", two cases: oblate spheroids a/b = 2, m =
   1.53 + 0.008i, wavelength 0.5, the power law with r_eff = 1.0 and
   0.5 (v_eff 0.1, surface-equivalent radii) on 7 and 4 Gauss points:
   C_ext, C_sca, the albedo and the mean cosine (six digits), the
   expansion coefficients (five decimals) and F at every 10 degrees
   (four decimals). With the same size quadrature and DDELT = 0.001,
   the tool agrees within one unit of the last printed digit in at
   least 99 percent of the values and within five units in all.
2. **The book's tables.** Tables 5.8 and 5.9 (oblate spheroids a/b =
   1.8, m = 1.53 + 0.008i, wavelength 0.63 micrometre, the power law
   with r_eff = 0.6 and v_eff = 0.2, 500 Gauss points; the text's C_ext,
   C_sca, albedo, mean cosine, r1 and r2, "accurate to within +-1 in the
   last decimals given"), read from the page images into
   `examples/data/tmatrix/`: within one unit of the last printed digit
   in at least 99 percent of the values and within five units in all.
   Tables 5.1 and 5.2 (the same law of spheres, the book's Mie code) are
   checked the same way with the tool at a/b = 1.000001 (the book's own
   advice for spheres) and with `tools/mie.py`.
3. **The built code, one spheroid in random orientation.** A grid of
   refractive indices that include ocean particles (1.05, 1.10, 1.20 +
   0.01i and 1.53 + 0.008i), axis ratios 0.5, 0.67, 1.5, 2 and 3, and
   surface-equivalent size parameters from 0.5 up to where the built
   code converges, at most 30. The code's printed precision is too short
   for this check, so its print statements are widened (the only change
   to it, recorded with the data). With the code's own n_max and number
   of surface points passed to the tool, C_ext, C_sca and the mean
   cosine within 1e-6 relative, and the expansion coefficients and F at
   every degree within 1e-6 of F11(0), in at least 99 percent of the
   values and within 1e-4 in all. With the tool's own convergence, the
   same quantities are reported with no criterion.
4. **Spheres.** At a/b = 1.000001 the tool agrees with `tools/mie.py`
   (C_ext, C_sca and the mean cosine within 1e-6 relative, F within
   1e-6 of F11(0)) for m = 1.05, 1.20 + 0.01i and 1.53 + 0.008i and x
   from 0.5 to 30.
5. **Identities.** With no absorption C_ext = C_sca within 1e-6
   relative; the phase function integrates to one within 1e-6 and its
   mean cosine is alpha_1(1) / 3; F12 = F34 = 0 and F22 = F33 at 0
   degrees and F12 = F34 = 0 and F33 = -F22 at 180 degrees within 1e-8
   of F11; the inequalities of van der Mee and Hovenier (1990) on the
   expansion coefficients that the code tests, as the book states them;
   and the `ScatteringMatrix` built from a result passes the package's
   own checks.

### A report, with no criterion

Within the tool's reach, the backscattering ratio of randomly oriented
spheroids against spheres of the same volume, for m = 1.05 and the
axis ratios of check 3, one size at a time and over a power law: how far
shape alone moves the share scattered backwards, which section 169 met
from the side of spheres. It is a number for these shapes and sizes, not
a claim about ocean particles, whose shapes and sizes the tool does not
know.

### Documents

The tool's docstring; the data in `examples/data/tmatrix/` with the
built code's outputs, the header's numbers and the book's tables; a
note in DATA.md on the sources and the reading of the tables; tests in
`tests/test_tmatrix_tool.py` recomputing checks 1, 2 and 4 and parts of
3 from the stored values, and running check 5; CHANGELOG; NEXT_STEPS.
A patch release, 1.43.1: tools and data only, no public name, and no
shipped value changes. Its commits and pull request are by Claude, at
the user's word (2026-12-09).

### Addendum to the plan (2026-12-09, after a first comparison, before the checks were run)

While the tool was written, it was run against the built code's two
header cases with its own convergence procedure, and against `tools/mie.py`
for spheres; that first comparison changes how checks 1 to 3 are posed.

- **The orders.** DDELT = 0.001 sets the accuracy of the expansion
  coefficients to about 1e-3 (the book's section 5.11.1), so two
  correct codes that choose n_max, n~_max or the surface points
  differently differ in the fifth decimal. With its own convergence
  the tool met the header's C_ext and C_sca within 2e-5 relative but
  its coefficients differed by up to 3.4e-4. To compare at the printed
  digits, the code's own choice per size is used: its main program
  carries a commented `PRINT 6070` of the size index, n_max, n~_max and
  its number of Gauss points on half the range; checks 1 to 3 turn it
  on (with the widened prints, the only changes to the code, made by
  `patch_reference` in the tool) and pass those orders to the tool,
  with 2 x NGAUSS points over [-1, 1]. The tool's own procedure stays
  the book's (Eqs. 5.266 to 5.269); its results are reported beside
  the code's, with no criterion.
- **Read from the code.** To know what to pass, the code's main program
  was read where it chooses the orders and sums the cross sections
  (from `DO 500 INK=1,NK` to `CALL GSP`): it raises n_max from x_v +
  4.05 x_v^(1/3) (x_v of the volume-equivalent radius), compares the
  full sums over n of the m = 0 block, takes n~_max from the size of
  single terms, raises the Gauss points one at a time, sums C_sca over
  n, n' and m up to n~_max and C_ext over n up to n_max and m up to
  n~_max. The tool sums the cross sections the same way, which the
  book's Eqs. (5.107) and (5.141) leave open (they are infinite sums);
  with these sums alpha_1 at s = 0 is one. Nothing else was read; no
  code was copied.
- **A slip found by the first comparison.** The first Clebsch-Gordan
  routine lost the downward half of the recursion when asked for fewer
  orders than n + n1; it was fixed before any check (the identity
  pi sum D = C_sca of the averaging then holds to 1e-15).
- **The sign of F34.** For spheres the book's b2 (Table 5.2, positive at
  10 degrees) is the negative of `tools/mie.py`'s F34 = Im(S2 S1*), the
  two sources' conventions for the time factor and the refractive
  index (m = n + ik against n - ik). Check 4 compares b2 with
  -Im(S2 S1*). The package's Mie functions follow `tools/mie.py`; the
  `ScatteringMatrix` the tool builds follows them too (F34 = -b2 / a1),
  so that a sphere gives the package's matrix. Which sign the package's
  Stokes V needs is not settled here: neither measured matrix in the
  package has an F34 (Voss and Fry did not measure it; Kokhanovsky's
  fit sets it to zero).
- **Check 5's equality** C_ext = C_sca with no absorption is posed on
  sums over the same orders (all n, n', m up to n_max); with C_ext to
  n_max and C_sca to n~_max they differ by the truncation, which is
  reported.
- **Check 3's grid** stores, per case, the cross sections, the mean
  cosine and the expansion coefficients of both, and F of both every
  10 degrees, with the largest difference over every degree; storing F
  at every degree for both would make the data some 8 MB.

### Result (1.43.1)

Differences from the plan and its addendum, all made before the checks
were judged unless said:

- **Check 2's accuracy.** At DDELT = 0.001 the built code and the tool,
  agreeing with each other within 1e-9, differ from the book's Table 5.8
  by up to 23.3 units of the fifth decimal. The code reproduces the
  tables at DDELT = 1e-5 and below; check 2 runs it at 1e-6 and passes
  its orders to the tool (found while the check was run, before it was
  judged; DATA.md section 59).
- **n~_max and spheres.** The n~_max of Eq. (5.269), judged on the
  cross sections of the m = 0 block, is too small for the angular
  detail of weakly refracting spheres: at m = 1.05 it leaves F off by up
  to 1.4e-4 of its largest value even at DDELT = 1e-7, while with all
  orders the tool equals `tools/mie.py`. Checks 2 (spheres) and 4, and
  the report, use all orders (n~_max = n_max); found in check 4's first
  run, which was run again.
- **The tool's search** for n_max is bounded to 40 steps from its start
  (x + 4.05 x^(1/3) of the largest semi-axis): in double precision some
  shapes never settle, and the first grid run spent its time there. It
  then says the case did not converge.
- **Threads.** The checks ran with one BLAS thread per process; four
  processes with four threads each slowed one another tenfold.

1. **Met.** All 800 values of the code's two header cases (C_ext,
   C_sca, the albedo and the mean cosine, the expansion coefficients and
   F) within half a unit of their last printed digit (at most 0.498),
   with the code's orders; the built code's own output reproduces them
   to the same rounding.
2. **Met.** Tables 5.8 and 5.9 with the text's numbers (330 values):
   all within 0.499 units. Tables 5.1 and 5.2 (274 values): all within
   0.499 units both by `tools/mie.py` on 500 Gauss points and by the
   tool at a/b = 1.000001.
3. **Not met as set.** Of 180 cases the built code ran 171; it stopped
   on a/b = 3 at x = 25 and 30 for three indices and at x = 20 to 30 for
   1.53 + 0.008i. 162 of the 171 (94.7 percent) agree within 1e-6 in
   C_ext, C_sca and the mean cosine and in the expansion coefficients
   and F every degree over F11(0); 167 within 1e-4. The nine others are
   the largest sizes of their shapes, near the limits of the book's
   Table 5.6, apart from one: the smallest case (m = 1.05, a/b = 1.5,
   x = 0.5), whose mean cosine 0.042353 differs by 1.24e-6 relative, 5e-8
   absolute. For the eight, a probe added after the run
   (`stability`: the largest change of C_ext or C_sca when the surface
   points rise by 2 or 4 or n_max by 1 or 2) gives 2.1e-5 to 5.7, against
   at most 1.6e-4 in the 162 that agree; in each, the two codes differ
   by no more than 1.6 times what the probe moves one of them. The
   inversion of Q is ill-conditioned there and rounding decides the
   result: those numbers are unreliable from either code, which the
   code's own convergence test does not catch. With its own convergence
   the tool refused nine cases (among them six of the eight) and in the
   162 others differed from the code by up to 1.6e-4 in C_ext and
   1.3e-3 in the mean cosine, the size DDELT = 0.001 allows.
4. **Met.** With all orders and DDELT = 1e-7: C_ext within 2.6e-9, C_sca
   within 2.6e-12 and the mean cosine within 8.1e-12 relative of
   `tools/mie.py`, and F within 6.9e-9 of its largest value, for the 27
   spheres; b2 is the negative of Im(S2 S1*) throughout.
5. **Met** on the 76 of 80 cases that converged (a/b = 3 at x = 20 did
   not, for any index). Without absorption C_ext = C_sca within 5.5e-7
   over all orders (with C_ext to n_max and C_sca to n~_max, within
   1.2e-4); alpha_1^0 = 1 within 3.1e-15; the phase function integrates
   to one and its mean cosine is alpha_1^1 / 3 within 2.7e-12; at 0 and
   180 degrees F12, F34, F22 - F33 and F33 + F22 vanish exactly as
   evaluated; (4.89) holds to rounding (alpha_1^0 exceeds 1 by 2.7e-15)
   and (4.90) holds. The `ScatteringMatrix` built from a spheroid is
   accepted by the package, and for a sphere its F34 is the package's
   Mie functions' (`tests/test_tmatrix_tool.py`).

### The report: shape and the share scattered backwards

For m = 1.05, all orders, DDELT = 1e-6, spheroids against the sphere of
the same volume (`examples/data/tmatrix/backscatter.csv`): at x_v = 1 the
spheroids scatter 0.90 to 0.99 times the sphere's share backwards; at
x_v = 2, 1.11 to 1.47 times; at x_v = 5, 1.03 to 1.31 times; at x_v = 10
to 20, 0.92 to 1.05 times. Over the power law with v_eff = 0.2, 1.04 to
1.30 times for r_eff = 3 / k and 1.02 to 1.08 times for r_eff = 6 / k.
a/b = 3 did not converge from x_v = 10. For these shapes and sizes,
shape alone moves the share by up to about half near x_v = 2 and by a
tenth or less from x_v = 10; nothing here says what ocean particles do,
whose shapes and sizes, mostly beyond x = 20, the tool does not reach.

## 171. The extended-precision reference, and why the tool's double precision fails first (1.43.2): the plan

Section 170's check 3 missed for nine cases, and its result put eight of
them down to rounding in an ill-conditioned inversion that leaves "those
numbers unreliable from either code". The user asked, on 2026-12-09, to
go on in the order proposed then: first build Mishchenko's
extended-precision code to learn the right values of those cases, then
give the tool more precision, then decide about larger particles.

### What was done before this plan (2026-12-09)

- **The extended-precision code built.** `tmq.lp.f`, `lpq.f` and
  `tmq.par.f` from the same page (REAL*16; same terms) call IBM XL
  Fortran's specific quad intrinsics (QCONJG, QSQRT, QFLOAT, QCMPLX,
  QMAX1 and others) and a Q edit descriptor, which gfortran lacks;
  `quad_for_gfortran` in the tool renames them to the generic intrinsics
  of the same kind, the only change besides `patch_reference`'s. Built
  so, it reproduces the numbers printed at its own head (C_ext 6.20059,
  C_sca 6.08811, albedo 0.981861, mean cosine 0.795853).
- **The eight cases and two stable controls** were run with it at the
  orders its own convergence chooses (the same n_max as the
  double-precision code). Against its C_sca, the double-precision code
  is off by 5e-7 to 8e-4 and the tool by 2.1e-5 to 12.5 percent; in the
  two controls all three agree within 1e-8. **Section 170 was wrong to
  call both codes unreliable there: the double-precision code stays
  close; the tool is what fails.** This section corrects it (section
  170 is not edited).
- **Probes of the tool (m = 1.53 + 0.008i, a/b = 3, x = 15, the worst
  case).** Inverting the tool's float64 Q and RgQ at 40 digits (mpmath)
  changes nothing: the error is in Q, not in its inversion. The
  spherical Bessel functions agree with mpmath within 2.4e-14 and
  computing the angular functions at 40 digits changes C_sca by under
  2 percent of the error. Dumping the code's Q and RgQ (a write added
  for this diagnosis only, not used as data): RgQ agrees within 6.6e-11
  in every block; Q agrees except in the elements that carry the
  Hankel function at large n in the blocks m = 0 and 1, where the
  condition number of the tool's Q is 8 to 85 times the code's. One
  such element evaluated at 50 digits from the book's Eqs. (5.196) to
  (5.199) is within 1.6 percent of the tool's value and far from the
  code's, so the code's Q is not the book's term for term there, yet
  its T is the better. Why is not known.
- To learn this, the code's routines that build Q (TMATR, VARY) and
  invert it (TT) were read; nothing was copied.

### The plan

1. **The reference data.** The ten cases with the extended-precision
   code, stored in `examples/data/tmatrix/quad.csv` beside the
   double-precision code and the tool; a test that the build reproduces
   the code's printed header.
2. **Find the source.** Compare the tool's and the code's Q block by
   block against a high-precision evaluation (mpmath, a tools-only
   dependency for this check) of the same quantity, to establish which
   convention or arrangement the code uses for the Hankel elements and
   whether it is an exact rewriting of the book's terms. Read further
   in the code only where the book is silent, and say so.
3. **Fix the tool if the cause is found**, from the book's formulas or
   an equivalent stated and derived here; then the tool must agree with
   the extended-precision code in the ten cases within 1e-4 relative in
   C_ext, C_sca and the mean cosine, and every check of section 170 must
   still pass at its stored values (checks 1, 2, 4, 5 unchanged; check 3
   rerun and reported).
4. **If no cause is found**, the tool gains an option to build Q in
   higher precision (mpmath), and the same 1e-4 criterion applies; its
   cost is reported.
5. Extended precision for larger particles, and whether to go beyond
   the EBCM, stay for a later section, as proposed.

A patch release, 1.43.2: tools and data only, no shipped value changes.
The default author.

### Result (1.43.2)

**The cause.** The tool took its surface points from NumPy's
`polynomial.legendre.leggauss`, whose points are right to one unit in
the last place but whose weights are right only to about 1.4e-11
relative at 150 points and 5.7e-10 at 400. In the blocks m = 0 and 1 the
Hankel terms of Q at large n are sums of values near 1e24 that cancel to
near 1e7; an error of 1e-11 in the weights moves them by order one, and
Q's condition number near 1e12 does the rest. Found in this order, each
step a probe, not a check:

- the tool's Q and RgQ inverted at 40 digits: no change (the inversion
  is not the cause);
- the code's Bessel arrays (a write added for the diagnosis only) against
  the tool's: within 2.3e-12; its angular functions (VIG) follow Eqs.
  (B.22) and (B.26) as the tool does;
- the tool's whole T matrix at 40 digits (mpmath; a first version had
  dropped a factor j_n'(k2 r) from the second term of J12 and h_n(k1 r)
  from that of J21, found when it disagreed with the tool in a stable
  case, and fixed): C_sca over n~_max 1962.10, C_ext 1527.07 with the
  float64 points, against the extended-precision code's 1248.98442 and
  1509.97062; with the points and weights computed at 40 digits,
  1248.98442 and 1509.97062, every digit printed. The book's terms are
  right; the discretisation is that sensitive to the weights.
- the float64 tool with the 40-digit points rounded to float64: 1249.24
  and 1249.02 at 138 and 150 points, against the extended-precision
  code's 1249.07 once converged further (DDELT 1e-5; at 1e-4 the
  double-precision code no longer converges).

The plan's remark that "the code's Q is not the book's term for term"
is withdrawn: with accurate weights the tool's book terms reproduce the
extended-precision code, so the differing large-n Hankel elements show
no different formula. Why the double-precision code's own elements
differ from the 50-digit value there was not pursued.

**The fix.** `gauss_legendre`: points by Newton's method on the
three-term recurrence of P_n and weights 2 / ((1 - x^2) P_n'(x)^2), in
float64; against 40-digit values, the weights within 1.1e-14 at 24
points, 8.9e-14 at 150 and 1.9e-12 at 400. The T matrix uses them;
the size and angle quadratures keep NumPy's, which no cancellation of
this kind touches. Written from the standard construction; the code's
own GAUSS routine was not read.

**Plan item 1.** `examples/data/tmatrix/quad.csv`: the ten cases by the
extended-precision code at its own orders, by the double-precision code
at its own, and by the tool at the extended-precision code's.

**Plan item 3, not met as set (8 of the ten within 1e-4).** In C_ext,
C_sca and the mean cosine the tool agrees with the extended-precision
code within 1e-4 relative in 8 of the ten cases (within 3e-6 in all
eight); it misses in m = 1.53 + 0.008i, a/b = 3, x = 15 (1.3e-4 in C_sca)
and a/b = 0.5, x = 30 (3.5e-3). With the weights at 40 digits rounded
to float64 the two stay (2.0e-4 and 2.6e-3), so what is left is double
precision; the double-precision code at its own orders is 6.3e-5 and
8.2e-4 off the same values. Section 170's checks, rerun with the new
points: checks 1, 2, 4 and 5 unchanged in outcome (header and book
values move by at most 4.9e-5 and 3.1e-9 relative and stay within 0.498
and 0.499 units; spheres and identities by 2.4e-15; the backscatter
report by 9.1e-8); check 3, still not met as set, now 164 of 171 within
1e-6 and 170 within 1e-4 (162 and 167 before). The seven beyond 1e-6
are the smallest case's mean cosine (5e-8 absolute) and six where the
stability probe is 1.1e-5 to 3.7e-2 and the two codes differ by at most
half of it. Its own convergence refuses five cases and elsewhere is
within 1.6e-4 of the code in C_ext and 1.3e-3 in the mean cosine.

**Plan item 4** was not needed: the cause was found. Higher precision in
the tool would help only together with points and weights at that
precision, which the 40-digit probe shows; it remains the way past
double precision (NEXT_STEPS.md), at a few minutes per particle with
mpmath.

**Correction to section 170.** Its check 3 put the eight misses down to
rounding that "decides the result: those numbers are unreliable from
either code". The double-precision code was within 5e-7 to 8e-4 of the
extended-precision code there; the tool's error came from NumPy's
weights. Section 170 stands as written; this corrects it.

## 172. The cancellation-free EBCM for spheroids in tools (1.43.3): the plan

Section 171 left two of the ten hardest spheroids beyond 1e-4 and the
tool's double precision ending near x = 30. Asked what methods reach
larger particles (2026-12-09), the survey recorded in NEXT_STEPS.md
recommended, first, the cancellation-free EBCM of Somerville, Auguié and
Le Ru for spheroids, and the user asked on 2026-12-10 to go on in that
order, starting with it. The package does not change.

### The sources

- W. R. C. Somerville, B. Auguié and E. C. Le Ru (2013), "A new
  numerically stable implementation of the T-matrix method for
  electromagnetic scattering by spheroidal particles", J. Quant.
  Spectrosc. Radiat. Transfer 123, 153-168, doi:10.1016/j.jqsrt.2013.01.023
  (given by the user, not shipped): the integrals of P and Q in their
  form (Eqs. 11 to 27), Q = P + iU (Eq. 28), the cancellation-free
  integrands of U (Eqs. 52 to 62) built on F+_nk, the part of
  x chi_n(x) psi_k(sx) with non-negative powers of x (Eq. 45), computed
  for the last row by the series of their Appendix B (Eqs. B.1 to B.24)
  and for the rest by the recursion of Eq. (51) in their direction (c),
  the rewriting of P11's diagonal (Eqs. 63 to 65), and the block
  inversion of Eq. (70).
- Their 2012 paper, J. Quant. Spectrosc. Radiat. Transfer 113, 524-535,
  doi:10.1016/j.jqsrt.2012.01.007 (given by the user), for why the
  cancellations occur.
- Read so far, Eq. (65)'s right-hand side prints s psi_n(s) psi_{n+1}(sx);
  Eqs. (63) and (64), which it says it follows from, give s psi_n(x)
  psi_{n+1}(sx). The tool uses the derived form; the misprint is to be
  confirmed numerically and recorded in DATA.md if it holds.

### The tool

`t_matrix(..., method="stable")` in `tools/tmatrix.py`, written from the
2013 paper: P and Q in its form on the same Newton-Gauss points as now,
U's integrals from F+ wherever the paper's ranges allow (and the direct
products elsewhere, as the paper says), T from Eq. (70) with LU on the
transposed matrices (their footnote 2), and the result mapped onto the
tool's T blocks so that the orientation average, the expansion
coefficients and every check of sections 170 and 171 run unchanged. The
classic method stays the default, so stored values do not move; the new
method is chosen by the argument.

### Checks, set now

1. **F+ itself.** Against P+ of x chi_n(x) psi_k(sx) evaluated at 60
   digits (mpmath, a check-only dependency, skipped where it is not
   installed), for N up to 60, x from 0.1 to 35 and s = 1.05, 1.1, 1.2 +
   0.01i and 1.5 + 0.02i: within 1e-10 relative wherever |F+| exceeds
   1e-300 of the largest in its row, in at least 99 percent of the
   entries, as the paper's Figs. 2 to 4 show for its own code.
2. **The paper's own numbers.** Table 2 (Kuik et al.'s spheroid, s = 1.55
   + 0.01i, x_max = 10.079368, prolate h = 4): its new DP Q_sca, Q_ext and
   albedo within 1e-9 relative. Table 1 B (prolate h = 4, x_max = 35, s =
   1.5 + 0.02i): within 1e-4 of its arbitrary-precision values, as its
   own DP code is.
3. **The ten hardest cases of section 171.** Against the extended-precision
   code: C_ext, C_sca and the mean cosine within 1e-4 relative in all
   ten.
4. **Beyond the classic reach.** m = 1.05, a/b = 2, x_v = 30, 60 and 100,
   against TransitionMatrices.jl's cancellation-free EBCM in Double64
   (MIT licence, run here as a reference; it implements the same paper's
   formulation, so this checks the implementation, not the method):
   C_ext and C_sca within 1e-6 relative where the reference's C_ext =
   C_sca holds to 1e-9. What the tool's own convergence reaches is
   reported.
5. **Unchanged where the classic tool is right.** For the cases of
   section 170's check 3 where the classic tool and the double-precision
   code agree within 1e-6, the new method agrees with both within 1e-6.

### Documents

The tool's docstring; `examples/data/tmatrix/stable_*.csv`; tests;
DATA.md for the misprint if confirmed; CHANGELOG; NEXT_STEPS. A patch
release, 1.43.3, tools and data only; the default author.

## 173. The cancellation-free EBCM in tools (1.43.3): the result

The plan is section 172; this section reports what was built, where it
departs from the plan and from the paper, and each check as set.

### What was built

In `tools/tmatrix.py`, written from the 2013 paper's equations:
`fplus_last_row` (the series of Appendix B), `fplus_matrix` (the last
row and the recursion of Eq. 51 in direction (c)), `fplus_auto` (the
choice of its order), `sal_matrices` (P and U of Eqs. 11 to 28 with
U's cancellation-free integrands of Eqs. 52 and 59 to 62),
`t_matrix_sal` and `t_matrix_stable`. `t_matrix`, `converge`,
`particle` and `ensemble` take `method="stable"`; `"classic"` stays the
default, so no stored value moves. The paper's T = P Q^-1 is exactly
minus the book's T = -RgQ Q^-1, block for block (within 1e-10 of the
classic blocks at x = 3 and 5), so the orientation average and
everything after it run unchanged.

### Where it departs

1. **Two misprints,** recorded in DATA.md section 60: Eq. (65) prints
   psi_n(s) for psi_n(x), as the plan suspected; and Eq. (B.16), the
   recursion for u_rb, lacks a factor 2 at each step that Eqs. (B.10)
   and (B.11) require. With the printed (B.16) the last row of F+ was
   wrong by order one at every k.
2. **The inversion.** The block steps of Eq. (70) lost precision in the
   blocks m = 1 to 3 at x = 35 (Table 1 B's Q_sca came out 3.00 against
   1.68 at N = 81); one LU factorisation of each parity group's whole
   Q, as the paper's own Section 4.5 also describes, does not. Eq. (70)
   is not used.
3. **Which integrand.** At large x, F+ itself grows far beyond the
   integral it gives: F+ = F - F-, and F- no longer small, so the
   cancellation the method removes comes back on integration. At m =
   1.53 + 0.008i, a/b = 0.5, x = 25 the stable C_ext moved by 1e-4 with
   the number of Gauss points and the order of F+, and random 1e-11
   noise in F+ destroyed T. Each element of K1, K2, L5 and L6 is
   therefore integrated with whichever of its two valid integrands, the
   direct product or the cancellation-free form, has the smaller
   rounding bound sum |f| w; L7 and L8 are not chosen separately,
   because only their combination L6 loses the negative powers (choosing
   them separately made the ten cases of check 3 wrong by up to 100
   percent). With this, the same case agrees with itself to 1e-10 over
   200 to 400 points and F+ orders 80 to 120.
4. **The order of F+.** The last row's series needs n well above |s| x
   (the paper's Fig. 4). The order starts at |s| x_max + 4.05 (|s|
   x_max)^(1/3) + 10 and rises by 10 until the series' largest term is
   at most 100 times its sum; at m = 1.05, a/b = 2, x_v = 60 a fixed
   order of 107 left every block's C_sca 1e3 to 1e5 times its C_ext.
5. **Range.** alpha, alpha-bar, c_qq and u_rb are carried as a mantissa
   and a power of two, which is exact: at x = 126 alpha alone reaches
   1e357. Logarithms were tried first and cost two digits.

### The checks as set

1. **F+, not met as set: 13621 of 13920 within 1e-10 (97.9 percent),
   all within 1e-8.** `stable_fplus.csv`, against 500-digit values
   (mpmath), n up to 61 with the order chosen as above (60 to 78). Every
   entry at x = 0.1, 1 and 10 is within 2e-14; the 299 misses are at x
   = 35, 298 of them at s = 1.05 (up to 6.5e-9) and one at s = 1.1.
2. **The paper's tables, met.** `stable_paper.csv`: Table 2 within
   1.6e-15 in Q_sca, Q_ext and the albedo (every printed digit); Table
   1 B within 8.6e-6 of the arbitrary-precision values, where the
   paper's own double-precision code is 7.1e-5 off in Q_sca.
3. **The ten hardest cases, met: all within 6.0e-6 of the
   extended-precision code** (`stable_quad.csv`), eight within 1.1e-7,
   including the two the classic method missed (now 1.2e-10 and 6.0e-6
   in C_sca, against 1.3e-4 and 3.5e-3).
4. **Beyond the classic reach, met at x_v = 30 and 60, not at 100.**
   `stable_beyond.csv`, against TransitionMatrices.jl 0.7.0 (commit
   e4eedb7): x_v = 30 within 1.8e-13, x_v = 60 within 6.7e-8 of its
   Double64 run (its own Float64 run is 1.5e-7 off). At x_v = 100 the
   tool is 8.1e-5 off in C_ext and 12 percent in C_sca at n_max = 145,
   and diverges at 160: the last row's series loses 1e3 to 1e17 until
   its order passes about 400, and even there every block is 4 percent
   off. TransitionMatrices.jl in Float64 is 5.4e-4 off there; both need
   more than double precision. The tool's own convergence (DDELT 1e-6,
   method "stable"): x_v = 30 at n_max 52, ng 104, within 5.7e-12 in
   C_ext and 4.5e-8 in C_sca (summed over n~_max = 44); x_v = 60 at
   n_max 100, ng 208, within 1.1e-7 and 7.1e-8, in 102 s.
5. **Unchanged where the classic tool is right, not met as set: 157 of
   164 within 1e-6.** `stable_grid.csv`. The seven are a/b = 3 at x =
   0.5 and 1, within 1.1e-5, where the stored orders' 26 Gauss points
   decide the result: at four times the points the two methods agree
   within 8.3e-13, and the stable method at 26 points is the closer of
   the two to that value (1.5e-7 against 9.9e-7 in C_ext at m = 1.2 +
   0.01i, x = 0.5).

An element-by-element comparison of U with a 60-digit sum on the same
points, tried during the work, is no reference at n near 60: its angular
functions are in double precision, so the analytic cancellation is not
exact in it. The checks above are made on T and on F+.

## 174. Double-double precision for the stable T matrix (1.43.4): the plan

Section 173 left the stable method short at x_v = 100 (m = 1.05, a/b =
2: 8.1e-5 in C_ext, 12 percent in C_sca), where double precision does
not suffice and TransitionMatrices.jl in Double64 does. The survey's
order (NEXT_STEPS.md) put double-double second, and the user asked on
2026-12-10 to go on with it. The package does not change.

### The arithmetic

A double-double number is a pair of float64, head and tail, whose sum is
the value, about 32 significant digits. The operations are written from
T. J. Dekker (1971), "A floating-point technique for extending the
available precision", Numer. Math. 18, 224-242, doi:10.1007/BF01397083:
the exact sum of Moller and Knuth (his 4.16), the split into half-length
numbers (6.5) with c = 2^27 + 1, the exact product (5.12), and the
double-length sum, product, quotient and square root of his Section 7.
Complex numbers are pairs of them. They are vectorised over NumPy
arrays; no dependency is added. Measured here, a double-double product
of arrays of the size of one block's integrands (150 by 150 by 290)
takes 0.40 s against 0.016 s in double: everything in double-double
would cost about an hour per particle.

### The stages

Precision is raised one stage at a time, and the tool keeps only the
stages the checks show are needed (the lesson of section 171):

1. F+ (the last row's series and the recursion) in double-double, the
   rest in double.
2. Also the radial functions and the integrals (products and sums).
3. Also the angular functions, the Gauss points and weights, and the
   inversion.

The stages taken become `precision="double-double"` of `method="stable"`
(default "double", so nothing stored moves); T is rounded to double
after the inversion, and the orientation average is unchanged.

### Checks, set now

1. **The arithmetic.** Sum, product, quotient and square root on 10^5
   random pairs spanning 1e-200 to 1e200, against mpmath at 60 digits:
   within 1e-30 relative.
2. **The paper's tables.** Table 1 B within 1e-8 of the paper's
   arbitrary-precision values (section 173: 8.6e-6 in double); Table 2
   within 1e-12 of its arbitrary-precision row.
3. **x_v = 60 and 100** (m = 1.05, a/b = 2) against TransitionMatrices.jl
   in Double64 (section 173's references): C_ext and C_sca within 1e-8.
   Also reported: the tool's own convergence at x_v = 100 and the time.
4. **The ten hardest cases** of section 171 against the
   extended-precision code at its orders: within 1e-7 (section 173:
   6.0e-6).
5. **Unchanged where double suffices.** At x_v = 30 and for Table 2 the
   double-double result agrees with the double one within the double
   one's accuracy (1e-12).
6. **Reported, not judged:** how far it reaches, at x_v = 150 if the
   reference can be run here in reasonable time, and the cost per
   particle at each stage.

A patch release, 1.43.4, tools and data only; the default author.

## 175. Double-double for the stable T matrix (1.43.4): the result

The plan is section 174; this section reports what was built, which
stages were needed and why, and each check as set.

### What was built

`tools/ddfloat.py`: double-double arrays (DD) and complex ones (CDD) on
NumPy, written from Dekker (1971) as section 174 says, with sin, cos and
exp by argument reduction and Taylor series (pi/2 and ln 2 as head and
tail pairs, within 1.5e-33 of their values). In `tools/tmatrix.py`:
the Gauss-Legendre points and weights, the spheroid's surface, the
Wigner d-functions, the Riccati-Bessel functions, the series and the
recursion for F+ and its forms, all in double-double
(`gauss_legendre_dd`, `surface_dd`, `pi_tau_d_dd`, `riccati_*_dd`,
`fplus_*_dd`), and `sal_matrices_dd`. `method="stable"` takes
`precision="double-double"`; `"double"` stays the default.

### Which stages were needed

Stage 1 (F+ alone) was not enough. With F+ in double-double and
converged in its order, the blocks m = 0 and 1 at x_v = 100 still
missed C_ext = C_sca by 6.8e-3 and 1.2e-2 at n_max = 175, and forming
the cancellation-free forms (Eqs. 59 to 62) in double-double before
rounding changed nothing. At x_v = 100 nearly every kind of integral
cancels: the ratio of its rounding bound sum |f| w to its value
reached 1e8 to 1e19 in P (which the paper found free of cancellation at
small x) and 1e17 to 1e20 in U. So stage 3 was needed in full: points,
weights, surface, angular and radial functions and F+ at the same
double-double points (an integrand up to 1e20 times its integral makes
even a float64 surface point too coarse). Each integral is first
computed in float64 from these and recomputed in double-double only
where its bound exceeds 100 times its value: 29 percent of the elements
at x_v = 100, about the same in every block m. The inversion in float64
was enough: Q's elements are then right to double precision, and the
results below agree with the references to 1.5e-14. It is not done in
double-double.

**The order of F+.** At large x the order needed is set by the
recursion of Eq. (51), not by the series: at x = 126, F+ changed by
1.2e-7 between orders 223 and 263 although the series lost only a
factor 2.2e6 at 223, and by 2.3e-14 between 343 and 383. The order is
therefore chosen per chunk of 48 points (ordered by x): it starts at 2
|s| x_max of the chunk and rises by 40 until F+ for n, k <= n_max + 1
changes by at most 1e-15, stopping short of an order where chi_n would
leave float64's range (above about 440 at x = 63). The first version
raised it to 1e-24 and ran past that range: chi_n overflowed and the
result was meaningless (C_sca 3e7 times C_ext). At x_v = 100 the orders
came out 215 to 505; the chunk at the largest x stopped at the range,
with a last change of 1.6e-15. With the order fixed at 383 and at 423
the block m = 0 agreed to the 11 digits printed.

### The checks as set

1. **The arithmetic, met.** `dd_arithmetic.csv`, 20000 pairs with
   exponents from -150 to 150 (the plan's 1e-200 to 1e200 would put
   products and quotients outside float64's range), against mpmath at
   60 digits: sum 1.8e-32, product 5.7e-32, quotient 7.0e-32, square
   root 3.2e-32. Results below 1e-270 are counted apart (80 products,
   101 quotients, up to 8.1e-27): there the tail falls below float64's
   normal range, a limit of the format.
2. **The paper's arbitrary-precision rows, met.** `dd_paper.csv`: Table 2
   within 8.7e-15, Table 1 B within 8.0e-10 (double: 8.6e-6).
3. **x_v = 30, 60 and 100, met: within 1.5e-14.** `dd_beyond.csv`,
   against TransitionMatrices.jl in Double64 at the same fixed orders
   (`BEYOND_FIXED`): x_v = 30 within 3.3e-16, x_v = 60 within 5.6e-16 at
   n_max 125 and 145, x_v = 100 within 1.5e-14. C_ext = C_sca within
   6.7e-16 in all. Time here: 13 s, 243 s (n_max 125) and 1275 s (n_max
   175), against 9 s, 99 s and 451 s for the Julia code in Double64.
4. **The ten hardest cases, met.** `dd_quad.csv`: C_ext and C_sca within
   4.0e-10 of the extended-precision code, the mean cosine within 2.8e-8
   (double: 6.0e-6).
5. **Unchanged where double suffices, met.** x_v = 30 within 5.7e-15 of
   the double result at the same orders, Table 2 within 1e-14 of it.
6. **Reported.** The tool's own convergence in double-double was not
   run at x_v = 100: each step of n_max recomputes F+ (several minutes),
   and the procedure takes tens of steps. x_v = 150 was not attempted:
   by the costs above (n_max near 260, four times the points' work per
   block and 1.5 times the blocks) about two hours and several GB, and
   its order of F+ at the smallest x would reach the edge of float64's
   range.

### A correction to section 173

Section 173's reference at x_v = 60 (TransitionMatrices.jl in Double64
with its iterative order, C_ext 32381.0587219) is 6.9e-8 off the value
both codes give at fixed orders 125 and 145 (32381.0564980477, equal in
every printed digit). Section 173's double result there (32381.0565404
at n_max 105) is within 1.3e-9 of it, not 6.7e-8 as reported. Its x_v =
30 and 100 references stand (8.1e-14 and 4.6e-11 off the fixed-order
values). `stable_beyond.csv` keeps the references it was computed with.

## 176. The invariant imbedding T-matrix method in tools (1.43.5): the plan

Step 3 of the order recorded in NEXT_STEPS.md (non-rotational particles
and x > 150) was taken up on 2026-12-10. Of the three methods surveyed
(the invariant imbedding T-matrix method, the discrete dipole
approximation, the physical-geometric optics hybrid), the user chose the
IITM first: it yields a T matrix, so the orientation average, the
expansion coefficients and every check after them are reused. The user
asked to use both the open sources and the PDFs they can supply. The
package does not change.

### The sources

- L. Bi, P. Yang, G. W. Kattawar and M. I. Mishchenko (2013), "Efficient
  implementation of the invariant imbedding T-matrix method and the
  separation of variables method applied to large nonspherical
  inhomogeneous particles", J. Quant. Spectrosc. Radiat. Transfer 116,
  169-183, doi:10.1016/j.jqsrt.2012.11.014, read in the copy NASA's
  Technical Reports Server makes available (20140010884; not shipped):
  the recurrence of Eq. (17) with Eqs. (18) to (25), its derivation in
  Appendix A (Eqs. 39 to 68), the U matrix for a particle with an axis
  and a plane of symmetry (Eqs. 30 and 31), its separation in m (Eq. 38),
  the start from the Lorenz-Mie T matrix of the inscribed sphere (Eq. 16
  and Fig. 1b), and the conventions (Eqs. 1 to 8), which follow
  Mishchenko et al. (2002) as the tool does.
- A. Doicu, T. Wriedt and N. Khebbache (2019), "An overview of the
  methods for deriving recurrence relations for T-matrix calculation",
  J. Quant. Spectrosc. Radiat. Transfer 224, 289-302,
  doi:10.1016/j.jqsrt.2018.11.029, read in the copy at elib.dlr.de (not
  shipped): an independent derivation of the same recurrence, and the
  treatment of overflow at large n.
- B. R. Johnson (1988), Appl. Opt. 27, 4861-4873, doi:10.1364/AO.27.004861,
  the original, if the user supplies it; otherwise recorded as not read.

### The tool, in two stages

1. **Rotationally symmetric particles with a plane of symmetry** (this
   section, 1.43.5): `t_matrix(..., method="iitm")` for spheroids,
   giving the tool's T blocks so that everything after them is unchanged.
   The radius from the inscribed to the circumscribed sphere is divided
   into layers by Gauss-Legendre points (the weights w_p of Eq. 53); at
   each the U matrix of Eq. (30) is integrated over theta, split where
   the layer's sphere crosses the surface, so that the step function of
   [epsilon(r, theta) - 1] is integrated exactly up to the quadrature's
   own error; the recurrence of Eq. (38) runs per m. Where it needs
   it, the double-double arithmetic of section 175 is available.
2. **Particles without an axis of symmetry** (a later section of its own,
   after this one): the full recurrence of Eq. (17) with the U matrix of
   Eq. (27), and the orientation average for a T matrix that couples m,
   checked against TransitionMatrices.jl's arbitrary-shape IITM and, if
   it can be built here, ADDA.

### Checks, set now

1. **A sphere.** The recurrence over a homogeneous sphere (from T = 0 at
   a small radius, without the Lorenz-Mie start) against `tools/mie.py`
   at x = 1, 10 and 50, m = 1.05 and 1.5 + 0.01i: C_ext and C_sca within
   1e-10 relative once the number of layers has converged.
2. **Spheroids against the stable EBCM.** The ten hardest cases of
   section 171 against the extended-precision code and the stable method
   (section 175): C_ext, C_sca and the mean cosine within 1e-6; the
   paper's Table 2 and Table 1 B of section 172 within 1e-6 of the
   arbitrary-precision values.
3. **Large spheroids.** m = 1.05, a/b = 2, x_v = 60 and 100 against
   section 175's fixed-order references: within 1e-6, with the layers
   and points needed and the time reported; x_v = 150 reported, against
   TransitionMatrices.jl in Double64 if that can be run here in
   reasonable time.
4. **The same method elsewhere.** One spheroid against TransitionMatrices.jl's
   axisymmetric IITM at the same orders (an implementation check, not of
   the method): within 1e-8.

A patch release, 1.43.5, tools and data only; the default author.

## 177. The invariant imbedding T-matrix method: what limits it, and the checks revised

Building section 176's tool found two things that change its checks.
The user chose on 2026-12-10 to go on with the method at the accuracy
it has (about 1e-4 for spheroids at practical orders) rather than to
extrapolate or to change method.

**The radial integration.** BYKM's recurrence (their Eq. 17, with the
radial points and weights of Eq. 53) converges as the square of the
layer thickness: for a sphere of x = 2, m = 1.5, its error fell by four
for each doubling of the layers (6.4e-4 at 40 layers, 1.0e-5 at 320),
as Doicu, Wriedt and Khebbache (2019) also report for their central
and forward recurrences ("the convergence rates ... rather low"). Their
Eq. (66) states the same T as the solution of a matrix Riccati
equation, which in BYKM's notation (k = 1) is dT/dr = i (J^T + T H^T) U
(J + H T); the tool integrates it by the classical fourth-order
Runge-Kutta method instead of the recurrence. Started from the T matrix
of the inscribed sphere (their initial condition 2, BYKM's Fig. 1b,
computed with every order by the tool's own EBCM at axis ratio 1), its
error for the sphere fell by about sixteen per doubling (x = 2: 3.8e-5
at 20 steps, 1.7e-7 at 80). Started from zero at r = 0 it lost its
order (the Hankel functions at small r). For a spheroid the set of
angles inside the particle changes like a square root of the radius
near the inscribed and circumscribed spheres; the radius is therefore
taken as r_in + (r_out - r_in)(3 s^2 - 2 s^3) of an even step in s,
which makes the integrand smooth (the remedy Wu and Xiong 2026,
arXiv:2606.21063, describe for faceted particles is the same kind of
substitution), and the theta integral of BYKM's Eq. (30) is split where
the sphere crosses the surface.

**The orders.** With the radial integration converged, the spheroid of
a/b = 0.5, x = 3, m = 1.5 + 0.02i differs from the stable EBCM (whose
C_ext has converged to 1e-12 by n_max = 16) by -6.33e-4 in C_ext at
n_max = 16, -3.18e-4 at 24, -2.15e-4 at 32, -1.35e-4 at 48 and -1.05e-4
at 64: the error falls about as 1/n_max. TransitionMatrices.jl's
boundary-conformal IITM gives -6.33e-4, -2.15e-4 and -9.7e-5 at 16, 32
and 64 (its plain IITM -1.1e-3, -1.3e-3 and +3.1e-4), so this is the
method, not the implementation: expanding the field inside a
non-spherical boundary on spherical shells converges slowly in the
order. BYKM report agreement with the EBCM "up to four decimal"
places, which is the same.

**The checks, revised** (section 176's checks 2 and 3 at 1e-6 cannot be
met at any order that can be computed):

1. **A sphere,** as set, but from the inscribed-sphere start of a
   smaller sphere (x/2) rather than from zero: C_ext and C_sca within
   1e-10 of `tools/mie.py` at x = 1, 10 and 50, m = 1.05 and 1.5 + 0.01i,
   with the steps needed reported.
2. **The same method elsewhere:** spheroids against TransitionMatrices.jl's
   boundary-conformal IITM at the same n_max, both converged in their
   radial and angular steps: within 1e-6.
3. **Against the EBCM, reported:** the ten hardest cases of section 171
   at the extended-precision code's n_max, the steps converged to 1e-7
   (the differences are near 1e-4; at twice n_max a case of x = 30 would
   take hours), against that code; no criterion.
4. Section 176's x_v = 60, 100 and 150 are not attempted with this
   method: at 1/n_max convergence they would need orders far beyond what
   the EBCM in double-double (section 175) already gives exactly.

The non-axisymmetric stage keeps its own later section; there the IITM
is the only method in the tool, and its checks will be set against the
same method elsewhere and against the order convergence seen here.

## 178. The invariant imbedding T-matrix method (1.43.5): the result

`t_matrix_iitm(eps, x_eq, m, n_max, nsteps)` in `tools/tmatrix.py`
gives the blocks of `t_matrix` for a spheroid by the matrix Riccati
equation of section 177, from the inscribed sphere to the circumscribed
one. It is a function of its own rather than `t_matrix(...,
method="iitm")` as section 176 planned, because it takes the number of
radial steps, which `t_matrix`'s convergence procedure (on the number
of Gauss points) does not choose; the steps are converged by doubling
(`_iitm_converged`). The checks (section 177's revised list) run with
`python tools/tmatrix.py iitm OUT_DIR`.

1. **A sphere: met, within 4.8e-14.** At x = 1, 10 and 50, m = 1.05 and
   1.5 + 0.01i, from the T matrix of the sphere of half the radius, the
   steps doubled from 25 until C_ext and C_sca changed by less than
   1e-12 (400 to 51 200 steps; all converged), C_ext and C_sca agree
   with `tools/mie.py` within 4.8e-14 (`iitm_sphere.csv`). The first run
   gave 4.1e-10 in C_ext at x = 50, m = 1.5 + 0.01i: not the IITM but the
   Lorenz-Mie series, which `mie.py` sums to Wiscombe's N (66 there)
   while the T matrix keeps 72 orders. `mie.coefficients` now takes an
   optional order, and the check sums both to the same n_max. The same
   run had also stopped that case at 12 800 steps unconverged while
   recording 25 600 (the cap was tested after doubling); the check now
   records whether the steps converged. The x = 50 cases take about an
   hour here.
2. **TransitionMatrices.jl's boundary-conformal IITM: met, within
   1.9e-8** (`iitm_reference.csv`): a/b = 0.5, x = 3, m = 1.5 + 0.02i at
   n_max = 16 and 32, and a/b = 2, x = 5, m = 1.33 at 18 and 36, both
   codes converged in their steps. Against the stable EBCM the same runs
   differ by -6.3e-4 to -1.9e-4, falling as 1/n_max (section 177).
3. **The ten hardest cases of section 171, reported** (`iitm_ebcm.csv`),
   at the extended-precision code's n_max, steps converged to 1e-7:
   C_ext and C_sca differ from that code by 2.4e-4 to 8.9e-3, the most
   for a/b = 3 (2.7e-3 to 8.9e-3) and the least for a/b = 2 with a small
   index (2.4e-4 at m = 1.05). This is the method's order convergence of
   section 177, larger for the more elongated particles; for spheroids
   the stable EBCM (section 175) stays the tool's reference.
4. Not attempted, as section 177 decided.

The non-axisymmetric stage, where the IITM will be the tool's only
method, keeps its own later section.

## 179. The IITM for particles without an axis of symmetry (1.43.6): the plan

The second stage of section 176, taken up on 2026-12-11 at the user's
request ("おすすめの順番で、③ の続きに"). The package does not change.

### The sources

- Bi, Yang, Kattawar and Mishchenko (2013), section 176: the U matrix
  of a particle of any shape, their Eq. (27), which couples every m and
  m' through the azimuthal integral of exp[i(m' - m) phi] over the part
  of the sphere of radius r inside the particle, and the recurrence of
  Eq. (17) without the separation in m of Eq. (38).
- Doicu, Wriedt and Khebbache (2019), section 177: the matrix Riccati
  equation (their Eq. 66) holds for the full T matrix as it stands; the
  tool integrates it as for spheroids (fourth-order Runge-Kutta, from
  the T matrix of the inscribed sphere, the radius substituted so that
  the integrand stays smooth).
- Mishchenko, Travis and Lacis (2002), the book of section 170: the T
  matrix in a rotated frame, Eq. (5.29) with the Wigner D functions of
  Appendix B; the symmetry of the T matrix from reciprocity, Eq. (5.34);
  and the orientation averages for a particle of any shape, C_ext by Eq.
  (5.102) and C_sca by Eq. (5.140).

The book's orientation-averaged scattering matrix (Eqs. 5.117 to 5.137)
assumes rotational symmetry. For a T matrix that couples m, the analytic
average is in Mackowski and Mishchenko (1996), J. Opt. Soc. Am. A 13,
2266-2278, doi:10.1364/JOSAA.13.002266, which is not open; it is left
for a later section, if the user can supply it. This stage therefore
gives the T matrix and the orientation-averaged C_ext and C_sca, not
the phase function.

### The tool

`t_matrix_iitm_general(shape, x, m, n_max, nsteps)` returning the full
T matrix (all m, m' together, the tool's ordering of n and m within
each of the four blocks), for a **triaxial ellipsoid** with semi-axes
a, b, c along x, y, z (and, for the checks, a spheroid whose axis is
tilted). On each sphere of radius r the part inside the ellipsoid is,
for each phi, an interval of theta that follows in closed form from the
ellipsoid's equation; the theta integral is Gauss-Legendre on that
interval, and the phi integral Gauss-Legendre on the pieces of [0, 2
pi) between the angles where the interval appears, disappears or
reaches a pole, so that no step function is integrated across. The
inscribed sphere has radius min(a, b, c) and the circumscribed one max
(a, b, c). Mirror symmetries are not used, so that a tilted particle
can be computed by the same code.

### Checks, set now

1. **A tilted spheroid** (an implementation check, exact in the
   method): the truncation of the IITM at n_max is invariant under
   rotation, since a rotation mixes only the m of each n. A spheroid of
   a/b = 0.5 and 2 (x = 3 and 5) with its axis tilted by 30 and 90
   degrees, by the general code, against the axisymmetric T matrix of
   section 178 rotated by Eq. (5.29), both converged in their steps and
   angular points: every element within 1e-8 of the largest; the
   orientation-averaged C_ext and C_sca within 1e-10 of the
   axisymmetric ones.
2. **Reciprocity** (Eq. 5.34) of the general T matrix of a triaxial
   ellipsoid: within 1e-10 of its largest element.
3. **The same method elsewhere:** triaxial ellipsoids (a : b : c = 1 :
   0.75 : 0.5 and 1 : 2 : 3, x of the volume-equivalent sphere 2 and 5,
   m = 1.33 and 1.5 + 0.02i) against TransitionMatrices.jl's IITM for
   arbitrary shapes (its SuperEllipsoid with both exponents 1), the same
   n_max, both converged: C_ext and C_sca in random orientation within
   1e-6.
4. **An independent method:** the same ellipsoids in random orientation
   by the discrete dipole approximation of ADDA (Yurkin and Hoekstra
   2011, doi:10.1016/j.jqsrt.2011.01.031, built here from its source),
   at increasing numbers of dipoles per wavelength: reported, with the
   differences expected near 1e-3 to 1e-2 from the dipole discretisation
   and 1e-4 from the IITM's order convergence (section 177); no
   criterion, but a difference that does not shrink with the dipole
   size would be a finding.

## 180. The general IITM: what the other code can check, and the angular quadrature

Section 179 is dated 2026-12-11 in error; it was written on 2026-12-10.

**TransitionMatrices.jl's IITM for shapes without an axis does not
converge in its angular points.** Its arbitrary and n-fold IITM
integrates theta by Gauss-Legendre over all of [0, pi] and phi by equal
steps, without dividing either where the sphere crosses the surface
(read in its source for this purpose only). For the spheroid of section
178's first reference case (a/b = 0.5, x = 3, m = 1.5 + 0.02i, n_max =
16), entered as its SuperEllipsoid with both exponents 1, C_ext differs
from section 178's value (80.0765334469, which its boundary-conformal
IITM also gives) by -3.9e-3, -4.5e-4 and -2.4e-4 at (N_r, N_theta,
N_phi) = (100, 32, 32), (200, 64, 64) and (400, 64, 64), and by -1.1e-3
and +4.2e-4 at (200, 128, 128) and (200, 256, 256): the angular error
does not fall steadily. Its boundary-conformal IITM, which divides the
angles, exists for spheroids, cylinders, prisms and bullets but not for
ellipsoids. Section 179's check 3 (ellipsoids against it within 1e-6)
therefore cannot be met by any setting; it becomes: **those values,
reported**, for one ellipsoid, to show the size of that code's angular
error, with no criterion. Check 1 (exact in the method) and check 4
(an independent method) carry the verification.

**The angular quadrature, refined.** On spheres just inside the middle
semi-axis of an ellipsoid the part inside nearly closes at two azimuths
without closing, so no cut is found there and the measure inside
changes on a scale of the square root of the distance to the
semi-axis; the fourth-order Runge-Kutta method samples radii within
1e-5 of the semi-axes, where 40 equal phi steps left U 5e-3 off. The
phi integral is therefore cut into panels, halved until the measure
inside (a scalar) is integrated to 1e-13 by 16 Gauss points, each panel
then getting 8 points and 6 n_max more per 2 pi; where no panels are
needed the trapezoidal rule is kept. At the two ends of each stretch,
where dr/ds = 0, U is not computed (it has no weight; at the inscribed
sphere of a tilted spheroid the panels would never converge, since the
sphere touches the surface along a circle there). With 3 n_max theta
and 6 n_max phi points U is then within 1e-12 of its value at twice
the points, near the semi-axes as elsewhere.

## 181. The IITM without an axis of symmetry (1.43.6): the result

`t_matrix_iitm_general(semi_axes, m, n_max, nsteps, ntheta, nphi,
euler)` in `tools/tmatrix.py` gives the full T matrix (all m and m'
coupled) of a triaxial ellipsoid, or of one rotated by Euler angles,
by the matrix Riccati equation of section 177 with the U matrix of
BYKM's Eq. (27), integrated on the quadrature of section 180 from the
inscribed sphere through each semi-axis to the circumscribed one;
`rotate_full` applies Eq. (5.29) and `full_cross_sections` Eqs.
(5.102) and (5.140). The checks run with `python tools/tmatrix.py
iitm_general [ADDA] OUT_DIR`, check 4 when the path of an ADDA
executable is given.

1. **A tilted spheroid: met, every element within 2.1e-11 of the
   largest** (`iitm_tilted.csv`). The two spheroids of
   `IITM_REFERENCE` (a/b = 0.5, x = 3, m = 1.5 + 0.02i, n_max = 16; a/b
   = 2, x = 5, m = 1.33, n_max = 18), at Euler angles (40, 30, 20) and
   (0, 90, 0) degrees, 80 steps, the angular points doubled from 2
   n_max until the T matrix changed by less than 1e-12 of its largest
   element (or 8 n_max): against the axisymmetric T matrix of the same
   steps rotated by Eq. (5.29), the elements agree within 1.7e-15 in
   three cases and 2.1e-11 in the fourth (a/b = 2 at 90 degrees, where
   8 n_max angular points were reached), and C_ext and C_sca in random
   orientation within 2.9e-15. The general code is therefore the
   axisymmetric one wherever both apply, at any orientation, and the
   rotation and the sign (-1)^(m + m') of BYKM's Eq. (27) agree with the
   book's convention.
2. **Reciprocity: met, within 5.6e-16** of the largest element, for
   the four ellipsoids and the four tilted spheroids.
3. **TransitionMatrices.jl, reported** (as section 180 revised it):
   for the ellipsoid a : b : c = 1 : 0.75 : 0.5, x_v = 2, m = 1.33 at
   n_max = 10, its IITM for arbitrary shapes gives C_ext differing from
   this tool's by 8.59e-4, -2.56e-4 and 2.21e-5 at (N_r, N_theta,
   N_phi) = (100, 32, 32), (200, 64, 64) and (200, 128, 128)
   (`IITM_GENERAL_JL`): it approaches this tool's value, not steadily,
   as section 180 found for the spheroid.
4. **ADDA, reported** (`iitm_adda.csv`). The four ellipsoids of
   section 179 (`iitm_ellipsoids.csv`), each converged in its steps to
   1e-8 at 3 n_max theta and 6 n_max phi points and confirmed at twice
   those: C_ext = 8.58707354382, 299.097341751, 20.0516459491 and
   257.809980701 (n_max 10, 16, 11 and 18 by x + 4.05 x^(1/3) + 2 of the
   circumscribed sphere). ADDA (orientation average to 1e-6, solver to
   1e-8) at 10, 20 and 40 dipoles per wavelength for x_v = 2, and at 10
   and 20 for x_v = 5, where 40 would take about a day here (a change
   from section 179, which set the same three for all): C_ext differs
   by 9.2e-3 and 4.9e-3 (1 : 0.75 : 0.5, x_v = 5), 2.7e-2, 3.4e-3 and
   1.9e-3 (1 : 2 : 3, x_v = 2) and 7.2e-3 and 2.8e-3 (1 : 2 : 3, x_v =
   5), falling with the dipole size as a discretisation error does; for
   the smallest ellipsoid it is -8.7e-4, -1.9e-4 and -7.5e-4, within the
   discretisation error but without a trend at that level. C_sca
   follows C_ext within 1.1e-3 of the IITM value. No finding.

**The orders.** The method's order convergence of section 177 holds
here as well: the first ellipsoid gives C_ext = 8.58681038571 at n_max
= 12 and 8.58639875870 at 14 (160 steps), -3.1e-5 and -7.9e-5 from n_max
= 10, so the IITM values above carry an error near 1e-4 from the order,
below ADDA's differences at the dipole sizes used.

**Section 180's quadrature statement, made exact:** U at 3 n_max theta
and 6 n_max phi points was compared with U at twice the theta and four
times the phi points (not twice both), and agreed within 8.2e-13.

**What is not done.** The orientation-averaged scattering matrix of a
T matrix that couples m (Mackowski and Mishchenko 1996) is not in the
tool, so the phase function of a particle without an axis of symmetry
is not given; it waits for that paper. x_v = 60 to 150 (section 176)
stays out of reach of the method, as section 177 found.

## 182. The orientation-averaged scattering matrix without an axis of symmetry (1.43.7): the plan

Taken up on 2026-12-11 when the user supplied Mackowski and Mishchenko
(1996), J. Opt. Soc. Am. A 13, 2266-2278, doi:10.1364/JOSAA.13.002266
(the page range of section 179 is confirmed by the paper itself), as
section 181 left it. The package does not change.

### The source

The paper is about clusters of spheres, but its section 2C applies to
any T matrix: the scattering matrix of a particle in random orientation
in closed form, without the rotational symmetry the book's Eqs. (5.117)
to (5.137) assume. Its Eq. (21) linearises the product of two rotation
functions with the coefficients C-hat of Appendix A (Eqs. A9 to A15);
Eq. (22) is the orthogonality that averages over the Euler angles;
Eqs. (27) to (30) give the matrix D from the T matrix and the incident
coefficients of Eq. (14); Eqs. (32) to (45) give all sixteen elements
as series in the rotation functions of Eq. (A6), with the coefficients
of Eqs. (46) to (54); Eqs. (55) and (57) give C_sca and C_ext. The
paper's T matrix T_{mnp klq} uses modes p = 1 (TM) and 2 (TE) and its
own normalisation of the rotation functions (Eq. A6) and of the
coefficients (Eq. 14); the tool's full T matrix (the book's T^{11} to
T^{22}) is converted to it by a mapping derived from the two papers'
definitions of the outgoing harmonics and the incident field, and the
mapping is checked by Eqs. (55) and (57) against `full_cross_sections`
before anything else.

### The tool

`full_scattering_matrix(T, n_max, angles_deg)` in `tools/tmatrix.py`
returning the sixteen elements of the orientation-averaged scattering
matrix, normalised as the tool's F11 for spheroids (section 170), and
the expansion in the rotation functions of Eqs. (32) to (45) from which
they follow.

### Checks, set now

1. **Spheroids, against the book** (exact in both methods): the T
   matrices of section 178's two reference spheroids, in the full form
   and rotated to an arbitrary orientation, through Eqs. (32) to (45),
   against the tool's axisymmetric average (`orientation_d`,
   `expansion`, `scattering_matrix_elements`) at 0 to 180 degrees:
   F11, F22, F33, F44, F12 and F34 within 1e-10 of F11 at the same
   angle, and the other ten elements within 1e-12 of it (they vanish
   for a particle with a plane of symmetry).
2. **Against a numerical average** (independent of the paper's
   algebra): the fixed-orientation amplitude matrix from the book's Eqs.
   (5.11) to (5.17), its Stokes products averaged over the Euler angles
   by Gauss quadrature until converged, for one ellipsoid of section 181
   and for a T matrix without any plane of symmetry (the sum of the T
   matrices of two spheroids tilted differently, which the average
   treats as any other T matrix, so that the elements that vanish for
   ellipsoids are tested): all sixteen elements within 1e-8 of F11.
3. **ADDA, reported:** the ellipsoid 1 : 0.75 : 0.5, x_v = 2, m = 1.33,
   its scattering matrix in random orientation from ADDA at the finest
   grid of section 181, against the tool; no criterion.

## 183. The orientation-averaged scattering matrix without an axis of symmetry (1.43.7): the result

`full_scattering_matrix(T, n_max, angles_deg)` in `tools/tmatrix.py`
gives the sixteen elements of the scattering matrix in random
orientation of any reciprocal T matrix by Mackowski and Mishchenko
(1996), section 2C and Appendix A, in the book's convention (that of
F11 to F44 for spheroids, F11 averaging to 1 over directions), with
C_sca by their Eq. (55) and C_ext by Eq. (57). The checks run with
`python tools/tmatrix.py mm96 [ADDA] OUT_DIR`.

**The mapping of section 182,** derived from the two sets of
definitions: the paper's harmonics of mode 1 (TM) and 2 (TE) are the
book's N_mn and M_mn divided by gamma_mn (the book's Eq. C.22), and the
book's incident coefficients times gamma_mn are the paper's Eq. (14)
(verified numerically for incidence along z); the paper's T matrix has
the opposite sign, as its Eq. (57) shows. The sign does not enter the
scattering matrix, which is quadratic in T.

**Four places where the paper as printed does not give the result,**
each found by the checks below and settled by them:

1. **Eq. (A11)** has + c_w S^{w+1}; the C-hat coefficients it then
   gives differ from the relation to the Clebsch-Gordan coefficients
   that the same appendix states. With - c_w S^{w+1} the two agree for
   all 21 792 coefficients with n, l <= 6 (exact rational arithmetic
   but for the root of Eq. A10). The tool computes C-hat by the
   Clebsch-Gordan relation (`chat`, through `cg_vec`) and keeps the
   corrected recurrence as a check (`chat_recurrence`).
2. **The limits of Eq. (27),** |n - n'| <= w <= n + n', changed C_sca by
   -2.6e-4 and S11 by up to a third for a spheroid of n_max = 6; summed
   over every w at which B is not zero, the result is the book's.
3. **The convention.** The paper follows Bohren and Huffman's
   definitions (its ref. 16): against the book's Eqs. (2.106) to
   (2.121) the eight elements with one index in (1, 2) and the other in
   (3, 4) have the opposite sign. This is a convention, not an error;
   the tool converts to the book's.
4. **Eqs. (35) and (41)** are printed as S42 and S41; each gives the
   other element.

The paper does not list S21 and S43; the tool returns S12 and -S34,
which the numerical average confirms for reciprocal T matrices (for a
T matrix that is not reciprocal the paper's series do not hold, as
expected, and the tool is not for it).

**Check 2 changed:** section 182 named the sum of the T matrices of two
spheroids tilted differently as a T matrix without a plane of symmetry;
but a set of centrally symmetric bodies about one centre is centrally
symmetric, and the eight elements vanished for it (and for three such
spheroids). A T matrix with random elements, made reciprocal by Eq.
(5.34) (`reciprocal_random_t`), replaces it; its eight elements reach
0.33 of F11.

1. **Spheroids against the book: met, within 1.8e-13 of F11**
   (`mm96_spheroids.csv`). The two spheroids of `IITM_REFERENCE` (n_max
   16 and 18, 80 steps), untilted and at Euler angles (40, 30, 20)
   degrees, at 0 to 180 degrees in steps of 1: F11, F22, F33, F44, F12
   and F34 agree with the book's average (`orientation_d`, `expansion`)
   within 1.8e-13 of F11, the other ten elements are within 3.8e-14 of
   F11 of zero, and C_sca and C_ext within 3.7e-15.
2. **Against the numerical average: met, within 2.3e-14 of F11**
   (`mm96_numerical.csv`). `average_numerical` (the book's amplitude
   matrix, Eqs. 5.11 to 5.17, for the T matrix rotated by Eq. 5.29, the
   Stokes products of Eqs. 2.106 to 2.121 averaged by 48 x 28 x 48
   points in alpha, cos beta and gamma, changing by at most 5.4e-15 from
   44 x 24 x 44) at 5 to 175 degrees in steps of 10: all sixteen
   elements agree within 2.3e-14 of F11 for the ellipsoid 1 : 0.75 :
   0.5, x_v = 2, m = 1.33 (n_max = 10, 160 steps) and within 3.0e-15 for
   the random reciprocal T matrix of n_max = 10.
3. **ADDA, reported** (`mm96_adda.csv`): that ellipsoid by ADDA at 40
   dipoles per wavelength (orientation average to 1e-6): F11 differs by
   at most 2.1e-2 (at 143.5 degrees), the ratios F12, F22, F33, F34 and
   F44 to F11 by at most 1.9e-2, and ADDA's eight off-block elements are
   2.3e-16 of F11, as for the IITM. No criterion; the differences are
   larger than ADDA's 7.5e-4 in C_ext (section 181), as expected of a
   quantity resolved in angle.

## 184. The sign of F34 and the handedness of Stokes V (1.43.8): the plan

The first of the remaining items of non-spherical scattering in
NEXT_STEPS.md, taken up on 2026-12-18 at the user's request ("おすすめの
順番で次に進めてください"): section 170 left open which sign of F34 the
package's Stokes V needs, since the book's b2 for spheres is the
negative of the package's Mie F34 = Im(S2 S1*) and neither measured
matrix in the package has an F34. No value is expected to change; if
the package's conventions are found inconsistent, the fix is planned
in a later section.

### The argument, to be checked

- The package never states V's handedness, but its Fresnel matrix
  (`polarisation.reflect`) fixes it: for a Jones matrix diag(r_p, r_s)
  in the basis (e1, e2 = d x e1), U' = Re(c) U - Im(c) V and V' = Im(c)
  U + Re(c) V with c = r_p r_s*, which is the Jones calculus exactly
  when U = 2 Re(E1 E2*) and V = 2 Im(E1 E2*). Its coefficients are
  those of fields exp(-i omega t): beyond the critical angle cos_t is
  the root with a positive imaginary part, which decays only with that
  time factor. With E(t) = Re[(E1 e1 + E2 e2) exp(-i omega t)], V > 0
  turns the field anticlockwise as seen looking along d: left-handed in
  the book's words (Mishchenko, Travis and Lacis 2002, Eqs. 1.54 and
  1.92 and the paragraph after them).
- `rotate` and U = I(+45) - I(-45) (+45 from e1 towards e2) agree with
  U = 2 Re(E1 E2*).
- The package's Mie amplitudes S1, S2 are Wiscombe's, m = n - ik, whose
  time factor is exp(+i omega t): in the convention above they are the
  complex conjugates. For a sphere (Jones diag(S2*, S1*)) the same
  calculus then gives F33 = Re(S2 S1*) and F34 = Im(S2 S1*), what
  `jerlov._mie` and `tools/mie.py` compute.
- The book's U is -2 Re(E_theta E_phi*) and its V is 2 Im(E_theta
  E_phi*) (Eq. 1.54), with theta-hat and phi-hat the package's e1 and
  e2: its U is the package's with the sign changed, so its Z34 is the
  package's F34 with the sign changed. That, not only the time factor
  as section 170 said, is why b2 = -F34.

### Checks, set now

1. **The calculus:** for random complex fields and Jones matrices,
   `reflect` with (r_p, r_s), and `apply_ratios` with the package's
   Mie ratios from S1 and S2 (spheres of x = 0.5, 5 and 20, m = 1.05,
   1.33 + 0.01i and 1.5 + 0.1i, every 5 degrees), give the Stokes
   vector (|E1|^2 + |E2|^2, |E1|^2 - |E2|^2, 2 Re(E1 E2*), 2 Im(E1 E2*))
   of the transformed fields (Jones diag(r_p, r_s) and diag(S2*, S1*)),
   within 1e-12 of I.
2. **The rotation:** `rotate` turns that Stokes vector as turning the
   fields' axes does, within 1e-12.
3. **The handedness:** for V > 0 the real field E(t) turns anticlockwise
   seen looking along d (the sign of (E(t) x E(t + dt)) . d is
   positive), and the book's definitions (Eq. 1.54) give its V the same
   value and its U the opposite.
4. **The book's spheres:** `tools/tmatrix.py`'s check 4 of section 170
   (b2 = -F34 against Table 5.2) is then the book's U convention, and is
   kept.

The package's module docstring and `ScatteringMatrix` then state V's
definition and handedness.

## 185. The sign of F34 and the handedness of Stokes V (1.43.8): the result

**The package is consistent; no value changes.** The checks of section
184 are in `tests/test_stokes_convention.py`.

1. **The calculus: met, within 1e-12.** `reflect` with Fresnel's
   coefficients from water (1.34) into air at 40 angles, half of them
   beyond the critical angle, and `apply_ratios` with the package's Mie
   ratios (`jerlov._mie.sphere` and `mueller`) for spheres of x = 0.5, 5
   and 20 and m = 1.05, 1.33 + 0.01i and 1.5 + 0.1i every 5 degrees,
   give, for random fields, the Stokes vector (|E1|^2 + |E2|^2,
   |E1|^2 - |E2|^2, 2 Re(E1 E2*), 2 Im(E1 E2*)) of the fields after the
   Jones matrices diag(r_p, r_s) and diag(S2*, S1*). Beyond the critical
   angle the package's cos_t has a positive imaginary part, the decaying
   root for exp(-i omega t). Wiscombe's amplitudes (m = n - ik) are those
   of exp(+i omega t), so their conjugates are the amplitudes of
   exp(-i omega t); section 170's check 4 (the book's b2 = -Im(S2 S1*),
   the book's fields being exp(-i omega t)) shows the same.
2. **The rotation: met, within 1e-12.** `rotate` gives the Stokes vector
   of the same fields on axes turned by chi from e1 towards e2.
3. **The handedness: met.** For V > 0 the real field turns about -d,
   anticlockwise seen looking along d, which the book calls left-handed
   (Mishchenko, Travis and Lacis 2002, Eq. 1.92 and the paragraph after
   it: "the polarization is left-handed if V is positive"); the book's
   Eq. (1.54), with theta-hat = e1 and phi-hat = e2 (both frames
   right-handed), gives the same V and the opposite U.
4. **The book's spheres:** b2 = -F34 (section 170, check 4) is the
   book's U = -2 Re(E_theta E_phi*): a matrix element that couples U and
   V changes sign with U. Section 170 put it down to the time factor and
   the sign of the imaginary index alone. Both enter: the book's Z34 is
   Im(S2 S1*) of exp(-i omega t) amplitudes, which is -Im(S2 S1*) of
   Wiscombe's; and the package's F34 is -Z34 because of U, so Im(S2 S1*)
   of Wiscombe's, what the package computes.

The module docstring of `jerlov.polarisation`, `ScatteringMatrix` and
the guide (docs/topics/depth_and_light.rst) now state V's definition and
handedness. Hansen and Travis (1974), whose matrices the package cites,
were not read for this; their V is not relied on.

## 186. The default n~_max of the T-matrix tool (1.43.9): the plan

The next item of non-spherical scattering in NEXT_STEPS.md, taken up on
2026-12-18 in the order recommended to the user: section 170 found that
the n~_max of the book's Eq. (5.269), with which `particle` and
`ensemble` average by default, leaves the matrix of weakly refracting
spheres off by up to 1.4e-4 of its largest value, and its checks of
spheres and its report used every order instead. Whether the tool's
default should be every order was left open.

**Measured before this plan, while looking at the question** (so
reported, not a check set in advance): for spheroids of a/b = 0.5 and 2,
x = 2 and 8, m = 1.05, 1.2 and 1.5 + 0.01i (twelve cases, the orders of
`converge`), the six elements with the book's n~_max differ from those
of a larger T matrix (n_max + 6, 12 more Gauss points, every order) by
0.46 to 4.0 percent of F11 at the same angle (the largest where F11 is
small, backwards), while with every order up to n_max they differ by
3.9e-7 to 8.8e-5; C_sca with the book's n~_max is 5.0e-6 to 1.0e-4
lower; the averaging takes up to 4.1 times as long (0.45 s at most).
The tool's purpose here is the backscattering of particles (section
170's report), where the book's choice is least accurate.

**The change:** `particle` (without nmax) and `ensemble` average over
every order up to n_max by default; `particle(..., ntilde="book")` and
`ensemble(..., all_orders=False)` keep the book's n~_max. The checks
against the book's code (sections 170 and 171), which pass that code's
own orders, are unchanged.

**Checks, set now:**

1. `check_ntilde` (`ntilde.csv`): the twelve cases recorded as above;
   every order within 1e-4 of F11 at every angle of the larger T
   matrix, the book's n~_max reported.
2. The defaults: `particle` without nmax uses n~_max = n_max, and with
   ntilde="book" the n~_max of `converge`; a sphere (a/b = 1.000001, x =
   4, m = 1.05) by the default within 1e-6 of `tools/mie.py` at every 10
   degrees.
3. The recorded checks of sections 170 to 183 pass unchanged.

## 187. The default n~_max of the T-matrix tool (1.43.9): the result

`particle` (without nmax) and `ensemble` now average every order up to
n_max; `ntilde="book"` and `all_orders=False` keep Eq. (5.269).

1. **Every order: met, within 8.8e-5 of F11** (`ntilde.csv`, from
   `check_ntilde`): in the twelve cases of section 186 the six elements
   with every order up to `converge`'s n_max agree with a larger T matrix
   (n_max + 6) within 3.9e-7 to 8.8e-5 of F11 at the same angle, every
   degree; with the book's n~_max they differ by 4.6e-3 to 4.0e-2 of
   F11. The averaging takes up to 0.45 s with every order.
2. **The defaults: met.** `particle` without nmax gives n~_max = n_max,
   `ntilde="book"` the n~_max of `converge` (and with nmax given it is
   refused, since only the convergence procedure defines it); a sphere
   of x = 4, m = 1.05 (a/b = 1.000001) by the default agrees with
   `tools/mie.py` within 4.8e-14 in the shape of F11 and 9.6e-11 in
   F12, F33 and F34 over F11 (F34 with section 185's sign), every 10
   degrees, where the book's n~_max (5 of 11) is 0.17 off in F12 / F11.
3. **The recorded checks pass unchanged:** they pass their orders
   explicitly (the full test suite).

## 188. Spheroids in the package: `spheroid_junge`, `spheroid_lognormal` and `SpheroidScattering` (1.44.0): the plan

Asked on 2026-12-18 whether randomly oriented spheroids should go into
the package (NEXT_STEPS.md, the last open item of non-spherical
scattering besides sizes beyond x = 150), the user chose to put them in
("回転楕円体を入れる"). They join Mie theory on the same terms as section
169: the distribution, its parameters, the refractive indices and here
the shape always given by the caller, none of them defaulted.

### The public names (163 to 165)

- `spheroid_junge(wavelength_nm, /, *, slope, r_min_um, r_max_um,
  aspect_ratio, refractive_index, medium_refractive_index)` and
  `spheroid_lognormal(wavelength_nm, /, *, r_mode_um, sigma,
  aspect_ratio, refractive_index, medium_refractive_index)`: the laws of
  `mie_junge` and `mie_lognormal`, with r the radius of the sphere of
  equal volume, and `aspect_ratio` a/b, a the semi-axis normal to the
  axis of symmetry and b along it (the book's epsilon: above 1 oblate,
  below 1 prolate; 1 a sphere). One aspect ratio per call; a mixture of
  shapes is not in this stage.
- Both return a `SpheroidScattering` with `MieScattering`'s fields and
  methods (cross sections per particle, albedo, asymmetry factor,
  backscatter ratio, the phase function on the same table of angles,
  the matrix as a `ScatteringMatrix` whose F22 and F44 now differ from
  F11 and F33, `inputs`), accepted by the Monte Carlo functions wherever
  a `MieScattering` is.

### The range, and refusal beyond it

The method is the cancellation-free EBCM of section 173 in double
precision, which section 173 checked on the grid of section 170 (a/b
0.5, 0.67, 1.5, 2 and 3; m 1.05, 1.1, 1.2 + 0.01i, 1.53 + 0.008i; x_v up
to 30) and the ten hardest cases. The package accepts only that range:
0.5 <= a/b <= 3, a real part of m from 1.01 to 1.53 and an imaginary
part from 0 to 0.01, and x_v = 2 pi r n_medium / lambda up to 30 for
every radius of the distribution (r_max for Junge's law, r_mode
exp(6 sigma) for the log-normal); beyond it the call is refused with
the largest radius allowed at that wavelength (about 2 micrometres at
550 nm in water). m from 1.01 to 1.05 and a/b = 1 lie outside the
checked grid and are checked here (check 2). One particle of x_v = 30
takes 9 to 21 s here (every order, section 187), growing about as
x_v^3.5; x_v 60 and beyond (section 175's double-double) are minutes to
tens of minutes per particle and stay in tools.

### The method

The tool's stable EBCM, its convergence procedure (Eqs. 5.266 to
5.268), the orientation average over every order (section 187) and the
expansion coefficients move into a private module `jerlov/_tmatrix.py`,
the code rather than a new derivation. A particle whose convergence
procedure does not settle is refused, not used. The distribution is
summed by Gauss-Legendre quadrature in ln r as for spheres, with fewer
nodes, since random orientation and shape smooth the oscillations in
size that made spheres need 200 per factor e: the number is set by
check 3.

### Checks, set now

1. **The private T matrix** equals `tools/tmatrix.py`'s stable EBCM
   within 1e-12 of the largest element on ten cases of the grid, and the
   package's particle (cross sections and expansion coefficients) the
   tool's `particle(..., method="stable")` within 1e-12.
2. **Spheres and weak refraction:** a/b = 1 gives `mie_junge`'s and
   `mie_lognormal`'s cross sections and matrix within 1e-5 of F11 (with
   the same size quadrature); m = 1.01 and 1.03 at a/b 0.5 and 3, x_v 5
   and 30, converge, with C_ext = C_sca within 1e-6 for m real and the
   stable and classic EBCM within 1e-6 where classic converges.
3. **The size quadrature:** for Junge (slope 4, r 0.05 to 1.5 um) and a
   log-normal (r_mode 0.3 um, sigma 0.4) at 550 nm, a/b 0.5 and 2, m 1.05
   and 1.2 + 0.005i, the package's nodes agree with twice as many within
   1e-4 relative in the cross sections and asymmetry factor and within
   1e-3 of F11 in the matrix at the table's angles above 0.1 degree.
4. **The table** as section 169's check 3.
5. **In the Monte Carlo** as section 169's check 4, against
   `tools/polarised_underwater.py`, with one `SpheroidScattering` in a
   clear and a turbid water.
6. **The inputs:** each argument missing, of the wrong type or out of
   range is refused with its name; a distribution beyond x_v = 30 is
   refused with the largest radius allowed.

## 189. Spheroids in the package (1.44.0): the result

`spheroid_junge`, `spheroid_lognormal` and `SpheroidScattering` are in
`jerlov/spheroid.py`, the T-matrix code moved from `tools/tmatrix.py`
into `jerlov/_tmatrix.py` (only the cancellation-free EBCM, its
convergence procedure, the orientation average and the expansion, in
double precision: the double-double branch and the classic EBCM left
out, lines wrapped to the package's length, nothing else changed). A
`SpheroidScattering` is a subclass of `MieScattering`, so the Monte Carlo
functions take it unchanged; their `inputs` name it "spheroids a/b ...".
The checks run with `python tools/spheroid_package.py OUT_DIR` (1 to 4)
and `tools/spheroid_mc.py` (5); check 6 is in `tests/test_spheroid.py`.

**The size quadrature: 32 nodes per factor e** (at least 16). The first
choice, 16, failed check 2a: a / b = 1 with m = 1.2 + 0.005i (Junge,
slope 4, 0.05 to 1 um at 550 nm) differed from `mie_junge` by 2.7e-4 in
the phase function; with 32 nodes it is 1.4e-6, with 64 8.5e-10, and the
convergence tolerance of each particle (1e-4 against 1e-6) changed
nothing, so the size quadrature was the cause. Checks 2a, 3 and 5 were
run again with 32.

**Check 3's log-normal law changed:** section 188 named r_mode 0.3 um and
sigma 0.4, whose sum over r_mode exp(6 sigma) reaches x_v 50 at 550 nm,
beyond the range; r_mode 0.2 um and sigma 0.3 (x_v at most 18.5) took
its place. Junge's law there runs to 1.5 um (x_v 23).

1. **The private T matrix: met, exactly** (`private.csv`). On the ten
   cases of section 170's grid (a/b 0.5 to 3, x_v 10 to 30, m 1.05 to
   1.53 + 0.008i), the package's convergence procedure chooses the
   tool's orders, and the T matrix, the cross sections and the expansion
   coefficients equal the tool's stable EBCM bit for bit.
2. **Spheres and weak refraction: met.** a / b = 1 gives `mie_junge`'s
   and `mie_lognormal`'s phase function and matrix within 1.4e-6 of F11
   and the cross sections within 3.8e-9 relative (`spheres.csv`; Junge
   0.05 to 1 um and the log-normal of check 3, m 1.05 and 1.2 + 0.005i).
   At m = 1.01 and 1.03, a / b 0.5 and 3, x_v 5 and 30 every particle
   converges, C_ext = C_sca within 1.4e-13 relative, and where the
   classic EBCM converges (x_v 5) the two agree within 6.2e-7 in the
   expansion coefficients; at x_v 30 the classic EBCM does not converge
   (`weak.csv`).
3. **The size quadrature: met** (`quadrature.csv`). Against twice as many
   nodes, for Junge (slope 4, 0.05 to 1.5 um) and the log-normal (r_mode
   0.2 um, sigma 0.3) at 550 nm, a / b 0.5 and 2, m 1.05 and 1.2 +
   0.005i: the cross sections and the asymmetry factor within 3.5e-7
   relative, the backscatter ratio within 6.0e-7, the phase function and
   the matrix within 2.2e-5 of F11 above 0.1 degree. The laws take 109
   and 116 nodes.
4. **The table: met** (`table.csv`): `cumulative(180)` is 1 exactly and
   `mean_cosine()` is within 8.3e-6 of the asymmetry factor for Junge's
   law of check 3 at a / b 0.5 and 2 and both indices.
5. **In the Monte Carlo: met, 48 of the 48 values and 16 of the 16**
   (`package_layers.csv`): spheroids of a / b 2, Junge slope 4 from 0.05
   to 1.5 um, m = 1.05 + 0.0005i at 450 nm, in the clear and the turbid
   water of `tools/polarised_underwater.py`, the sun at 30 and 60
   degrees; lu's I, Q and U at 1, 2, 5 and 10 m within 3 SE (combined) +
   1e-4 of that tool's own photons, and the scalar lu likewise.
6. **The inputs: met** (`tests/test_spheroid.py`): every argument missing,
   of the wrong type or out of range is refused with its name, and a
   distribution beyond x_v 30 with the largest radius allowed (1.96 um at
   550 nm in water of index 1.34).

**Cost** (one thread here): the law of the tests (Junge to 0.4 um, x_v
6) takes 8 s, Junge to 1.5 um (x_v 23) 91 s; one particle of x_v 30
takes 9 to 21 s (section 188), so a law reaching x_v 30 takes some
minutes.

## 190. Spheroids in the package, wider (1.45.0): the plan

Asked on 2026-12-18 which to take next, the range of the package's
spheroids or sizes beyond x = 150, the user took the recommendation,
the range ("範囲を広げる方に進めてください"). Two parts.

### A mixture of shapes

`spheroid_junge` and `spheroid_lognormal` take a sequence of aspect
ratios with `aspect_weights`, the number fraction of each shape (the
same size distribution for every shape), required with a sequence and
refused with a single aspect ratio, and normalised to sum to one: a
single shape's resonances show in its scattering, and studies that use
spheroids for marine particles mix several. The mixture is the sum over
shapes and sizes of each particle's D sums and cross sections weighted
by its number (Eqs. 5.272 to 5.275, the shapes entering as sizes do).
Each aspect ratio must lie in the range of section 188; `inputs` carry
the ratios and weights, and the Monte Carlo functions name the shapes.

Checks: (A1) a mixture of one shape equals the single shape bit for
bit; (A2) a mixture of two equals the weighted sum of the two single
results computed apart (cross sections, and the phase function and the
matrix reconstructed from them by weighting with each one's C_sca)
within 1e-12; (A3) the inputs: weights missing with a sequence, given
with a single ratio, of another length, negative, all zero, or any ratio
out of range, refused.

### Larger sizes

Section 188 stopped at x_v = 30, the edge of section 170's grid; the
stable EBCM was checked beyond it only for m = 1.05 and a/b = 2 (x_v 60
within 6.7e-8 of double-double, section 175). The size limit is raised
only as far as a new grid shows: a/b 0.5, 2 and 3, m 1.05, 1.2 + 0.005i
and 1.53 + 0.008i, x_v 40, 50 and 60, the package's particle (its own
convergence) against the tool's stable EBCM in double-double at the same
orders: C_ext and C_sca within 1e-6 relative and the expansion
coefficients within 1e-6 of alpha_1 at order 0. The new limit is the
largest x_v at which every case of the grid passes, and the time a
particle takes there is reported; if no larger x_v passes for every
case, the limit stays at 30 and the grid is reported.

## 191. The wider spheroids: where double precision stops, and the size limit by index (1.45.0)

**What section 190's grid found.** In double precision the package's
convergence procedure settles at x_v 40, 50 and 60 for m = 1.05 at a/b
0.5, 2 and 3 (n_max 66 to 125, 25 s to 524 s a particle here), but for
m = 1.2 + 0.005i only at a/b 2 and x_v 40, and for m = 1.53 + 0.008i at
none tried (a/b 0.5 at x_v 40 and 50; the last cases were stopped once
the pattern was plain). Where it fails, C1 and C2 of the m = 0 block
wander by about 1e-3 between successive n_max and then blow up (for a/b
0.5, x_v 40, m 1.2 + 0.005i, from n_max 105): rounding, with |m| times
the circumscribed size parameter near 76 and above. Section 190's rule,
one limit for every case, therefore keeps x_v 30.

**Changed, at the user's choice on 2026-12-18** ("おすすめで進めてください",
to the recommendation put to them): the limit depends on the index.
Particles with a real index of at most 1.05 and an imaginary index of
at most 0.005, the soft particles most marine particles are, may reach
x_v 60 (about 3.9 um of radius at 550 nm in water), if they pass the
check below; the rest keep x_v 30. The cost was stated with it: a
particle of x_v 60 takes 2 to 9 minutes here, a law reaching it one to
three hours.

**The check (B), set now:** at the package's own orders, the package's
particle against the tool's stable EBCM in double-double (section 175):
m = 1.05 at a/b 0.5, 2 and 3 and x_v 40, 50 and 60, and at x_v 60 also m
= 1.05 + 0.005i and m = 1.01; C_ext and C_sca within 1e-6 relative and
the expansion coefficients within 1e-6 of alpha_1 at order 0 (which is
1). If any case fails, the limit for these particles is the largest x_v
at which every case passes.

## 192. The wider spheroids (1.45.0): results

**A mixture of shapes (section 190).** (A1) A mixture of one aspect
ratio equals that single shape bit for bit (cross sections, phase
function and every matrix element). (A2) For a/b 0.5 and 2 in number
fractions 0.25 and 0.75 (Junge, slope 4, 0.05 to 0.4 um, m 1.05 +
0.001i, 550 nm), the cross sections and g equal the weighted sums of
the two single results within 4.4e-16, the phase function within
3.3e-9 relative and the matrix elements within 7.1e-10. Section 190 set
1e-12 for the phase function and matrix too; that cannot hold, and is
corrected here to 1e-8: each table, the mixture's and each single
shape's, is normalised by its own trapezoid over the 1801 angles, so the
weighted sum of two normalised tables differs from the normalised
mixture by the trapezoid's error, about 1e-9 here. The cross sections
and g, which involve no quadrature over angle, keep 1e-12. (A3) Every
refusal listed in section 190 is made.

**Check B (section 191).** The 15 cases, and, once these settled the
question, m 1.05 + 0.005i and m 1.01 at x_v 40 for a/b 0.5, 2 and 3 (21
rows in examples/data/spheroid/soft.csv; the last case, m 1.01 at a/b
0.5 and x_v 60, was run for the record after the decision):

- At x_v 40 all nine cases pass: C_ext and C_sca within 4.7e-9 relative,
  the expansion coefficients within 1.1e-7. The package takes 30 to 82 s
  a particle here.
- At x_v 50, m 1.05 at a/b 0.5 fails (coefficients off by 8.2e-5, C_ext
  by 9.5e-7) and at a/b 3 the coefficients are off by 1.5e-6; a/b 2
  passes.
- At x_v 60, m 1.05 + 0.005i at a/b 0.5 does not converge in double
  precision at all, and at a/b 3 its C_sca is off by 4.5e-3 and its
  coefficients by 0.21 (there the package's convergence settles at n_max
  133, against 117 for m 1.05: rounding, not convergence, sets it).
  m 1.05 at a/b 3 is off by 8.0e-6 in C_ext and 1.2e-3 in the
  coefficients.

By the rule set in section 191, the limit for soft particles (real
index at most 1.05, imaginary at most 0.005) is therefore x_v 40, about
2.6 um of equal-volume radius at 550 nm in water, not 60; the rest keep
30. `size_parameter_max(m)` gives the limit, and a call beyond it is
refused naming the limit that applies and the largest radius allowed.
The two failure modes at 50 and 60 are those of section 191 (C1 and C2
wandering, then the convergence failing), reached at smaller sizes for
the more elongated shapes and for absorption.

**What remains.** Larger soft particles need the T matrix in extended
precision in the package, or another method; sizes beyond x = 150 are a separate question
(section 190's alternative). Neither is started.

## 193. Spheroids beyond size parameter 150 in tools: physical optics on traced rays, and the DDA (1.45.1): the plan

Asked on 2026-12-23 which of the remaining candidates to take, the user
chose sizes beyond x = 150 ("x > 150(DDA・PGOH)"). The package does not
change.

### Which method does what

- **The DDA cannot give an orientation average here.** M. A. Yurkin,
  V. P. Maltsev and A. G. Hoekstra (2007), J. Quant. Spectrosc. Radiat.
  Transfer 106, 546-557 (read as arXiv:0704.0037), Table 1, needed
  1.3e8 dipoles for one sphere of x = 160 at m = 1.05 and 9.6 dipoles per
  wavelength, on a cluster. This machine has 15 GB. ADDA is therefore an
  independent check at fixed orientation only, at the coarser dipoles
  that fit, its own error first measured on a sphere against Lorenz-Mie.
- **The method for the sizes themselves is the physical-geometric optics
  hybrid**: the field on the particle's surface by geometric optics,
  mapped to the far field by the exact surface integral. Source: P. Yang,
  J. Ding, R. L. Panetta, K.-N. Liou, G. W. Kattawar and M. Mishchenko
  (2019), Prog. Electromagn. Res. 164, 27-61 (open access; read at
  par.nsf.gov, 10096983), Eq. (22) for the integral and Eqs. (35) to (39)
  for the sum over orders of reflection. The original papers (Bi, Yang,
  Kattawar, Hu and Baum 2011, doi:10.1016/j.jqsrt.2011.02.015; Yang and
  Liou 1996, 1997) have not been read. Yang et al. treat particles with
  flat facets, where each beam's integral is closed; a spheroid has none,
  so what follows is this project's own and rests on the checks.

### The tool: `tools/pgoh.py`

- Rays enter on a Gauss-Legendre by trapezoidal grid over the lit half
  of the spheroid, taken as a sphere stretched along its axis (chords
  stay chords, and the edge of the lit half is a great circle).
- At each surface the Fresnel coefficients act on the vector field. The
  tangential E and H just outside are the incident plus reflected field
  on the lit half, and the transmitted field at each later meeting with
  the surface; beyond the critical angle the evanescent field is kept,
  since its tangential parts are continuous.
- The amplitude follows the cross section of the ray tube, from the
  derivatives of the ray's position and direction with respect to its two
  entry coordinates, carried analytically. Each focal line crossed turns
  the phase by -pi/2 (time factor exp(-i omega t)).
- The integral is over entry coordinates, so a caustic on the surface is
  integrable. No incident field is subtracted: its integral over a closed
  surface is zero.
- Absorption: real rays, the complex index in the Fresnel coefficients
  and exp(-k_i s) along the path; for imaginary indices small against
  the real one.
- C_ext by the optical theorem, C_abs from the rays, C_sca both as their
  difference and as the integral over angles; the two need not agree,
  and their difference is reported as the method's own inconsistency.
- Random orientation by quadrature over the tilt of the axis and the
  azimuth of scattering. The far-field sums are non-uniform Fourier
  sums, by finufft where it is installed and directly in NumPy otherwise.

What geometric optics leaves out is the field near the edge of the
shadow, a relative error expected to fall like x^(-2/3).

### Checks, set now

1. **The implementation.** (a) The power carried out by the rays plus
   that absorbed equals the power entering within 1e-6, for an index
   without absorption and one with. (b) A sphere entered at two
   orientations gives the same amplitudes within 1e-8. (c) Doubling the
   ray grid changes C_ext by less than 1e-6 relative at x = 150.
   (d) finufft against the direct sum within 1e-8 of the largest
   amplitude.
2. **Spheres against `tools/mie.py`**, x = 60, 100, 150, 300, 600 and
   1000, m = 1.02, 1.05, 1.05 + 0.005i, 1.2 + 0.005i and 1.53 + 0.008i:
   wanted at x >= 150, C_ext and C_sca within 1 percent, 1 - g within 5
   percent and the backscattered fraction within 10 percent, the last two
   averaged over sizes within 2 percent of x since a sphere's ripple is
   finer than any distribution of sizes.
3. **Spheroids in random orientation against the T matrix**: m = 1.05,
   a/b = 0.5, 2 and 3 at x_v = 60 (reported), and a/b = 2 at x_v = 100 and
   150 in double-double (section 175): the same limits as check 2 at 100
   and 150.
4. **Fixed orientation beyond 150 against ADDA**: a/b = 2, m = 1.05,
   three tilts, at the largest x_v that fits in memory; C_ext within 1
   percent plus ADDA's own error on the sphere of the same x and dipole
   size.

Where a limit of checks 2 to 4 is missed it is recorded, with the size
from which it is met, and the tool states that range; the limits are not
moved. Whether any of this enters the package is a later question. A
patch release, 1.45.1, tools and data only; the default author.

## 194. Beyond x = 150: what the rays miss, and the field carried as a wave instead (1.45.1)

Written on 2026-12-23 after section 193's sphere check had run to x =
150 and before the checks set below.

**The rays do not meet the limits.** For m = 1.05 at x = 150 the surface
integral of section 193 gives C_ext 3.6 percent low, and C_sca by angles
7.6 percent low; at m = 1.02 the light it sends beyond about 30 degrees is
tens of times too much. The error is that of the fields near the edge of
the shadow, not of the quadrature. For so weak an index the volume
integral (Eq. 23 of Yang et al. 2019), whose factor 1 - m^2 multiplies the
error, does better to the side and behind but not in C_ext (8.5 percent
low at x = 60, 9.1 at 100, m = 1.05). The tool keeps both forms, since the
comparison is the finding. Section 193's check 1 (c), 1e-6 on doubling
the grid, is also missed: caustics and the critical angle leave kinks, and
C_ext settles to about 1e-5 (volume) and 1e-4 (surface) at the grids used.

**The change: the field inside by a one-way wave equation.** What a soft
particle does to light is mostly forward: the field is carried through it
plane by plane, each step the exact propagation of the angular spectrum in
the medium, exp(i dz sqrt(1 - q^2)) by FFT, and a phase (m - 1) dz where
the plane is inside the particle (the split-step or beam propagation
method). Diffraction at the edge is then in the field, which is what the
rays lack. The far field is the same volume integral, Eq. (23), which on
the planes is a sum of FFTs and gives every direction of the forward and
backward halves at once. The amplitude inside carries the transmission at
normal incidence, 2 / (1 + m); light reflected inside is left out, as is
the turning of the polarisation, so the light scattered along the
scattering plane's polarisation is the scalar field times cos(theta).
This is written from the equation above, not from a paper or a code, and
rests on the checks. A trial on a sphere of x = 60 (a prototype; it also
showed that the factor 2 / (1 + m) was needed) gave C_ext within 1.4e-4,
9e-4 and 5e-3 at m = 1.02, 1.05 and 1.2 + 0.005i, and the backward half
off by tens of percent.

**The checks for it, set now**, in `tools/forward_wave.py`, the limits
those of section 193 (C_ext and C_sca 1 percent, 1 - g 5 percent, the
backscattered fraction 10 percent) and required for real indices up to
1.05, reported for 1.2:

1. Halving both steps, and widening the grid by a quarter, change C_ext
   by less than 1e-3 at x = 150; a sphere through the tilted-spheroid
   code is the same at any tilt.
2. Spheres at x = 60, 100, 150, 300 and 600 (five sizes within 2 percent
   up to 300, one at 600), m = 1.02, 1.05, 1.05 + 0.005i and 1.2 + 0.005i.
3. Random orientation against the T matrix, as section 193's check 3, with
   the rays' result beside it at x_v = 60.
4. ADDA at fixed orientation beyond x_v = 150, as section 193's check 4.

The backscattered fraction is not expected to pass, from the trial.


## 195. Spheroids beyond x = 150 in tools (1.45.1): the results

The numbers below are in `examples/data/large/` and recomputed by
`tests/test_large_spheroid_tool.py`.

**The one-way wave (`tools/forward_wave.py`), section 194's checks.**

1. Steps: met. At x = 150 halving both steps moves C_ext by 3.2e-5 (m =
   1.05) and 2.8e-4 (1.2 + 0.005i), a grid wider by a quarter by at most
   4.2e-7, and a sphere through the tilted-spheroid code is the same at
   40 degrees of tilt within 6.7e-16 (`steps.csv`).
2. Spheres (`spheres.csv`): **C_ext and C_sca met** for real indices up to
   1.05 at every size from 60 to 600: C_ext within 1.4e-3, C_sca within
   5.2e-3 as C_ext - C_abs and 5.4e-3 as the sum over directions. At m =
   1.2 + 0.005i C_ext is within 3.4e-3 and C_sca within 2.6e-2. **1 - g and
   the backscattered fraction not met.** At x >= 150 and m = 1.05, 1 - g is
   28 to 41 percent too small and the backscattered fraction 87 to 94
   percent too small; with an imaginary index of 0.005 the fraction is 9
   to 54 percent too small. The error in g itself is at most 0.0077.
   What is missing is light reflected inside the particle.
3. Random orientation against the T matrix (`tmatrix.csv`,
   `spheroids.csv`): m = 1.05, x_v =
   60 at a/b 0.5, 2 and 3 and x_v = 100 at a/b 2, 24 tilts: **C_ext and
   C_sca met**, C_ext within 1.6e-3 and the sum over directions within
   2.2e-3 (at x_v = 100, 4.6e-4 and 1.8e-3). **1 - g and the
   backscattered fraction not met**: 12 to 20 percent and 37 to 74 percent
   too small. The x_v = 150
   comparison section 193 asked for was **not made**: the T matrix there
   (a/b 2) ran out of memory with n_max 250 and 1000 points, and with 240
   and 540 points it diverged (C_ext of 1e20). The ADDA check below is the
   only one at that size.
4. ADDA at fixed orientation, x_v = 160, a/b = 2, m = 1.05, 5.0 dipoles
   per wavelength (`adda.csv`): **met.** ADDA's
   own error on the sphere of x = 160 is 5.2e-3 against Lorenz-Mie, so the
   limit was 1.5e-2; the wave's C_ext is off by -2.7e-3, 5.7e-3 and 5.9e-4
   at tilts of 0, 45 and 90 degrees. The sphere was solved to a residual of
   1e-4, the spheroids to 1e-3 to save time.

**The rays (`tools/pgoh.py`), section 193's checks.** (a) The power
balance is exact without absorption; with it the parts miss the whole by
1.2e-4 at m = 1.05 + 0.005i, not within 1e-6, because with a complex index
the Fresnel coefficients do not split the power exactly. (b) Met. (c) Not
met (section 194). (d) finufft and the direct sum agree within the 1e-6
its test sets; 1e-8 was asked. Check 2, the spheres
(`rays_spheres.csv`): the surface
integral is off in C_ext by up to 10 percent at x = 60 and 100 and by up
to 3.9 percent at 150. For m = 1.05 it meets the limits on the cross
sections from x = 600 (3.0e-3 and 2.2e-3 at 600 and 1000) and every limit
at 1000; at 1.2 + 0.005i and 1.53 + 0.008i C_ext comes within 1 percent
only at 1000, with the sum over directions still 1.8 and 1.9 percent
low; at 1.02 it does not settle (4.8 percent at 300, 2.5 at 1000). **Its
backscattered fraction meets 10 percent** at 1.53 + 0.008i at every size,
at 1.2 + 0.005i from 300, at 1.05 from 600 and at 1.05 + 0.005i at 1000,
where it is too large by a factor of 1.6 to 12 at 150 and below. The volume
integral, run to 300, is off by 1.4 to 4.3 percent in C_ext at 300. At x_v = 60 in random orientation (a/b = 2, m =
1.05) C_ext is 5.2 percent low by the surface integral and 6.0 percent by
the volume integral, where the wave is 0.13 percent high.

**Tried and not kept.** Adding to the wave the light the rays put after
their first inner reflection, amplitude by amplitude: at x = 60 it gave
1.5 times the light between 40 and 90 degrees where the wave alone has 0.8
(sphere and a/b = 2, m = 1.05), and was worse for m = 1.02.

**What this settles.** For soft particles beyond the T matrix, cross
sections and forward light come from the wave, at seconds to minutes an
orientation, within about half a percent. Their backscattering, which
ocean colour depends on most, comes from neither between the T matrix's
sizes and x of about 600; from there the rays' surface integral gives a
sphere's within 10 percent (m = 1.05), and for harder particles from about
300. That was seen on spheres only: a spheroid of those sizes has nothing
here to be checked against. The gap from about 100 to 600 for soft
particles stays open. Nothing enters the package.

## 196. The backscattering of large soft spheroids, by solving the volume integral equation (1.45.2): the plan

Asked on 2026-12-23 to go on to the next candidate, taken from section
195's end: the light a soft particle sends backward between x of about
100 and 600, which neither the one-way wave nor the rays give.

**What is missing and why a full solution is within reach.** The one-way
wave leaves out the light reflected inside. The volume integral equation
for the field inside, E = E_inc + (I + grad div) g * ((m^2 - 1) E), leaves
nothing out. The DDA solves it too, on dipoles much finer than the
wavelength (section 193), since a stepped surface scatters backward by
itself. For an index close to 1 the grid can be coarser: the field inside
holds spatial frequencies up to about m, light scattered backward needs
the shape's frequencies up to about 2, and a spheroid's Fourier transform
is known in closed form. So the shape is put on the grid by its Fourier
transform, cut at the grid's highest frequency, not by counting points
inside; about 4.3 points a wavelength hold it.

**The method**, for `tools/volume_wave.py`:

- The convolution by FFT with the Green's function cut off beyond the
  particle's diameter, whose transform is finite, on a grid padded so
  that nothing comes round: F. Vico, L. Greengard and M. Ferrando (2016),
  J. Comput. Phys. 323, 191-203 (not read; the transform of the cut
  function is derived here again, and the cut is averaged over a range of
  radii by a smooth weight so that the derivatives of its edge do not
  ring). Unknowns only inside the particle and a thin skin.
- BiCGStab for the solution. Absorbing borders with the convergent Born
  series (Osnabrugge, Leedumrongwatthanakun and Vellekoop 2016,
  arXiv:1601.05997; Krueger, Brenner and Kienle 2017, Opt. Express 25,
  25165; neither read in full) were tried first and dropped: light came
  round through a border thin enough to be worth having.
- The far field is the volume integral over the solution, each direction
  by the axis it lies nearest to, with smooth weights.
- The jump of the normal field at the surface is smoothed over a grid
  step, an error of second order in m^2 - 1, so this is for soft
  particles.

**A trial before this plan** (a prototype, spheres, m = 1.05, 4.3 points
a wavelength, a residual of 1e-4) gave C_ext within 7e-4 at x = 20 and 40,
2.3e-4 at 60 and 3.3e-5 at 100, 1 - g within 0.4 percent and the
backscattered fraction within 3.2 percent (0.3 at x = 100), but the light
between 140 and 180 degrees up to 28 percent low, with x = 100 in 57 s.

**The checks, set now.** The limits are those of section 193: C_ext and
C_sca 1 percent, 1 - g 5 percent, the backscattered fraction 10 percent;
and, new, the light in 140 to 180 degrees 10 percent. Required for real
indices up to 1.05, reported for 1.2.

1. At x = 60, m = 1.05: a finer step (3/4), a residual of 1e-5, a wider
   skin and a wider cut each change C_ext by less than 1e-3 and the
   backscattered fraction by less than 5 percent. A sphere turned by 40
   degrees through the tilted-spheroid code is the same within 1e-3.
2. Spheres against Lorenz-Mie, x = 60, 100, 150 and 200, and the largest
   that fits here, m = 1.02, 1.05, 1.05 + 0.005i and 1.2 + 0.005i, one
   size each.
3. Random orientation against the T matrix's results of section 195 (x_v
   = 60 at a/b 0.5, 2 and 3; x_v = 100 at a/b 2), both polarisations.
4. The three fixed orientations of ADDA at x_v = 160: C_ext within 1.5e-2,
   as in section 195.
5. Reported, not a check: from what size the rays' surface integral takes
   over, by both methods at the same spheres and spheroids.

If the grid that meets 1 is finer than the trial's, the finer one is used
throughout. A limit missed is recorded and not moved. Whether this enters
the package is a later question. A patch release, 1.45.2, tools and data
only; the default author.

## 197. The backscattering of large soft spheroids (1.45.2): the results

The numbers below are in `examples/data/large/volume_*.csv` and tested by
`tests/test_volume_wave_tool.py`. The grid is finer than the trial's
throughout: a step of 1.25 / k, five points a wavelength, because 1.45
lost up to 28 percent of the light between 140 and 180 degrees.

1. **Settings: met** (`volume_steps.csv`). At x = 60, m = 1.05 a finer
   step, a smaller residual, a wider skin and a wider cut change C_ext by
   at most 1.6e-4 and the backscattered fraction by at most 1 percent; the
   sphere turned by 0.7 rad (40 degrees) is the same within 2e-6 in C_ext.
   The light in 140 to 180 degrees is less settled than the sum: it goes
   from 3.5 percent low to 6.5 percent high with the finer step.
2. **Spheres: met** at every size for real indices up to 1.05
   (`volume_spheres.csv`), x = 60, 100, 150, 200 and 250, the largest
   tried: at 300 the estimate is 14 to 20 GB at this step, and there are
   15 here. C_ext is within 1.1e-3, C_sca within 1.5e-3, 1 - g within 1.1
   percent, the backscattered fraction within 4.3 percent and the light
   in 140 to 180 degrees within 9 percent; the last comes closest to its
   limit, 8.9 percent low at x = 150, m = 1.02, and is low in 14 of the 15
   cases. At m = 1.2 + 0.005i, reported only, x = 60 is as good
   (backscattered fraction 1.1 percent high) but took 356 products with
   the operator where 1.05 + 0.005i took 18; x = 100 **did not converge**,
   the residual still 1.8e-4 after 600, and 150 and 200 were not tried.
3. **Random orientation: met** (`volume_spheroids.csv`). Against the T
   matrix, m = 1.05, 24 tilts, x_v = 60 at a/b 0.5, 2 and 3 and x_v = 100
   at a/b 2: C_ext within 2.6e-4, 1 - g within 0.3 percent, the
   backscattered fraction within 0.7 percent (0.06 at x_v = 100, where the
   one-way wave was 74 percent low) and the light in 140 to 180 degrees 4
   to 7 percent low.
4. **ADDA at fixed orientation: met** (`volume_adda.csv`). x_v = 160, a/b
   = 2, m = 1.05: C_ext off by -3.3e-3, 4.5e-3 and 7.9e-4 at tilts of 0,
   45 and 90 degrees, where the limit is 1.5e-2 and the one-way wave,
   gave -2.7e-3, 5.7e-3 and 5.9e-4.
   ADDA's scattering by angle was not kept, so the backscattering at this
   size has no outside check on a spheroid.
5. **Where the rays take over: not by x = 600** (`volume_rays.csv`), for
   soft particles one size at a time. Their surface integral at m = 1.05
   has the sphere's backscattered fraction 63 percent high at 150, 6 low at
   200, 33 low at 250, 68 high at 400, 23 low at 600 and 14 high at 1000.
   The 6 percent at 200 is chance: the light between 10 and 40 degrees is
   43 to 46 percent low there. With an imaginary index of 0.005 it is 14
   percent high at 600 and 2 at 1000; at m = 1.02 it is 26 percent high
   even at 1000. **This narrows section 195**, which put the rays within 10
   percent from x = 600 at m = 1.05: that was a mean over five sizes
   within 2 percent, and one size alone is not. For the spheroid (a/b = 2,
   m = 1.05), against this section's method, the rays' fraction is too
   large by a factor of 4.2 to 6.1 at x_v = 100 at
   tilts of 0, 45 and 90 degrees, and of 1.9 and 2.7 at x_v = 160 at 45
   and 90.

**What it costs.** Four threads here: a sphere of x = 100 takes about a
minute, of 200 from 7 to 35 minutes, of 250 from 17 minutes to 2 hours; a
spheroid of x_v = 100 in random orientation 95 minutes. The one-way wave
takes seconds to minutes and stays the choice for cross sections.

**What this settles.** The backscattering of a soft particle (real index
up to 1.05) is now within reach of the tools up to x = 250, where section
195 had nothing above the T matrix's sizes. From 250 to about 1000 it
stays open for a particle of one size; for a mean over sizes the rays are
within 10 percent from 600 at m = 1.05 (section 195). Beyond 250 the same
method needs more memory, not another idea; a harder particle needs a
better solver. Nothing enters the package.

## 198. Should the package take the large particles? The plan of the decision

Asked on 2026-12-24 to settle whether the tools for large soft spheroids
(sections 193 to 197) go into the package, whose spheroids stop at x_v =
30, or 40 for soft ones (section 192). Nothing here changes the package.

**The ways to do it.** (A) `tools/forward_wave.py`, the one-way wave.
(B) `tools/volume_wave.py`, the volume integral equation. (C) A table made
once with B, shipped and interpolated. (D) Spheres in place of the
spheroids beyond the limit, by the Mie theory the package has. (E) To
leave it, and say what the limit costs.

**What entering takes, set now.** A `SpheroidScattering` is taken by the
Monte Carlo functions, so its phase function has to hold, not its cross
sections alone.

1. Accuracy: C_ext within 1 percent, 1 - g within 5, the backscattered
   fraction within 10 and the light in 140 to 180 degrees within 10, the
   limits of sections 193 and 196. These are already far looser than the
   package's 1e-6.
2. Time: a size distribution from the present limit to x_v = 100 within
   an hour on the four threads here. For C the hour is the user's, and
   making the table must take no more than a week here.
3. Range: the soft range of `size_parameter_max` (n 1.01 to 1.05, k to
   0.005) and a/b from 0.5 to 3.

**What is measured**, by `tools/large_in_package.py`:

1. What the limit cuts off: the share of scattering and of backscattering
   by spheres larger than x = 40, 100 and 250, for Junge's law with slopes
   of 3.5, 4 and 4.5 from 0.05 to 50 um at 550 nm in water, m = 1.02, 1.05
   and 1.05 + 0.005i.
2. The time of A and B for a size distribution, from the stored times and
   the package's 32 sizes per factor e (section 189).
3. D against the T matrix: spheres of equal volume and of equal mean
   projected area, each averaged over sizes within 2 percent, against
   random spheroids at x_v = 60 (a/b 0.5, 2, 3) and 100 (a/b 2), m = 1.05;
   and, over a law of sizes (Junge, slope 4, x_v 20 to 30), against the
   package's own spheroids at a/b 0.5, 2 and 3, m = 1.05.

A way that misses a condition does not go in. If none meets all, the
answer is E, with the numbers of 1 given to users; whether to ship D as a
documented approximation is the user's to say if it misses by little.

## 199. The large particles stay in tools (1.45.3): the decision

Made by `tools/large_in_package.py`; the numbers are in
`examples/data/large/package_*.csv` and tested by
`tests/test_large_in_package_tool.py`.

**No way meets the three conditions of section 198, so the package keeps
its limit** (E), and its documentation now says what the limit costs.

- **A, the one-way wave: fails accuracy.** Its cross sections hold (0.2
  percent), its time too (about 11 minutes for 30 sizes from x_v 40 to 100,
  one shape and index), but the backscattered fraction is 37 to 74 percent
  low and 1 - g 12 to 20 percent (section 195). A `SpheroidScattering` made
  of it would put that into the Monte Carlo functions unseen.
- **B, the volume integral equation: fails time.** It meets every limit
  (section 197), at an estimated 14 hours for the same law and about 410
  to x_v 250, from the power law through its times at 60 and 100.
- **C, a table made with B: fails time, by the smallest margin.** A week
  holds about 12 pairs of shape and index at m = 1.05. Five shapes, three
  real and two imaginary indices need about 250 hours, counting lower
  indices as cheaper by their products with the operator; shapes cannot be
  much sparser, since a sphere's extinction over the law of 40 to 100 is 11
  to 13 percent below that of its neighbours at a/b 0.5 and 2. This is an
  estimate, not a run, and holds for this machine; it is the way to look
  at again with a larger one.
- **D, spheres instead: fails accuracy, not by little.** At one size
  (`package_spheres.csv`) C_ext is off by 20 to 33 percent at x_v = 60 and
  by 9 (equal volume) and 24 (equal area) at 100. Over Junge's law from
  x_v 20 to 30 (`package_laws.csv`), against the package's spheroids,
  spheres of equal volume are 4 to 13 percent high in C_ext and within 7
  percent in the backscattered fraction, those of equal area 18 to 63
  percent high; from 40 to 100, against the wave
  (`package_wave_laws.csv`, a check added after the plan), equal volume is
  11 to 24 percent low and equal area 7 to 11 percent low. Neither is the
  better one throughout, so no correction suggests itself.

**What the limit costs** (`package_share.csv`; spheres, 0.05 to 50 um, 550
nm). With a slope of 4 spheres beyond x = 40 give 22 to 64 percent of the
scattering but 1 to 6 percent of the backscattering; with 4.5, 10 to 41
percent and under 1 percent; with 3.5, 41 to 81 percent and 8 to 36
percent. So for the usual slopes the backscattering, which reflectance
depends on, is nearly whole within the package's range, and what is lost
is light sent forward. **This corrects a judgement in NEXT_STEPS and
section 195**, that these particles' backscattering is what ocean colour
depends on most: that is so only for laws with many large particles.

**For users.** The documentation gives these shares and says that the rest
of a law can be computed with `mie_junge` as spheres, with the errors of D.
No function does it for them: which sphere to take is a choice with an
error of tens of percent at worst, and the package does not make such
choices silently. A patch release, 1.45.3, documentation and tools; the
default author.

## 200. Harder particles by a preconditioner (1.45.4): the plan

Asked on 2026-12-24 to go on to harder particles (relative index 1.2),
where section 197's solution did not converge at x = 100.

**The idea.** The solver's products grew as x^1.7 at m = 1.2 + 0.005i (36
at x = 15, 106 at 30, 356 at 60): the free-space operator has to build the
wave inside, whose wavelength is another one, by repeated scattering. In an
endless medium of index m the same equation has a closed solution, E = r +
(I + grad div / m^2) g_m * ((m^2 - 1) r), with g_m the Green's function of
that medium. Used within the particle it is an approximate inverse that
errs only at the surface. It costs the same as a product with the operator
and needs the same grid. Derived here; the literature was not searched for
it.

**A trial before this plan** (spheres, a residual of 1e-4, products of both
kinds counted): at m = 1.2 + 0.005i 40 products against 106 at x = 30 and
44 against 356 at 60, with C_ext within 9e-4 there; at m = 1.05 and x = 60
16 against 20; at m = 1.53 + 0.008i and x = 20 116 products, C_ext 0.7
percent low. GMRES and IDR(4) without it saved at most a fifth.

**The checks, set now.** The limits are section 196's: C_ext and C_sca 1
percent, 1 - g 5, the backscattered fraction 10, the light in 140 to 180
degrees 10. Required up to a real index of 1.2, reported above.

1. The preconditioned and the plain solution at x = 60, m = 1.05 and 1.2 +
   0.005i: C_ext within 5e-4, the backscattered fraction within 1 percent.
2. Settings at x = 60, m = 1.2 + 0.005i, as section 196's check 1: C_ext
   moves by less than 1e-3 and the backscattered fraction by less than 5
   percent.
3. Spheres against Lorenz-Mie, x = 60, 100, 150 and 200, m = 1.1, 1.15,
   1.2 and 1.2 + 0.005i. Reported: 1.53 + 0.008i at 20, 40 and 60.
4. Random orientation against the T matrix, m = 1.2 + 0.005i, a/b 0.5, 2
   and 3 at x_v = 30 (the package's own spheroids), and 60 where the tool's
   T matrix converges.
5. The time for a soft law of sizes again. If it now meets section 198's
   conditions, that decision is opened again in a section of its own; it is
   not changed here.

A limit missed is recorded and not moved. A patch release, 1.45.4, tools
and data only; the default author.

## 201. Harder particles by a preconditioner (1.45.4): the results

The numbers below are in `examples/data/large/hard_*.csv` and tested by
`tests/test_volume_wave_tool.py`. The grid is section 197's, a step of 1.25
/ k. A product with the approximate inverse costs what one with the operator
does, and both are counted.

1. **Against the plain solution: met but for one figure, by a hair.** At x =
   60 and m = 1.05 C_ext differs by 3.8e-5 and the backscattered fraction by
   0.3 percent. At 1.2 + 0.005i C_ext differs by 2.9e-5, and the
   backscattered fraction by 1.04 percent where the limit was 1. The new
   solution is the nearer one to Lorenz-Mie, 0.05 percent against 1.1: a
   residual of 1e-4 leaves about that much open in either.
2. **Settings: met** (`hard_steps.csv`). At x = 60, m = 1.2 + 0.005i a finer
   step, a smaller residual, a wider skin, a wider cut and a tilt of the
   sphere change C_ext by at most 6.1e-4 and the backscattered fraction by
   at most 0.65 percent.
3. **Spheres** (`hard_spheres.csv`), m = 1.1, 1.15, 1.2 and 1.2 + 0.005i:
   **met at 60 and 100, at 150 but for m = 1.1, and at 200 for 1.1 and 1.2 +
   0.005i but not for 1.15; at 200 and 1.2 there is no result**: the
   residual was 2.7e-4 after the 600 products allowed, in 3.3 hours, where
   1e-4 is asked. It was not run longer. Of the eleven that meet the limits
   at 60 to 150 C_ext is within 0.25 percent, 1 - g within 3.7, the
   backscattered fraction within 5.3 and the light in 140 to 180 degrees
   within 8.5. At x = 150, m = 1.1, 1 - g is 5.4 percent high, the
   backscattered fraction 10.9 and the light in 140 to 180 degrees 16.9;
   C_ext is within 0.24 percent. The harder spheres of the same size do
   better, so hardness is not the reason. **It sits on a resonance**, a
   check added after the plan. Neither a residual of 1e-5 (the backscattered
   fraction 7.9 percent high) nor a step of 0.94 (10.4) settles it
   (`hard_look.csv`). The exact result itself moves by more: for sizes from
   149.8 to 150.2 the backscattered fraction runs from 11 percent below to
   40 above that at 150, in peaks about 0.25 apart (`hard_near.csv`). A
   sphere 0.017 percent larger, 150.025, has exactly computed what the tool
   gives at 150 with the smaller residual: C_ext, the backscattered fraction
   and the light in 140 to 180 degrees within 0.1 percent and 1 - g within
   0.3. A grid whose cells are 0.8 percent of the radius cannot be asked for
   that. **The same at x = 200, m = 1.15**: 1 - g is 6.7 percent low, the
   backscattered fraction 10.8 and the light in 140 to 180 degrees 24. There
   200 itself stands on the flank of a peak about 0.005 wide, 0.003 percent
   of the size, in which the exact backscattered fraction rises by a fifth;
   a sphere 0.04 percent larger, beside it, has all of the tool's numbers
   within 1.2 percent. Both sizes were found by looking, so this shows that
   the misses are of the size of the resonances, not that they are nothing
   else. The limits stay missed: single large spheres without absorption
   test the size as much as the method.
4. **Random orientation: met** (`hard_spheroids.csv`), m = 1.2 + 0.005i, 24
   tilts, against the package's own T matrix at x_v = 30, a/b = 0.5, 2 and
   3: C_ext within 0.21 percent, 1 - g within 0.26, the backscattered
   fraction within 0.28, the light in 140 to 180 degrees 1 to 4 percent low.
   **And at x_v = 60**, against the tool's T matrix in extended precision:
   C_ext within 0.10 percent, 1 - g within 0.21, the backscattered fraction
   within 0.37, the light in 140 to 180 degrees 2 to 5 percent low. At a/b 2
   the T matrix is the same to 1e-10 at two orders and numbers of points; at
   0.5 and 3 it was run at one, larger than either.
5. **The time for a soft law of sizes: about half, and one condition of
   section 198 may now be met.** Random spheroids of m = 1.05, a/b = 2 and
   24 tilts take 568 s at x_v = 60 and 2579 s at 100 (`hard_soft.csv`),
   where they took 856 and 5715, within every limit as before. By section
   199's estimate, the power law through the two (2.96, where it was 3.72)
   over the package's 32 sizes per factor e, a law from 40 to 100 takes 7.4
   hours (13.5 before) and one to 250 takes 117 (414). So B, the solver in
   the package, still fails its hour. **C, a table made once, was estimated
   at 250 hours against a week, 168; in the same proportion it is now about
   137.** That is a proportion of an estimate: how the products of the lower
   indices fell was not measured, and with none of them cheaper than m =
   1.05 it would be 222. Section 199's decision is therefore to be opened
   again, in a section of its own and after that is measured; it stands
   until then.

**Reported, 1.53 + 0.008i**, a mineral's: it converges, in 116 to 136
products at x = 20, 40 and 60, and C_ext is within 0.7 percent, but at 40
and 60 the backscattered fraction is 11 percent low, 1 - g 7 percent and the
light in 140 to 180 degrees 16 and 23. A wave inside is 1.53 times shorter
and has 3.3 points on this grid where it has 4.2 at 1.2. A finer step was
not tried.

**What it costs.** Products at x = 60, 100 and 150: 28, 48 and 128 at m =
1.1; 64, 136 and 176 at 1.15; 108, 140 and 332 at 1.2; and 44, 44 and 40 at
1.2 + 0.005i, where the plain solver took 356 at 60 and had not converged
after 600 at 100. So a little absorption settles it, and without any the
products still grow with size. The times stored are from runs beside other
work on the same machine and are upper bounds. At 200 they are 172, 344 and
40 at 1.1, 1.15 and 1.2 + 0.005i.

**What this settles.** Spheres of a relative index up to 1.2 are within
reach of the tools to x = 150, and to 200 with a little absorption or an
index of 1.15 at most, where section 197 had 1.2 only at 60; the
size-to-size wandering of single spheres apart. Spheroids in random
orientation, whose average has no such peaks, were checked to x_v = 60.
Nothing enters the package.

## 202. A tutorial on the light field (the release after 1.45.4): the plan

Section 201 is kept for the results of section 200, which run while this is
written.

Asked on 2026-12-24 whether, beside the examples, a tutorial like those of
other radiative transfer codes would serve. It would: thirty-three examples
each answer one reader's question, and the three guides stop at Kd. Nothing
leads a newcomer from a, b and a phase function to a light field and on to
doubting it. Two lectures were read for how they are built, Lafrance and
Chami's tutorial on OSOAA (one simulation set up in full and run, then one
setting changed at a time) and Hedley's introduction to HydroLight (the
whole path from inputs to outputs first, and what the model does not know).
Only the order of ideas is taken; no text, figure or setting is copied.

**Five chapters** in `docs/tutorial/`, in English, pages of the site rather
than slides, since a page's numbers can be tested as section 63's are:

1. What goes in and what comes out: a, b, the phase function, the sun, the
   surface, the bottom; which of them a Jerlov type gives.
2. A first light field: type III at 500 nm, every setting named; Ed, Eu,
   Eo, Kd, rrs and their standard errors; what was left out.
3. One change at a time: the sun, an overcast sky, wind, a bottom, the
   phase function; which moves Kd and which moves rrs.
4. A chlorophyll layer at 30 to 50 m in clear water, by layers; what of it
   shows from above.
5. How to doubt it: more photons, the energy balance, a second method, a
   measurement, and the way on to OSOAA and HydroLight.

Each ends with exercises whose answers are run on the same page.

**Checks.** (1) Every number printed by a code block is tested by doctest,
as in the guides, and each page is tested; numbers in the prose are those
printed, or rounded from them. (2) Where the prose says a change is or is
not seen, the difference against its standard error is stated: seen, more
than 3 standard errors of the difference; not seen, less than 2. (3) The
five pages run in about a minute on one thread. (4) The pages pass with
the oldest NumPy, 1.24, and the newest. (5) The site builds without
warnings.

Two texts found out of date on the way are corrected with it: "Water for
other software" still says the Monte Carlo knows one layer under a flat
surface only, and the page of examples heads its table "All thirty-two".

After the tutorial, in the same release, three examples for functions that
no example uses: water in layers, particles from Mie theory and spheroids
to a light field, and Raman scattering. They get a plan of their own. A
page with controls for the sun, the wind and a layer is left for later. A
patch release; the default author.

## 203. The tutorial (the release after 1.45.4): what was done

The five chapters are in `docs/tutorial/`, with two figures drawn by
`tools/site_figures.py`, one of them from the runs of chapter 4. The checks
of section 202:

1. Every printed number is run by `tests/test_docs.py`, which also requires
   every chapter to be tested, listed in order and to have exercises and
   answers.
2. Changes are given with their distance from the standard run in standard
   errors. One falls between the two rules, neither seen nor not seen: a
   bright bottom at 11 m moves Kd by 2 percent, 2.2 standard errors. The
   text says that it is too little to be sure of.
3. All five pages with the other tests of the chapters took 52 s on one
   thread, with another calculation running beside it.
4. They pass with NumPy 1.24.0 and 2.4.6.
5. The site builds without warnings.

**A change from the first draft.** Chapters 3 and 4 were to compare rrs. In
runs of a few seconds rrs is too uncertain for that: in type III at 500 nm
its standard error did not even fall between 10 000 and 40 000 photons,
since it rests on rare photons sent straight up. They compare Eu / Ed at 1 m
instead, and chapter 5 uses the behaviour of rrs to show that a standard
error needs checking too.

**What the runs teach, as found.** In the clear sea of chapter 4 a layer of
3 mg/m3 lowers Eu / Ed at 490 nm by 26 percent at the surface, by 12 from 10
m and by 4 from 30 m, the last not distinguishable (1.3 standard errors),
though it leaves a quarter of the light below it. Kd from the same recipe is
below Morel and Maritorena's (2001) fit, 0.094 against 0.171 per metre at 3
mg/m3; the chapter gives this as its lesson on what the recipe leaves out.

"Water for other software" and the light field's topic now say that layers,
waves, Raman scattering and polarisation are there, and the table of
examples is headed thirty-three. The three new examples of section 202 are
still to come.

## 204. Three examples of light fields (the release after 1.45.4): the plan

The three of section 202, for functions no example uses. Each follows the
others' form: a reader named at the top, numbered parts, the assumptions at
the end, NumPy only, no stored data, a minute or so on one thread. Trial
runs before this plan showed that each is feasible, and gave the choices
below.

1. `chlorophyll_profile.py`, for those who work with chlorophyll profiles
   or with satellite chlorophyll: `monte_carlo_layered_light_field`. A sea
   of 0.1 mg/m3 with a Gaussian peak of 1.5 more, 10 m wide (sigma), at
   443 nm. How thin the layers must be; the uniform sea with the same
   Eu / Ed, for peaks at several depths, against the mean of the profile
   weighted by the way there and back, exp(-2 Kd z); and how much light that
   uniform sea wrongly puts at 100 m. The tutorial's chapter 4 has one
   block-shaped layer; this has a profile and asks what it is taken for.
2. `particles_to_light_field.py`, for those who have a size distribution
   from a counter: `mie_junge` and `spheroid_junge`. From a law of sizes, an
   index and a volume of particles to a, b, the phase function, and Kd and
   Eu / Ed at 550 nm; organic-like and mineral-like, two slopes; then
   spheres against flat spheroids for small particles, where the package's
   T matrix takes seconds.
3. `raman_red_light.py`, for those who look at red under water:
   `monte_carlo_raman_light_field`. The sun's light and the Raman light at
   600 and 650 nm down to 60 m, where the second overtakes the first, how
   fast the red then fades, what the 12 percent between published Raman
   coefficients does, and its share in what comes up at the surface.

**Checks.** (1) Statements that something differs rest on more than 3
standard errors, and that it does not on less than 2, as in section 202;
between, the text says so. (2) In the second, the volume per particle by
formula and by summing agree to 1e-3, and the light field's energy balance
holds to 2 percent. (3) In the third, where the sun's part has run out of
photons its light is continued with its last well-determined Kd, and the
output says from which depth. (4) Tests run each example once and check the
sentences it prints and the numbers quoted in `examples/README.md`.

## 205. Three examples of light fields (the release after 1.45.4): what was done

`examples/chlorophyll_profile.py`, `particles_to_light_field.py` and
`raman_red_light.py`, tested by `tests/test_light_field_examples.py`, which
runs each once. The checks of section 204 hold: statements of a difference
rest on more than 3 standard errors; the mean volume by formula and by
summing agree to 1e-3; the energy balance holds to 2 percent; the sun's red
is continued with its last Kd from the first depth where its standard error
passes 5 percent, marked in the output.

**What they show.**

- *A chlorophyll peak.* The uniform sea that reflects the same at 443 nm has
  close to the mean of the profile weighted by exp(-2 Kd z), for all four
  peaks tried (10 to 70 m): within 25 percent, the worst at 30 m, 0.42
  against 0.35 mg/m3, about two standard errors of the reflectance apart.
  The weight is the way there and back; it was derived here, not taken from
  a paper, and the literature on it was not searched. That uniform sea is
  far too dark at 100 m if the peak is near the surface and several times
  too bright if it is deep.
- *Layers* must be no thicker than the peak's sigma. The trial's first
  wording, that light below the peak hardly depends on the cut, was wrong:
  with layers of 20 m against 5 the light at 40 m is 4 percent lower, more
  than 4 standard errors, because absorption grows more slowly than
  chlorophyll and smearing the peak raises it. The example says so.
- *Particles.* Index and slope move Eu / Ed by more than ten times; being
  flat, for small hard particles, by 6 percent.
- *Red light.* In clear water Raman light is more than half of the red below
  37 m at 600 nm and 27 m at 650 nm, and adds 27 percent to the sun's
  radiance straight up at 1 m.

The section's examples share no code with the package's tests of the same
functions; those (sections 156, 165, 167 and 170) are the checks of the
functions themselves.

## 206. Water that changes with depth on the first site page (the release after 1.45.4): the plan

"The colour of daylight on the way down" takes the surface type's Kd to 100 m
and says in its notes that real water changes. The tutorial's chapter on
layers and `chlorophyll_profile.py` now show how much that matters, so the
page gets a switch between the same water all the way down, which stays the
first thing shown, and the water as typically found below each type,
Williamson & Hollins's (2023) profile as `jerlov.descend` follows it.

- The page embeds, for each type, the type of each 10 m layer to where the
  profile ends (`water_type_at_depth`, at most 200 m), and its arithmetic
  sums Kd over them. Everything on the page follows the switch: the columns,
  the numbers, the spectrum, the Kd chart, the materials.
- **Below the end of a profile nothing is drawn or printed.** For 9C that is
  10 m, for 5C and 7C 20, for 3C 70. The columns are hatched there and the
  numbers say that no typical water is known. A PAR depth beyond the end is
  given as below it, not extrapolated.
- With the typical water chosen, the share of PAR with the same water all
  the way stands beside it.

**Checks.** The colour and PAR of the page's own script against
`jerlov.descend`, `spectrum_to_srgb` and `par_profile`, within section 109's
1e-5, at depths within layers and at their edges; the PAR 1 percent depths
within 1e-3 m; no value beyond a profile's end; the page looked at in a
browser, wide and at phone width, light and dark.

## 207. Water that changes with depth on the first site page (the release after 1.45.4): what was done

As planned in section 206. `tests/test_site_pages.py` runs the page's own
script at 12 depths, within layers and at their edges, against
`jerlov.descend` with `spectrum_to_srgb` and with the PAR of the same
spectrum: within 1e-5 in both; the PAR 1 and 0.1 percent depths within 1e-3
m of `par_profile`'s where they lie within the profile, and none given where
they do not; no value below a profile's end. The page was looked at in
Chromium at 1200 and 390 pixels, light and dark.

For 1C at 45 m the switch takes the share of PAR from 0.085 to 0.15 percent,
since the coastal water clears below 20 m; for I at 60 m from 9.4 to 5.9,
since the clearest water does not last. The Kd chart draws the water at the
chosen depth heavily while the switch is on. The page on shallow water embeds
the same arithmetic and does not use the new part.

## 208. A page on the sun, the wind and a hidden layer (the release after the tutorial's, or with it): the plan

The page section 202 left for later. The tutorial's chapters 3 and 4 as
something to try without Python: choose the sun, the wind and the depth of a
chlorophyll peak, and see the light with depth and what shows from above.

**What it shows.** `light.html`, the fifth page.

- *Controls*, each a few choices: the sun 30, 60 or 80 degrees from the
  zenith, or an overcast sky; a flat surface, or a wind of 5 or 10 m/s; no
  peak, or one centred at 10, 30, 50 or 70 m; and the light looked at, PAR or
  one of 13 wavelengths.
- *One case kept for comparison*, drawn dashed, since the tutorial's lesson
  is to change one thing at a time. A button takes the present case as the
  one kept.
- *Two charts*: the light left against depth, 1 to 100 m, with the layer
  shaded; and Eu / Ed at 1 m against wavelength, what is seen from above.
- *A sentence for each quantity* on what the change did: Kd near the
  surface, the depth of 1 percent, the light at 100 m, Eu / Ed. It says that
  something changed where the difference passes 3 standard errors, that
  these runs show no change below 2, and between them that they cannot tell.

**Only computed cases.** Every choice is a run of
`monte_carlo_layered_light_field`; nothing is interpolated between choices,
so there are no sliders for the sun or the wind. The water is that of
`examples/chlorophyll_profile.py`: 0.1 mg/m3 with a peak of 1.5 more, 10 m
wide (sigma), in layers of 5 m. 4 suns x 3 winds x 5 peaks x 13 wavelengths
(400 to 700 nm by 25) are 780 runs of 10 x 4000 photons, in
`examples/data/light_page/runs.csv`, made by `tools/light_page.py`.

**PAR.** Interpolating the attenuation itself between 13 wavelengths misses
PAR by up to 4 percent at 100 m in a trial, since pure water's absorption
bends in between. What is interpolated is the attenuation to a depth over
the water's absorption to it, and the absorption is taken at every
nanometre. Where fewer photons than 10 percent precision needs arrive, that
ratio is continued from the depth above; no such light counts in PAR.
Sunlight's spectrum is that of a clear sky with the sun at 30 degrees in
every case, so that only the water's part changes; the page says so.

**Checks.** (1) PAR against runs at the 12 wavelengths between, for two
cases: within 2 percent at every depth to 100 m where PAR is above 0.1
percent. (2) The run of one case against the example's own function. (3) The
page's arithmetic in its own script against NumPy's within 1e-5. (4) The
sentences' thresholds as in section 202. (5) The page looked at wide and at
phone width, light and dark. (6) Under 300 kB, and nothing asked of another
host.

A prototype is shown to the author before the page joins the site.

## 209. A page on the sun, the wind and a hidden layer (the release after the tutorial's, or with it): what was done

`docs/pages/light.html`, from the 780 runs of `tools/light_page.py` in
`examples/data/light_page/runs.csv`. The author saw the prototype and had it
join the site. The checks of section 208, in `tests/test_light_page.py`:

1. PAR from 13 wavelengths against 25 is within 0.7 percent at every depth
   to 100 m, for no peak and for one at 50 m, where the plan allowed 2.
2. The layers are the example's own, a and b alike.
3. The script that the page runs gives Kd, the depth of 1 percent, the light
   at 100 m and Eu / Ed as NumPy does, to 1e-5. PAR is not the script's work,
   as the plan had it, but the tool's; the page carries it ready made.
4. The words follow the thresholds, tested on made-up pairs and on the
   page's own suggestions.
5. Looked at in Chromium at 1200 and 390 pixels, light and dark, and drawn
   once for each of the 60 cases and 14 choices of light without a missing
   number.
6. 168 kB, and nothing asked of another host.

**What it shows.** Under a sun at 30 degrees a wind of 10 m/s changes neither
Kd nor Eu / Ed that these runs can show; at 80 degrees it raises Kd of PAR
near the surface by 6 percent. The peak at 70 m leaves 0.22 of the light at
100 m and does not show in Eu / Ed at 450 nm.

## 210. A table of large soft spheroids for the package (after the light page's release): the plan

Section 199 left the large soft particles in tools and named a table made
once, its way C, as the one to look at again. Section 201's solver takes
2579 s where the earlier one took 5715 for random spheroids at x_v = 100, m
= 1.05, a/b = 2, so the question is open again. The plan was asked for on
2026-12-25 (Japan); making the table was not, and is asked for separately
after step 3. Nothing is computed yet.

**What it would be worth.** By `package_share.csv`, with Junge's slope of 4
and m = 1.05, spheres beyond x = 40 give 27 percent of the scattering and 6.1
of the backscattering; beyond 100, 9.0 and 4.4. At m = 1.02 it is 64 and 1.8
percent against 25 and 0.8. So a table from 40 to 100 brings back about two
thirds of the scattering now cut off, and little backscattering. It does not
close the question of the size limit; to 250 the same solver needs about 117
hours for each pair of shape and index and is not considered.

**What it would be.** For random spheroids at x_v from 40 to 100: C_ext, C_sca
and the scattering matrix, as expansion coefficients, one entry for each size,
shape and index. The sums over sizes in `spheroid_junge` and
`spheroid_lognormal` would take the T matrix up to 40, as now, and the table
beyond. Real indices 1.01 to 1.05 and imaginary to 0.005, the soft range of
`size_parameter_max`; harder particles keep their limit of 30.

**What entering takes.** Section 198's limits stand: over a law of sizes C_ext
within 1 percent, 1 - g within 5, the backscattered fraction within 10 and the
light in 140 to 180 degrees within 10; at most a week, 168 hours, of
computing here; the soft range of index and a/b from 0.5 to 3. They cover the
whole error, the solver's and the interpolation's. Three are added here:

- Interpolation alone may use half of each limit: 0.5, 2.5, 5 and 5 percent.
- The ratios of the matrix, F12/F11, F22/F11, F33/F11, F34/F11 and F44/F11,
  within 0.02 where F11 is above 1e-3 of its value at 90 degrees, since the
  polarised Monte Carlo functions read them.
- The table adds at most 5 MB to the wheel, and the package still needs
  NumPy only.

**The steps, cheapest first. A step that fails stops the work**, except where
it names a way on.

1. **The grid of the table**, by the package's own T matrix at x_v 20 to 40
   and by the one-way wave (C_ext only, good to 0.2 percent) at 40 to 100. No
   run of the new solver.
   - *Sizes:* 32, 16 and 8 for each factor e, the values between
     interpolated, against the finest. 32 was set by spheres of m = 1.2 +
     0.005i (section 189); soft random spheroids may need fewer.
     The fewest that keep the interpolation limits are taken.
   - *Real index:* nodes at 1.01, 1.03 and 1.05, tested at 1.02 and 1.04,
     interpolated at equal x and at equal phase shift 2 x (n - 1); the better
     one is taken.
   - *Imaginary index:* nodes at 0 and 0.005, tested at 0.0005 and 0.002; a
     third node at 0.0015 if two do not do.
   - *Shape:* nodes at a/b 0.5, 0.7, 1.5, 2 and 3, with spheres from
     Lorenz-Mie, tested at 0.6, 1.2 and 2.5. Spheres differ from their
     neighbours by more than 10 percent (section 199), so this is the likely
     failure. **The way on:** beyond x_v = 40 only the shapes of the table
     are accepted and another a/b is refused by name; mixtures of them are
     what `aspect_weights` is for.
2. **The matrix by angle.** `far` in `tools/volume_wave.py` returns integrals
   over angle. It has to give the averaged matrix. Checked at x_v = 30, a/b
   0.5, 2 and 3, m = 1.05 and 1.05 + 0.005i, against the package: the limits
   above, at one size.
3. **The time.** One tilt at x_v = 60 and 100 for each index of the grid and
   each shape, the machine doing nothing else; the products counted. The sum
   over the grid step 1 chose is the estimate. Above 168 hours the shapes are
   cut first, then the imaginary index; a/b 0.5, 2 and 3 and the range of
   index are not cut, and if that is not enough the answer is section 199's.
4. **The user decides**, with the estimate, what the table would hold and what
   steps 1 to 3 found.
5. **The table**, one entry a file as it is finished, so that a restart loses
   one. The first entries are x_v = 60, a/b 0.5, 2 and 3 and x_v = 100, a/b
   2, m = 1.05, whose T matrix is stored: outside the limits there, it stops.
6. **In the package.** At x_v = 40, where both exist, table and T matrix agree
   within the limits for every shape and index computed. A law to x_v = 60 at
   m = 1.05, a/b 2, agrees with the tool's T matrix summed over the same
   sizes. Laws ending at 40 or below give bit for bit what they gave. The
   documentation says which part of a result comes from the table and that it
   is good to 1 to 10 percent, not to the 1e-6 of the rest; the result's
   `inputs` say so too.

**What the time may be**, from two numbers and to be replaced by step 3. By
the power law through 568 and 2579 s a pair of shape and index takes 7.4
hours with 32 sizes for each factor e, 30 sizes, and 3.7 with 16, 15 sizes.
Five shapes, three real and two imaginary indices are 30 pairs: 222 hours or
111 if no index is cheaper than m = 1.05. Lower indices take fewer products
and a sphere takes none, so both are meant as upper bounds, but elongated
shapes at other a/b were not timed with the new solver. A third imaginary node
makes 45 pairs, 166 hours with 16 sizes, at the edge. So the number of sizes
decides, and step 1 comes first.

**Against it, to weigh at step 4.** The package's spheroids are exact to 1e-6
now; past 40 they would not be. The table fixes the grid of shapes. And what
it brings is mostly light scattered forward, which moves reflectance little.

A minor release if it goes in, a new range of an existing function; if it does
not, the results are a section and nothing in the package changes.

## 211. The grid of the table, step 1 of section 210: the settings, before any run

Begun on 2026-12-26. `tools/table_grid.py` does it; nothing in the package
changes.

**One way of section 210 is ruled out before running.** Interpolating in
the real index at equal phase shift, 2 x (n - 1), needs the lower node at a
larger size: n = 1.02 at x_v = 100 needs n = 1.01 at 200, and 1.04 needs
1.03 at 133. The table ends at 100 and a size of 200 costs about eight times
one of 100. So only equal size is tried, with the values as they are and
divided by |m - 1|^2, the scaling of very soft particles; the better is
taken.

**Runs.** Sizes are spaced evenly in ln x.

- *T matrix, x_v 18.9 to 40* (40 exp(-i / 32), i = 0 to 24). Sizes: a/b 0.5,
  2 and 3 with m = 1.01, 1.05 and 1.05 + 0.005i at every i; for m = 1.05
  also halfway between, 64 for each factor e, so that 32 is tested too.
  Index and shape: every fourth i, at all nodes of section 210 (a/b 0.5,
  0.7, 1, 1.5, 2, 3; n 1.01, 1.03, 1.05; k 0, 0.0015, 0.005) and at the tests:
  n 1.02 and 1.04 (a/b 0.5, 1.5 and 3, k 0 and 0.005), k 0.0005 and 0.002
  (a/b the same, n 1.01 and 1.05), a/b 0.6, 1.2 and 2.5 (n 1.01 and 1.05, k 0
  and 0.005), and off every node at once (the two n, the two k and the three
  a/b). The sphere is computed by the same T matrix, which is Lorenz-Mie's
  to 1.4e-6 (section 189).
- *The one-way wave, x_v 40.4 to 100* (100 exp(-i / 32), i = 0 to 29), C_ext
  only, 24 tilts: the same, without the halfway sizes and without the runs
  off every node at once.
- *Spheres by Lorenz-Mie over the same 40.4 to 100*, all quantities, for the
  sizes and the two indices. An addition: the sizes step by 6 percent at 16
  for each factor e whatever the size, while the fringes in angle keep a
  spacing in x, so x_v up to 40 does not show what happens at 100. A sphere,
  with no average over orientations, is the hardest case, so it is reported
  and does not decide.

**What is interpolated.** C_ext and C_sca times each element of the matrix,
by polynomials: in ln x through the four nearest nodes, in n through the
three, in k through two or three, in ln(a/b) through the two or the four
nearest. Either the values, or the logarithms of C_ext and of C_sca F11 with
the ratios to F11 as they are.

**What is compared.** Junge laws of slope 3.5, 4 and 4.5 over the whole range
of the sizes run, the interpolated against the computed, by the same sum
over the same sizes; every one must keep section 210's limits for
interpolation: C_ext 0.5 percent, 1 - g 2.5, the backscattered fraction 5,
the light in 140 to 180 degrees 5, the ratios 0.02. Errors at one size are
reported. Where one axis passes alone but the runs off every node fail, the
grid fails.

**What decides.** The fewest sizes that pass; two nodes in k if they pass,
three if not; the shape by interpolation if it passes, else section 210's way
on, the shapes of the table only. If the real index fails, two nodes more,
1.02 and 1.04, tested at 1.015 and 1.035, and the time of step 3 pays for
them.

## 212. The grid of the table: changed after the first comparison

Written after the T-matrix runs of section 211 were compared and before the
wave's and the new runs below. The limits are section 210's, unchanged.

**What was seen.** Sixteen sizes for each factor e pass in all nine cases.
Interpolation in the real index passes in all six cases without absorption
(values divided by |m - 1|^2, logarithms) and fails in all six with it, C_ext
6 to 12 percent off and everything else within the limits: the scaling is
that of the light scattered, and it was put on the light absorbed too, which
goes with the imaginary index and hardly with the real one. Interpolation
in shape keeps C_ext, 1 - g and the backscattering with four nodes but not
the ratios, up to 0.18 off at a/b = 1.2, 0.08 at 0.6 and 0.06 at 2.5.

**Changed.**

- The absorbed and the scattered light are interpolated apart: C_abs as it
  is, C_sca F over |m - 1|^2. The laws of section 211 are compared again so.
- Since the way was chosen on those runs, it is tested on new ones: a/b 0.5,
  1.5 and 3, at the real indices 1.015, 1.02, 1.04 and 1.045 with the
  imaginary 0.0005, 0.001, 0.002 and 0.003, a real and an imaginary index
  both off the nodes, and at sizes halfway between nodes 8 for each factor e
  (40 exp(-i / 64), i = 4, 12, ... 44), so that all three interpolations err
  at once and with wider sizes than the 16 that passed. Of the sixteen pairs
  eight are run: 1.015 and 1.04 with 0.0005 and 0.003, 1.02 and 1.045 with
  0.001 and 0.002.
- The shape takes section 210's way on: beyond x_v = 40 only the shapes of
  the table. The wave runs lose their tests of shape and keep C_abs beside
  C_ext.

**The first of the new tests, and one more** (added after seeing it). With
nodes 8 for each factor e 12 of the 24 pass: C_ext, 1 - g and the
backscattering are within the limits in all, the ratios up to 0.038 off, a/b
0.5 failing throughout. That spacing had failed alone at a/b 0.5 (section
211's comparison), so this says that 8 is not enough and nothing about 16. The
same eight pairs of index are therefore run at sizes halfway between nodes 16
for each factor e, 40 exp(-i / 64), i = 6, 14, ... 46, with those nodes added.

## 213. The grid of the table: three real indices are not enough, and five are tried

Written after every run of sections 211 and 212 was compared
(`table_sizes.csv`, `table_grid.csv`) and before the runs below.

**The real index fails with three nodes.** By the one-way wave at x_v 40 to
100 C_ext is up to 5.0 percent off with the values as they are and 6.7 with
logarithms, against 0.5 allowed, and none of the twelve cases passes; below
40, by the T matrix, the same interpolation passed in all twelve. The phase
2 x (n - 1) runs over 8 radians between n = 1.01 and 1.05 at x = 100, more
than three nodes follow. The T matrix's test of both indices and the size at
once, at 16 sizes for each factor e, says the same more mildly: 16 of 24
pass, and the other eight, all at n = 1.04 and 1.045 with a/b 0.5 and 1.5,
miss by the ratios alone, 0.0206 to 0.0223 against 0.02. By section 211 that
fails the grid as it was set.

**What passed.** Sixteen sizes for each factor e in all nine cases of both
the T matrix and the wave; eight for C_ext at 40 to 100, but not for the
ratios below. Three imaginary nodes, 0, 0.0015 and 0.005, in all cases of
both; two in none of both. The shape is not interpolated (section 212).
Spheres at 40 to 100, reported and not deciding: 16 sizes keep C_ext, 1 - g and
the light behind but miss the ratios widely, up to 0.33.

**The way on, set in section 211 before any run:** nodes at 1.02 and 1.04
too, the polynomial in n through all five, tested at 1.015 and 1.035.

- *The wave*, C_ext, every eighth size of 40.4 to 100, a/b 0.5, 1.5 and 3, k 0
  and 0.005.
- *The T matrix*, all three interpolations at once as in section 212: nodes 16
  for each factor e, three in k, tests halfway between the sizes, 1.015 and
  1.035 with k 0.0005 and 0.003. Of these 1.015 was already compared with
  three nodes, where it passed; 1.035 is new.

The limits do not change. If five fail as well, no further node is tried: more
would not fit the 168 hours, and the answer is section 199's.

## 214. The grid of the table is settled (step 1 of section 210), and how the time is measured

**Five real indices pass**, all of section 213's tests: C_ext by the wave
at x_v 40 to 100 within 0.29 percent with logarithms and 0.46 without, where
0.5 is allowed; by the T matrix, both indices and the size off the nodes at
once, 12 of 12, C_ext within 0.13 percent, 1 - g 0.20, the backscattered
fraction 0.63, the light in 140 to 180 degrees 1.84 and the ratios 0.0190,
close to their 0.02. The size is what those ratios come from: the real
index alone leaves 0.0013.

**The grid of the table:** 16 sizes for each factor e, 15 from 41.7 to 100
(below, the T matrix); n = 1.01, 1.02, 1.03, 1.04 and 1.05; k = 0, 0.0015
and 0.005; only the shapes computed. Fifteen pairs of index for each shape,
45 for the least section 210 allows, a/b 0.5, 2 and 3. Spheres need no
table, Lorenz-Mie gives them. Not shown: that the matrix, beyond C_ext,
interpolates between 40 and 100 as it does below; the spheres' ratios do
not (section 213). Steps 5 and 6 of section 210 would have to test it.

**Step 2 stands so** (`table_matrix.csv`): with 24 tilts five of the six
cases pass and one, a/b 2 at m = 1.05, misses by a ratio, F44/F11 off by
0.031 at 180 degrees. With 48 tilts, tried after seeing that, it passes,
0.012. At one size, x_v = 30; larger particles need more tilts if anything.

**Step 3, before running.** One orientation, the light at 60 degrees to the
axis, both polarisations and the matrix at the 200 cosines of the table, at
x_v 60 and 100, for the 45 pairs, four threads and nothing else running. The
grid's points differ between tilts, so a time is scaled by their mean over
the 24 tilts to that of the tilt run. A power law through the two sizes is
summed over the 15. The estimate is given for 24 and for 48 tilts, the
first being the lower bound. Above 168 hours at 24 tilts nothing is left to
cut, since the shapes are the least already and two imaginary indices failed,
and the answer is section 199's.

## 215. The time of the table (step 3 of section 210), and a test of the tilts added to it

**126 hours with 24 tilts, 252 with 48**, against 168 (`table_time.csv`, by
`hours` in `tools/table_grid.py`; the machine idle). By shape 43 hours for
a/b 0.5, 37 for 2 and 46 for 3; by real index 19 at 1.01 to 33 at 1.05; the
imaginary index changes little, 40 to 44. So the least shapes fit with 24
tilts, up to 31 fit, 48 do not, and no fourth shape fits with 24: one more
costs about 42 hours, to 168 in all, with nothing left for a run lost.

**So the number of tilts decides, and it was in doubt** (section 214). Added
before asking, and written before running: a/b 2, m = 1.05, the case that
missed at x_v = 30, at x_v = 60 with 24, 31 and 48 tilts. No T matrix by angle
is stored there, so 24 and 31 are compared with 48, by the whole limits of
section 210. 24 passes: the 126 hours stand. Only 31 passes: 163 hours, hardly
a margin. Neither passes: the table as planned does not fit, unless the
ratios are given up or averaged over a law of sizes, and that is said to the
user as it is. One case at one size; at 100 more tilts may be needed than at 60.

## 216. The tilts at x_v = 60, and what steps 1 to 3 of section 210 found

**Neither 24 nor 31 tilts pass** (`table_tilts.csv`; a/b 2, m = 1.05, x_v =
60, against 48). Everything but the ratios is settled by 24: C_ext, 1 - g, the
backscattered fraction and the light in 140 to 180 degrees all move by less
than 0.1 percent. The ratios move by up to 0.071 (F12/F11 at 174 degrees)
with 24 and 0.027 (F44/F11 at 180) with 31, where 0.02 is allowed. By section
215 the table as planned does not fit the 168 hours: the 48 tilts take 252,
and 48 were not themselves tested at 60.

**What is not known.** The limits of section 210 hold for a law of sizes and
this is one size; the misses change with size and a law averages some of them,
how much was not computed. So the ratios with 24 tilts are not shown to fail
over a law, only not shown to hold.

**What the table could be**, for the user's decision (step 4):

1. *Not made*; section 199 stands and the tools keep the grid found here.
2. *Made with 24 tilts*, 126 hours, for unpolarised light only, F11 and the
   cross sections, the ratios left out or marked as not checked near 180
   degrees. That drops one of section 210's conditions after seeing it
   missed.
3. *The ratios over a law first*, sizes between 40 and 60 with 24 tilts
   against 48, a few hours, and then 1 or the full table.

Against making it, beside section 210's reasons: only a/b 0.5, 2 and 3 would be
accepted beyond x_v = 40; an entry of the matrix beyond 40 has not been shown to
interpolate; and the 126 hours need a machine that stays up for over five
days.

## 217. The table is not made (step 4 of section 210): the decision

The user decided on 2026-12-26, with section 216's three choices before them,
that the table is not made. Section 199 stands: the package's spheroids end
where they did, larger soft particles stay in the tools, and steps 5 and 6 of
section 210 are not done. The reasons are section 216's: with the
polarisation it does not fit the week, only three shapes would be accepted,
and what it adds is mostly light scattered forward.

Kept for whoever looks again: the grid (section 214), the time
(section 215), `tools/table_grid.py` and the averaged matrix in
`tools/volume_wave.py`. Open are the ratios over a law of sizes with 24
tilts, and the matrix's interpolation between x_v 40 and 100. Nothing in the
package changes.

## 218. The backscattering at an index of 1.53 with a finer grid: the plan

Asked on 2026-12-27 to go on to what section 201 left open: at m = 1.53 +
0.008i `tools/volume_wave.py` converges, but at x = 40 and 60 the
backscattered fraction is 11 percent low, 1 - g 7 percent and the light in 140
to 180 degrees 16 and 23.

**What it is worth.** 1.53 is a mineral's index in air, that of dust. In sea
water the same mineral is near 1.15 to 1.2 relative to the water, which
section 201 covers. So this widens what the tool can do and does not mend
anything for the sea.

**The likely cause.** The step, 1.25 / k, is 5 points a wavelength outside and
3.3 inside at 1.53, where it is 4.2 at 1.2. The jump of the normal field at
the surface is smoothed over a step too, an error that grows as (m^2 - 1)^2.
All three misses have the sign of a surface that is too soft. A finer step
acts on both causes; it does not tell them apart.

**The checks, set now**, spheres against Lorenz-Mie, limits as before: C_ext
and C_sca 1 percent, 1 - g 5, the backscattered fraction 10, the light in 140
to 180 degrees 10.

1. x = 20, 40 and 60 at steps of 1.25, 0.9375, 0.75 and 0.625. The coarsest
   step that meets every limit at all three sizes is taken, provided that
   the finer ones meet them too.
2. **If none does**, or only 0.625: the results at two steps are extrapolated
   to a step of zero, the error taken as linear or as quadratic in the step,
   whichever is nearer at the three sizes of check 1. If that fails as well
   the work stops here and the limit of the tool stays 1.2.
3. The way chosen on sizes it was not chosen on: x = 30, 50, 80 and 100, all
   within the limits. Single spheres have resonances (section 201), but the
   absorption of 0.008 damps the sharp ones. Reported only: 1.53 + 0.001i at 40.
4. Random orientation against the package's T matrix, a/b 0.5, 2 and 3 at
   x_v = 20 and 30, 24 tilts: the same limits.

The products and the time are reported. A limit missed is recorded and not
moved. Tools and data only; nothing in the package changes.

**Changed while the checks ran** (checks 1 and 3 and x_v = 20 of check 4 were
seen, x_v = 30 was not). The package's T matrix does not converge at x_v = 30
for this index at any of the three shapes, so the reference there is the
tool's in double-double, at n_max 80, 70 and 80 for a/b 0.5, 2 and 3; twelve
orders more change its C_ext and C_sca by less than 2e-7. The sphere of 1.53 +
0.001i at x = 40, reported only, did not converge in 600 products at the step
of 0.9375 (a residual of 1.4e-3); since the products fell with a finer step in
check 1, 0.75 is tried as well.

## 219. What the package says about the size of hard spheroids: the plan

Section 218's reference turned up a promise the package does not keep.
`size_parameter_max` and the documentation give 30 for any index that is not
soft. At m = 1.53 + 0.008i the T matrix does not converge at a/b 3 from x_v =
25, at a/b 0.5 from 28 and at a/b 2 at 30. The call stops with "n_max did not
converge", so no wrong value is returned, but it says neither which particle
nor what to do, and may come after minutes of work, since the sizes are taken
in rising order.

**Where it comes from.** Section 188 took its range from section 173's checks
and said that the package "accepts only that range". The file of those checks
(`stable_grid.csv`) lacks the very cases: at 1.53 + 0.008i, a/b 0.5 at 25 and
30, 2 at 30 and 3 from 15. They were compared only where the older method had
converged. So "the range checked" was too wide there. Asked on 2026-12-27, the
user wants what the package says put right.

**What is measured**, by `tools/spheroid_package.py`:

1. Where the package's own convergence procedure settles: a/b 0.5, 0.67, 1,
   1.5, 2 and 3; n 1.05, 1.1, 1.15, 1.2, 1.3, 1.4 and 1.53; k 0, 0.005 and
   0.01; x_v 10 to 30 in steps of 2.5.
2. Whether what it returns near the edge is right: for every shape and index
   with a failure, the largest size below the first failure, against the
   tool's stable EBCM in double-double at the same orders, C_ext, C_sca and
   the expansion coefficients within 1e-6 as in section 191; and the same at
   x_v = 30 for n = 1.2, k = 0.01 at a/b 0.5, 2 and 3.
3. From 1, the size to which every shape converged, by index. Then 200
   particles drawn at random below those sizes (shape, index and size off the
   grid of 1). If any fails, the size given for its index is lowered.

**What changes in the package, set now.**

- No call that works today is refused: the limit stays 30, since a/b 1.5 or 2
  at 1.53 does converge beyond the size where a/b 3 fails.
  `size_parameter_max` keeps its values, and its description says that they
  are what is accepted, not what is sure to converge.
- The documentation gives the sizes of 3.
- The error names the particle, its size and radius, and says what to do. It
  stays a `RuntimeError`.
- The largest size is computed first, so that a law that cannot be finished
  stops at once. The sums keep their order, and so their values.
- If 2 finds a value beyond 1e-6, that is recorded here and told to the user
  before anything else is changed.

## 220. The backscattering at an index of 1.53 with a finer grid: the results

The numbers are in `examples/data/large/mineral_*.csv` and tested by
`tests/test_volume_wave_tool.py`. **At a step of 0.9375 / k every required
check of section 218 is met: the tool reaches an index of 1.53 + 0.008i.** It
is a tool; the package does not change by it.

1. **The step.** Against Lorenz-Mie, m = 1.53 + 0.008i:

   | x | step | backscattered fraction | 1 - g | light in 140 to 180 |
   |---|---|---|---|---|
   | 20 | 1.25 | -4.0 % | -3.6 % | 0.93 |
   | 40 | 1.25 | -11.4 % | -7.2 % | 0.84 |
   | 60 | 1.25 | -10.8 % | -6.8 % | 0.77 |
   | 20 | 0.9375 | -0.5 % | -0.7 % | 1.00 |
   | 40 | 0.9375 | -1.3 % | -0.4 % | 1.01 |
   | 60 | 0.9375 | +0.5 % | +0.7 % | 1.06 |

   0.75 and 0.625 meet every limit too, so 0.9375, the coarsest that does, is
   taken. The products fall with it, from 136 to 92 at x = 60, while the time
   grows from 46 to 65 s. The extrapolation of check 2 was not needed.
2. **Sizes it was not chosen on: met.** At x = 30, 50, 80 and 100 C_ext is
   within 0.27 percent, 1 - g within 0.91, the backscattered fraction within
   0.68, and the light in 140 to 180 degrees 2 to 7 percent high. x = 100 took
   84 products and 291 s.
3. **Random orientation: met.** a/b 0.5, 2 and 3 at x_v = 20 and 30 with 24
   tilts: C_ext within 0.55 percent, 1 - g within 1.3, the backscattered
   fraction within 2.0, and the light in 140 to 180 degrees 3 to 7 percent
   high, in 567 to 1714 s each.
4. **Weak absorption is not reached.** The sphere of 1.53 + 0.001i at x = 40,
   reported only, did not converge in 600 products at either step: the
   residual was 1.4e-3 at 0.9375 and 1.0e-3 at 0.75, where 1e-4 is asked. No
   file holds these two, since the tool returns nothing then.

The light near 180 degrees is high nearly everywhere, by up to 7.4 percent of
the 10 allowed, and does not shrink as x grows; sizes beyond 100 have not been
tried. For minerals in sea water, 1.15 to 1.2 relative to the water, section
201 and the step of 1.25 stand.

## 221. What the package says about the size of hard spheroids: the results

The numbers are in `examples/data/spheroid/reach*.csv`, made by
`tools/spheroid_package.py` and tested by `tests/test_spheroid.py`. No value
the package returns has changed.

1. **Where the package converges** (`reach.csv`). Of 1134 particles 44 do not:
   all have a real index of 1.3 or more and a/b 0.5, 2 or 3. Up to 1.2, and at
   a/b 0.67, 1 and 1.5 for every index, all converge up to 30. The sizes at
   which every shape still converged:

   | real index up to | size parameter | radius at 550 nm in water |
   |---|---|---|
   | 1.2 | 30 | 1.96 um |
   | 1.3 | 27.5 | 1.80 um |
   | 1.4 | 22.5 | 1.47 um |
   | 1.53 | 20 | 1.31 um |

   Between two indices of the map the size of the higher one is given. The
   edge is not always sharp: at 1.53 without absorption a/b 2 fails at 27.5 and
   converges at 30.
2. **Near the edge the results are right, but not to 1e-6: the check is
   missed** (`reach_edge.csv`). Only 3 of the 25 particles have C_ext, C_sca
   and every expansion coefficient within 1e-6. The worst are 3.9e-6 in
   C_ext, 3.3e-6 in C_sca and 1.4e-4 in a coefficient. The limit is not moved.
   What it means for a user was measured besides, after the first coefficients
   were seen: F11 at every half degree is within 0.052 percent, and the
   backscattered fraction within 0.0044. The documentation, which gave 1e-6 as
   the reason for the limit of soft particles, now gives figures for hard ones
   too. The
   particle that converges beyond a failure is among them (1.8e-5 in a
   coefficient).
3. **Off the grid** (`reach_random.csv`): all 200 particles drawn below the
   sizes of the table converge, so none of them is lowered.

**What changed in the package**, as section 219 set it: the descriptions of
`size_parameter_max`, `spheroid_junge` and `spheroid_lognormal`; the page on
light at depth; the message of the `RuntimeError`, which names the shape,
index, size and radius; and the order, the largest size first, so that a law
that cannot be finished stops at its first particle. One wording was added:
the refusal beyond the limit said that spheroids "were checked to 30", which
was not so for every index, and now says "are accepted up to 30". Every call
that worked works, with the same values.

Section 188's sentence that the package accepts only the range of section
173's checks is corrected by this. **Not done:** making those particles
converge, which takes more than double precision in the package (section 192).

## 222. A solver without noise that also gives the sensitivities, in tools: the plan

Asked on 2026-12-27 for the next work, the user chose the trial of the
discrete ordinates with an adjoint, planned since section 138. A draft of that
time is lost; this is written anew. The scope of the package (section 138) does
not change: this is a tool, and whether any of it enters the package is a
later question.

**What it is for.** The Monte Carlo has noise, which hides small effects: how
the reflectance answers to a, to b, to the bottom or to the scattering at one
angle has been found by running pairs of cases (sections 114, 134 and 135). An
adjoint solution gives the derivative of one result by every input at once, for
about the cost of one more solution.

**The equation.** The scalar equation in plane layers, each homogeneous, under
a flat surface, over a Lambertian bottom or without one, lit by the sun. Ed,
Eu, Eo and the radiance looking straight down need only the mean over azimuth,
so only that is solved. Not in it: other directions, waves, polarisation,
an atmosphere, Raman scattering.

**The method**, `tools/adjoint.py`, derived here:

- Gauss-Legendre directions in each of the two ranges of the cosine that total
  reflection separates, upward and downward. The sun's direct beam and the
  direction straight up are two more directions, which the others do not
  receive from as part of the quadrature: the beam feeds them, straight up only
  receives. So there is no source term, and a layer obeys dI/dz = M I.
- The phase function enters by its Legendre moments, truncated at the order the
  directions can carry, the rest of the forward peak taken as going straight on
  (the delta-M idea of Wiscombe 1977, cited from memory of the literature and
  not read here).
- Each layer is solved exactly in depth by the eigenvectors of M, the unknowns
  scaled so that no exponential grows; the layers by block elimination.
- The adjoint: the transposed system, solved once for a result J, and the
  integral over depth of adjoint times light, which is a sum of exponentials.
  It gives dJ by a and by every Legendre moment of the volume scattering
  function in each layer, hence by b, and as a function K(psi) of the angle:
  dJ is the integral of K times the change of the function over solid angle,
  the extinction it brings included.

**The checks, set now.**

1. Closed forms. For isotropic scattering, albedo 0.5, 0.72 and 0.9: the
   slowest decay and Eu / Ed deep down against the exact ones (section 40)
   within 1e-6, and without a surface (index 1) the radiance straight up at the
   top against Chandrasekhar's H functions within 1e-5, for the sun at 0, 30
   and 60 degrees. Without scattering Beer's law within 1e-10. Gershun's law,
   the loss of net irradiance against a times the integral of Eo, within 1e-9.
2. Mobley et al. (1993), problems 1, 2, 3 and 6 by the measure of sections 140
   and 164 with no standard error: |x - mean| <= 2 s + 0.005 mean, in at least
   90 percent of the 51 entries. Problem 3's profile in layers of 0.5 m, the
   water below 60 m as C0's.
3. The package's Monte Carlo on the same problems, stored in
   `runs_all_facets.csv` and `stratified.csv`: within three of its standard
   errors in at least 95 percent of the entries.
4. The number of directions: the default is the smallest of 8, 16, 24, 32 and
   48 a range at which doubling moves Ed, Eu and Eo by less than 0.1 percent
   and Lu by less than 0.5 in problems 1 and 2.
5. The adjoint against central differences, in three layers over a bottom,
   for rrs, Kd between two depths and Eu / Ed: by a and b of each layer, the
   bottom's albedo, and a bump of the volume scattering function at 10, 60, 90
   and 140 degrees, within 1e-5 relative.
6. K(0) = 0: light scattered by no angle changes nothing. Within 1e-9 of the
   largest |K|.
7. The time of one solution and of the adjoint is reported.

Problems 1, 2 and 6 have 42 entries and problem 3 has nine. If 1 or 5 fails the tool is wrong and is mended; 2, 3 and 4 are
recorded as they fall. **After that**, in a section of its own: the first use, the
question of section 135, which angles of the phase function set the rrs over a
black bottom.

## 223. A solver without noise that also gives the sensitivities, in tools: the results

`tools/adjoint.py`; the numbers are in `examples/data/adjoint/*.csv`, made by
`python tools/adjoint.py checks examples/data/adjoint` in under a minute, and
tested by `tests/test_adjoint_tool.py`. **Every check of section 222 is met.**

**Changed after the first run.** With the truncated series alone, Lu with Table
2's peaked function stood 5.0 and 5.2 of the Monte Carlo's standard errors off
at 24 directions a range, slowly shrinking with more. The beam scattered once
straight up is now taken from the function itself at that one angle. The
gradient by that value stands apart from K(psi) for the same reason: it belongs
to a single angle, where the exact K has a spike.

1. **Closed forms: met.** The decay and Eu / Ed of isotropic scattering within
   4.8e-8, the radiance against Chandrasekhar's H functions within 2.3e-8,
   Beer's law and Gershun's law within 1e-12.
2. **Mobley et al. (1993): met, 51 of the 51 entries.** Ed is 0.996 to 1.068
   of Table 5's mean, Eou 0.899 to 1.060 and Lu 0.927 to 1.278, the widest
   where the 1993 codes themselves spread most.
3. **The package's Monte Carlo: met, 50 of the 51 entries** within three
   standard errors. The one is Eou at an optical depth of 10 in problem 2 with
   an albedo of 0.2, 3.4 of them, where few photons return.
4. **Directions: 16 a range**, 32 up and 32 down. Doubling them moves Ed, Eu
   and Eo by at most 0.045 percent and Lu by 0.17; 8 miss with Lu at 1.5.
5. **The adjoint: met**, 57 derivatives against differences, the worst 1.6e-6
   apart, where the derivative itself is 1.6e-7 and the differences lose
   digits.
6. **K(0) = 0: met**, within 1e-15 of the largest. It holds by construction.
7. **Time.** One layer takes 2 ms, and all the derivatives of one result
   another 0.4 ms.

What it does not do is what section 222 left out: directions other than the
mean over azimuth, waves, polarisation, sky light, Raman scattering. Water with
no absorption at all is refused, since two of the rates are then zero.

## 224. Which angles of the phase function set the rrs over a black bottom: the plan

The first use of section 223's tool. Question 5 of OPEN_QUESTIONS.md found that
bb/b does not fix the rrs of shallow water over a black bottom. Section 135
asked whether the backward half of the phase function does, by pairs of Monte
Carlo runs: it had the larger effect in 49 of 72 pairs where 54 were asked, and
the rest were put down to noise. Without noise that can be settled.

`tools/adjoint_phase.py`, with the waters of `tools/shallow_rrs_mc.py`: the same
24 cells, three stations, their Fournier-Forands and the halves exchanged.

1. **The tool against the stored runs**: the 270 of `monte_carlo.csv`, the 48
   other stations of `black_bottom.csv`, the 72 of `fournier_forand.csv` and
   the 144 of `halves.csv`, with the runs' cut below 1 degree. At least 95
   percent within three standard errors.
2. **Section 135's measure 1 again**, without noise: the backward effect the
   larger in at least 54 of the 72 pairs. And its measure 2: a correlation of
   at least 0.9 in the 8 cells.
3. **By angle.** The change of rrs for a change of the logarithm of the
   particles' function, by angle, from one adjoint: its parts from below 10
   degrees, 10 to 90, 90 to 180, and the one angle of single scattering.
   Reported, with b following the function (a held).
4. **What the kernel is good for**: the difference of rrs between a station and
   its Fournier-Forand, from the kernel at the mean of the two, against the
   difference solved: within 5 percent of it or 1 percent of the rrs in every
   one of the 72 pairs.
5. **The cut**: what leaving out scattering below 1 degree does to the rrs,
   reported.

## 225. Which angles of the phase function set the rrs over a black bottom: the results

`tools/adjoint_phase.py`, about six seconds; the numbers are in
`examples/data/adjoint/phase_*.csv` and tested by `tests/test_adjoint_tool.py`.

1. **Against the stored runs: met, 515 of 534** within three standard errors
   (96.4 percent, 95 asked). Three of the misses are far, 7.2, 8.0 and 10.2.
   **Where they part, the Monte Carlo's standard error is too small**, checked
   after they were seen: four of those runs made again with sixteen other seeds
   (`phase_seeds.csv`) average within 1.1 standard errors of the tool. In the
   furthest the runs scatter by 8.2e-5 where the stored run gave 2.42e-6 as its
   error. In water that scatters little, a few photons that turn nearly
   straight up carry much of the estimate; a run that has none is low and does
   not show it. The errors stored in `examples/data/shallow_rrs_mc` are to be
   read so for thin water. Nothing there is changed.
   Question 5's misses stand: with the tool in place of the Monte Carlo the
   model is within 10 percent in 239 of the 270 runs, not 236, and high by more
   in 11 black-bottom cells, not 13.
2. **Section 135's measures, without noise: both met.** The backward half has
   the larger effect in 55 of the 72 pairs, where 54 were asked and the Monte
   Carlo gave 49: by a hair. For AUTEC 8 and HAOCE 11 it is 42 of 48. For
   NUC 2240 it is 13 of 24, and that is not noise as section 135 supposed: its
   two halves differ from its Fournier-Forand's equally little, by 0.013 and
   0.014 in the median. The correlation with the ratio at the angle of single
   scattering is 0.988 in the 8 cells.
3. **By angle.** The change of ln rrs for a change of the logarithm of the
   particles' function, the median over 36 pairs each:

   | bp/a | below 10 | 10 to 90 | 90 to 180 | the angle of single scattering |
   |---|---|---|---|---|
   | 3 | 0.000 | 0.030 | 0.227 | 0.579 |
   | 30 | 0.007 | 0.281 | 0.551 | 0.140 |

   Where scattering is low the one angle from the sun to straight up carries
   more than the rest together in the median; where it is high the whole backward half
   does, and the forward half beyond 10 degrees a good part. The 90 to 180
   column leaves the one angle out. Scattering by less than 10 degrees moves
   the rrs by 0.021 at most.
4. **The kernel as a predictor: met in all 72.** From one solution at the mean
   of two phase functions it gives the difference of their rrs within 0.12
   percent of the rrs, and within 4.1 percent of the difference itself.
5. **The cut** at 1 degree changes the rrs by 0.017 percent at most.

So bb/b does not order the rrs because bb weighs all backward angles alike,
while the light that is seen weighs them by K. What does order it is the sum
of K times the function, which one adjoint gives. It depends on the sun, the
depth and the water, so it is not one number of the water.

**What next** is the user's to say: directions other than straight up, a sky
and waves in the solver, or whether something of it belongs in the package.

## 226. Sky light in the solver with an adjoint: the plan

Of the ways on from section 225 the user chose on 2026-12-27 to add the light
of the sky. The solver of `tools/adjoint.py` had the sun alone. Tools only.

**What is added.** A share d of the planar irradiance just above the surface
comes from a sky whose radiance depends on the zenith angle alone, the rest from
the sun; d = 1 is an overcast. The shape of the sky's radiance is given by the
caller; uniform radiance, the package's overcast, is the one tried most. Each
direction in the water inside the cone of refraction gets n^2 t L, L the
radiance of the direction in air it comes from and t the surface's
transmittance. A sky that depends on azimuth gives the same Ed, Eu, Eo and Lu
as its mean over azimuth, so nothing is lost for these.

From one adjoint also comes the derivative by the share, and by the sky's
radiance from every direction the solver has.

**The checks, set now.**

1. Without scattering: Ed at 0 and 5 m, a = 0.2, against the integral over the
   sky by 2000 points, uniform and L ~ 1 + 2 cos(zenith), within 1e-3 relative.
2. The sky as many suns: the results for the two skies against the sum of
   solutions for the sun at 60 zenith angles weighed by the sky, in the three
   layers of section 222, Ed, Eu, Eo and Lu at four depths within 1e-3. The
   beam and the sky enter by different ways, so this checks both.
3. Against stored runs: the 24 of `black_bottom.csv` with 30 percent of the
   light below the surface from a uniform sky, at least 22 within three
   standard errors (they are waters whose stored errors section 225 found too
   small at times).
4. Against the package's Monte Carlo under an overcast, new runs: a = 0.1, 0.2
   and 0.5 with b = 0.2, 1 and 0.5, a Fournier-Forand of backscatter share
   0.018, Ed, Eu, Eo and Lu at 1, 4 and 8 m, 1 million photons in each of 10
   batches: at least 95 percent of the 36 within three standard errors.
5. The default of 16 directions a range holds: doubling moves Ed, Eu and Eo by
   less than 0.1 percent and Lu by less than 0.5 under both skies in problems
   1 and 2's waters. If not, how the sky enters is changed, and said.
6. The derivative by the share and by the sky's radiance in one direction
   against differences, within 1e-5. Without a sky every stored number of
   sections 223 and 225 stays as it is.

**Then, reported:** what the sky does to rrs over the black bottom in section
225's 24 cells, and to Kd and rrs of deep water with the sun at 30 and 60
degrees, for shares of 0, 0.3 and 1.

## 227. Sky light in the solver with an adjoint: the results

`tools/adjoint.py` takes `sky_share` and the shape of the sky's radiance; the
checks are `tools/adjoint_sky.py`, about four minutes, nearly all of it Monte
Carlo; the numbers are in `examples/data/adjoint/sky_*.csv` and tested by
`tests/test_adjoint_tool.py`. **Every check of section 226 is met but the fifth,
which asked for more directions.**

**What was changed for check 5.** With a sky, Lu in Table 2's water of albedo
0.2 moves on doubling the directions by 1.13 percent at 16, 0.69 at 24 and
0.10 at 32, where 0.5 is allowed; Ed, Eu and Eo pass at 8. The cause is that of
section 223: light scattered once straight up by the truncated series, here
from every direction of the sky. The plan spoke of changing how the sky enters.
Taking the function itself for each of those directions would do it, but would
make K(psi) a row of spikes that no longer reads as a function of the angle. So
the directions are 32 a range with a sky, and stay 16 with the sun alone. The
files of sections 223 and 225 are as they were.

1. **Without scattering: met**, within 1.5e-5.
2. **As many suns: met**, Ed, Eu and Eo within 1.8e-5 and Lu within 6.7e-5.
3. **The stored runs with 30 percent sky: met**, 23 of 24 within three standard
   errors, the largest 3.3.
4. **The package's Monte Carlo under an overcast: met**, 35 of 36, the largest 3.3
   (Eo, where the two are 0.07 percent apart).
5. **Directions: 32**, as above.
6. **The derivatives: met**, within 7e-9.

**What the sky does.** The rrs over the black bottom against the sun alone, the
range over the 8 cells of each sun, by the share of the light above the surface
that comes from a uniform sky:

| share | sun at 0 | at 30 | at 60 |
|---|---|---|---|
| 0.3 | 1.007 to 1.047 | 1.007 to 1.028 | 0.976 to 0.992 |
| 1 | 1.025 to 1.159 | 1.024 to 1.095 | 0.919 to 0.975 |

In deep water with NUC 2240's particles an overcast makes Kd 1.035 to 1.098
and rrs 1.009 to 1.021 of what the sun at 30 degrees gives, and 0.896 to 0.959
and 0.977 to 0.992 at 60. Kd is taken over the first 1 / a metres.
So an overcast acts on the Kd like a sun between the two.

## 228. Directions other than straight up in the solver with an adjoint: the plan

Of the ways on from section 227 the user chose on 2026-12-27 the radiance in
other directions. `tools/adjoint.py` solves the mean over azimuth, which is
enough for Ed, Eu, Eo and Lu straight up and for nothing else. Tools only; the
scope of the package (section 138) does not change.

**The method**, derived here:

- The radiance is a sum of cos(m phi) terms, phi the azimuth from the
  direction away from the sun, as in `monte_carlo_light_field`. Each m obeys
  the equation of section 222 with the Legendre polynomials replaced by the
  associated ones, normalised so that the addition theorem has weights 1 and 2;
  so the same layers, elimination and adjoint serve every m. The bottom and the
  sky enter m = 0 alone, the beam enters each m alike.
- A direction asked for is one more direction of weight 0, down and up at the
  same angle, since the surface turns the one into the other. It receives from
  the others and feeds none, so adding it changes nothing else.
- The beam scattered once into it is taken from the volume scattering function
  itself at the angle between the two, not from the truncated series (section
  223 needed that for straight up): the series leaves it out, and a separate
  system without scattering between directions carries it, through the layers
  and the reflection at the surface.
- The derivatives are the sum over m of those of section 222, and by the
  function's value at the one angle of single scattering of each direction.
- What is given is the light that has been scattered, or comes from the sky; the
  sun's own beam is not a radiance. Close to the beam the truncated peak is
  wrong beyond the first scattering, so the checks leave out directions within
  20 degrees of the beam in the water and report them apart.

**The checks, set now.**

1. Closed forms without a surface (index 1), water without end, at the top, for
   the sun at 30 and 60 degrees and light leaving at 0, 40 and 70 degrees from
   the vertical: isotropic scattering of albedo 0.5 and 0.9 against
   Chandrasekhar's H functions, no azimuth in it; and Rayleigh's scalar
   function 1 + cos^2, whose cos(phi) and cos(2 phi) parts have closed forms with
   H functions of their own. Within 1e-5 relative.
2. Within the tool: straight up as a direction asked for against Lu within
   1e-10; with the sun overhead no change with azimuth, within 1e-10; the
   radiance integrated over the upward half against Eu and Eou in the three
   layers of section 222, at 0 and 5 m, within 1e-3.
3. Reciprocity without a surface: the radiance leaving, over the beam's
   irradiance on the horizontal, unchanged on exchanging the two directions, for
   Table 2's peaked function of albedo 0.2 and 0.9, within 1e-6.
4. Against the package's Monte Carlo, new runs: the three waters of section
   226, sun at 40 degrees, at 1 and 4 m, in cells of 10 degrees of zenith by 30
   of azimuth, 1 million photons in each of 20 batches. The tool is averaged
   over the cell. At least 95 percent of the cells that lie wholly beyond 20
   degrees of the beam within three standard errors.
5. The number of directions a range: the smallest of 16, 24, 32 and 48 at which
   doubling moves the radiance by less than 0.5 percent, in problems 1 and 2's
   waters at 1 and 5 m, in directions every 10 degrees from 10 to 170 but 90,
   at azimuths 0, 90 and 180, those within 20 degrees of the beam left out. If
   none does, the best is taken and said.
6. The adjoint against central differences in the three layers, for the
   radiance at one upward and one downward direction over Ed, by all the inputs
   of section 222, within 1e-5.
7. A uniform sky as many suns, for upward directions, within 0.5 percent.
8. Every stored file of sections 223, 225 and 227 comes out as it was. The time
   of a solution and of a gradient is reported.

If 1, 2, 3, 6 or 8 fails the tool is wrong and is mended; 4, 5 and 7 are recorded
as they fall. **Then, reported:** the light leaving the sea towards a sensor at 40
degrees from the vertical and 135 from the sun, against straight up, in the deep
waters of section 227, and which angles of the phase function that ratio answers
to.

## 229. Directions other than straight up in the solver with an adjoint: the results

`tools/adjoint_views.py`, on `tools/adjoint.py`; the numbers are in
`examples/data/adjoint/views_*.csv` and tested by
`tests/test_adjoint_views_tool.py`. All but the Monte Carlo takes about three minutes.
**Every check of section 228 is met.**

1. **Closed forms: met**, isotropic scattering within 3.7e-8 and the cos(phi) and
   cos(2 phi) parts of Rayleigh's within 4.1e-7.
2. **Within the tool: met.** Straight up within 1e-15 of Lu, no change with
   azimuth under an overhead sun within 1e-13, and Eu and Eou from the radiance
   within 3.9e-5.
3. **Reciprocity: met**, within 1e-13.
4. **The package's Monte Carlo: met, 595 of the 600 cells** beyond 20 degrees
   of the beam within three standard errors, the largest 3.8; the median
   standard error is 0.69 percent. Of the 48 cells nearer, 36 agree: all 36 that
   lie 5 degrees or more from the beam, and none of the 12 within, where the tool
   is 0.67 to 1.02 of the Monte Carlo. So the 20 degrees were cautious for
   cells this wide. At a point they are not: see 5.
5. **Directions: 16 a range**, the smallest tried, as section 223 has for Lu.
   Doubling them moves the radiance by at most 0.21 percent beyond 20 degrees of the
   beam, and by as much as 81 percent within. More directions mend that
   slowly, 31 percent at 48.
6. **The adjoint: met**, 38 derivatives within 1e-7.
7. **The sky as many suns: met**, within 7.8e-5. With a sky the directions
   are 32, as in section 227.
8. **The stored files** of sections 223, 225 and 227 come out byte for byte as
   they were, but for the seconds in `timing.csv`. A solution for one direction
   takes 0.10 s in one layer and its derivatives 0.01, 32 parts of azimuth in
   place of one.

**Changed after the first run.** The beam's single scattering was solved for all
directions in one matrix and 1700 of them exhausted the memory; they go in
twelves now, since none feeds another. A layer cut by a depth takes its modes
from the first cut rather than solving again. The first run of checks 1 to 4 and
7 had 32 directions a range; when check 5 gave 16 by its rule, they were made
again with 16, the Monte Carlo's numbers kept, and met the same.

**What the direction does.** The light leaving the sea at 40 degrees from the
vertical, 135 from the sun, over that straight up, in the deep waters of section
227 with NUC 2240's particles:

| bp/a | sun at 30 | at 60 |
|---|---|---|
| 3 | 1.073 to 1.074 | 1.102 to 1.117 |
| 30 | 1.040 | 1.033 to 1.035 |

So a sensor there sees 3 to 12 percent more than one looking straight down, a
flat surface and black sky taken. **What that ratio answers to** is not mainly the
angle of single scattering. A change of the logarithm of the particles' function
moves the ratio's most through the angles from 10 to 90 degrees, by -0.065 to
-0.008, in each of the eight; those from 90 to 180 give -0.001 to 0.041, the
single scattering of the two directions together 0.002 to 0.016, and below 10
degrees -0.002 to -0.001. All are small: a phase function 10 percent higher over
10 to 90 degrees moves the ratio by 0.7 percent at most.

**Not in it:** waves, polarisation, Raman scattering, and the radiance within a
few degrees of the beam.

## 230. Waves in the solver with an adjoint: the plan

Of the ways on from section 229 the user chose on 2026-12-31 a wavy surface.
`tools/adjoint.py` and `tools/adjoint_views.py` have a flat one. The surface is
that of the package's Monte Carlo (sections 139 to 143): facets with Cox and
Munk's isotropic Gaussian slopes, each weighed by the share of the light it
intercepts, those turned away in shadow, `"one"` facet a crossing or `"all"`.
So the two can be compared without a difference of model. Tools only.

**The method**, derived here:

- For one slope, light from one direction goes to one other, and the solid
  angles are in a known ratio. So the radiance leaving the surface in a direction
  is an integral over the slopes of the radiance arriving from where each facet
  takes it from, and that is interpolated between the solver's directions by
  polynomials. This gives a matrix for each m of cos(m phi), whatever the width
  of the slopes. It takes the place of Fresnel's reflectances on the diagonal.
- `"all"`: light that a facet leaves on its way to the surface again, below it or in
  the air above, is a field of its own, on the same directions below and on
  sixteen in the air; the repeated meetings are the inverse of a matrix. Light
  that a facet refracts from the air upwards into the water is left out; section
  141 found none.
- The sun's beam leaves the surface spread over a few degrees. It becomes eight
  beams, the Gauss quadrature of its distribution over the cosine, each feeding
  the others as the one beam did. The first scattering straight up, and in a
  direction asked for, stays that of the function itself, for the latter averaged
  over where the beam's light goes.
- Light scattered once upwards and reflected by the waves into a downward
  direction asked for is taken with the rest, by the series.
- The adjoint is as before, with the matrix transposed. The derivative by the
  wind is not made.

**The checks, set now.**

1. The surface alone: of a uniform radiance from below, and of light from each of
   three single directions of the solver, the flux sent back down by the
   matrix against an integral over the slopes made forwards, `"one"`, wind 2, 5
   and 15 m/s, within 0.5 percent of the light arriving; and the light of the
   sun let in, `"one"`, at 30, 60 and 80 degrees, against the same within 1e-3.
2. Slopes of variance 1e-6 against the flat surface: Ed, Eu, Eo and Lu, and the
   radiance in the two directions of section 228's sixth check, in the three
   layers at 0.5, 2 and 5 m, within 1e-3.
3. Problem 5 of Mobley et al. (1993), `"all"`: the nine entries by section 222's
   measure, all of them; and within three standard errors of the package's stored
   Monte Carlo in at least eight.
4. The package's Monte Carlo, new runs, `"all"`: the three waters of section 226 with
   the sun at 40 degrees and wind 5 m/s, and the second of them with the sun at 70
   and wind 10 m/s and under an overcast with wind 10. Ed, Eu, Eo and Lu at 1 and
   4 m: at least 95 percent of the 40 within three standard errors. In the four
   with a sun the radiance in the cells of section 228 beyond 20 degrees of the
   flat surface's beam: at least 95 percent.
5. The thirteen stored runs of question 5 with waves, `"all"`: at least 12 within
   three standard errors.
6. The directions: doubling 16 (32 with a sky) moves Ed, Eu and Eo by less than
   0.1 percent and Lu by less than 0.5 in problems 1 and 2's waters with wind 5
   m/s, at 1, 5 and 10 m. If not, the smallest of 24, 32 and 48 that does, and it is
   said.
7. The adjoint against differences in the three layers, by all the inputs of
   section 222 for its three results and for the two directions of section 228,
   within 1e-5.
8. Without waves every stored file of sections 223 to 229 is byte for byte as it
   was, but for times. The time with waves is reported.

If 1, 2, 7 or 8 fails the tool is wrong and is mended; the others are recorded as
they fall. **Then, reported:** what wind of 2, 5, 10 and 15 m/s does to Kd, to rrs, and
to section 229's ratio of the light towards a sensor, taken just below the
surface, in the deep waters of section 227 with the sun at 30 and 60 degrees.

## 231. Waves in the solver with an adjoint: the results

`tools/adjoint_waves.py`; `Waves` is the surface, given to the solvers of
`tools/adjoint.py` and `tools/adjoint_views.py`. The numbers are in
`examples/data/adjoint/waves_*.csv` and tested by
`tests/test_adjoint_waves_tool.py`. All but the Monte Carlo takes a few minutes.
**Every check of section 230 is met but one entry of the first**, and that is the
check's own.

1. **The surface alone.** The sun's light let in within 5e-5, a uniform radiance
   from below within 5.5e-5. Of the nine single directions eight are within the
   0.5 percent; from a cosine of 0.730, by the edge of total reflection, wind 2
   m/s, the light sent down is 0.66 percent of what arrives too much. The matrix is not
   at fault: with the flux sent down summed over 200 directions in place of the
   solver's 32, all nine are within 0.2 percent. Light confined to one direction is
   more than sixteen a range can sum, and does not occur in water; the light that does
   is smooth, as the uniform case is and as check 6 shows. Nothing was changed for it.
2. **Nearly flat: met**, Ed, Eu, Eo and Lu within 3.1e-6 and the radiance within 2.2e-5.
3. **Problem 5: met**, all nine entries by Table 5's measure, and all nine within
   1.8 standard errors of the package's Monte Carlo.
4. **The package's Monte Carlo: met.** Of Ed, Eu, Eo and Lu 40 of the 40 are within
   three standard errors, the largest 2.5. Of the cells beyond 20 degrees of the
   beam 798 of the 806, the largest 4.2. Of the 58 nearer, 39 of the 42 that lie 5
   degrees or more from it agree, and none of the 16 within, where it is 0.97 to 1.17 of
   the Monte Carlo.
5. **Question 5's runs: met**, 12 of the 13, the other 4.1. That run is again one whose
   stored error is too small (section 225): sixteen more with other seeds
   (`waves_seeds.csv`) scatter by 1.3e-05 where the stored run gave 5.0e-06, and the
   tool is from their average within 1.2 of their standard error. Lee et al.'s model is
   within 10 percent of it in 0 of the 13, so without noise too the waves do not close
   question 5's second group.
6. **Directions: 16 a range, 32 with a sky, as before.** Doubling moves Ed, Eu and Eo by
   at most 0.012 percent and Lu by 0.028. With more it stays near 0.01, which is the sum over
   the slopes and not the directions.
7. **The adjoint: met**, 95 derivatives within 2.7e-6, the worst where the derivative is
   6.3e-8 and the differences lose digits; the rest within 2.7e-7.
8. **Without waves** every stored file comes out byte for byte as it was, but for the
   times; of the two with new Monte Carlo runs the solver's column was made again,
   not the runs. With waves the matrices of a wind take 0.8 s to make, and
   a solution then 7 ms in three layers.

**Changed after the first run**, before any of these figures:

- The light was divided by the mean share of the facets that face it, and not by the
  chance that a facet does. The sun at 80 degrees over problem 5's waves let in 12
  percent too little. The Monte Carlo draws again a facet that is turned away, which is
  that chance.
- The radiance looking up, whose light the waves turn down after one scattering, took
  that scattering from the truncated series, and stood 2.4 percent from the flat surface's
  at a variance of 1e-6. It now comes from directions beside the solver's own, which take it
  from the function, as section 228 does for the flat surface.

**What the waves do**, against a flat surface, in the deep waters of section 227, the
range over the four waters; the last of each three is the radiance just below the surface
towards section 229's sensor over that straight up:

| wind, m/s | Kd, sun at 30 | rrs | sensor / nadir | Kd, sun at 60 | rrs | sensor / nadir |
|---|---|---|---|---|---|---|
| 2 | 1.000 to 1.001 | 1.000 | 1.000 | 1.001 to 1.005 | 1.001 to 1.004 | 0.997 to 0.999 |
| 5 | 1.000 to 1.002 | 0.999 to 1.000 | 1.000 | 1.003 to 1.012 | 1.002 to 1.008 | 0.995 to 0.999 |
| 10 | 1.000 to 1.003 | 0.999 | 1.000 to 1.001 | 1.006 to 1.023 | 1.003 to 1.014 | 0.991 to 0.998 |
| 15 | 1.001 to 1.005 | 0.999 | 0.999 to 1.001 | 1.009 to 1.034 | 1.005 to 1.021 | 0.988 to 0.997 |

So with the sun at 30 degrees the waves change these by half a percent at most, and at 60
by up to 3.4 percent, in Kd over the first 1 / a metres. A Monte Carlo could not have shown
most of that: its standard error on Lu above is about 1 percent.

**Not in it:** the wind's direction, whitecaps and foam, the waves' shape from one facet to
the next, and what is left out of section 229.

## 232. What an uncertain a and b do to Kd and rrs: the plan

Section 26 carried the uncertainty of a caller's a and b and did not propagate it,
"propagation needs the correlation between a and b, which only the caller knows".
The solver of sections 222 to 231 gives the derivatives that were missing too. The user
chose this next on 2026-12-31. Tools only.

**What is made**, `tools/adjoint_error.py`: from a solution, the results wanted, the
standard deviations of a and of the particles' b in each layer and of the bottom's albedo,
and **their correlations, which have no default**, the standard deviation of each result
and of their logarithms, their correlation, and each input's part. First order: the
covariance is J C J^T, J the derivatives. The shape of the phase function is held.

**What it is tried on.** `examples/data/blue_end/` has a and b of each campaign behind
Williamson & Hollins's averages, so the correlation of a with b among the waters of a type
can be taken from them and not guessed; and `matched.csv` has Kd measured in the same campaign.
Seen before this plan: how many campaigns have both at each wavelength, and their columns. No
correlation and no result was looked at. This spread is of waters given one type, the error of the
instruments in it; it is not the uncertainty of one measurement, and the documents say so.

Conditions, one choice each and stated: the sun at 30 degrees and no sky, a flat surface, deep
water, pure water's scattering from `pure_water_scattering` at a salinity of 35, NUC 2240's
particles, Kd over the upper 10 m as the campaigns have it, rrs just below the surface.

**The checks, set now.**

1. The algebra: with a and b wholly correlated the standard deviation is that of the
   derivative along the two together, against differences within 1e-5; with none, the parts add in
   squares within 1e-12; in the three layers of section 222.
2. Against sampling: 10 000 draws of a and b, Gaussian with correlations of -0.5, 0 and
   0.8, each solved, type III's mean water at 488 nm. The first order within 3 percent of the
   drawn standard deviation of Kd and of rrs for relative deviations of 5 and 10 percent, and within 10
   at 20. At 30 it is reported.
3. Against the campaigns themselves: for each type and wavelength with at least 20 campaigns
   that have both a and b positive and b above pure water's, the first order with their own covariance
   against the standard deviation over the campaigns of ln Kd and of ln rrs, each solved with
   its own a and b. Within 20 percent in at least 80 percent of the cells, Kd and rrs apart.
   If not, it is said where the first order does not hold.
4. Correlation missing, of the wrong size, not symmetric or not possible: refused.

**Reported:** the correlation of a with b by type and wavelength; how far off the result is
if it is left out; the part of a and of b in Kd and in rrs; what another station's phase function does
beside them; and in the matched set, by type and wavelength with at least 20, the standard deviation of ln
Kd as measured beside that from the same campaigns' a and b, and their correlation. The types were given by
the measured Kd, which narrows its spread within a type, so the two need not agree, and no measure is set.

## 233. What an uncertain a and b do to Kd and rrs: the results

`tools/adjoint_error.py`; the numbers are in `examples/data/adjoint/error_*.csv` and tested by
`tests/test_adjoint_error_tool.py`. The sampling takes ten minutes, the rest under one.
**The algebra is right; the first order holds for Kd and, in a and b themselves, not well enough
for rrs. In their logarithms it holds for both.** Two of the four checks of section 232 are met.

1. **The algebra: met**, within 1e-10 wholly correlated and exactly with none.
2. **Against sampling: met for Kd, not for rrs.** Kd is within 0.8 percent up to a relative
   deviation of 30 percent. For rrs, the worst of the three correlations: off by 1.2 percent at 5 percent,
   4.0 percent at 10 where 3 was asked, 17.1 percent at 20 where 10 was, and 46.3 percent at 30, always too
   small. rrs goes about as b / a, and 1 / a is curved.
3. **Against the campaigns: not met**, within 20 percent in 26 of 34 for Kd and 25 of 34 for rrs where 28
   were asked. In the 16 cells where neither deviation passes 45 percent of its mean it holds for Kd in all,
   0.84 to 1.10 of the campaigns' own. It fails most in type III, whose campaigns spread by more than half the
   mean with a long tail upwards, by up to 1.9 times for Kd and 2.3 for rrs, too large.
4. **Refusals: met.**

**Added after that was seen, and so not a measure:** the same covariance taken of the logarithms of a and b,
about their geometric means. Then it is within 20 percent in all 34 cells for both, 0.86 to 1.02 for Kd and
0.90 to 1.03 for rrs. `spread` does it as it stands: give it the geometric means and, for each deviation, the mean times
that of the logarithm. That is the way to use it where a or b spreads by more than about a tenth.

**What the campaigns say.** This is the spread among waters given one type, not the error of one measurement.

- **a and b go together.** Their correlation is positive in 31 of the 34 cells, the median 0.41, from -0.61 to
  0.78. Left out, the deviation of Kd comes out 0.78 to 1.85, the median 0.90 of what it is, and of rrs 0.95 to 1.55, the
  median 1.24: in Kd a and b add, in rrs they work against each other. Section 26 was right not to assume one.
- **What each brings**, the median deviation of the logarithm from a alone and from b alone:

  | | Kd from a | Kd from b | rrs from a | rrs from b |
  |---|---|---|---|---|
  | to 555 nm | 0.22 | 0.06 | 0.26 | 0.29 |
  | from 630 nm | 0.05 | 0.03 | 0.05 | 0.36 |

  In the red the water's own absorption hardly varies, and what is left in rrs is b.
- **The phase function is the larger unknown for rrs.** HAOCE 11's in place of NUC 2240's, a and b the same, moves ln Kd by
  -0.07 to -0.01 and ln rrs by -0.07 to 0.06; AUTEC 8's by 0.01 to 0.14 and 0.64 to 1.18, more than the spread of a
  and b. For Kd it is the smaller.
- **Against the Kd measured in the same campaigns**, 12 cells: Kd solved from each campaign's a and b has a median of 0.91 to 1.05 of
  the measured, but spreads 1.7 to 3.0 times as much, and follows it with a correlation from 0.05 to 0.83, the median 0.37. The type was given
  by the measured Kd, which narrows that; and what differs between two measurements of one water, in depth, time or instrument, is in a
  and b. The data do not say how much each does. So the spread of a type's a and b is not to be read as that of its Kd.

## 234. Should the package take the solver with an adjoint? The plan of the decision

Asked on 2026-12-31 to settle whether the solver of sections 222 to 233 goes into the package. Nothing here
changes the package; what is measured is for the user, who decides.

**What stands in the way.** Section 12 left solving the equation out, section 38 refused a solver "for
answering with a default" the choices a water type does not fix, and section 138 let in one method, the Monte Carlo,
because each of those choices is a required argument. The same would hold here. What section 138 did not
have to ask is this: a Monte Carlo states its own error, and a solver with a fixed number of directions does not.

**The ways to do it.** (A) Leave it in tools. (B) The core: Ed, Eu, Eo, Lu, Kd and rrs in layers, under the sun, a
uniform sky or both, a flat surface or waves, with the derivatives and what an uncertain a and b do. (C) B and the radiance
by direction. (D) A package of its own beside this one.

**What entering takes, set now**, on inputs drawn over what `monte_carlo_light_field` accepts and not on the waters
the tools were made with: 600 cases, a from 0.005 to 5 per metre and b from 0.002 to 20 (both even in the
logarithm), Fournier-Forands with a backscattered share from 0.002 to 0.2 and the Petzold stations of question 5, the sun
from 0 to 85 degrees or an overcast, deep or over a bottom at 0.5 to 50 m of albedo 0 to 1, flat or with wind from 1 to 15
m/s, at three depths down to an optical depth of 10.

1. **It does not break**: no case fails or gives a value that is not finite and positive; the loss of net irradiance is a times the
   integral of Eo within 1e-6.
2. **It is accurate as it comes** (16 directions a range, 32 with a sky): Ed, Eu and Eo within 0.5 percent and Lu within 1
   of the solution with 64, in 95 percent of the cases each; none off by more than 5.
3. **It can state its error**: twice the change on doubling the directions, plus 0.05 percent, is at least the
   distance from 64 directions in 95 percent of the values.
4. **It agrees with what the package has**: 40 of the cases run by `monte_carlo_light_field`, at least 95 percent of Ed, Eu, Eo and
   Lu within three standard errors.
5. **It is worth having**: a solution, its error and one gradient in under 0.5 s, and the time the Monte Carlo takes for the
   same accuracy in Lu, reported.
6. **It holds where the package runs**: NumPy alone, and the same within 1e-8 on the oldest NumPy the package takes.
7. **It is of a size that can be kept**: the lines and public names each way adds, reported.

If B misses 1, 4 or 6 the answer is A. If it misses 2 or 3 it can go in only with the number of directions chosen by the solver
from its own error, which would be planned and checked apart. C is B's conditions for the radiance too, and is judged after B.

## 235. Should the package take the solver with an adjoint? What was measured

`tools/adjoint_in_package.py`; the numbers are in `examples/data/adjoint/package_*.csv` and tested by
`tests/test_adjoint_in_package_tool.py`. The Monte Carlo of 40 cases takes about half an hour, the rest ten minutes.
**The core, B, meets the conditions of section 234, one of them in part. The decision is the user's.**

1. **It does not break: met.** None of the 600 cases fails, and Gershun's law holds within 2e-12.
2. **It is accurate as it comes: met.** Ed, Eu, Eo and Lu are within their limits in 600, 599, 599 and 598 of the 600; the
   furthest are off by 0.49, 0.52, 0.52 and 1.15 percent.
3. **It can state its error: met**, for 99.5 percent of the values. **What doubling the directions does not see** was found
   here: with the sun within 10 degrees of the horizon and a wind of 1 m/s the solutions scatter by up to 0.5 percent about each other
   whatever the directions, from the sum over the slopes of the light that enters by a second facet. With three times as many slopes a
   side it is 0.1. In the package the slopes would have to be doubled with the directions, or that light summed otherwise.
4. **It agrees with the package's Monte Carlo: met**, 458 of the 480 values within three standard errors, 456 asked. Several of the
   misses are far, the largest 13.9, at an optical depth of 10, where few photons come and their standard error is itself uncertain.
   Two cases missed Ed by 0.4 percent where the error was 0.1: an overcast over water that hardly scatters, run with the same random numbers.
   Each run again with three other sets of 4 million photons is within 0.1 percent of the solver, two of the three within 0.01.
5. **It is worth having: met but for the first time a wind is used.** A solution with its error and a gradient takes 0.04 s
   under the sun and 0.07 under a sky; making a wind's matrices takes 2.5 to 4.2 s, once. For 1 percent in Lu the Monte Carlo needs 5
   s in the median of the 40 cases and more than 870 in a tenth of them, and gives no gradient.
6. **It holds where the package runs: met**, NumPy alone, and the same within 1e-11 on 1.24.0 and on 2.4.6.
7. **Its size.** The lines of the tools without their checks: the solver 569, the waves 348, the uncertainty 106, so B is about a thousand
   beside the package's 16 257, 6 percent; the radiance by direction 203 more. Two to four public names beside 166.

**For it:** what it gives is not in the package: no noise, the derivatives by every input, and so what an uncertain a and b do. The
objection of section 38 is met as in section 138, since no choice would be defaulted.
**Against it:** a second method to keep, for one maintainer; scalar light only, so the Monte Carlo stays for polarisation and Raman scattering, and
the documentation has to say which to use when; and once public it is held to the promise of 1.0 until 2.0. Water with no absorption is
refused. In Eo close under waves, and in Lu of clear peaked functions, the half and one percent above are its limits.

**The recommendation: B, as 1.46.0**, on these terms, which its own plan would set as checks:

- every choice that sets the result is a required argument, the number of directions too, and `MissingQuantityError` for one left out;
- each result comes with its error, from doubling directions and slopes together, so that it stands beside the Monte Carlo's standard error;
- the correlation of a with b is the caller's (section 26), and the uncertainty of rrs is taken in the logarithms (section 233);
- a homogeneous layer or several, the sun, a uniform sky or both, flat or with waves: what the Monte Carlo functions take, by the same names;
- section 12 is amended again and says so, and the tools stay as the independent record of the checks.

C, the radiance by direction, after B has been in use: it is not true within some degrees of the beam (section 229), and how to refuse
that has to be thought through. D, a package of its own, is not recommended: it would need this one's phase functions and
surfaces, and double the releases.

## 236. A light field without noise in the package: the scope amended again, and the plan (1.46.0)

On 2026-12-31 the user took section 235's recommendation: the core goes in. **Section 12 is amended a second time.** Section
138 let the package compute a light field by one method, the Monte Carlo; it may now do so by a second, discrete ordinates with an
adjoint, on section 138's terms: every choice that sets the result is a required argument, nothing is defaulted, and what is left
out is said in the result. The Monte Carlo stays, for polarisation, Raman scattering and the radiance by direction, and as the other method to
check this one by.

### The function

    jerlov.discrete_ordinates_light_field(
        layers, wavelength_nm, /, *, salinity_psu, cut_deg, refractive_index,
        sun_zenith_deg, sky_share, depth_m, bottom_albedo, depths_m,
        directions, wind, surface_facets)

- As `monte_carlo_layered_light_field` where the names are the same: `layers` a list of `WaterLayer`, one for homogeneous water; a layer with a
  `polarisation` matrix is refused, since the equation here is the scalar one, and so is one with a = 0, which the method cannot take.
- `sky_share`: the share of the planar irradiance just above the surface from a sky of uniform radiance, the rest from the sun; 0 the
  sun alone, 1 an overcast, for which `sun_zenith_deg` is None and only then.
- `directions`: how many in each of the two ranges of the cosine, up and down, an even number from 16 to 64. The documentation says which was enough
  where (section 235); it is not defaulted.
- No `slab_m`, cells, photons, batches or seed: the method has none.

It returns a `DiscreteOrdinatesLightField`: Ed, Eu, Eo and Lu at `depths_m`, Kd between them, the mean cosine, Eu / Ed and Eo / Ed, and rrs just
below the surface, by the Monte Carlo result's names, **each with its `_error`**: the change from a solution with half the directions
and, with waves, half the slopes a side. It is an error of the method, not of the inputs, and no standard error.

Two methods give what is new:

- `sensitivity(quantity)`: the derivatives of one quantity, `"rrs"` or `("kd", 0)`, by each layer's a, by its particles' b (the shape held) and
  by pure water's b, by the bottom's albedo and by the sky's share: a `LightFieldSensitivity`.
- `uncertainty(quantities, *, deviations, correlation, logarithms)`: to first order (sections 232 and 233), a `LightFieldUncertainty`. The correlation has no default
  (section 26). `logarithms`, required, says whether the deviations are those of the inputs or of their logarithms, and so of the results; section 233 found the second needed for
  rrs beyond about a tenth.

Not in it: the derivative by the phase function at each angle (section 223), whose one angle of single scattering needs a form of its own, a sky brighter in one part,
radiance by direction (section 235, C). They stay in tools. Four public names: 170.

### How

`jerlov/_ordinates.py`, the method, from `tools/adjoint.py` and `tools/adjoint_waves.py` with what only the mean over azimuth needs, and
`jerlov/ordinates.py`, the public part. Two things are changed from the tools, for what section 235 found: the sun's light that enters by a second facet is taken
from its own density at each slope, not from sixteen directions in the air; and the waves' matrices, which took 2.5 to 4 seconds, are made by sorting the slopes into a fine grid of the cosine once a direction, with
twice the slopes a side. The tools stay as they are, the independent record.

### Checks, set before writing it

1. Against the tools at the same number of directions: flat within 1e-8, with waves within 1e-3, in Ed, Eu, Eo and Lu of 60 of section 234's cases.
2. Section 234's 600 cases through the public function, 32 directions with the sun and 64 with a sky: none fails; Ed, Eu and Eo within 0.5 percent and Lu within 1 of a solution
   with twice as many; that distance at most twice the stated error plus 1e-4 in 95 percent of the values.
3. The case section 235 found, the sun at 83.6 degrees and wind 1 m/s: 16, 32 and 64 directions within 0.1 percent of each other in Ed.
4. The stored Monte Carlo runs: `package_runs.csv` and the 40 fluxes of `waves_runs.csv`, at least 95 percent of each within three standard errors.
5. `sensitivity` against central differences of the public function within 1e-5 for every input and quantity, in three layers over a bottom, flat and with waves; `uncertainty` against `tools/adjoint_error.py` within 1e-6.
6. Every refusal: each required argument missing, NaN, a bool, text, out of range; the wrong kind of layer; the correlations as in section 232. Results compare by value, survive pickling, and hold arrays that cannot be written.
7. Time: flat under 0.1 s in one layer, with waves under 2.5 s the first time a wind is used and 0.1 after.
8. NumPy 1.24.0 and the newest within 1e-8.

### Documents

API reference; the map of functions, saying which of the two methods to take when; the topic page; section 12's place in README if it names the scope; CHANGELOG; the Zenodo description.
New public functions and an amended scope: 1.46.0.

## 237. A light field without noise in the package: the results (1.46.0)

`jerlov.discrete_ordinates_light_field`, in `jerlov/ordinates.py` and `jerlov/_ordinates.py`, 1282 lines with their docstrings. The checks
of section 236 are `tools/ordinates_package.py`, about fifteen minutes; the numbers are in `examples/data/adjoint/ordinates_*.csv` and
tested, with closed forms and refusals, by `tests/test_discrete_ordinates.py`. **Every check is met but two by a hair**, the first with waves and the seventh at 64 directions.

1. **Against the tools:** flat within 9.1e-12. With waves within 1.1e-03, where 1e-3 was asked, in Eo of one case: the difference is the tool's, whose
   light in the air has sixteen directions and whose shadow comes from a table (below).
2. **The 600 cases: met.** None fails. From a solution with twice the directions Ed, Eu, Eo and Lu are off by at most 0.01, 0.03, 0.20 and 0.65
   percent. The stated error covers that in 100.0 percent of the 7200 values, all but one.
3. **The low sun and weak wind: met**, 16, 32 and 64 directions within 0.003 percent of each other in Ed, where the tools scattered by 0.5.
4. **The stored Monte Carlo: met**, 459 of the 480 values of section 235's 40 cases and 40 of the 40 of section 231's.
5. **The derivatives: met**, 198 against differences within 4e-8; and the uncertainty as the tool has it, within 1e-12.
6. **The refusals: met.**
7. **Time:** flat 0.05 s with 32 directions and 0.10 with 64, for which under 0.1 was asked; with waves 0.9 to 1.2 s the first time a wind is used with 32, and 1.9 to 2.2
   with 64; 0.05 and 0.11 after.
8. **NumPy 1.24.0** and 2.4.6 within 2e-11.

**Found on the way, and changed before these figures:**

- The light that enters by a second facet was still 0.1 percent uneven when summed over slopes, twice as many as planned made it little better, and it is
  summed over the directions it comes from instead, in which it is smooth: seven digits at a tenth of the time.
- **A table that ends too soon.** The mean share of the light that facets take goes as 1 / mu at the horizon. The Monte Carlo's table of it starts at a cosine of
  1e-4 and is constant below; a slope that happened to send light in from still lower got a weight far too large, and with one number of slopes the reflection
  from below was 0.2 percent high. The closed form of section 143 is used in its place. The tools have the table too, and stay as they are; the Monte Carlo
  meets such light almost never and divides by its own drawing, so nothing there is changed.
- The sun's part of a wind's surface was made anew at each call; it is kept now.

**What it leaves out** is said in each result: an atmosphere, polarisation, Raman scattering and fluorescence, water that varies within a layer, and the radiance by direction. The derivative by
the phase function at each angle, and a sky brighter in one part, stay in tools.

## 238. A chapter and an example for the light field without noise (1.46.1): the plan

Asked on 2026-12-31. `discrete_ordinates_light_field` has its reference and a passage in the topic page; its derivatives and
uncertainties are new to the package, and nothing leads a reader to them. A trial run before this plan gave the choices below.

**The chapter**, `docs/tutorial/what_it_hangs_on.rst`, "5. What the answer hangs on", before "How to doubt it", which becomes the sixth, so that
the last chapter stays the one on checking. Chapter 3 changed one setting at a time and could not see small changes for the noise. This one has none:
the run of chapter 2 by the other method and what its error is; the derivatives, and what they mean as percent for a percent; the same found by
changing a, as a check the reader can make; what a tenth in a and a fifth in b do to Kd and rrs, for three correlations; and what no derivative
here tells, the phase function. Two exercises with answers. The chapter on checking gains the second method where it asks for one.

**The example**, `examples/which_error_matters.py`, for those who measure a and b, or choose the instrument, and want Kd or rrs from them. The
reader named at the top, numbered parts, the assumptions at the end, NumPy only:

1. What one percent of a, of the particles' b and of pure water's does to Kd over 0 to 10 m and to rrs, at five wavelengths, type III.
2. A budget: errors the reader puts in, here 0.005 per metre and 5 percent in a and 10 percent in b, for correlations of -0.5, 0 and 0.5; which of
   the two to measure better, as the share of the variance each has.
3. From how deep: the weight of each 5 m of a uniform sea in rrs, by the derivatives of layers, against exp(-2 Kd z), the rule of
   `chlorophyll_profile.py` and of chapter 4.
4. What the budget leaves out: another bbp / bp in place of the one chosen, beside it.
5. Whether the first order holds: the water solved again at one and two deviations.

**Checks.** (1) Every printed number of the chapter is tested as the others are, and the page passes with NumPy 1.24.0 and the newest. (2) The derivatives of rrs by a, b and pure
water's b, each times its coefficient, sum to nothing in deep water: made of ratios alone, rrs cannot change when all three grow alike. The
example prints that sum and a test holds it below 1e-6 of rrs. (3) What the example says of a sign, an order or a size is tested against what it computed.
(4) A minute at most on one thread. A patch release, 1.46.1; the default author.

## 239. A chapter and an example for the light field without noise (1.46.1): what was done

`docs/tutorial/what_it_hangs_on.rst`, the fifth chapter of six, and `examples/which_error_matters.py`, the thirty-seventh example, tested by
`tests/test_docs.py` and `tests/test_which_error_example.py`. **The four checks of section 238 are met**: the chapter's numbers on NumPy 1.24.0 and 2.4.6; the three derivatives of rrs
summing to nothing within 1e-6; what the example says tested against what it found; and three seconds for the example.

**What they show**, for type III with the sun at 30 degrees and a backscattered share of 0.018:

- Kd follows a, 0.88 to 0.96 percent for one percent from 412 to 650 nm, and the particles' b by 0.06 to 0.15. rrs falls with a as it rises with all of b together, which
  is exact in deep water: it tells the ratio of b to a and not how much there is of either.
- With errors of 7.8 percent in a and 10 in b, a has 95 percent of the variance of Kd and half of that of rrs. The correlation of the two counts for as much as either:
  rrs is known to 13.6 percent at -0.5 and 7.9 at 0.5.
- The upper 5 m hold 61 percent of what rrs answers to and the upper 10 m 86; the rule exp(-2 Kd z), used in the tutorial and in
  `chlorophyll_profile.py`, gives 66 and 88.
- A backscattered share of 0.03 in place of 0.018 moves rrs by 52 percent, 3.8 times the largest of those budgets.
- The first order, in logarithms, holds within 0.7 percent for changes of two deviations.

The chapter on checking compares the Monte Carlo with the second method now: Kd 0.1117 with a standard error of 0.0003 against 0.1114.

**Corrected while writing**, against the output: that scattering adds "a tenth" of what absorption does to Kd (a twentieth, per 0.01 per metre), and a sentence that gave a cause for the rule's
being a little high, which nothing here tests; it is left out.

## 240. The radiance by direction in the package: the plan (1.47.0)

On 2026-12-31 the user asked for section 235's C: the radiance by direction goes from tools into the package. It widens what section 236 let in and
changes none of its terms: no choice is defaulted, each value has its error, and what the method cannot give is refused.

### Near the beam

Section 235 left open how to refuse the directions close to the sun's beam, where the truncated peak is wrong beyond the first scattering. Looked at before this plan,
with `tools/adjoint_views.py`: 48 of section 234's cases with a sun, a flat surface in each, three depths, three directions at each angle from the beam, against 64 directions a range. The
largest distance in 95 percent of the cases, in percent:

| angle from the beam | 1 | 2 | 3 | 5 | 7 | 10 | 15 | 20 | 30 |
|---|---|---|---|---|---|---|---|---|---|
| 16 a range | 116 | 24 | 1.7 | 6.0 | 1.6 | 2.2 | 1.3 | 1.1 | 0.4 |
| 32 a range | 20 | 3.5 | 3.1 | 1.1 | 0.3 | 0.4 | 0.2 | 0.1 | 0.2 |

The scale of it is the finest angle that the polynomials of so many directions carry, so the limit is taken from that and not fixed: **a direction within 180 / directions degrees of the
beam is refused**, 11.25 for 16, 5.6 for 32 and 2.8 for 64. Whoever needs to go closer takes more directions, or the Monte Carlo. Waves spread the
beam; the angle is then from the flat surface's beam, less twice the root mean square of the angle between that and the light the waves let in. Under an overcast there is no beam and no limit.
Refused, with the angle and the limit in the message, and not returned as nan: the caller chose the direction.

### The interface

`discrete_ordinates_light_field` takes nothing new, since a new required argument would break what 1.46 promised. The radiance is asked of its result:

    field.radiance(zenith_deg, azimuth_deg, /)

- A direction is that of travel, as in `monte_carlo_light_field`: zenith below 90 going down, above 90 going up, azimuth 0 away from the sun. The two are broadcast
  together; the result has a row for each of `depths_m` and then their shape. Within 0.1 degree of the horizontal is refused.
- It returns a `DiscreteOrdinatesRadiance`: `radiance`, `radiance_error` (as section 236, from half the directions), `from_beam_deg`, None under an overcast, and the directions. The sun's own beam is not in it, and says so.
- `sensitivity` and `uncertainty` take two more quantities, `("radiance", index, zenith, azimuth)` and `("radiance_over_ed", index, zenith, azimuth)`, the second the remote sensing reflectance towards a
  slanted sensor where the depth is 0.

One new public name: 171. Not in it: the light above the surface, polarisation, Raman scattering, a sky brighter in one part.

### How

By section 228's method, in the package's engine. Two things are done otherwise than in the tool. A direction asked for feeds no other, so its modes follow from those of the quadrature's
directions by a division and are not found again. And the sum over azimuth's orders ends when two in turn move nothing asked for by more than 1e-8 of itself, in place of running to the last.

### Checks, set before writing it

1. Against `adjoint_views.Views` at the same number of directions, 40 of section 234's cases: flat within 1e-6, with waves within 2e-3.
2. The first 160 of section 234's 600 cases, 32 directions with the sun and 64 with a sky, in directions at the limit, at 1.5 and at 3 times it, above, below and beside the beam, and in six more over the sphere: none fails; within 1
   percent of a solution with twice the directions in 95 percent of the values; that distance at most twice the stated error plus 1e-3 of the value in 95 percent.
3. Within itself: straight up against `lu` within 1e-9; the radiance over the upward half against `eu` within 1e-3; no change with azimuth under an overhead sun within 1e-9; isotropic scattering without a surface against
   Chandrasekhar's H functions within 1e-5.
4. The stored Monte Carlo cells of sections 229 and 231, those that lie wholly beyond the limit: at least 95 percent of each within three standard errors.
5. The derivatives of both new quantities against central differences within 1e-5, up and down, flat and with waves.
6. Every refusal; comparison by value, pickling, arrays that cannot be written.
7. Time, one direction with 32 a range on one thread, the error included: flat under 1 s, with waves under 10 s the first time a wind is used and 2 after.
8. NumPy 1.24.0 and the newest within 1e-8.

If waves miss 1, 3 or 4 they are refused here and stay in tools; if 2 fails the limit is widened and that is said.

## 241. The radiance by direction in the package: the results (1.47.0)

`DiscreteOrdinatesLightField.radiance`, in `jerlov/ordinates.py` and `jerlov/_ordinates.py`. The checks of section 240 are
`tools/ordinates_radiance.py`; the numbers are in `examples/data/adjoint/radiance_*.csv` and tested by `tests/test_discrete_radiance.py`. **With a flat surface every
check is met. With waves the first and the third are missed**, the first because of the tool and not of the package, as a comparison added here shows.

1. **Against the tool:** the 20 flat cases within 5.0e-10. Of the 20 with waves the light going up is within 5.7e-04, but in 9 the light going down is further off than the 2e-3 asked, by up to 29
   percent, 7 of them with the sun beyond 20 degrees. With twice the slopes and twice the directions in the air the tool comes within 2e-3 in 4 of the 9; the rest are below.
2. **160 of the drawn cases: met.** None fails and none is negative. Of the 6255 values 6252 are within 1 percent of a solution with twice the directions and the other three within 1.04; the stated error covers 6253. At the limit 95 percent
   are within 0.52 percent, at 1.5 times it 0.35, at three times 0.10. So the limit is not widened.
3. **Within itself:** flat, met: straight up within 3.2e-15 of `lu`, the upward half within 2.6e-05 of `eu`, no change with azimuth under an overhead sun, and isotropic scattering within 6.2e-10 of Chandrasekhar's. With waves straight up is
   within 7.8e-06, where 1e-9 was asked, and azimuth moves the light under an overhead sun by 3.3e-08. The first scattering straight up is taken from eight beams in `lu` and from
   all the light the waves let in here, which are two sums for one integral.
4. **The stored Monte Carlo: met**, 631 of the 636 cells beyond the limit under a flat surface within three standard errors, and 824 of the 830 under waves. The nearest cells are 8.7 and 13.9 degrees from the beam.
5. **The derivatives: met**, 88 against differences within 3.3e-06.
6. **The refusals: met.**
7. **Time: met**, one direction with 32 a range, its error included: flat 0.5 s; with waves 4.9 s for light going up and 7.8 for light going down the first time a wind is used, 0.5 and 2.0 after. With 64 a range it is about 3 s, and with waves 17
   and 27 the first time.
8. **NumPy 1.24.0** and 2.4.6 within 3.5e-11.

**What the plan had not seen.**

- **Light let in by a second facet is sharp in azimuth.** With the sun low, light that one facet turns down in the air and a second lets into the water keeps close to the sun's azimuth, and a sum over as many orders of azimuth as the
  method has, twice the directions, ends too soon: it swings above and below, far from the sun too. The package's first version did this, as the tool does. The package now adds that light in the direction asked for with 240 orders, apart from the
  equation. **Checked by a comparison that was not in the plan**: strongly absorbing water just below waves of 1 and 10 m/s, the sun at 75 degrees, against 24 million photons each. The package is within three standard errors
  in 100 of the 100 downward cells beyond the limit, the tool in 79, and the tool is off by up to 81 percent. Section 240 said that waves would be refused if they missed the first check; that was to keep out a wrong package, and it is the tool that is wrong here, so they
  stay. The tool stays as it is, the record of sections 228 to 231, whose cells were for the sun at 40 and 70 degrees.
- The Monte Carlo of that comparison averages over a slab, and the package was first taken at its middle: 88 of 100, the misses all to one side. Averaged over the slab it is 100.
- The sum over the orders ends at 1e-8 with a flat surface, as planned, and with waves at 1e-7, since the sums over the slopes are no finer; and from the 36th order on the waves are taken to turn nothing down. At 1e-6 two derivatives missed check 5.
- The parts for the orders above 0 take half the slopes a side, 160, which made the first use of a wind three times faster.

**What the radiance leaves out:** the sun's own beam, that is, light that has not been scattered since the surface first let it in, with waves too. The Monte Carlo's `radiance` leaves out the same, so the two are one quantity.
Not in it: the light above the surface, polarisation, Raman scattering, a sky brighter in one part, and the derivative by the phase function at each angle.

## 242. An example for a sensor that does not look straight down (1.47.1): the plan

Asked on 2027-01-01. `DiscreteOrdinatesLightField.radiance` (section 241) has a reference and a passage in the topic page and no example. A trial run before this plan gave the choices below.

**The example**, `examples/slanted_sensor.py`, for those who measure the reflectance of water from a boat or a tower with a radiometer tilted away from the vertical, to keep clear of the sun's glint and of their own
shadow, and compare it with a model or a product that looks straight down. The reader named at the top, numbered parts, the assumptions at the end, NumPy only. What is computed is the reflectance towards the
sensor over that straight down, just above a flat surface, the reflected sky taken off:

1. By the tilt and by the sensor's heading from the sun, at 500 nm in type III with the sun at 30 degrees.
2. At a tilt of 40 degrees and headings of 90 and 135 degrees, the usual ones, by the height of the sun.
3. The same in five Jerlov types and at five wavelengths, and what the derivatives say one percent of a or b does to it.
4. What else moves it: the particles' phase function, Fournier-Forand's at two more backscattered shares and three of Petzold's measured ones; wind; light from the sky.
5. Against Lee et al. (2011), whose coefficients `lee2011_rrs` carries for six slanted views, from HydroLight: each over their view straight down with the sun overhead.

**Checks.** (1) What the example says of a sign, an order or a size is tested against what it computed, and the figures `examples/README.md` quotes too. (2) A tilt of zero gives 1 within 1e-9. (3) One of the ratios by the package's Monte Carlo or by 64
directions: 64 directions, within 0.1 percent. (4) The six of Lee et al. within 5 percent, reported as they fall. (5) A minute at most on one thread. A patch release, 1.47.1; the default author.

## 243. An example for a sensor that does not look straight down (1.47.1): what was done

`examples/slanted_sensor.py`, the thirty-eighth example, tested by `tests/test_slanted_sensor_example.py`. **The five checks of section 242 are met**: what it says tested against what it found; a tilt of zero
giving 1; 64 directions within 0.1 percent; the six views of Lee et al. (2011) within 1.3 percent, where 5 was asked; and about 40 seconds. The waters are four and the wavelengths three, fewer than planned, for the time.

**What it shows**, at a tilt of 40 degrees with the sun at 30, type III at 500 nm, a backscattered share of 0.018:

- The water is 3.9 percent brighter than straight down at a heading of 90 degrees from the sun and 6.8 at 135; with the sun at 60, 7.4 and 9.7.
- From type IB to 5C and from 412 to 650 nm the view at 135 changes by 0.8 percent and the one at 90 by 4.5. Wind of 5 m/s changes either by 0.2 at most.
- With Petzold's three measured functions the view at 90 gives from -12.1 to +1.6 percent.

**Found on the way, and not in the plan: a heading at which the phase function hardly matters.** Most of this light is scattered once. The angle it turned by is 158 degrees for the view straight down, 144 for the one at 90 and 160 for
the one at 135. The first draft of the example advised 135 for that. That holds for the sun at 30 and not at 60, where Petzold's functions differ more at 135 than at 90. What holds is the heading at which the two angles are equal; with s and v
the angles in the water from the vertical of the sun's light and of the light seen, cos(heading) = -tan(v / 2) / tan(s), from cos s = cos s cos v - sin s sin v cos(heading). It is 129 degrees for the sun at 30, 114 at 45, 108 at 60 and 104 at 75,
and there is none with the sun less than 19 from the vertical. There the four functions differ by 0.5 percent at most, where they differ by up to 16 at 90 and 15 at 135. With 30 percent of the light from the sky and the sun at 30 it is 1.7 and 12.7 at 90.
Whether anyone has said this before was not looked for, and nothing here says it is new.

**Not in it:** the sky and the sun reflected at the surface, waves where the light leaves, polarisation, Raman scattering, the boat's shadow.

## 244. Who said before that equal scattering angles make the phase function drop out (1.47.2)

Section 243 found a heading at which the phase function hardly matters and left open whether it was known. Looked for on 2027-01-01, by search and by the texts that could be read.

**The principle is known.** From the texts that could be opened, searched for the angles and the azimuth and read where they speak of them:

- Twardowski & Tonizzo (2018), Appl. Sci. 8(12), 2684, doi:10.3390/app8122684, whose model follows Zaneveld (1995), J. Geophys. Res. 100(C7), 13135, doi:10.1029/95JC00453. They assume that a shape factor for a view off the nadir can be taken from the view
  straight down with the sun moved to where the scattering angle in the water is the same, and report that HydroLight bears this out to 2 percent in the solar plane and 5 within the upward hemisphere. That is the same equality of angles, used the other way
  round: they move the sun in the model, the example moves the sensor. They do not write a heading for a sensor, nor say that the choice of phase function drops out of the correction at it.
- Morel, Antoine & Gentili (2002), Appl. Opt. 41, 6289: (p. 6295) where little light is scattered more than once, the upward radiance field is directly related to the shape of the volume scattering function. That is the reason behind both.
- Harmel (2023), Front. Remote Sens. 4, 1307976, doi:10.3389/frsen.2023.1307976, advises to turn the sensor with the sun, for another reason: the doubt in the sky's reflection is least where the scattering angle **above** the water is about 135 degrees, and at a tilt of 40 he
  gives headings of 90 degrees for the sun at 20 and 150 for the sun at 80.

**Not read**, for want of access, beyond their abstracts: He et al. (2017), doi:10.1002/2017JC013313, a model of the same family made with 114 measured functions; Talone, Zibordi & Lee (2018), doi:10.1364/OE.26.00A541; D'Alimonte et al. (2025), doi:10.1016/j.rse.2025.114606, which compares the methods; and
"Analytical modeling and correction of the ocean colour bidirectional reflectance across water types" (2025), doi:10.1016/j.rse.2025.114920. Any of them may say it outright. So the heading is given as what follows from a known principle, and not as new; that it was not found stated is all that can be said.

**What came of it.** Harmel's heading grows as the sun sinks, 98 degrees for the sun at 30 and 145 at 75 for an angle of 135, and the example's shrinks, 129 and 104. They meet with the sun at 47 degrees, at a heading of 113. So one heading serves both only with the sun at about that height; elsewhere the
two aims pull apart, and the example says so. It names its forerunners now.

## 245. The four papers that section 244 had not read

All four were read on 2027-01-01, one from a repository and three from copies the user supplied: the passages on angles, azimuth, geometry and the phase function, and the theory of He et al. in full. **None gives a heading for a sensor at which the phase function
drops out.** What they add:

- **He, Zhang, Xiong & Gray (2017)** state the principle more generally than Twardowski & Tonizzo. Of Zaneveld's shape factor for the light scattered back they write (after their eq. 9) that it does not depend on the exact geometry but on the mean scattering angle; and they
  fit it, for particles and for water, as a function of the single scattering angle alone (eqs. 14 and 15), on HydroLight runs with 114 measured functions. So in their model too, two views of one scattering angle share that factor. They also say that the mean angle is not the single one, since light is scattered more
  than once. They are named in the example beside Twardowski & Tonizzo.
- **Talone, Zibordi & Lee (2018)** measured what the correction from 40 degrees of tilt and 90 of azimuth to the nadir is worth, and find uncertainties of the IOP-based one, in optically complex waters, of 20 to 35 percent of it. They keep to the one azimuth.
- **D'Alimonte et al. (2025)** compare the methods, the two above among them, in measurements at azimuths of 90 and 135 among others. They advise on methods and not on azimuths.
- **Pitarch et al. (2025)** note that in turbid water the scattering angle that counts shifts from the single one to smaller ones, where the function varies more, after Loisel & Morel (2001).

**The last was a doubt to settle**, since the heading of section 243 is that of light scattered once. The example now tries it with the particles' b of type III times 1, 10 and 100, at 500 nm. The most that the four phase functions differ by, percent, the sun at 30 and at 60:

| b / a | this heading | 90 | 135 |
|---|---|---|---|
| 3.6 | 0.4 | 15.9 | 14.9 |
| 35.3 | 1.2 | 3.4 | 3.8 |
| 352.3 | 0.7 | 1.0 | 0.9 |

It worsens somewhat and stays the best of the three; and in the most turbid water no heading matters much. So the heading stands, as what follows from a known principle; section 244's wording stays.

## 246. An optional C++ extension, sweeps and the corrections of a review (1.48.0)

Written after the work and not before it: the code came as one patch, made on a Mac from 1.47.2, and was checked here before it
was taken in. What was decided, and what was found in the checking.

**The package stays pure Python and needs NumPy only.** The extension is a second package, `jerlov-native`, built from `native/`, and is
not on PyPI. Without it nothing is missing but speed. The Python equations are the reference; a kernel is judged by them. So the
default of each new setting is what 1.47.2 did: one worker, the CPU, and no GPU unless asked for. `JERLOV_BACKEND` is `auto`, so a
machine that has the extension uses it; results then differ in the last digits, and `python` gives the old path back.

**More cores must not change the experiment.** A Monte Carlo batch keeps its seed, `seed` plus its number, and the number of batches is the
caller's; only who computes them changes. All sums are taken in the order of the serial code.

**The GPU is single precision**, for the angular products only. It is for speed where 1e-6 in the phase function does not matter, so it
is never chosen unless asked for. The thresholds of `auto` come from one machine, an Apple M3. It was not run on a GPU after it was taken in here.

**`integrate_response` takes the common interval only.** Setting the response to zero at the samples outside its range and then
integrating by trapezoids added a triangle beyond each end. That is an error of the method and not a choice, so it was corrected, in a minor release.

**Results compared by value have read-only arrays.** They can be dictionary keys, and a key that can be changed is lost. CONTRIBUTING.md
promises reading a result's attributes, not writing into them.

**Checks.** The full suite passes with each backend, Python 3.13 and NumPy 2.6.0 on Linux. Between the two, in `tools/benchmark_native.py`,
the spheroid and Monte Carlo cases are equal to the last bit, and the Mie case differs by at most 5.7e-14, in the phase function.

**Found in the checking, and corrected.**

- On the daylight page the settings a visitor had left behind replaced those of a link they were sent, since they were read after it. The
  link is now read last, and a test holds the order.
- A test still wrote into a result's array.
- The pages had been generated on a Mac, and the last digit of a colour matrix differed. They were generated again on Linux, and carry the data of 1.47.2.
- On Windows 25 tests stopped reading the documents, which are UTF-8, as cp1252. The tests now say which encoding.

## 247. jerlov-native on PyPI: the plan

Section 246 left the extension to be built from the source. It is to be on PyPI too, so that it can be had without a compiler.

- **It stays a package of its own**, with its own version, beginning at 0.1.0. `pip install jerlov` stays pure Python on every platform, and a fault in a wheel cannot reach it. Putting the extension into jerlov's own wheels was the alternative; it would make
  the package's releases wait on five machines and end the promise of section 246.
- **Wheels** for CPython 3.11 to 3.14 on Linux (x86-64 and ARM), Windows (x86-64) and macOS (Apple silicon and Intel). Elsewhere pip builds from the sdist. Not the GPU path, which no CI machine can test.
- **Each wheel is tested before it is kept**: the tests that compare it with the Python equations run on it, against the jerlov of the same commit.
- **Published by hand from main**, by `publish-native.yml`, with no GitHub Release, since Zenodo archives every Release as a version of jerlov.
- **The order**: 1.48.0 of jerlov, then jerlov-native 0.1.0, then a jerlov whose extra `native` asks for `jerlov-native>=0.1,<0.2`. The extra comes last, so that no release asks for a package that is not there.

It is done when the wheels pass their tests on all five machines and, on a machine without a compiler, `pip install "jerlov[native]"` gives `cpp` as the active backend.

## 248. jerlov-native on PyPI: what was done (1.48.1)

jerlov-native 0.1.0 was published on 2027-01-02, as section 247 planned: 20 wheels, for CPython 3.11 to 3.14 on the five machines, and the sdist. On each wheel the 61 tests that compare it with the Python equations passed before the upload. The first run stopped
before building anything on Linux x86-64, where the download of the build image timed out, and published nothing; that job was run again.

jerlov 1.48.1 has the extra `native`. With no compiler to be had, on Linux x86-64 with Python 3.13, a wheel of 1.48.1 installed with the extra takes jerlov-native from PyPI and gives `cpp` as the active backend; without the extra it is `python`. Those are the two conditions section 247 set. The wheels for the other
machines were tested where they were built, and not again from PyPI.

Nothing in jerlov comes to need the extension. A release that changes what the two modules say to each other has to raise the version of the extension and the range in the extra together.

## 249. What the particles' phase function does to the light field, in the package: the plan (1.49.0)

`sensitivity` and `uncertainty` of `discrete_ordinates_light_field` answer by a, by b, by the bottom and by the sky, the shape of the phase function held. Section 233 found that shape the larger unknown for rrs,
and section 237 left its derivative in tools, because the one angle of single scattering needs a form of its own. The user chose it next on 2027-01-02.

**It needs no kernel.** The derivatives are linear in the function that is added. So a function cut to a range of angles is given to them as any other is, and the one angle falls in the range that holds it.

**What is made.**

1. `field.phase_sensitivity(quantity, edges_deg)`, a new result `PhaseFunctionSensitivity`. For each layer and each range between consecutive edges: `by_vsf`, the change of the quantity for a change of the logarithm of the particles' volume scattering function in that range,
   a held and b following; `by_shape`, the same with b held, the whole function scaled back to it; `share`, the part of the particles' b scattered into the range; and `by_vsf_error`, the change from half the directions. The ranges are the caller's, with no default. An edge is 0 or not below
   `cut_deg`, since nothing is told apart below the cut.
2. `by_particle_backscatter_ratio` in what `sensitivity` returns, and `("particle_backscatter_ratio", k)` among the inputs of `uncertainty`. The ratio is changed by scaling the function beyond 90 degrees by one number and the rest by another, a and b held. **That is a choice, the one that adds no
   family of functions**: waters whose ratio differs differ in shape within each half too, and the documents say so. What it is worth is measured below.

**The checks, set now.** Quantities: rrs, Kd over the upper 10 m, and Eu / Ed at 10 m; and the radiance over Ed of a slanted view.

1. The ranges from 0 to 180 add up to the particles' b times the derivative by it, within 1e-9 of it; `by_shape` adds up to 0, within 1e-9 of the largest.
2. Against differences: the function scaled by 1 + 1e-3 and 1 - 1e-3 in one range, solved at the same directions, within 1e-5 of the quantity per unit of the logarithm. With a flat surface, waves, two layers, a sky and a bottom.
3. Against the tool: section 225's stored parts to 10, to 90 and to 180 degrees with the single angle in its range, 72 waters, within 1e-3 of ln rrs.
4. How it converges: 60 waters drawn over what the arguments take, eighteen ranges of 10 degrees, 32 directions against 64. Every range within 1 percent of the quantity in at least 95 percent of the values, and the stated error not below the actual in at least 95 percent of those off by more than 1e-4.
5. **What the ratio is worth**: Fournier-Forand functions whose ratio is 10 percent up and down, by `mobley2002_fournier_forand`, and Petzold's stations in place of one another: the change of ln rrs, ln Kd told from the ratio against the change solved. Reported, no measure set; the documents give the numbers.
6. What is missing or cannot be is refused.

## 250. What the particles' phase function does to the light field, in the package: the results (1.49.0)

`tools/ordinates_phase.py`, about 80 seconds on four cores; the numbers are in `examples/data/adjoint/ordinates_angles_*.csv` and tested by `tests/test_discrete_ordinates.py`. The public names are 173.

1. **The sums: met.** The ranges add up to the particles' b times its derivative within 1e-13 of it; `by_shape` to 0.
2. **Differences: met**, 2.4e-8 of the quantity at most in 192 (1e-5 asked), with waves, a sky, a bottom and under an overcast, in both of two layers.
3. **The tool: met**, 1e-6 of ln rrs at most in the 72 waters (1e-3 asked). The first run gave 2.0e-3: it had 32 directions where the stored numbers were made with 16. The two counts differ by that much, in the forward range and over shallow black bottoms.
4. **Convergence: half met.** All 3240 values are within 1 percent of the quantity, the worst 0.22 percent. **The stated error is not a bound**: of the 62 values, all of rrs, that are off by more than 1e-4, it covers 51 (95 percent asked, 82 found), and twice the error 53. In the worst the value is 9.6 times as far off as
   the error says, and still 0.11 percent of rrs. `by_vsf_error` is to be read as the size of the error and not as its limit.
5. **What the ratio is worth**: 72 changes of one function for another, each for rrs and Kd. The change of the logarithm told, over that solved:

   | | rrs | Kd |
   |---|---|---|
   | Fournier-Forand, the ratio 10 percent up or down | 0.68 to 0.98 | 0.28 to 0.54 |
   | one of Petzold's stations for another | -0.67 to 2.2, the sign wrong in 12 of 36 | -2.2 to 4.6, the sign wrong in 8 of 36 |
   | the same by `by_shape` in ranges of 10 degrees: furthest off, Fournier-Forand | 0.002 | 0.001 |
   | and Petzold's | 0.067 of up to 0.57 | 0.027 of up to 0.16 |

   **One number does not stand for the shape**, as section 225 found for bb/b. Kd answers mostly to how much is scattered by small angles, which the ratio moves as one with the rest of the forward half. The ratio is kept as an input because it is what is measured, with these numbers beside it where it is described. The ranges are the answer where the function is known.
6. **Refusals: met.**

Found on the way: in type III water at 500 nm, the sun at 30 degrees, the 0.2 percent of the particles' scattering that goes to 150 to 170 degrees carries 43 percent of rrs, since light scattered once from the beam straight up has turned by 158.

Not in it: uncertainties given by range as inputs of `uncertainty` (the two lines of algebra are the caller's), and the sensitivity to pure water's function, which is known.
