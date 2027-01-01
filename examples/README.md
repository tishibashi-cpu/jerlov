# Examples

Thirty-eight scripts. Each runs against the installed package and needs nothing beyond
NumPy, except `fq_at_45_degrees.py`, which reads your own copy of Morel et
al.'s f/Q archive given as `--archive PATH` and without it only says so;
`closure_with_jerlov_kd.py` and `shallow_water_closure.py` also read results kept beside them in
`examples/data/`, so it needs the repository, and so does part 3 of
`phase_function_choice.py`, which says so when they are not there.

```
python examples/sources_disagree.py
python examples/from_one_measurement.py
python examples/synthetic_underwater_images.py
python examples/solar_heating.py
python examples/what_an_eye_sees.py
python examples/light_at_depth.py
python examples/measured_scattering.py
python examples/what_is_in_the_water.py
python examples/euphotic_zone.py
python examples/optical_link.py
python examples/seagrass_depth_limit.py
python examples/isolumes.py
python examples/lure_colours.py
python examples/ultraviolet.py
python examples/radiance_distribution.py
python examples/painted_sphere.py
python examples/wave_focusing.py
python examples/fish_colour_differences.py
python examples/ocean_colour_and_secchi.py
python examples/sunlight_and_d65.py
python examples/looking_up_and_down.py
python examples/snells_window.py
python examples/polarised_light.py
python examples/chlorophyll_profile.py
python examples/particles_to_light_field.py
python examples/raman_red_light.py
python examples/which_error_matters.py
python examples/slanted_sensor.py
python examples/rendering_export.py
python examples/rgb_versus_spectral.py
python examples/water_lookup_tables.py
python examples/phase_function_choice.py
python examples/reference_images.py
python examples/closure_with_jerlov_kd.py
python examples/shallow_water_closure.py
python examples/fq_at_45_degrees.py --archive PATH
python examples/jerlov_kd_below_pure_water.py
```

CI runs all of them on every push, so an example that has stopped working is a
failed build rather than something a reader discovers.

Each prints the version and path it loaded first. `python examples/foo.py`
puts `examples/` on `sys.path`, not the current directory, so an installed
copy of the package silently wins over the working tree. In a clone, run
`pip install -e .` first.

## Which one to read

| If you | Start with |
|---|---|
| wonder why `water()` asks for a source | `sources_disagree.py` |
| have measurements from an instrument, including a backscattering sensor | `from_one_measurement.py` |
| need synthetic underwater imagery | `synthetic_underwater_images.py` |
| write an ocean circulation model | `solar_heating.py` |
| study vision, or design a sensor | `what_an_eye_sees.py` |
| need the light at depth, below the top 10 m | `light_at_depth.py` |
| need a backscatter ratio and have no instrument | `measured_scattering.py` |
| work with absorption, or with phytoplankton and CDOM | `what_is_in_the_water.py` |
| need the depth of the euphotic zone, or the light phytoplankton get | `euphotic_zone.py` |
| design an underwater optical link or a lidar | `optical_link.py` |
| work on seagrass, or on restoring a meadow | `seagrass_depth_limit.py` |
| study vertical migration, or where animals sit in the light | `isolumes.py` |
| design or test painted fishing lures or other gear | `lure_colours.py` |
| study ultraviolet exposure under water, of reefs, plankton or chemistry | `ultraviolet.py` |
| need the radiance distribution, the mean cosine or scalar irradiance | `radiance_distribution.py` |
| render or photograph objects under water, from any direction | `painted_sphere.py` |
| work with the flicker of light under waves, near the surface | `wave_focusing.py` |
| study fish vision, or how water changes colour differences for an animal | `fish_colour_differences.py` |
| have a chlorophyll concentration, or a and bb, rather than a water type; or want a Secchi depth | `ocean_colour_and_secchi.py` |
| have used D65 as the light above the sea, or need the sun's spectrum at the surface | `sunlight_and_d65.py` |
| see under water along a slanted line, looking up or down | `looking_up_and_down.py` |
| look up from under water, or study what animals see from below | `snells_window.py` |
| see how polarised the light under water is, and in which plane | `polarised_light.py` |
| have chlorophyll by depth, or chlorophyll from a satellite | `chlorophyll_profile.py` |
| have a size distribution of particles, from a counter or a microscope | `particles_to_light_field.py` |
| look at, photograph or measure red light below 20 m | `raman_red_light.py` |
| measure a and b, or choose the instrument, and want Kd or the reflectance | `which_error_matters.py` |
| measure reflectance with a tilted radiometer, and compare it with a view straight down | `slanted_sensor.py` |
| render water, in film, games or simulation | `rendering_export.py` |
| make images of water in RGB, and wonder what it costs the colours | `rgb_versus_spectral.py` |
| draw water every frame from a precomputed table, in a game or simulator | `water_lookup_tables.py` |
| choose a phase function for light in water | `phase_function_choice.py` |
| need reference colours to check a rendering or photograph against | `reference_images.py` |

## What each shows

**`sources_disagree.py`** — the same Jerlov water type has different
coefficients in different papers. At 510 nm the scattering coefficient of
Jerlov III differs by a factor of **3.8** between the two published sets. Also
shows what each source says is doubtful about itself, what happens at the
cells a published table got wrong, and the three things the package refuses to
guess.

**`from_one_measurement.py`** — the routes from an instrument reading to a
spectrum: reconstructing Kd from one wavelength (Austin & Petzold 1986),
estimating b from a transmissometer's c (Smart 2007), handing over your own
measured spectra with `Water.from_measurements`, and converting a
backscattering sensor's single-angle reading to bb (Boss & Pegau 2001). Each
result carries the accuracy the paper claims for it.

It also marks a doubtful channel and attaches replicate uncertainties to
your own spectra: a value you flag `suspect` warns exactly as a published one
does, and a status the package does not know is refused.

It ranks the published types by their distance from a measured Kd, from one
wavelength and from a spectrum, and shows why the spectrum tells oceanic and
coastal types apart better.

It ends by putting the measured bb back into a scene and comparing against a
plausible guess: at 5 m the guess overstates the contrast by 65 percent. That
is the argument for why `Water.bb` has no default, made with numbers rather
than asserted.

**`synthetic_underwater_images.py`** — how five reflectance patches appear at
ranges from 0 to 16 m in Jerlov III water at 15 m depth, white-balanced two
ways: to daylight, which keeps the water's cast, and to the downwelling
irradiance at depth, which removes it. Then the veiling fraction, the
contrast, and coefficients in the Akkaynak-Treibitz form.

**`solar_heating.py`** — the Paulson & Simpson (1977) two-exponential
parameters that ROMS, MITgcm, NEMO and CESM all use, the per-layer heating
they imply, and where they fail: **46 percent off their own source at 1 m**,
because two exponentials cannot follow the near-surface decay. Part 6
sets Lee et al.'s (2005) model, whose attenuation changes with depth,
beside them: at 1 m it is 0.91 to 1.08 of the table, and in the top 10 m
it misses less for three or four of the five oceanic types; below, the
fit to the table does.

**`what_an_eye_sees.py`** — `integrate_response` against any spectral
sensitivity. Six photoreceptors and a three-channel camera, at four depths,
counting photons. At the surface the L and M cones catch the most; by 20 m
in Jerlov II the 480 nm rod is ahead. Counted as energy instead, the S
cone's surface catch would be 57 percent of the largest rather than 46: the
basis of the curve has to be that of the spectrum. The camera's red-to-blue
ratio falls by a factor of 29 over 50 m.

**`light_at_depth.py`** — `descend` carries the downwelling irradiance
down through the typical depth profile of Williamson & Hollins (2023), each
10 m layer with its own type's Kd. The correction runs both ways: at 490 nm
and 60 m, Jerlov I receives a third less light than its surface Kd implies,
and 3C **530 times more**. The 1 percent light level of Jerlov I rises from
197 m to 133 m. Where the paper declared no type, it stops. Then PAR, which
reaches 1 percent shallower than 490 nm light from I to 5C and deeper in 7C
and 9C, and a scene
built from the descent with `Scene.at_depth`.

**`measured_scattering.py`** — Petzold's (1972) eight measured volume
scattering functions. Their backscatter ratios run from **0.013 to 0.044**,
the clearest water highest; every phase function falls by four orders of
magnitude from 1 to 90 degrees and rises again by up to three times towards
180. Swapping a guessed 0.015 for the measured ratios of the coastal and
harbor waters moves the contrast of a target at 5 m from 4.0 to 2.6.

**`what_is_in_the_water.py`** — the absorption of a water's contents, a
minus the pure water spectrum the source built a on. At 412 nm the contents
of 5C absorb twelve times what those of IB do; at 600 nm pure water is 78
to 98 percent of every type's absorption. At
715 nm the measured averages lie 14 to 16 percent above a fit that gives
the contents nothing there.

**`euphotic_zone.py`** — from one Kd(490) reading to the depth of the
euphotic zone: `classify_kd` finds the nearest type (IA, with IB close
behind), `descend` follows it as it turns IB below 30 m, and `par_profile`
attenuates PAR wavelength by wavelength. The usual shortcut, 4.6 / Kd(490),
puts the 1 percent level at **154 m**; PAR, layer by layer, at **101 m**. At
that depth 88 percent of what is left is violet-blue and the red band of
chlorophyll a gets almost nothing. Set beside the quanta irradiance Jerlov
measured in IA water (`jerlov1977_quanta`), and integrated over his
350-700 nm with `band=`, the profile agrees within 1.8 percentage points
down to 10 m and then keeps too much light: its 1 percent level is
**100 m** against his **87 m**. Three editions of the classification
are compared, and agree here; at Kd(490) = 0.045 they do not. Part 7
takes the depths of Jerlov's quanta levels from a(490) and bb(490)
instead (Lee et al. 2007), with Solonenko & Mobley's and Williamson &
Hollins's IOPs: a median of 1.13 and 0.91 of his depths.

**`optical_link.py`** — beam attenuation at common laser lines, and the
range a loss budget buys: each attenuation length costs 4.34 dB, so 40 dB
is 9.2 of them in any water. The clearest wavelength moves from 494 nm in
IB to 564 nm in 5C, and the two published IOP sets disagree on the range
at 532 nm by up to a factor of **2.9**, in Jerlov III. Petzold's eight
measured waters, and the depth a narrow-beam lidar reaches.

**`seagrass_depth_limit.py`** — the depth at which the bottom still gets
25, 11 or 5 percent of the surface PAR, spanning the light requirements
reported for seagrasses (Duarte 1991; Dennison et al. 1993; Kenworthy &
Haunert 1991). At 11 percent the limit runs from 13.4 m in Jerlov III to
2.7 m in 9C; one step from 1C to 3C costs 3.3 m of depth. In 3C and more
turbid water, Duarte et al. (2007) find seagrasses need more light, and
their 33.3 percent puts the limit 2.1 to 2.2 times shallower than 11
percent does. A Kd(PAR) measured in the top metre puts the limit in III at
9.4 m rather than 13.4, because PAR attenuates fastest near the surface.
With only a Secchi depth, K = 1.7 / Secchi depth (Poole & Atkins 1929),
which both Duarte papers used where no K was reported, puts the 11 percent
depth at 1.30 Secchi depths in any water; the scatter behind 1.7, from
1.32 to 2.18, would put it anywhere from 1.01 to 1.67.

**`isolumes.py`** — the depth of light levels from a tenth to a
hundred-thousandth of the surface PAR, and how far each moves for a tenfold
dimming at dusk. The steps grow with depth as the spectrum narrows to the
blue. In Jerlov I they are 58 and 61 m; with I's own Kd all the way down
they would be 106 and 114 m, so the typical turn to IB below 40 m roughly
halves them. A thousandth of the surface light lies 9 times shallower in 9C
than in II. For an eye rather than PAR, with `photon_weight=`, a 480 nm rod's
isolume lies 26 m below PAR's in I and 13 m in II.

**`lure_colours.py`** — six painted finishes seen horizontally through 0.5
to 5 m of water, as colour swatches beside the paint in air (and, with
`--png`, an image) and as luminance contrast against the open water behind
them. What the water
decides is exact: at each wavelength the contrast left at range r is
exp(-c r), so in Jerlov 1C 22 to 35 percent of it is left at 2 m,
depending on wavelength. What it does not decide is where the contrast
starts: with the light on the lure's side and the water's backscatter
ratio as guesses, the same finish starts anywhere across a factor of
**124**, and red, blue and black change sign. It says so, and suggests
measuring the start instead.

**`ultraviolet.py`** — how deep UV-A (315-400 nm) goes against PAR in each
Jerlov type, with `par_profile(..., band=)` and the depth profile of
`descend`. Jerlov's (1976) Kd covers UV-A for 8 of the 10 types; 7C and 9C
have none below 350 nm and are left out. UV-A reaches **0.61 to 0.76** of
PAR's 1 percent depth in the oceanic types and **0.22 to 0.25** in the
coastal ones, and where PAR is down to 10 percent, 3.3 to 7.0 percent of
the surface UV-A is left in the open ocean against 0.04 to 0.05 percent on
the coast.

**`radiance_distribution.py`** — the light arriving from each direction at
depth in Jerlov II, by a Monte Carlo solution of the radiative transfer
equation, `monte_carlo_light_field` (which carried this example's own
engine until 1.33.0, DECISIONS.md section 138), from the package's a and
b, a Petzold phase function and pure water's. Gershun's law recovers the a put in to within 2
percent; Kd is within 6 percent of Jerlov's (1976) at 500 and 550 nm and 20
to 24 percent above at 450. Scalar irradiance exceeds planar by 1.24 to
1.37, and the next nearest of Petzold's stations changes Eu / Ed at 10 m by
about half. Then the same model in Lake Pend Oreille against the radiance
Tyler (1958) measured there, with a taken from his light by Gershun's law:
the model's mean cosine is 0.76 to 0.77 against his 0.70 to 0.72, its Eu / Ed
0.56 to 0.80 of his, and its radiance 65 and 85 degrees from the zenith too
low, under either sky and with either phase function run. Changing one
thing at a time, any of three other Petzold phase functions, or a b about
1.7 times larger, brings it within 0.002 of his mean cosine; the figures
compared do not tell which. Takes about two minutes.

**`painted_sphere.py`** — a sphere in four stand-in paints, 10 m deep in
Jerlov II, seen 2 m away from above, from below, and horizontally towards
and away from the sun, lit by the same Monte Carlo light field, copied
into the script. A face turned up receives Ed within 2 percent. The grey
sphere is 14.5 times as bright as the water seen from above and 0.42 times
seen from below; the paints are 7.0 times apart from above and 1.06 from
below. The next nearest Petzold station moves the grey sphere by a quarter
to a third from above and with the sun behind. Under a uniform overcast the
two horizontal views come together, 2.17 and 2.19 times the water. A clear
coat reflects 0.32 percent from water against 4.0 from air, and changes the
grey sphere by at most 8.9 percent; the sphere's shadow, at most 0.4. `--png`
writes the picture, sun and overcast, with each paint in air beside it.
Takes about two minutes.

**`wave_focusing.py`** — the flicker of the light under a wind-driven
sea, against what Darecki et al. (2011) measured in the Santa Barbara
Channel. A random surface from Elfouhaily et al.'s (1997) spectrum refracts
the sunbeam; the rays are counted at each depth, blurred by the sun's disc
and a 2.5 mm collector. With the scattered light spread evenly, as fixed
beforehand, the measured coefficient of variation is 1.5 to 2.7 times the
model's down to 2.84 m. Light scattered on its way down still carries the
pattern, shifted; with that, the measurement is 0.69 to 1.24 times the
model down to 2.84 m and 0.54 to 0.77 below. Adding the sky's light,
uniform, with its share from Gregg and Carder's (1990) clear-sky model for
a range of atmospheres, raises the deeper ratios to 0.64-0.88 under the
clearest sky and 0.86-1.20 under the haziest, where the shallow ones rise
to 1.16-1.87: the sky accounts for part of the shortfall. `--png` draws the light
shafts seen looking up towards the sun, beside a flat surface's. Takes about
ten minutes.

**`fish_colour_differences.py`** — the difference between two colours as
the cones of *Dicentrarchus labrax* count it, by the receptor-noise model of
Vorobyev & Osorio (1998), along a horizontal path in Jerlov II, III and 1C.
The cones are the peaks Brill et al. (2019) fitted to the ERG of juveniles,
in the template of Govardovskii et al. (2000), quoted in the script and not
shipped. It shows how fast the difference shrinks with distance for three
pairs of painted surfaces, one of which only the short-wave cone can tell
apart, and which orderings survive 32 variants: the published peaks, the
other template's peaks, each peak moved 15 nm either way, and one cone at a
time twice as noisy. The backscatter ratio and the light on the faces cancel
from what it reports. It says nothing about what a fish notices or at what
distance.

**`ocean_colour_and_secchi.py`** — four published relations that start
from something other than a water type. Lee et al.'s (2013) Kd, from a,
bb and the sun, is checked against the Kd Solonenko & Mobley computed with
Hydrolight from the same a and b, for three particle backscatter ratios,
one of them Hydrolight's own. From the remote sensing reflectance
(Gordon et al. 1988; Lee et al. 2002) and Kd it computes the Secchi depth
by Lee et al.'s (2015) model for IB, II, III and 1C, says which orderings
of the types hold whatever the backscatter ratio and coefficients, and
sets the model beside Poole & Atkins's 1.7. Last, Morel & Maritorena's
(2001) Kd for six chlorophyll concentrations and the Jerlov type nearest
each. A fifth part inverts the reflectance again by both versions of the
quasi-analytical algorithm and compares the a they recover with the a it
started from. A sixth builds a and bb from chlorophyll alone (Bricaud et
al. 1995 for phytoplankton, Morel & Maritorena 2001 for particle
backscattering, and stated choices for the rest) and sets the Kd they
give beside Morel & Maritorena's. A seventh looks at the reflectance off
nadir, at Lee et al.'s (2011) seven printed geometries: up to **8
percent** above the nadir one, and the nadir one up to 14 percent from
Gordon et al.'s (1988), within the range of bb/(a + bb) Lee et al.
fitted to; Jerlov III at 412-488 nm lies outside it, and says so. Lee et al.'s (2013) Raman correction puts the
Raman part of a measured reflectance at 2 to 11 percent of its elastic
part for these waters. The choice of reflectance model moves the Secchi
depth by at most 2.4 percent. An eighth asks what the choice among the five
pure water absorption spectra does to the reflectance of the clearest
water: in pure sea water it moves Rrs by up to **6.85** times at 380 nm and
2.62 at 443, and in Jerlov IB by 1.12 to 1.34 times, less than the
particles' backscatter ratio does at every wavelength. A ninth recovers
Rrs from above-water radiances with the sea surface's reflectance factor
from Mobley's 1999 and 2015 tables: at the recommended view they give
0.0283 and 0.0411, and recovering IB's Rrs with the wrong one is off by 16
percent at 443 nm and **619 percent** at 670 nm, or below zero.

**`sunlight_and_d65.py`** — the clear sky at the sea surface by the model
of Gregg & Carder (1990), for one stated maritime atmosphere and the sun
at 0, 30, 60 and 80 degrees, set beside D65. Every one of the model's
skies is redder than D65: the ratio of 450 to 650 nm is **1.20 to 1.29**
against D65's 1.46. Below the surface the difference moves the depth of
1 percent PAR by up to **2.9 m** in IB (94.1 m under D65) and by 0.5 m at
most in the coastal types, and a white card at depth in III, recorded by
a camera balanced for D65, changes by up to 7 percent in its blue
channel. It also gives the level D65 does not have, PAR from 43 to 454 W
m-2 at 10 km visibility, and, through Gordon's (1989) D0, shows Jerlov
II's Kd(490) spanning **17 percent** between the sun overhead and 60
degrees from it under this sky.

**`looking_up_and_down.py`** — a black target seen from 41.3 m in Lake
Pend Oreille along five lines, straight up to straight down, by
`Scene.observe_slant` (Duntley 1963), with the radiance of the water and
its K taken from Tyler's (1958) measured radiance distribution in the same
lake rather than guessed. Over about 12 m, looking up leaves **7.0 times**
the contrast a horizontal line does and looking down **1/7.5** of it; the
distance at which the contrast falls to 2 percent is 16.4 m up, 9.9 m
across and 7.0 m down. Tyler's K differs by direction by a factor of 2.0
near the surface and agrees within 12 percent from 16.6 to 53.7 m, as
Duntley's asymptotic light field has it. Duntley's eq. (12) as printed
would make the open water read 46 times what Tyler measured.

**`snells_window.py`** — the sky seen from under water through a flat
surface: a cone of half-angle **48.3** degrees at n = 1.34 (47.7 to 48.8
over the range of `quan1995_refractive_index`, 0 to 35, 0 to 30 C and
400 to 700 nm), into which the lowest 20 degrees of sky crowd within
its outer **3.7** degrees; the window **1.76** times as bright as an even
sky at its centre and half as bright 0.4 degrees inside its rim; outside
it, a mirror of the water below; a circle on the surface 1.121 times the
eye's depth in radius. In Tyler's (1958) measured radiance, the step
across the edge is the steepest looking up at 3 of 5 azimuths away from
the sun at 4.24 m and at 29 m, at 1 and 2 at 10.4 and 16.6 m, and at
none from 41.3 m down.

**`polarised_light.py`** — how polarised the light under water is, and in
which plane, with `monte_carlo_light_field(polarisation=...)` and
Kokhanovsky's (2003) fit to Voss and Fry's (1984) measured matrix of sea
water: looking horizontally at 5 m with the sun at 40 degrees, a clear
water's light is linearly polarised by up to about a half, most looking at
right angles to the sun, and a turbid water's by less than a fifth; what
the scalar equation misses (a few percent in the light coming up); and how
much that whole-water matrix, given as the particles', counts pure water's
polarisation twice (DECISIONS.md section 152).

**`chlorophyll_profile.py`** — a sea of 0.1 mg/m3 with a peak of 1.5 more
at 10 to 70 m, in layers (`monte_carlo_layered_light_field`), at 443 nm. By
its reflectance the sea with the peak at 50 m looks like a uniform one of
0.18 mg/m3, and the profile's mean weighted by the way there and back,
exp(-2 Kd z), is 0.18 too. That uniform sea is 3.1 times too bright at 100 m;
with the peak at 10 m it is the other way, 0.03 times. Smearing the peak over
layers of 20 m makes the sea too dark (DECISIONS.md sections 204 and 205).

**`particles_to_light_field.py`** — from Junge's law of sizes, an index and a
volume of particles to a, b and the phase function by Mie theory
(`mie_junge`), and on to Kd and Eu/Ed at 550 nm. One ppm of hard particles
(relative index 1.15) with a slope of 4 scatters 1.14 per metre, of watery
ones (1.05) 0.37, and reflects about ten times as much. Particles below 0.5
um give 87 percent of the watery ones' backscattering and 15 percent of
their scattering. Small flat particles against spheres of the same volumes
(`spheroid_junge`): 6 percent less Eu/Ed.

**`raman_red_light.py`** — the sun's red and the red that Raman scattering
makes from green light on the way down (`monte_carlo_raman_light_field`), in
clear water. The second overtakes the first at 37 m at 600 nm and at 27 m at
650 nm, whichever of three published coefficients is taken, within half a
metre. Below, the red fades as the green that makes it, 0.054 per metre at
650 nm where water absorbs 0.341. Near the surface Raman light is 27 percent
as much as the sun's in what comes straight up.

**`which_error_matters.py`** — what one percent of a and of b does to Kd
and to rrs, by `discrete_ordinates_light_field`, the light field without
noise, in Jerlov III. At 500 nm one percent more a raises Kd by 0.88 percent
and lowers rrs by 1.02; one percent more of the particles' b raises them by
0.15 and 0.78. With a known to 7.8 percent and b to 10, independent errors, a
has 95 percent of the variance of Kd and 51 of that of rrs; and rrs is known to
13.6 percent or to 7.9 as the two errors go against each other or together. The
upper 10 m hold 86 percent of what rrs answers to. Another backscatter ratio
(0.03 for 0.018) moves rrs by 52 percent, more than all of that (DECISIONS.md
sections 238 and 239).

**`slanted_sensor.py`** — the reflectance towards a radiometer tilted by 40
degrees over that straight down, by the radiance in any direction from
`discrete_ordinates_light_field`, in Jerlov III at 500 nm. With the sun at 30
degrees the water is 3.9 percent brighter at 90 degrees from the sun and 6.8 at
135. The water changes this little and the particles' phase function much: with
Petzold's three measured ones the view at 90 gives from -12.1 to +1.6
percent. At the heading where the sun's light turns by the same angle to the
sensor as to go straight up, cos(heading) = -tan(v / 2) / tan(s), 129 degrees
here, the four functions agree within 0.5 percent, under the sun alone; that
equal angles can stand for one another is in the models of He et al. (2017) and
Twardowski & Tonizzo (2018). Lee et al.'s (2011) coefficients for six slanted
views agree within 1.3 percent (DECISIONS.md sections 242 to 245).

**`rendering_export.py`** — Jerlov III and 1C as a renderer in RGB takes
them: one extinction, absorption and scattering coefficient per channel
of linear sRGB, ACEScg and Rec. 2020, for D65 crossing 0.5 to 10 m. One
exponential per channel misses the red channel's true transmittance by
up to **8 percent** in ACEScg and Rec. 2020 and **49 percent** in linear
sRGB; for IB over 20 m linear sRGB is refused, every channel staying
positive only to 8.6 m. Henyey-Greenstein g for Petzold's eight
stations, matched to B/S (0.822 to 0.941) or to the mean cosine, which
backscatters 5 to 30 percent less than the station; either way HG falls
58 to 310 times short at 0.1 degree. Jerlov III is then written as a
Mitsuba 3 medium in RGB and spectrally, as a pbrt-v4 medium and as the
values of Blender's volume nodes. The Mitsuba media were rendered once by
hand outside CI; Mitsuba's spectral variants give NaN where a spectrum
stops short of 830 nm.

**`rgb_versus_spectral.py`** — five invented surfaces seen through IB, III
and 1C, drawn spectrally and as an RGB renderer draws them with
`rgb_attenuation`'s coefficients, fitted over 0.5 to 10 m. Inside that
range the largest CIE 1976 colour difference, with D65 as white, is
**8.1** in linear sRGB, 5.8 in ACEScg and 5.7 in Rec. 2020 (linear sRGB
refuses IB). Balanced on the white surface at each distance, as a camera
would be, the difference grows to 23.8 in ACEScg inside the range and
47.4 beyond it, and a white surface drawn in RGB turns cyan. It can write
the two renderings as an image.

**`water_lookup_tables.py`** — the tables a shader reads for Jerlov III:
by depth (0 to 50 m) and distance (0 to 30 m), the transmittance per
ACEScg channel, from `rgb_transmittance`, and the path radiance, from D65 at the surface, Jerlov's
Kd and the single-scattering estimate with Petzold's HAOCE 5 bb/b, every
choice stated. One coefficient per channel over 1 to 30 m is off by up to
**32 percent** for the light at the surface and 5 percent at 50 m, where
the light is bluer. It writes the tables as CSV and preview images.

**`phase_function_choice.py`** — what Henyey-Greenstein does at
Petzold's eight stations, with g matched either way. Within 1 degree of
the sun's beam HG scatters **0.07 to 0.59** of the measured light towards
the eye, and at 90 degrees 1.08 to 1.80 times it. The stations scatter
0.20 to 0.37 of their light within 1 degree of forward; HG 0.004 to
0.046, moving the tight glow around the sun out to wider angles. Part 3:
without the report's power-law extension below 0.1 degree, the mean
cosine falls by 0.004 to 0.015 and B/S rises by 3.5 to 17.0 percent, while
Kd, by Monte Carlo, moves by **-0.63 to +0.13** percent. Part 4 sets a
Fournier-Forand, the particles' phase function alone, against each
station's particles (Petzold's vsf less pure water's): on Mobley et al.'s
line at the particles' backscatter ratio, it gives **0.95 to 1.13** of
their phase function at 1 degree, against HG 0.27 to 1.10 with the same
ratio. Within 1 degree of forward the particles scatter 0.21 to 0.38 of
their light, the Fournier-Forand 0.24 to 0.40 and HG 0.019 to 0.093. The
ratio rests on the pure water taken out: fresh water instead of salinity
35 raises it by up to 46 percent at the clear Bahamas stations.

**`reference_images.py`** — ten materials whose reflectance the USGS
Spectral Library measured, from white PVC to cobalt violet, seen through
Jerlov IB, III and 1C at 5 and 15 m depth, from the surface of the
material out to 10 m, balanced on the light at depth, with every choice
stated. At 10 m a coloured material keeps a median **0.30** of its chroma
in IB at 5 m, 0.11 in III and 0.05 in 1C, and less at 15 m in every type.
It writes the chart as CSV, linear and 8-bit, and as images.

**`radiative_transfer_inputs.py`** — Jerlov III written for two radiative
transfer codes, which it does not run: at 440 nm for OSOAA, as a profile
of a and b less OSOAA's own pure seawater and Petzold's HAOCE 5 phase
function, with the command line that takes them, and from 400 to 700 nm
for HydroLight, in its standard ac-9 format. OSOAA adds its water back and
runs c = **0.433** and b/c = 0.7206, Williamson & Hollins's values.
Subtracting Williamson & Hollins's own aw instead of OSOAA's would leave
a short by **9.6 percent** in IB and 1.1 percent in 5C; Pope & Fry's aw
makes a less pure water negative from 650 nm in IB, and the file is
refused. It writes the three files. With `--read DIR`, the folder of an
OSOAA run made with them, it reads OSOAA's results back: in the run kept
in `tests/data`, at 440 nm with the sun at 30 degrees, Ed falls with a
mean Kd of **0.158** per m from 0 to 50 m, above Jerlov's 0.129 (1968)
and 0.145 (1976); HydroLight made 0.123 of Solonenko & Mobley's IOPs for
the same type. (Releases before 1.15.5 wrote the phase function 4 pi too
small, and OSOAA's Kd came out lower.)

**`closure_with_jerlov_kd.py`** — an open question with numbers
(`OPEN_QUESTIONS.md`): do Williamson & Hollins's measured a and b, put
through a radiative transfer calculation, give back the Kd Jerlov printed
for the same types? It reads 240 Monte Carlo runs kept in
`examples/data/kd_closure/` and computes every figure. Against Jerlov
(1976) the computed Kd is **0.98 to 1.47** times Jerlov's for IB and 0.84
to 0.98 for III, but down to **0.51** for 3C at 425 nm. The sun moves Kd by
-7.7 to +22.4 percent, the phase function by -6.4 to +14.5 and the pure
water by -10.9 to +9.3; together they cover the gap except at the blue
end. OSOAA, run as a second calculation, gives Kd 1.007 to 1.096 times
the Monte Carlo's. The OSOAA runs of 1.15.3, made with the phase function
4 pi too small, gave Kd up to 23.1 percent too low; they are kept as the
record. Parts 5 and 6 read 2457 more runs in `examples/data/sm_closure/`
with pure water's own scattering and a clear sky: OSOAA then gives 0.991
to 1.018 times the Monte Carlo's Kd, and from Solonenko & Mobley's a and
b the Monte Carlo gives a median **0.970** of the Kd HydroLight made of
them, 94.4 percent of 143 cells within 10 percent. Part 7 reads the Kd
that Williamson & Hollins's own campaigns measured
(`examples/data/blue_end/`): the waters typed 1C and 3C measured Kd at 412
nm of **0.59** and 0.53 of Jerlov's (1976), what their IOPs give, while
IB's high blue rests on six campaigns, two of which measured a at or
above their own Kd.

**`shallow_water_closure.py`** — another open question with numbers
(`OPEN_QUESTIONS.md`, question 5), for those who model or invert the
reflectance of shallow water: why does `lee1999_shallow_rrs` miss a Monte
Carlo where pure water carries most of the backscattering, and over a
black bottom in shallow, turbid water? It rebuilds the waters of Lee et
al.'s own runs and reads 435 more Monte Carlo runs in
`examples/data/shallow_rrs_mc/`. The model over the Monte Carlo falls
from **1.023-1.157** with particles alone to 0.783-0.902 with pure water
nearly alone. Over a black bottom no single change closes the gap; the
particles' phase function alone moves the ratio by a factor of up to
**1.92**. Part 5 holds bb/b and changes only the shape, with
Fournier-Forand phase functions: the rrs changes by **0.49 to 1.09**
times, so bb/b does not fix it; with the sun high and little scattering
the backward half of the phase function carries most of it. Part 6 runs
Petzold's average-particle phase function, HydroLight's own, built from
three of his stations: it brings **1** of the black-bottom group's 13
runs within 10 percent, and with HydroLight's angular quads 4. Part 7
adds waves at Lee et al.'s 5 m/s, from `monte_carlo_light_field`: 1 of
the 13.

**`fq_at_45_degrees.py`** — a sixth open question (`OPEN_QUESTIONS.md`,
question 6), for those who correct water-leaving radiance with Morel et
al.'s (2002) f/Q tables: where does their archive's dip at a sun of 45
degrees lie? Given your own copy of the archive (`--archive PATH`; the
package does not ship it), it finds that one run, the sun at 45 degrees
and 0.03 mg/m3, lies below the line between 30 and 60 degrees at every
wavelength, by **1.01 to 3.44** percent, where every other chlorophyll
lies above it, and that the run is out of order against its neighbour in
chlorophyll at all 7 wavelengths. With `--ocssw DIR` (NASA's OCSSW copies,
and h5py) it shows that the authors' later hyperspectral tables do not
have the dip; it shows that the paper's own Fig. 13, read by
`tools/read_fig13.py` into `examples/data/fq_at_45_degrees/`, already
plots it; and with `--olci PATH` (EUMETSAT's auxiliary file
`OL_2_OCP_AX`, and h5py) that the f/Q table of the OLCI processor does not
have the dip either.

**`jerlov_kd_below_pure_water.py`** — a seventh open question
(`OPEN_QUESTIONS.md`, question 7), for those who use Jerlov's types in the
red or measure Kd themselves: why does some of Jerlov's Kd lie below the
absorption of pure water, as Austin & Petzold (1986) pointed out? It finds
where and by how much in both editions, shows that rounding cannot do it,
and works out by Marshall & Smith's (1990) Eq. (37) how far a broad
filter alone lowers the attenuation a detector sees: through 40 nm,
pure water over 0-10 m appears at **0.853** of its absorption at 700 nm,
which reaches the 1976 deficit there; at 675 nm no filter up to 60 nm
does. Raman scattering, the other mechanism Marshall & Smith name, is
computed by their own two-stream model: over 0-10 m it lowers Kd by at
most **0.59** percent at 675 and 700 nm. A Monte Carlo of the same case
(`tools/raman_mc.py`, not this script) gives more, up to 1.46 percent at
700 nm, mostly because the model halves its Raman source; see
`OPEN_QUESTIONS.md` question 7.

## What they do not show

Three scripts compare with field measurements: `euphotic_zone.py` with
Jerlov's quanta irradiance by water type, `radiance_distribution.py` with
Tyler's radiance distribution in a lake, which it does not match (part 6),
and `wave_focusing.py` with Darecki et al.'s flicker under waves.
Nothing else has been compared against photographs or field radiometry; the
output is what the published coefficients imply.

**Every script ends with the assumptions it made** — stated backscatter
ratios, approximate veiling geometry, invented reflectance and receptor
curves, D65 standing in for real daylight (`sunlight_and_d65.py` measures
what that costs). Each is a choice a caller can
replace with a measurement.
