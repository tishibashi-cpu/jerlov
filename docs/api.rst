.. meta::
   :description: API reference of the jerlov Python package: Jerlov water
      types, absorption, scattering, Kd, PAR, ocean colour, Monte Carlo light
      fields and solar heating.

API reference
=============

Every name in ``jerlov.__all__``, which is what 1.0 promises to keep
working until 2.0 ("Compatibility" in `CONTRIBUTING.md`_). Import them from
``jerlov`` itself; the modules inside the package are not part of the
promise. The entries are built from the docstrings.

.. module:: jerlov

Water types and their coefficients
----------------------------------

.. autofunction:: water

.. autoclass:: Water
   :members:

.. autofunction:: pure_water_absorption
.. autofunction:: pure_water_absorption_table

.. autofunction:: pure_water_absorption_uncertainty

.. autoclass:: PureWaterAbsorptionUncertainty
   :members:
   :undoc-members:

.. autofunction:: measured_points

.. autoclass:: MeasuredPoints
   :members:
   :undoc-members:

.. autofunction:: classify_kd

.. autoclass:: KdClassification
   :members:
   :undoc-members:

From a measurement
------------------

.. autofunction:: kd_spectrum

.. autofunction:: b_from_c

.. autofunction:: k_from_secchi

.. autodata:: POOLE1929_SECCHI_COEFFICIENT

The type changes with depth
---------------------------

.. autofunction:: water_type_at_depth

.. autofunction:: profile_depth

.. autofunction:: descend

.. autoclass:: Descent
   :members:
   :undoc-members:
   :exclude-members: _kd

Light for photosynthesis
------------------------

.. autofunction:: par_profile

.. autoclass:: ParProfile
   :members:

.. autodata:: PAR_RANGE_NM

.. autofunction:: jerlov1977_quanta

.. autoclass:: QuantaLevels
   :members:
   :undoc-members:

.. autodata:: QUANTA_BAND_NM

.. autofunction:: morel2007_stations

.. autoclass:: ClearWaterStation
   :members:
   :undoc-members:

Looking at something through water
----------------------------------

.. autoclass:: Scene
   :members:

.. autoclass:: Observation
   :members:

.. autoclass:: AttenuationCoefficients
   :members:
   :undoc-members:

.. autofunction:: veiling_radiance_estimate

Colour
------

.. autofunction:: spectrum_to_xyz

.. autofunction:: spectrum_to_srgb

.. autofunction:: xyz_to_srgb

.. autofunction:: integrate_response

.. autofunction:: cie_1931_cmf

.. autofunction:: d65

.. autoexception:: GamutWarning

.. autoexception:: CoverageWarning

Scattering and backscattering
-----------------------------

.. autofunction:: pure_water_vsf

.. autofunction:: pure_water_backscattering

.. autofunction:: pure_water_scattering

.. autofunction:: quan1995_refractive_index

.. autofunction:: bb_from_vsf

.. autoclass:: Backscattering
   :members:
   :undoc-members:

.. autofunction:: particulate_chi

.. autoexception:: AngleWarning

.. autofunction:: petzold_scattering

.. autoclass:: ScatteringFunction
   :members:
   :undoc-members:

.. autodata:: PETZOLD_STATIONS

.. autofunction:: forward_scatter

.. autoclass:: ForwardScatter
   :members:

.. autofunction:: attenuation_within

.. autofunction:: fournier_forand

.. autofunction:: mobley2002_fournier_forand

.. autoclass:: FournierForand
   :members:

.. autofunction:: mie_junge

.. autofunction:: mie_lognormal

.. autoclass:: ScatteringSweep
   :members:

.. autoclass:: MieScattering
   :members:

.. autofunction:: spheroid_junge

.. autofunction:: spheroid_lognormal

.. autofunction:: size_parameter_max

.. autoclass:: SpheroidScattering
   :members:

Light field by Monte Carlo
--------------------------

.. autofunction:: monte_carlo_light_field

.. autoclass:: MonteCarloLightField
   :members:

.. autofunction:: monte_carlo_layered_light_field

.. autoclass:: WaterLayer
   :members:

.. autofunction:: monte_carlo_raman_light_field

.. autofunction:: monte_carlo_layered_raman_light_field

.. autoclass:: MonteCarloRamanLightField
   :members:

Light field without noise
-------------------------

.. autofunction:: discrete_ordinates_light_field

.. autoclass:: DiscreteOrdinatesLightField
   :members:

.. autoclass:: DiscreteOrdinatesRadiance
   :members:

.. autoclass:: LightFieldSensitivity
   :members:

.. autoclass:: LightFieldUncertainty
   :members:

.. autoclass:: PhaseFunctionSensitivity
   :members:

Scattering matrices
-------------------

.. autoclass:: ScatteringMatrix
   :members:

.. autofunction:: kokhanovsky2003_scattering_matrix

.. autofunction:: voss1984_scattering_matrix

.. autoclass:: MeasuredScatteringMatrix
   :members:

Measured reflectances
---------------------

.. autofunction:: usgs2017_reflectance

.. autoclass:: MeasuredReflectance
   :members:

.. autodata:: USGS2017_MATERIALS

Measured light fields
---------------------

.. autofunction:: tyler1958_radiance

.. autoclass:: RadianceDistribution
   :members:
   :undoc-members:

.. autodata:: TYLER1958_DEPTHS

.. autofunction:: darecki2011_irradiance_cv

.. autoclass:: IrradianceFluctuation
   :members:
   :undoc-members:

.. autofunction:: darecki2011_radiance_cv

.. autoclass:: RadianceFluctuation
   :members:
   :undoc-members:

.. autodata:: DARECKI2011_PANELS

.. autofunction:: darecki2011_spectral_cv

.. autoclass:: SpectralFluctuation
   :members:
   :undoc-members:

.. autofunction:: gernez2009_cv_by

.. autoclass:: ConditionFluctuation
   :members:
   :undoc-members:

.. autodata:: GERNEZ2009_PLOTS

.. autodata:: GERNEZ2009_VARIABLES

.. autofunction:: gernez2009_cv_by_sun_zenith

.. autoclass:: SunZenithFluctuation
   :members:
   :undoc-members:

.. autofunction:: gernez2009_spectral_cv

.. autoclass:: SkySpectralFluctuation
   :members:
   :undoc-members:

.. autofunction:: gernez2009_band_cv

.. autoclass:: BandConditionFluctuation
   :members:
   :undoc-members:

.. autodata:: GERNEZ2009_BAND_VARIABLES

.. autofunction:: gernez2009_diffuse_share

.. autoclass:: DiffuseShare
   :members:
   :undoc-members:

Visual pigments and receptor noise
----------------------------------

.. autofunction:: visual_pigment_template

.. autofunction:: receptor_noise_distance

The irradiance at the sea surface under a clear sky
---------------------------------------------------

.. autofunction:: gregg1990_irradiance

.. autoclass:: SurfaceIrradiance
   :members:

Coefficients for renderers
--------------------------

.. autofunction:: rgb_attenuation

.. autoclass:: RgbAttenuation
   :members:

.. autodata:: RGB_COLOUR_SPACES

.. autofunction:: rgb_transmittance

.. autoclass:: RgbTransmittance
   :members:

.. autofunction:: henyey_greenstein_fit

.. autoclass:: HenyeyGreensteinFit
   :members:

.. autofunction:: spectral_coefficients

.. autoclass:: SpectralCoefficients
   :members:

Radiative transfer codes: input files and OSOAA's results
---------------------------------------------------------

What each code adds back, and what was run, are in DATA.md section 38.

.. autofunction:: osoaa_user_profile

.. autofunction:: osoaa_phase_function

.. autofunction:: hydrolight_ac9_file

.. autofunction:: read_osoaa_flux

.. autoclass:: OsoaaFlux
   :members:

.. autofunction:: read_osoaa_radiance_vs_depth

.. autoclass:: OsoaaRadianceProfile
   :members:

.. autofunction:: read_osoaa_radiance_vs_vza

.. autoclass:: OsoaaRadianceScan
   :members:

Kd without a water type, Rrs and the Secchi depth
-------------------------------------------------

.. autofunction:: morel2001_kd

.. autofunction:: morel1988_kd

.. autofunction:: bricaud1995_aph

.. autofunction:: morel2001_bbp

.. autofunction:: lee2005_kd

.. autofunction:: lee2013_kd

.. autofunction:: lee2005_kvis

.. autofunction:: lee2007_depth_of_fraction

.. autofunction:: mobley_rho

.. autofunction:: rrs_from_above_water

.. autofunction:: morel2002_nadir_fq

.. autoclass:: NadirFQ
   :members:
   :undoc-members:

.. autofunction:: morel2002_fq_tables

.. autoclass:: Morel2002FQTables
   :members:

.. autofunction:: rottgers2013_scatter_correction

.. autofunction:: rottgers2013_a715

.. autofunction:: gordon1989_d0

.. autofunction:: gordon1989_kd

.. autofunction:: subsurface_rrs

.. autodata:: GORDON1988_RRS_COEFFICIENTS

.. autodata:: LEE2002_RRS_COEFFICIENTS

.. autofunction:: above_surface_rrs

.. autofunction:: lee2011_rrs

.. autodata:: LEE2011_RRS_COEFFICIENTS
   :no-value:

.. autofunction:: lee1999_shallow_rrs

.. autoclass:: ShallowRrs
   :members:

.. autofunction:: lee2015_secchi_depth

From Rrs to a and bb
--------------------

.. autofunction:: qaa_ioccg2006

.. autofunction:: qaa_v6

.. autoclass:: QAAResult
   :members:

.. autofunction:: lee2013_raman_correction

.. autoclass:: RamanCorrection
   :members:

Solar heating
-------------

.. autofunction:: shortwave_parameters

.. autoclass:: ShortwaveParameters
   :members:
   :undoc-members:

.. autofunction:: solar_fraction

.. autofunction:: jerlov1968_solar_fraction

.. autofunction:: lee2005_kir

.. autofunction:: lee2005_shortwave_transmittance

Sources
-------

.. data:: SOURCES
   :type: dict[str, Source]

   Every published set of coefficients the package ships, by the key that
   ``source=`` takes. :func:`get_source` looks one up and names the others
   when the key is unknown. Writing to it is not part of what 1.0 promises.

.. autoclass:: Source
   :members:
   :undoc-members:

.. autofunction:: get_source

.. autoclass:: ScatteringConstants
   :members:
   :undoc-members:

.. autodata:: HALTRIN1999

Warnings and errors
-------------------

.. autoexception:: ProvenanceWarning

.. autoexception:: MissingQuantityError
