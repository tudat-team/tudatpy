/*    Copyright (c) 2010-2021, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */
#if TUDATPY_ENABLE_DETAILED_PYBIND11_ERRORS
#define PYBIND11_DETAILED_ERROR_MESSAGES
#endif
#include "expose_light_time_corrections.h"

#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudat/astro/basic_astro/ionosphereModel.h"
#include "tudat/astro/observation_models/lightTimeSolution.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/estimation_setup/createLightTimeCorrection.h"
#include "tudat/simulation/estimation_setup/createObservationModelSettings.h"
// #include <pybind11/native_enum.h>

namespace tom = tudat::observation_models;
namespace tuc = tudat::unit_conversions;
namespace ti = tudat::interpolators;

namespace tudatpy
{
namespace estimation
{
namespace observable_models_setup
{

namespace light_time_corrections
{

void expose_light_time_corrections( py::module& m )
{
    py::class_< tom::LightTimeCorrection, std::shared_ptr< tom::LightTimeCorrection > >(
            m,
            "LightTimeCorrection",
            R"doc(Base model for a correction to the propagation time of an electromagnetic signal between link ends.)doc" );

    py::enum_< tom::LightTimeCorrectionType >( m,
                                               "LightTimeCorrectionType",
                                               R"doc(Enum identifying each type of light-time correction registered on a link.

Used as a filter by :func:`~tudatpy.estimation.observations_setup.observations_dependent_variables.light_time_correction_components_dependent_variable`
to select which correction contributions are saved individually.)doc" )
            .value( "first_order_relativistic", tom::first_order_relativistic, R"doc(First-order relativistic light-time correction.)doc" )
            .value( "function_wrapper_light_time_correction",
                    tom::function_wrapper_light_time_correction,
                    R"doc(Light-time correction evaluated by a user-supplied function.)doc" )
            .value( "tabulated_tropospheric",
                    tom::tabulated_tropospheric,
                    R"doc(Tropospheric light-time correction from tabulated delays.)doc" )
            .value( "measured_tropospheric",
                    tom::measured_tropospheric,
                    R"doc(Tropospheric light-time correction from measured zenith path delays.)doc" )
            .value( "saastamoinen_tropospheric",
                    tom::saastamoinen_tropospheric,
                    R"doc(Tropospheric light-time correction using the Saastamoinen model.)doc" )
            .value( "vmf3_tropospheric",
                    tom::vmf3_tropospheric,
                    R"doc(Tropospheric light-time correction using Vienna Mapping Function 3 products.)doc" )
            .value( "vmf3o_tropospheric",
                    tom::vmf3o_tropospheric,
                    R"doc(Optical tropospheric light-time correction using VMF3o products.)doc" )
            .value( "tabulated_ionospheric",
                    tom::tabulated_ionospheric,
                    R"doc(Ionospheric light-time correction from tabulated delays.)doc" )
            .value( "jakowski_vtec_ionospheric",
                    tom::jakowski_vtec_ionospheric,
                    R"doc(Ionospheric light-time correction using the Jakowski VTEC model.)doc" )
            .value( "inverse_power_series_solar_corona",
                    tom::inverse_power_series_solar_corona,
                    R"doc(Solar-corona light-time correction using an inverse-power electron density model.)doc" )
            .value( "ionex_vtec_ionospheric",
                    tom::ionex_vtec_ionospheric,
                    R"doc(Ionospheric light-time correction using IONEX vertical total electron content maps.)doc" )
            .value( "nequick2_ionospheric",
                    tom::nequick2_ionospheric,
                    R"doc(Ionospheric light-time correction using the NeQuick2 electron density model.)doc" )
            .export_values( );

    py::class_< tom::LightTimeCalculatorBase, std::shared_ptr< tom::LightTimeCalculatorBase > >(
            m,
            "LightTimeCalculatorBase",
            R"doc(Non-templated view over a light-time calculator, primarily exposing access to the per-correction
breakdown from the last light-time evaluation.)doc" )
            .def( "get_current_light_time_correction_components",
                  &tom::LightTimeCalculatorBase::getCurrentLightTimeCorrectionComponents,
                  py::return_value_policy::copy,
                  R"doc(Return the per-correction values cached during the last call to `setTotalLightTimeCorrection`.
The returned list's order matches `get_light_time_correction_list()`.)doc" )
            .def( "get_light_time_correction_list",
                  &tom::LightTimeCalculatorBase::getLightTimeCorrectionList,
                  R"doc(Return the list of light-time correction objects registered on this calculator.
Order corresponds to the values returned by `get_current_light_time_correction_components`.)doc" );

    py::class_< tom::LightTimeConvergenceCriteria, std::shared_ptr< tom::LightTimeConvergenceCriteria > >( m,
                                                                                                           "LightTimeConvergenceCriteria",
                                                                                                           R"doc(

         Base class to define criteria of light time convergence.

         Base class to define criteria of light time convergence.
         This class is not used for calculations of corrections, but is used for the purpose of defining the light time convergence criteria.
         Specific light time convergence criteria must be defined using an object derived from this class.
         Instances of this class are typically created via the :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings` function.

         Examples
         --------
         .. code-block:: python

             # Code snippet to show the creation of a LightTimeConvergenceCriteria object
             from tudatpy.estimation.observable_models_setup import light_time_corrections

             # Create Default Light Time Convergence Settings (no args specified = setting default arguments)
             light_time_convergence_settings = light_time_corrections.light_time_convergence_settings()

             # Show that it is an LightTimeConvergenceCriteria object.
             print(light_time_convergence_settings)




      )doc" );

    py::class_< tom::LightTimeCorrectionSettings, std::shared_ptr< tom::LightTimeCorrectionSettings > >( m,
                                                                                                         "LightTimeCorrectionSettings",
                                                                                                         R"doc(

         Base class to define light time correction settings.

         Base class to define light time correction settings.
         This class is not used for calculations of corrections, but is used for the purpose of defining the light time correction properties.
         Specific light time correction settings must be defined using an object derived from this class.

         Instances of this class are typically created via the
         :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.first_order_relativistic_light_time_correction` function

         Examples
         --------
         .. code-block:: python

             # Code snippet to show the creation of a LightTimeCorrectionSettings object
             from tudatpy.estimation.observable_models_setup import light_time_corrections, links

             # Create Link Ends dictionary
             link_ends = dict()
             link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
             link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

             # Create a Link Definition Object from link_ends dictionary
             Link_Definition_Object = links.LinkDefinition(link_ends)

             # Case 1: perturbing body (Earth) involved in the observations
             # In this case, Earth is a receiver, so the body's state will be evaluated at the reception time.
             perturbing_body = ['Earth']
             doppler_observation_settings = light_time_corrections.first_order_relativistic_light_time_correction(perturbing_body)

             # Show that it is a LightTimeCorrectionSettings object.
             print(doppler_observation_settings)

             # Case 2: perturbing body (Sun) not involved in the observations
             # In this case, the body's state will be evaluated at the midpoint time between the transmission and reception events.
             perturbing_body = ['Sun']

             # Use: light_time_corrections.first_order_relativistic_light_time_correction to create a LightTimeCorrectionSettings object
             # Note: first_order_relativistic_light_time_correction only requires the perturbing list of bodies to be passed as arguments
             doppler_observation_settings = light_time_corrections.first_order_relativistic_light_time_correction(perturbing_body)

             # Show that it is an LightTimeCorrectionSettings object.
             print(doppler_observation_settings.transmitter_proper_time_rate_settings)
             print(dir(doppler_observation_settings))



      )doc" );

    py::enum_< tom::LightTimeFailureHandling >( m, "LightTimeFailureHandling", R"doc(

Enumeration of behaviour when failing to converge light-time with required settings.

Examples
--------
.. code-block:: python

    # Code snippet to print all available Light Time Failure Handling Types
    from tudatpy.estimation.observable_models_setup import light_time_corrections

    num_LightTimeFailureHandling_types = len(light_time_corrections.LightTimeFailureHandling.__members__)
    print(f'The length of all available Tudatpy Light Time Failure Handling Types is: {num_LightTimeFailureHandling_types}')

    # Print all available Observation Viability Types using the "name" property
    for i in range(num_LightTimeFailureHandling_types):
        print(i, light_time_corrections.LightTimeFailureHandling(i).name)



      )doc" )
            .value( "accept_without_warning",
                    tom::LightTimeFailureHandling::accept_without_warning,
                    R"doc(Accept the last light-time iterate without warning if convergence fails.)doc" )
            .value( "print_warning_and_accept",
                    tom::LightTimeFailureHandling::print_warning_and_accept,
                    R"doc(Warn and accept the last light-time iterate if convergence fails.)doc" )
            .value( "throw_exception",
                    tom::LightTimeFailureHandling::throw_exception,
                    R"doc(Raise an exception if light-time convergence fails.)doc" )
            .export_values( );

    m.def( "light_time_convergence_settings",
           &tom::lightTimeConvergenceCriteria,
           py::arg( "iterate_corrections" ) = false,
           py::arg( "maximum_number_of_iterations" ) = 50,
           py::arg( "absolute_tolerance" ) = TUDAT_NAN,
           py::arg( "failure_handling" ) = tom::accept_without_warning,
           R"doc(

 Function for creating convergence settings for solving the light-time equation.

 Function for creating convergence settings for solving the light-time equation. Computing the light time
 :math:`s=t_{R}-t_{T}` between two receiver :math:`R` and transmitter :math:`T` requires the iterative
 solution of the following equation:

 .. math::
     t_{R} - t_{T} = c\left(|\mathbf{r}_{R}(t_{R}) - \mathbf{r}_{T}(t_{T})| + \Delta s(t_{R}, t_{T}, \mathbf{r}_{R}(t_{R}), \mathbf{r}_{T}(t_{T}))\right)

 where either the reception time :math:`t_{R}` or the transmission time :math:`t_{T}` is kept fixed (reference link end time). The term :math:`\Delta s` contains any
 deviations in the light-time from straight-line propagation at speed of light (relativistic corrections, media corrections, etc.). The algorithm starts
 at :math:`t_{R}=t_{T}`, and uses this to evaluate the right-hand side of the above equation. This leads to a new value of :math:`t_{R}` or :math:`t_{T}` (depending on which is kept fixed)
 and the right-hand side is re-evaluated in a new iteration. The input to this function defines the settings for when the iteration will terminate.

 Parameters
 ----------
 iterate_corrections : bool, default = False
     Boolean denoting whether the terms :math:`\Delta s` are recomputed at each iteration or not. If false, the corrections are calculated only on the first iteration. Afterwards, the value
     is kept fixed until convergence. Once preliminarily converged, the algorithm recomputes :math:`\Delta s`, and continues the iteration (until proper convergence) while now recomputing
     :math:`\Delta s` each iteration. Setting this input to false is typically safe, and is computationally more efficient.

 maximum_number_of_iterations : int, default = 50
     Maximum number of iterations taken by the algorithm. If this number of iterations is reached without convergence (as defined by ``absolute_tolerance`` input),
     the behaviour of the algorithm is defined by the ``failure_handling`` input.

 absolute_tolerance : float, default = nan
     Difference in :math:`t_{R}-t_{T}` between two consecutive iterations below which the algorithm is considered to be converged. Default value is nan, which means the default value is taken.
     The default value depends on the time representation used (1 ps for float; 1 fs for Time class)

 failure_handling : LightTimeFailureHandling, default = accept_without_warning
     Input defines behaviour when failing to converge within the required number of iterations. NOTE: the default value should be overridden for high-accuracy applications

 Returns
 -------
 :class:`LightTimeConvergenceCriteria`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria` with the required settings.

 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the light_time_convergence_settings function
     from tudatpy.estimation.observable_models_setup import light_time_corrections

     # The light_time_convergence_settings function can be used with default inputs as just:
     light_time_convergence_settings = light_time_corrections.light_time_convergence_settings()
     # A LightTimeConvergenceCriteria object is returned
     print(light_time_convergence_settings)

     # Users can also specify the following input arguments:
     # iterate_corrections, maximum_number_of_iterations, absolute_tolerance, failure_handling.
     # Let's set the failure_handling argument to LightTimeFailureHandling.print_warning_and_accept (default was LightTimeFailureHandling.accept_without_warning)
     light_time_convergence_settings = light_time_corrections.light_time_convergence_settings(
         failure_handling = light_time_corrections.LightTimeFailureHandling.print_warning_and_accept
     )
     # Again, a LightTimeConvergenceCriteria object is returned
     print(light_time_convergence_settings)



     )doc" );

    m.def(
            "first_order_relativistic_light_time_correction",
            []( const std::vector< std::string >& perturbingBodies, const bool computeMassiveBodyAtClosestApproach ) {
                // Force bending to always be false
                return tom::firstOrderRelativisticLightTimeCorrectionSettings(
                        perturbingBodies, false, computeMassiveBodyAtClosestApproach );
            },
            py::arg( "perturbing_bodies" ),
            py::arg( "compute_massive_body_at_closest_approach" ) = false,
            R"doc(

Function for creating settings for first-order relativistic light-time corrections.

Function for creating settings for first-order relativistic light-time corrections:  These corrections account for the delay in light travel time caused by stationary point masses, calculated up to
:math:`c^{-2}` according to general relativity (e.g., Moyer, 2000 Eq 8.55). A key consideration in the model is the time at which the states of the perturbing bodies are evaluated. This depends on their involvement in the observation link ends:

* 1. **Perturbing Body as a Link End:** If the perturbing body (e.g., Earth) is directly involved in the observation (e.g., as the location of a transmitter or receiver):

    - The body's state is evaluated at the **transmission time** if it acts as the **transmitter**.
    - The body's state is evaluated at the **reception time** if it acts as the **receiver**.

* 2. **Perturbing Body Not as a Link End:** If the perturbing body is not part of the observation link ends, its state is evaluated at the **midpoint time** between the transmission and reception events.

This is the default. Alternatively (if ``compute_massive_body_at_closest_approach`` is true), the state of each perturbing body is evaluated at the time of its closest approach to the signal path between transmitter and receiver (within each light-time leg). For a spacecraft close to a planet (e.g. Juno at Jupiter), this choice is more accurate.
In both cases, the partial derivatives neglect the dependency of the evaluation epoch on the link end states.

Parameters
----------
perturbing_bodies : List[str]
    A list containing the names of the bodies due to which the light-time correction is to be taken into account.
compute_massive_body_at_closest_approach : bool, default = False
    Boolean denoting whether the states of the perturbing bodies are evaluated at their closest approach to the signal path (instead of at the link end or light-time midpoint).

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` configured to include
    first-order relativistic light-time corrections.

Examples
--------
.. code-block:: python

    # Code Snippet to showcase the use of the first_order_relativistic_light_time_correction function
    from tudatpy.estimation.observable_models_setup import light_time_corrections, links

    # Create Link Ends dictionary
    link_ends = dict()
    link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
    link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

    # Create a Link Definition Object from link_ends dictionary
    Link_Definition_Object = links.LinkDefinition(link_ends)

    # The function first_order_relativistic_light_time_correction() requires a list of strings (perturbing body/bodies) as input
    # and a boolean value for bending (default is True).
    perturbing_body = ['Earth']
    doppler_observation_settings = light_time_corrections.first_order_relativistic_light_time_correction(perturbing_body)

    # Show that it returns a LightTimeCorrectionSettings object.
    print(doppler_observation_settings)

     )doc" );

    m.def(
            "approximated_second_order_relativistic_light_time_correction",
            []( const std::vector< std::string >& perturbingBodies, const bool computeMassiveBodyAtClosestApproach ) {
                // Force bending to always be true
                return tom::firstOrderRelativisticLightTimeCorrectionSettings(
                        perturbingBodies, true, computeMassiveBodyAtClosestApproach );
            },
            py::arg( "perturbing_bodies" ),
            py::arg( "compute_massive_body_at_closest_approach" ) = false,

            R"doc(

Function for creating settings for Moyer, 2000 Eq 8.55 approximated second-order relativistic light-time corrections.

Function for creating settings for approximated second-order relativistic light-time corrections:  These corrections account for the delay in light travel time caused by stationary point masses, calculated up to
:math:`c^{-2}` according to general relativity ( Moyer, 2000 Eq 8.55; correction term for Sun) and it includes the bending of light due to the perturbing body. A key consideration in the model is the time at which the states of the perturbing bodies are evaluated. This depends on their involvement in the observation link ends:

* 1. **Perturbing Body as a Link End:** If the perturbing body (e.g., Earth) is directly involved in the observation (e.g., as the location of a transmitter or receiver):

    - The body's state is evaluated at the **transmission time** if it acts as the **transmitter**.
    - The body's state is evaluated at the **reception time** if it acts as the **receiver**.

* 2. **Perturbing Body Not as a Link End:** If the perturbing body is not part of the observation link ends, its state is evaluated at the **midpoint time** between the transmission and reception events.

This is the default. Alternatively (if ``compute_massive_body_at_closest_approach`` is true), the state of each perturbing body is evaluated at the time of its closest approach to the signal path between transmitter and receiver (within each light-time leg). For a spacecraft close to a planet (e.g. Juno at Jupiter), this choice is more accurate.
In both cases, the partial derivatives neglect the dependency of the evaluation epoch on the link end states.

Parameters
----------
perturbing_bodies : List[str]
    A list containing the names of the bodies due to which the light-time correction is to be taken into account.
compute_massive_body_at_closest_approach : bool, default = False
    Boolean denoting whether the states of the perturbing bodies are evaluated at their closest approach to the signal path (instead of at the link end or light-time midpoint).

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` configured to include
    approximated second-order relativistic light-time corrections.

Examples
--------
.. code-block:: python

    # Code Snippet to showcase the use of the first_order_relativistic_light_time_correction function
    from tudatpy.estimation.observable_models_setup import light_time_corrections, links

    # Create Link Ends dictionary
    link_ends = dict()
    link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
    link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

    # Create a Link Definition Object from link_ends dictionary
    Link_Definition_Object = links.LinkDefinition(link_ends)

    # The function first_order_relativistic_light_time_correction() requires a list of strings (perturbing body/bodies) as input
    perturbing_body = ['Earth']
    doppler_observation_settings = light_time_corrections.approximated_second_order_relativistic_light_time_correction(perturbing_body)

    # Show that it returns a LightTimeCorrectionSettings object.
    print(doppler_observation_settings)

     )doc" );

    py::enum_< tom::TroposphericMappingModel >( m,
                                                "TroposphericMappingModel",
                                                R"doc(

         Enumeration of zenith-to-line-of-sight tropospheric mapping functions.

      )doc" )
            .value( "simplified_chao",
                    tom::TroposphericMappingModel::simplified_chao,
                    R"doc(Simplified Chao tropospheric mapping function.)doc" )
            .value( "niell", tom::TroposphericMappingModel::niell, R"doc(Niell tropospheric mapping function.)doc" )
            .value( "vmf3", tom::TroposphericMappingModel::vmf3, R"doc(Vienna Mapping Function 3.)doc" );

    py::enum_< tom::WaterVaporPartialPressureModel >(
            m, "WaterVaporPartialPressureModel", "enum.IntEnum", R"doc(Enumeration for water vapor partial pressure models.)doc" )
            .value( "tabulated",
                    tom::WaterVaporPartialPressureModel::tabulated,
                    R"doc(Use the water vapor partial pressure values directly from the GroundStation's water vapor partial pressure data.)doc" )
            .value( "bean_and_dutton",
                    tom::WaterVaporPartialPressureModel::bean_and_dutton,
                    R"doc(Compute the water vapor partial pressure using the Bean and Dutton (1966) model as given in Eq. 16 of Estefan and Sovers (1994), based on the GroundStation's temperature and relative humidity.)doc" );

    m.def( "dsn_tabulated_tropospheric_light_time_correction",
           &tom::tabulatedTroposphericCorrectionSettings,
           py::arg( "file_names" ),
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           py::arg( "mapping_model" ) = tom::TroposphericMappingModel::niell,
           py::arg( "seasonal_correction_file_name" ) = "",
           R"doc(

           Function for creating settings for DSN tabulated tropospheric light-time corrections.

           The tabulated tropospheric correction settings are created based on files according to the TRK-2-23 Media Calibration Interface document.
           The tropospheric correction files contain time-series coefficients for the dry and wet tropospheric zenit delay, which are then mapped to the slant range using the specified mapping function.
           The correction is composed of a seasonal correction and an adjustment to that, based on measured data.
           The tropospheric corrections are spacecraft-independent.

           Parameters
           ----------

           file_names : list[str]
               List of paths to the tropospheric correction files. These files should only include the monthly adjustments to the seasonal model as given by the DSN, not the seasonal model.
           body_with_atmosphere_name : str, default = "Earth"
               Name of the body with the troposphere.
           mapping_model : TroposphericMappingModel, default = niell
               Mapping model used to map the zenith delay to the slant range.
           seasonal_correction_file_name : str, default = ""
               Path to the CSP file containing the seasonal tropospheric correction model. If empty, the DSN default seasonal model from the `PDS <https://pds-geosciences.wustl.edu/radiosciencedocs/urn-nasa-pds-jpl_dsn_mmm/tro/1972_001_2048_001_tro.csp>`_ is used, without the constant terms.

           Returns
           -------
           :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
               Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` configured for DSN tabulated tropospheric corrections.

           )doc" );

    m.def( "measured_tropospheric_light_time_correction",
           &tom::measuredTroposphericCorrectionSettings,
           py::arg( "zenith_delays_per_station" ),
           py::arg( "fallback_settings" ),
           py::arg( "maximum_interpolation_gap" ),
           py::arg( "use_measured_dry_delay" ) = false,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           py::arg( "mapping_model" ) = tom::TroposphericMappingModel::niell,
           py::arg_v( "interpolator_settings", ti::linearInterpolation( ), "tudatpy.math.interpolators.linear_interpolation()" ),
           R"doc(

Function for creating settings for a tropospheric light-time correction from measured zenith path delays.

Function for creating settings for a tropospheric light-time correction from measured zenith path delays (e.g. from water vapour
radiometers, see :func:`~tudatpy.data_input.environment_data.get_valid_dsn_amc_zenith_delays`), mapped to the signal elevation with the selected
mapping function (independent of the mapping function of the fallback correction). The measured zenith wet path delay replaces the wet
path delay of the fallback correction; the dry path delay of the fallback correction is retained, unless ``use_measured_dry_delay`` is
true. The measurements are interpolated (using ``interpolator_settings``) at times between measurements separated by at most
``maximum_interpolation_gap``. Outside of the measurements (and for ground stations without measurements), the fallback correction
is used.

For DSN averaged Doppler observables, the fallback correction is used for a leg (uplink or downlink) at both the start and end of
the integration time if the measurements are available at only one of the two. For other integrated observables, a switch between
measurements and fallback correction may cause an error due to the difference between the two.

Parameters
----------
zenith_delays_per_station : dict[str, dict[float, numpy.ndarray]]
    Per ground station (key), zenith [dry, wet] path delays [m], with UTC time (seconds since J2000) as key. For DSN AMC data, the
    path delays for a station are the output of :func:`~tudatpy.data_input.environment_data.get_valid_dsn_amc_zenith_delays`.
fallback_settings : LightTimeCorrectionSettings
    Settings for a (mapped) tropospheric correction used outside of the measurements (e.g. from :func:`dsn_tabulated_tropospheric_light_time_correction`).
maximum_interpolation_gap : float
    Maximum interval [s] between two measurements over which they are interpolated.
use_measured_dry_delay : bool, default = False
    Boolean denoting whether the measured dry path delay replaces that of the fallback correction. If true, measurements with NaN
    dry path delay are skipped.
body_with_atmosphere_name : str, default = "Earth"
    Name of the body with the atmosphere.
mapping_model : TroposphericMappingModel, default = niell
    Mapping function used to map the zenith path delays to the signal elevation.
interpolator_settings : math.interpolators.InterpolatorSettings, default = math.interpolators.linear_interpolation()
    Settings for the interpolator of the measured zenith path delays.

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Settings for the measured tropospheric light-time correction.

Examples
--------
.. code-block:: python

    from tudatpy.data_input import environment_data
    from tudatpy.estimation.observable_models_setup import light_time_corrections

    # Read AMC file and retrieve valid zenith path delays for DSS-25
    records = environment_data.read_dsn_amc_file("amc_dss25.txt")
    zenith_delays = environment_data.get_valid_dsn_amc_zenith_delays(records)

    # Use measured delays for DSS-25, with tabulated (TSAC) corrections as fallback
    fallback_settings = light_time_corrections.dsn_tabulated_tropospheric_light_time_correction(tro_file_names)
    correction_settings = light_time_corrections.measured_tropospheric_light_time_correction(
        {"DSS-25": zenith_delays}, fallback_settings, maximum_interpolation_gap=30.0)

           )doc" );

    m.def( "saastamoinen_tropospheric_light_time_correction",
           &tom::saastamoinenTroposphericCorrectionSettings,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           py::arg( "mapping_model" ) = tom::TroposphericMappingModel::niell,
           py::arg( "water_vapor_partial_pressure_model" ) = tom::WaterVaporPartialPressureModel::tabulated,
           R"doc(

           Function for creating settings for Saastamoinen tropospheric light-time corrections.

           The Saastamoinen tropospheric correction compute the tropospheric zenith delay based on the local meterological conditions at the ground station.
           This requires the meteorological data to be set in the :class:`~tudatpy.dynamics.environment.GroundStation` object.
           The dry delay is computed according to Eq. (12,13) in Estefan and Sovers (1994), while the wet delay is computed according to Eq. (18).
           The zenith delay is then mapped to the slant range using the specified mapping function.

           Parameters
           ----------
           body_with_atmosphere_name : str, default = "Earth"
               Name of the body with the troposphere.
           mapping_model : TroposphericMappingModel, default = niell
               Mapping model used to map the zenith delay to the slant range.
           water_vapor_partial_pressure_model : WaterVaporPartialPressureModel, default = tabulated
               Model used to compute the water vapor partial pressure required for the wet delay computation.

           Returns
           -------
           :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
               Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` configured for Saastamoinen tropospheric corrections.
           )doc" );

    m.def( "dsn_tabulated_ionospheric_light_time_correction",
           &tom::tabulatedIonosphericCorrectionSettings,
           py::arg( "file_names" ),
           py::arg( "spacecraft_name_per_id" ) = std::map< int, std::string >( ),
           py::arg( "quasar_name_per_id" ) = std::map< int, std::string >( ),
           py::arg( "reference_frequency" ) = 2295e6,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           R"doc(

           Function for creating settings for DSN tabulated ionospheric light-time corrections.

           The tabulated ionospheric correction settings are created based on files according to the TRK-2-23 Media Calibration Interface document.
           The ionospheric correction files contain time-series coefficients for the delay due to charged particles in the ionosphere at the reference frequency.
           The ionospheric corrections are spacecraft-specific.

           Parameters
           ----------
           file_names : list[str]
               List of paths to the ionospheric correction files.
           spacecraft_name_per_id : dict[int, str], default = {}
               Map with the name of the body associated with each spacecraft ID in the CSP file.
           quasar_name_per_id : dict[int, str], default = {}
               Map with the name of the body associated with each quasar ID in the CSP file.
           reference_frequency : float, default = 2295e6
               Reference frequency at which the ionospheric correction coefficients are given, in Hz. The correction is scaled to the actual frequency of the signal using the inverse-square law.
           body_with_atmosphere_name : str, default = "Earth"
               Name of the body with the ionosphere.

           Returns
           -------
           :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
               Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` configured for DSN tabulated ionospheric corrections.

           )doc" );

    m.def( "jakowski_ionospheric_light_time_correction",
           &tom::jakowskiIonosphericCorrectionSettings,
           py::arg( "ionosphere_height" ) = 400.0e3,
           py::arg( "first_order_delay_coefficient" ) = 40.3,
           py::arg( "solar_activity_data_path" ) = tudat::paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt",
           py::arg( "geomagnetic_pole_latitude" ) = tuc::convertDegreesToRadians( 80.9 ),
           py::arg( "geomagnetic_pole_longitude" ) = tuc::convertDegreesToRadians( -72.6 ),
           py::arg( "use_utc_for_local_time_computation" ) = false,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           R"doc(

Function for creating settings for Jakowski VTEC ionospheric light-time corrections.

Computes the ionospheric delay using the Jakowski et al. (2011) analytical VTEC model with a Modified Single Layer
Model (MSLM) mapping function. The model computes VTEC at the sub-ionospheric point as a function of geomagnetic
latitude, local time, and solar activity (F10.7 index), then maps to slant TEC via :math:`\text{STEC} = \text{VTEC} / \cos(z')`,
where :math:`z'` is the zenith angle at the ionospheric pierce point.

This correction is suitable for ground-to-GNSS geometries where the receiver is below the ionosphere.

Parameters
----------
ionosphere_height : float, default = 400.0e3
    Height of the ionospheric single-layer shell [m].
first_order_delay_coefficient : float, default = 40.3
    Coefficient relating STEC to range delay: :math:`\Delta\rho = c_1 \cdot \text{STEC} / f^2` [m :sup:`3` /s :sup:`2`].
solar_activity_data_path : str
    Path to space weather data file containing F10.7 solar radio flux values.
geomagnetic_pole_latitude : float, default = 80.9 deg (in radians)
    Geodetic latitude of the geomagnetic north pole [rad].
geomagnetic_pole_longitude : float, default = -72.6 deg (in radians)
    Geodetic longitude of the geomagnetic north pole [rad].
use_utc_for_local_time_computation : bool, default = False
    If True, use UTC for local time computation instead of TDB.
body_with_atmosphere_name : str, default = "Earth"
    Name of the body with the ionosphere.

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    configured for Jakowski VTEC ionospheric corrections.

           )doc" );

    // IONEX-based VTEC correction (DEPRECATED)
    m.def(
            "ionex_ionospheric_light_time_correction",
            []( const std::string& bodyWithIonosphere,
                const std::optional< double >& ionosphereHeight,
                const double firstOrderDelayCoefficient ) {
                if( ionosphereHeight.has_value( ) &&
                    PyErr_WarnEx(
                            PyExc_FutureWarning,
                            "The ionosphere_height argument of "
                            "tudatpy.estimation.observable_models_setup.light_time_corrections.ionex_ionospheric_light_time_correction "
                            "is deprecated, is not used, and will be removed in a future version. The reference ionosphere height "
                            "is now read from the 'HGT1 / HGT2 / DHGT' header record of the IONEX files loaded with "
                            "tudatpy.estimation.observable_models_setup.light_time_corrections.set_ionosphere_model_from_ionex.",
                            1 ) < 0 )
                {
                    throw py::error_already_set( );
                }
                return tom::ionexIonosphericCorrectionSettings( bodyWithIonosphere, firstOrderDelayCoefficient );
            },
            py::arg( "body_with_ionosphere_name" ),
            py::arg( "ionosphere_height" ) = py::none( ),
            py::arg( "first_order_delay_coefficient" ) = 40.3,
            R"doc(

.. deprecated::
    Use :func:`nequick2_ionospheric_light_time_correction` instead, which provides physically
    correct path-integrated ionospheric corrections for all geometries including space-based receivers.

Function for creating settings for IONEX-based ionospheric light-time corrections using the
Modified Single Layer Model (MSLM). This approximation maps VTEC to STEC via
:math:`\text{STEC} = \text{VTEC} / \cos(z')` and is only valid when the receiver is below the ionosphere
and the transmitter is above it. For receivers inside the ionosphere (e.g., ISS at ~420 km), this
mapping is geometrically meaningless.

The height of the single-layer shell and the radius of the body used in this mapping are the values in the headers of the
IONEX files (``HGT1`` and ``BASE RADIUS``) :cite:p:`Schaer1998`, see :func:`set_ionosphere_model_from_ionex`.

Parameters
----------
body_with_ionosphere_name : str
    Name of the body with the ionosphere (e.g., ``"Earth"``).
ionosphere_height : float, default = None
    Deprecated and not used; will be removed in a future version. The reference ionosphere height is read from the
    ``HGT1 / HGT2 / DHGT`` header record of the IONEX files loaded with :func:`set_ionosphere_model_from_ionex`.
first_order_delay_coefficient : float, default = 40.3
    Coefficient relating STEC to range delay [m :sup:`3` /s :sup:`2`].

           )doc" );

    // NeQuick-2 path-integrated ionospheric correction
    m.def(
            "nequick2_ionospheric_light_time_correction",
            []( bool useIonexRescaling,
                double firstOrderDelayCoefficient,
                int quadratureOrder,
                const std::string& ccirDataPath,
                const std::string& solarActivityDataPath,
                double ionexRmsBiasTecu ) {
                return tom::nequick2IonosphericCorrectionSettings( "Earth",
                                                                   useIonexRescaling,
                                                                   firstOrderDelayCoefficient,
                                                                   quadratureOrder,
                                                                   ccirDataPath,
                                                                   solarActivityDataPath,
                                                                   ionexRmsBiasTecu );
            },
            py::arg( "use_ionex_rescaling" ) = true,
            py::arg( "first_order_delay_coefficient" ) = 40.3,
            py::arg( "quadrature_order" ) = 50,
            py::arg( "ccir_data_path" ) = "",
            py::arg( "solar_activity_data_path" ) = "",
            py::arg( "ionex_rms_bias_tecu" ) = 0.0,
            R"doc(

Function for creating settings for NeQuick-2 path-integrated ionospheric light-time corrections.

Computes the ionospheric delay by numerically integrating the NeQuick-2 electron density profile
:cite:t:`iturP53115,nava2008` along the transmitter-receiver ray path using Gauss-Legendre quadrature. The delay is
given by
:math:`\Delta\tau = c_1 \cdot \text{STEC} / f^2 / c`, where STEC is the path-integrated electron content.

Unlike the MSLM-based corrections (:func:`ionex_ionospheric_light_time_correction`,
:func:`jakowski_ionospheric_light_time_correction`), this correction works for **arbitrary geometries**:

- Ground-to-GNSS (classical)
- Ground-to-LEO (low elevation, receiver below ionosphere)
- Space-to-space (both endpoints above surface)
- **Receivers embedded in the ionosphere** (e.g., ISS at ~420 km, ACES MWL)

When ``use_ionex_rescaling`` is True and an IONEX ionosphere model has been loaded on the body, the NeQuick-2
F2-layer peak density (NmF2) is rescaled so that the NeQuick-2 vertical TEC column matches the IONEX VTEC at the
ionospheric pierce point. This preserves the physical profile shape while anchoring the total electron content to
the GNSS-derived IONEX measurement :cite:t:`hernandezPajares2009`. When set to False, the model runs in free climatology
mode using F10.7 only.

Parameters
----------
body_with_ionosphere_name : str, default = "Earth"
    Name of the body with the ionosphere.
use_ionex_rescaling : bool, default = True
    If True, rescale NmF2 so that the NeQuick-2 vertical TEC matches the IONEX VTEC at the ionospheric
    pierce point. Requires an ionosphere model (from IONEX) to be set on the body via
    :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.set_ionosphere_model_from_ionex`.
    If the body has no ionosphere model set, falls back to free-running NeQuick-2 without error.
first_order_delay_coefficient : float, default = 40.3
    Coefficient relating STEC to range delay: :math:`\Delta\rho = c_1 \cdot \text{STEC} / f^2` [m :sup:`3` /s :sup:`2`].
quadrature_order : int, default = 50
    Number of Gauss-Legendre quadrature nodes for numerical integration along the ray path.
    50 nodes provide sub-0.1% accuracy for smooth ionospheric profiles.
ccir_data_path : str, default = ""
    Path to directory containing the NeQuick-2 CCIR coefficient files (``ccir11.asc`` through ``ccir22.asc``)
    and the modified dip latitude grid (``modip.asc``). If empty, uses the default path
    (``~/.tudat/resource/ionosphere/nequick2/``).
solar_activity_data_path : str, default = ""
    Path to space weather data file containing F10.7 solar radio flux values.
    If empty, uses the default space weather file.
ionex_rms_bias_tecu : float, default = 0.0
    Additional bias term [TECU] added in quadrature to the IONEX RMS uncertainty.
    The total 1-sigma VTEC uncertainty is computed as
    :math:`\sigma_{\text{total}} = \sqrt{\text{RMS}_{\text{IONEX}}^2 + \text{bias}^2}`.
    A typical value of 2-5 TECU accounts for systematic errors in the IONEX maps
    not captured by the formal RMS. Set to 0 to use only the IONEX RMS.
    The resulting correction uncertainty is stored internally and can be retrieved
    as a dependent variable after simulation.

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    configured for NeQuick-2 path-integrated ionospheric corrections.

Examples
--------
.. code-block:: python

    from tudatpy.estimation.observable_models_setup import light_time_corrections

    # Load IONEX maps onto Earth body (required for IONEX-constrained mode)
    light_time_corrections.set_ionosphere_model_from_ionex(
        data_files=["path/to/ionex_file.INX"],
        bodies=bodies
    )

    # Create NeQuick-2 correction with IONEX rescaling (default)
    nequick2_correction = light_time_corrections.nequick2_ionospheric_light_time_correction()

    # Or without IONEX rescaling (free-running NeQuick-2 climatology)
    nequick2_free = light_time_corrections.nequick2_ionospheric_light_time_correction(
        use_ionex_rescaling=False
    )

           )doc" );

    // VMF3 Tropospheric correction
    m.def( "vmf3_tropospheric_light_time_correction",
           &tom::vmf3TroposphericCorrectionSettings,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           py::arg( "use_gradient_correction" ) = true,
           py::arg( "tropospheric_mapping_model" ) = tom::TroposphericMappingModel::vmf3,
           R"doc(Create VMF3 tropospheric light time correction settings.)doc" );

    m.def( "vmf3o_tropospheric_light_time_correction",
           &tom::vmf3oTroposphericCorrectionSettings,
           py::arg( "body_with_atmosphere_name" ) = "Earth",
           py::arg( "use_gradient_correction" ) = true,
           py::arg( "tropospheric_mapping_model" ) = tom::TroposphericMappingModel::vmf3,
           py::arg( "observation_wavelength_nm" ) = 532.0,
           R"doc(
Create VMF3o (optical) tropospheric light time correction settings.

This model applies VMF3o mapping coefficients and wavelength-dependent scaling to the hydrostatic and wet
tropospheric delays. The required station troposphere data must be configured separately.

Parameters
----------
body_with_atmosphere_name : str, default = "Earth"
    Body carrying the atmosphere and ground station.
use_gradient_correction : bool, default = True
    Whether to include the horizontal tropospheric-gradient contribution.
tropospheric_mapping_model : TroposphericMappingModel, default = vmf3
    Mapping model used to convert zenith delays to slant delays.
observation_wavelength_nm : float, default = 532.0
    Positive observation wavelength in nanometres, used for the VMF3o optical scaling.

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings`
    configured for VMF3o optical tropospheric corrections.
           )doc" );

    py::enum_< tom::SolarCoronaModel >( m, "SolarCoronaModel", R"doc(

         Enumeration of published solar-corona electron density models, see :func:`solar_corona_model_coefficients`.

      )doc" )
            .value( "morley_budnik_2007",
                    tom::morley_budnik_2007_solar_corona,
                    ":cite:t:`morley2007`, Rosetta 2006 solar conjunction: :math:`c` = [0.12e14, 0.41e12], :math:`k` = [6, 2]." )
            .value( "de102_esoc",
                    tom::de102_esoc_solar_corona,
                    "DE102 :cite:p:`newhall1983` and the original ESOC model: :math:`c` = [1.3e14, 0.5e12], :math:`k` = [6, 2]." )
            .value( "muhleman_1977",
                    tom::muhleman_1977_solar_corona,
                    ":cite:t:`muhleman1977`, Mariner 7: :math:`c` = [1.3e14, 0.66e12], :math:`k` = [6, 2.08]." )
            .value( "aksim_pavlov_2022",
                    tom::aksim_pavlov_2022_solar_corona,
                    ":cite:t:`aksim2022`, EPM: :math:`c` = [:math:`C N_0` (1 AU / :math:`R_\\odot`)²], :math:`k` = [2], with "
                    ":math:`N_0` = 5.97 cm⁻³ and :math:`C` = 1.31." );

    m.def( "solar_corona_model_coefficients",
           &tom::getSolarCoronaModelCoefficients,
           py::arg( "model" ),
           R"doc(

         Coefficients and exponents of a published solar-corona electron density model.

         Parameters
         ----------
         model : SolarCoronaModel
             Published model.

         Returns
         -------
         tuple[list[float], list[float]]
             Coefficients :math:`c_i` [m⁻³] and positive exponents :math:`k_i`, as input for
             :func:`inverse_power_series_solar_corona_light_time_correction`.

      )doc" );

    m.def( "inverse_power_series_solar_corona_light_time_correction",
           &tom::inversePowerSeriesSolarCoronaCorrectionSettings,
           py::arg( "coefficients" ) = std::vector< double >{ 0.12e14, 0.41e12 },
           py::arg( "positive_exponents" ) = std::vector< double >{ 6.0, 2.0 },
           py::arg( "delay_coefficient" ) = 40.3,
           py::arg( "sun_body_name" ) = "Sun",
           R"doc(

         Create a dispersive solar-corona light-time correction from an inverse-power electron density model.

         The electron density is modelled as :math:`N_e(r)=\sum_i c_i (r/R_\odot)^{-k_i}`, with :math:`r` the distance
         to the centre of the Sun and :math:`R_\odot` the (average) radius of its shape model, without dependence on
         the heliographic latitude or time. The light-time correction of each leg of the link is
         :math:`\pm 40.3 / (c f^2) \int N_e \, ds` (positive for group-delay observables such as range, negative for
         phase observables such as Doppler), with :math:`f` the frequency of the leg [Hz] (eq. 1 of :cite:t:`verma2013`).
         The integral is computed per term over the angle along the line of sight (analytically for integer exponents
         of at least 2). The frequencies are obtained from the link (frequency bands and transmitted frequencies), so the
         correction is only available for observables with frequency information (e.g. DSN data).

         The default coefficients are those estimated by :cite:t:`morley2007`. Other published models are given by
         :func:`solar_corona_model_coefficients`:

         .. code-block:: python

            coefficients, exponents = light_time_corrections.solar_corona_model_coefficients(
                light_time_corrections.SolarCoronaModel.aksim_pavlov_2022 )
            correction = light_time_corrections.inverse_power_series_solar_corona_light_time_correction(
                coefficients, exponents )

         Parameters
         ----------
         coefficients : list[float], default = [0.12e14, 0.41e12]
             Coefficients :math:`c_i` [m⁻³] of the inverse-power series defining the solar-corona electron density.
         positive_exponents : list[float], default = [6.0, 2.0]
             Positive powers :math:`k_i` of the distance normalized by the solar radius, paired with the coefficients.
         delay_coefficient : float, default = 40.3
             Coefficient [m³ s⁻²] converting the electron-density integral into the light-time correction.
         sun_body_name : str, default = "Sun"
             Name of the Sun body in the system of bodies (must have a shape model).

         Returns
         -------
         LightTimeCorrectionSettings
             Settings for the model defined above.

      )doc" );

    py::class_< tom::VtecCalculator, std::shared_ptr< tom::VtecCalculator > >( m,
                                                                               "VtecCalculator",
                                                                               R"doc(

         Base interface for computing vertical total electron content for ionospheric light-time corrections.

      )doc" );

    py::class_< tom::JakowskiVtecCalculator, std::shared_ptr< tom::JakowskiVtecCalculator >, tom::VtecCalculator >(
            m,
            "JakowskiVtecCalculator",
            R"doc(

         Jakowski vertical total electron content model using solar declination and F10.7 radio flux functions.

      )doc" )
            .def( py::init< std::function< double( double ) >, std::function< double( double ) >, bool >( ),
                  py::arg( "sun_declination_function" ),
                  py::arg( "f10p7_function" ),
                  py::arg( "use_utc_time_for_local_time" ) = false,
                  R"doc(

         Create a Jakowski VTEC model from epoch-dependent solar declination and F10.7 functions, optionally using UTC
         for local time.

         Parameters
         ----------
         sun_declination_function : Callable[[float], float]
             Function returning the Sun's declination, in radians, from epoch in seconds since J2000.
         f10p7_function : Callable[[float], float]
             Function returning the 10.7 cm solar flux, in solar flux units, from epoch in seconds since J2000.
         use_utc_time_for_local_time : bool, default = False
             Whether to interpret the epoch as UTC when computing local time.

      )doc" )
            .def( "calculate_vtec",
                  &tudat::observation_models::JakowskiVtecCalculator::calculateVtec,
                  py::arg( "time" ),
                  py::arg( "sub_ionospheric_point" ),
                  R"doc(

         Evaluate vertical total electron content at ``time`` and ``sub_ionospheric_point``.

         The epoch is in TDB seconds since J2000 and the point contains geodetic altitude in metres, latitude in radians and longitude in radians.
         Returns vertical total electron content in electrons per square metre.

         Parameters
         ----------
         time : float
             Epoch at which to evaluate the model, in seconds since J2000.
         sub_ionospheric_point : numpy.ndarray[numpy.float64[3, 1]]
             Geodetic position of the sub-ionospheric point: altitude in metres, latitude and longitude in radians.

         Returns
         -------
         float
             Vertical total electron content at the sub-ionospheric point, in electrons per square metre.

      )doc" );

    py::class_< tom::GlobalIonosphereModelVtecCalculator,
                std::shared_ptr< tom::GlobalIonosphereModelVtecCalculator >,
                tom::VtecCalculator >( m,
                                       "GlobalIonosphereModelVtecCalculator",
                                       R"doc(

VTEC calculator that wraps an IonosphereModel (e.g., from IONEX data).

Computes the vertical total electron content at a given sub-ionospheric point
by querying the underlying ionosphere model. This is used internally by the
IONEX ionospheric light-time correction, but can also be used directly to
sample VTEC on a grid for visualization (e.g., global VTEC maps).

The sub-ionospheric point is specified as a geodetic position vector
``[altitude_m, latitude_rad, longitude_rad]``.

Examples
--------
.. code-block:: python

    from tudatpy.estimation.observable_models_setup import light_time_corrections

    ionosphere_model = bodies.get("Earth").get_ionosphere_model()
    vtec_calc = light_time_corrections.GlobalIonosphereModelVtecCalculator(ionosphere_model)

    # Sample VTEC at 450 km, 45 deg N, 15 deg E
    import numpy as np
    geodetic = np.array([450e3, np.deg2rad(45.0), np.deg2rad(15.0)])
    vtec = vtec_calc.calculate_vtec(epoch_tdb, geodetic)  # returns VTEC in el/m^2

                )doc" )
            .def( py::init< std::shared_ptr< tudat::environment::IonosphereModel > >( ),
                  py::arg( "ionosphere_model" ),
                  R"doc(

Construct a VTEC calculator from an ionosphere model.

Parameters
----------
ionosphere_model : IonosphereModel
    The ionosphere model to wrap (e.g., from ``bodies.get("Earth").get_ionosphere_model()``).

                  )doc" )
            .def( "calculate_vtec",
                  &tudat::observation_models::GlobalIonosphereModelVtecCalculator::calculateVtec,
                  py::arg( "time" ),
                  py::arg( "sub_ionospheric_point" ),
                  R"doc(

Calculate the vertical total electron content at a sub-ionospheric point.

Parameters
----------
time : float
    Time [seconds since J2000 TDB].
sub_ionospheric_point : numpy.ndarray
    Geodetic position as [altitude_m, latitude_rad, longitude_rad].

Returns
-------
float
    Vertical TEC in electrons/m^2 (multiply by 1e-16 to convert to TECU).

                  )doc" );

    m.def( "set_vmf_troposphere_data",
           &tom::setVmfTroposphereCorrections,
           py::arg( "data_files" ),
           py::arg( "file_has_meteo" ),
           py::arg( "file_has_gradient" ),
           py::arg( "bodies" ),
           py::arg( "set_troposphere_data" ) = true,
           py::arg( "set_meteo_data" ) = true,
           py::arg_v( "interpolator_settings", ti::cubicSplineInterpolation( ), "tudatpy.math.interpolators.cubic_spline_interpolation()" ),
           py::arg( "retrieve_mapping_internally" ) = false,
           R"doc(
Set VMF/VMF3/VMF3o troposphere (and optional meteo) data in Earth ground stations.

If ``retrieve_mapping_internally`` is ``True``, station-name matching first attempts direct key matching and then
internally maps ILRS station code <-> DOMES identifiers using the default ILRS SINEX ``SITE/ID`` registry.

Parameters
----------
data_files : list[str]
    Paths to the VMF data files.
file_has_meteo : bool
    Whether the files contain meteorological data.
file_has_gradient : bool
    Whether the files contain tropospheric gradient data.
bodies : dynamics.environment.SystemOfBodies
    Bodies containing the Earth ground stations to update.
set_troposphere_data : bool, default = True
    Whether to set the zenith hydrostatic and wet delays in the ground stations.
set_meteo_data : bool, default = True
    Whether to set the meteorological data in the ground stations.
interpolator_settings : math.interpolators.InterpolatorSettings, default = math.interpolators.cubic_spline_interpolation()
    Settings used to interpolate the VMF data.
retrieve_mapping_internally : bool, default = False
    Whether to retrieve the ILRS station-code to DOMES-identifier mapping internally.
           )doc" );

    m.def( "set_ionosphere_model_from_ionex",
           &tom::setIonosphereModelFromIonex,
           py::arg( "data_files" ),
           py::arg( "bodies" ),
           py::arg( "interpolator_settings" ) = std::shared_ptr< ti::InterpolatorSettings >( ),
           py::arg( "station_subset" ) = std::vector< std::pair< std::string, std::string > >( ),
           py::arg( "subset_padding_deg" ) = 30.0,
           py::arg( "use_rotated_map_interpolation" ) = false,
           R"doc(

Load IONEX global ionosphere map data and set the resulting ionosphere model on the Earth body.

Reads one or more IONEX files (e.g., from IGS, CODE, JPL, ESA, UPC analysis centres), builds a 3D
interpolator over [time, latitude, longitude], and attaches the resulting
:class:`TabulatedIonosphereModel` to the ``"Earth"`` body. This model provides VTEC values at arbitrary
locations and times, which can then be used by the NeQuick-2 ionospheric light-time correction.

The vertical TEC is obtained by multi-linear interpolation of the maps (see ``interpolator_settings``). By default,
this interpolation is done directly at the requested time :math:`t`, latitude :math:`\phi` and longitude :math:`\lambda`.
With ``use_rotated_map_interpolation``, it is instead done at :math:`(t_{1},\phi,\lambda_{1})` and
:math:`(t_{2},\phi,\lambda_{2})`, with :math:`t_{1}` and :math:`t_{2}` the epochs of the maps before and after :math:`t`,
:math:`\lambda_{i}=\lambda+\omega(t-t_{i})` and :math:`\omega` the rotation rate of the Earth w.r.t. the Sun (360 degrees
per day). The vertical TEC is then interpolated linearly in time between these two values :cite:p:`Schaer1998`. Since the
ionosphere is approximately fixed w.r.t. the Sun, time and longitude do not vary independently; this keeps both maps at
the same local time and avoids kinks in the vertical TEC at the map epochs.

When ``station_subset`` is provided, the IONEX map is spatially cropped to a bounding box around the
specified ground stations (plus ``subset_padding_deg`` on each side). This significantly reduces memory
usage and interpolation time, especially for long arcs with high-resolution IONEX products. The station
geodetic positions are looked up from the ``bodies`` object.

Parameters
----------
data_files : list[str]
    List of paths to IONEX files (``*.INX`` or ``*.ionex``). Files from any IGS analysis centre
    (COD, EMR, ESA, IGS, JPL, UPC) and any temporal resolution (15 min to 2 hours) are supported.
bodies : :class:`~tudatpy.numerical_simulation.environment.SystemOfBodies`
    System of bodies. The ionosphere model will be set on the ``"Earth"`` body.
interpolator_settings : InterpolatorSettings, default = None
    Settings of the interpolator over time, latitude and longitude; only multi-linear interpolation is supported. If not
    provided, multi-linear interpolation with a hunting lookup scheme and boundary-value extrapolation is used.
station_subset : list[tuple[str, str]], default = []
    List of ``(body_name, station_name)`` pairs defining the ground stations around which to crop
    the IONEX grid. When empty (default), the full global grid is loaded. Example:
    ``[("Earth", "OPMT"), ("Earth", "WTZR")]``.
subset_padding_deg : float, default = 30.0
    Padding in degrees of latitude and longitude around the bounding box of the station locations.
use_rotated_map_interpolation : bool, default = False
    If ``True``, interpolate the two maps at the same local time and then linearly in time (see above). If ``False``,
    interpolate directly at the requested time, latitude and longitude.

Examples
--------
.. code-block:: python

    # Load full global IONEX grid (default)
    light_time_corrections.set_ionosphere_model_from_ionex(
        data_files=["path/to/ionex.INX"], bodies=bodies)

    # Load only a regional subset around two stations (saves memory)
    light_time_corrections.set_ionosphere_model_from_ionex(
        data_files=["path/to/ionex.INX"], bodies=bodies,
        station_subset=[("Earth", "OPMT"), ("Earth", "WTZR")],
        subset_padding_deg=30.0)

           )doc" );
}

}  // namespace light_time_corrections
}  // namespace observable_models_setup
}  // namespace estimation
}  // namespace tudatpy
