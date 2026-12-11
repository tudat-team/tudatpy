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
#include "expose_model_settings.h"

#include <pybind11/functional.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudat/simulation/estimation_setup/createLightTimeCorrection.h"
#include "tudat/simulation/estimation_setup/createObservationModelSettings.h"

namespace tom = tudat::observation_models;
namespace tba = tudat::basic_astrodynamics;

namespace tudatpy
{
namespace estimation
{
namespace observable_models_setup
{

namespace model_settings
{

void expose_observable_type( py::module& m )
{
    py::enum_< tom::ObservableType >( m, "ObservableType", R"doc(

Enumeration of available observable types.

Examples
--------
.. code-block:: python

    # Code snippet to print all available Observable Types
    from tudatpy.estimation.observable_models_setup import model_settings

    num_observable_types = len(model_settings.ObservableType.__members__)
    print(f'The length of all available Tudatpy Observable Types is: {num_observable_types}')

    # Print all available Observable Types using the "name" property
    for i in range(num_observable_types):
        print(i, model_settings.ObservableType(i).name)




      )doc" )
            .value( "one_way_range_type", tom::ObservableType::one_way_range, R"doc(One way range observable.)doc" )
            .value( "n_way_range_type", tom::ObservableType::n_way_range, R"doc(N way range observable.)doc" )
            .value( "angular_position_type", tom::ObservableType::angular_position, R"doc(Angular position observable.)doc" )
            .value( "azimuth_elevation_type", tom::ObservableType::azimuth_elevation_angle, R"doc(Azimuth elevation observable.)doc" )
            .value( "relative_angular_position_type",
                    tom::ObservableType::relative_angular_position,
                    R"doc(Relative angular position observable.)doc" )
            .value( "position_observable_type", tom::ObservableType::position_observable, R"doc(Position observable.)doc" )
            .value( "velocity_observable_type", tom::ObservableType::velocity_observable, R"doc(Velocity observable.)doc" )
            .value( "relative_position_observable_type",
                    tom::ObservableType::relative_position_observable,
                    R"doc(Relative position observable.)doc" )
            .value( "one_way_instantaneous_doppler_type",
                    tom::ObservableType::one_way_doppler,
                    R"doc(One way instantaneous doppler observable.)doc" )
            .value( "one_way_averaged_doppler_type",
                    tom::ObservableType::one_way_differenced_range,
                    R"doc(One way averaged doppler observable.)doc" )
            .value( "two_way_instantaneous_doppler_type",
                    tom::ObservableType::two_way_doppler,
                    R"doc(Two way instantaneous doppler observable.)doc" )
            .value( "n_way_averaged_doppler_type",
                    tom::ObservableType::n_way_differenced_range,
                    R"doc(N way averaged doppler observable.)doc" )
            .value( "euler_angle_313_observable_type",
                    tom::ObservableType::euler_angle_313_observable,
                    R"doc(Euler angle 313 observable.)doc" )
            .value( "dsn_one_way_averaged_doppler_type",
                    tom::ObservableType::dsn_one_way_averaged_doppler,
                    R"doc(Dsn one way averaged doppler observable.)doc" )
            .value( "dsn_n_way_averaged_doppler_type",
                    tom::ObservableType::dsn_n_way_averaged_doppler,
                    R"doc(Dsn n way averaged doppler observable.)doc" )
            .value( "doppler_measured_frequency_type",
                    tom::ObservableType::doppler_measured_frequency,
                    R"doc(Doppler measured frequency observable.)doc" )
            .value( "dsn_n_way_range_type", tom::ObservableType::dsn_n_way_range, R"doc(Dsn n way range observable.)doc" )
            .value( "one_way_doppler_measured_frequency_type",
                    tom::ObservableType::one_way_doppler_measured_frequency,
                    R"doc(One way Doppler measured frequency observable.)doc" )
            .value( "differenced_time_of_arrival_type",
                    tom::ObservableType::differenced_time_of_arrival,
                    R"doc(Differenced time of arrival observable.)doc" )
            .value( "pixel_coordinates_type", tom::ObservableType::pixel_coordinates, R"doc(Pixel coordinates observable.)doc" )
            .value( "differenced_frequency_of_arrival_type",
                    tom::ObservableType::differenced_frequency_of_arrival,
                    R"doc(Differenced frequency of arrival observable.)doc" )
            .value( "position_angle_type", tom::ObservableType::position_angle, R"doc(Position angle observable.)doc" )
            .value( "separation_distance_type", tom::ObservableType::separation_distance, R"doc(Angular separation observable.)doc" )
            .value( "position_angle_and_separation_type",
                    tom::ObservableType::position_angle_and_separation,
                    R"doc(Position angle and angular separation observable.)doc" )
            .export_values( );
}

void expose_model_settings( py::module& m )
{
    py::class_< tom::DopplerProperTimeRateSettings, std::shared_ptr< tom::DopplerProperTimeRateSettings > >(
            m,
            "DopplerProperTimeRateSettings",
            R"doc(

         Base class to define proper time rate settings.

         Base class to define proper time rate settings (at a single link end) for instantaneous Doppler observation model settings.
         Specific proper time rate settings must be defined using an object derived from this class.
         The derived classes are made accessible via dedicated functions.





      )doc" );

    py::class_< tom::ObservationModelSettings, std::shared_ptr< tom::ObservationModelSettings > >( m, "ObservationModelSettings", R"doc(

         Base class to define settings of observation models.

         Base class to define settings of observation models.
         Observation model settings define at least the type and geometry of a given observation.
         They can furthermore set observation biases and/or light-time corrections.
         Simple observation models settings that are fully characterised by these elements can be managed by this base class.
         Instances of this class are typically created via functions, such as
         :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`, :func:`~tudatpy.estimation.observable_models_setup.model_settings.cartesian_position`,
         :func:`~tudatpy.estimation.observable_models_setup.model_settings.angular_position`, etc.
         Model settings for specific observation models that require additional information such as integration time, retransmission time, etc. must be defined using an object derived from this class.
         The derived classes are made accessible through further functions.

         Examples
         --------
         .. code-block:: python

             # Code snippet to show the creation of an ObservationModelSettings object
             from tudatpy.estimation.observable_models_setup import links, model_settings

             # Create Link Ends dictionary
             link_ends = dict()
             link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
             link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

             # Create a Link Definition Object from link_ends dictionary
             Link_Definition_Object = links.LinkDefinition(link_ends)

             # Create minimal ObservationModelSettings object (only required Link_Definition_Object argument is passed)
             # Other optional parameters (bias_settings, light_time_correction_settings,  light_time_convergence_settings) are set by default
             observation_settings = model_settings.one_way_range(Link_Definition_Object)

             # Show that it is an ObservationModelSettings object.
             print(observation_settings)




      )doc" );

    py::class_< tom::OneWayDopplerObservationModelSettings,
                std::shared_ptr< tom::OneWayDopplerObservationModelSettings >,
                tom::ObservationModelSettings >( m,
                                                 "OneWayDopplerObservationModelSettings",
                                                 R"doc(

         Derived Class for defining the settings of one-way instantaneous Doppler observation models.

         Derived Class for defining the settings of one-way instantaneous Doppler observation models.
         Settings object can account for additional observation model aspects such as light time corrections and proper time rate settings.
         Instances of this class can be created via the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous` function.
         Associated base class: :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`.

         Examples
         --------
         .. code-block:: python

             # Code snippet to show the creation of a OneWayDopplerObservationModelSettings object
             from tudatpy.estimation.observable_models_setup import links, model_settings

             # Create Link Ends dictionary
             link_ends = dict()
             link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
             link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

             # Create a Link Definition Object from link_ends dictionary
             Link_Definition_Object = links.LinkDefinition(link_ends)

             # Use: model_settings.one_way_doppler_instantaneous to create a OneWayDopplerObservationModelSettings object (only required Link_Definition_Object argument is passed)
             # Other optional parameters (bias_settings, light_time_correction_settings,  light_time_convergence_settings, proper time rate) are set by default
             doppler_observation_settings = model_settings.one_way_doppler_instantaneous(Link_Definition_Object)

             # Show that it is an OneWayDopplerObservationModelSettings object.
             print(doppler_observation_settings)




      )doc" );

    py::class_< tom::NWayRangeObservationModelSettings,
                std::shared_ptr< tom::NWayRangeObservationModelSettings >,
                tom::ObservationModelSettings >( m,
                                                 "NWayRangeObservationModelSettings",
                                                 R"doc(

         Derived class for defining the settings of n-way range observation models.

         Instances of this class are created by :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_range`,
         :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_range_from_one_way_links`,
         :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_range`, and
         :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_range_from_one_way_links`.
         Associated base class: :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`.

      )doc" );

    m.def( "one_way_range",
           &tom::oneWayRangeSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "time_scale_for_observable" ) = tba::tdb_scale,
           R"doc(

 Function for creating settings for a one-way range observable.

 Function for creating observation model settings of one-way range type observables, for a single link definition. The associated observation model creates
 a single-valued observable :math:`h_{_{\text{1-range}}}` as follows (in the unbiased case):

 .. math::
    h_{_{\text{1-range}}}(t_{R},t_{T})&=c\left(t_{R}-t_{T}\right)\\
                                      &=|\mathbf{r}_{R}(t_{R})-\mathbf{r}_{T}(t_{T})| + \Delta s

 where :math:`\mathbf{r}_{R}`, :math:`\mathbf{r}_{T}`, :math:`t_{R}` and :math:`t_{T}` denote the position function of receiver and transmitter, and evaluation time
 of receiver and transmitter. The term :math:`\Delta s` denotes light-time corrections due to e.g relativistic, atmospheric effects (as defined by the ``light_time_correction_settings`` input).
 The transmission and reception time are related to the light-time :math:`T=t_{R}-t_{T}`
 As a result, the calculation of the one-way range (and light-time) requires the iterative solution of the light-time equation (see :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings` for details).

 If the observable is computed in a different time scale (that is, if the ``time_scale_for_observable`` is set to something other than TDB), the observable is computed from:

 .. math::
      \bar{h}_{_{\text{1-range}}}(t_{R},t_{T})=h_{_{\text{1-range}}}(t_{R},t_{T})+\left(\bar{t}_{R}-t_{R}\right)-\left(\bar{t}_{t}-t_{t}\right)

 Here, :math:`t` denotes the epoch in TDB and :math:`\bar{t}` the epoch on the time scale defined by ``time_scale_for_observable`` (typically UTC),
 :math:`h_{_{\text{1-range}}}` is the observable as defined above (as computed from the TDB light time) and :math:`\bar{h}_{_{\text{1-range}}}` is the
 corrected observable as computed from the light time as measured in the correct time scale. It is important to note that the time tag of the observation
 will always be in TDB.



 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is None (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 time_scale_for_observable : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the light time is to be computed (TDB by default)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the one-way observable.


 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the one_way_range function
     from tudatpy.estimation.observable_models_setup import links, model_settings

     # Create Link Ends dictionary
     link_ends = dict()
     link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
     link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

     # Create a Link Definition Object from link_ends dictionary. This will be the input to the function.
     Link_Definition_Object = links.LinkDefinition(link_ends)

     # Create minimal ObservationModelSettings object (only required Link_Definition_Object argument is passed)
     # Note: other optional parameters (bias_settings, light_time_correction_settings,  light_time_convergence_settings) can be set
     observation_settings = model_settings.one_way_range(Link_Definition_Object)

     # Show that this returns an ObservationModelSettings object.
     print(observation_settings)



     )doc" );

    m.def( "two_way_range",
           &tom::twoWayRangeSimple,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "time_scale_for_observable" ) = tba::tdb_scale,
           R"doc(

 Function for creating settings for a two-way range observable.

 Same as :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_range`, with :math:`n=2`. This function is provided
 for convenience.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used for each constituent one-way range. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation).
     Note that only one bias setting is applied to the n-way observable.

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 time_scale_for_observable : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the light time is to be computed (TDB by default)


 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings` class.

 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the two_way_range function
     from tudatpy.estimation.observable_models_setup import links, model_settings

     # two_way_range() takes a Link Definition Object as input to the function.
     # Note: as for this case, transmitter, retransmitter and receiver are required to define the Link Ends dictionary
     link_ends = dict()
     link_ends[links.transmitter] = links.body_origin_link_end_id("Earth")
     link_ends[links.retransmitter] = links.body_origin_link_end_id("Delfi-C3")
     link_ends[links.receiver] = links.body_origin_link_end_id("Earth")

     # Create the LinkDefinition object
     Link_Definition_Object = links.LinkDefinition(link_ends)

     # Create minimal ObservationModelSettings object (only required Link_Definition_Object argument is passed)
     # Note: other optional parameters (bias_settings, light_time_correction_settings,  light_time_convergence_settings) can be set
     observation_settings = model_settings.two_way_range(Link_Definition_Object)

     # Show that two_way_range() returns an NWayRangeObservationModelSettings object.
     print(observation_settings)



     )doc" );

    m.def( "two_way_range_from_one_way_links",
           &tom::twoWayRange,
           py::arg( "one_way_range_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg( "time_scale_for_observable" ) = tba::tdb_scale,
           R"doc(

 Function for creating settings for a two-way range observable.

 Same as :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_range_from_one_way_links`, with :math:`n=2`. This function is provided
 for convenience.


 Parameters
 ----------
 one_way_range_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` ]
     List of observation model settings of size two, with the first entry the one-way range settings for the uplink, and the second entry the one-way range settings for the downlink.
     Each one-way range settings object must have ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.
     The ``LinkDefinition`` of this two-way range observable is created from this list, with the ``transmitter`` and ``retransmitter`` defined by the
     ``transmitter`` and ``receiver`` of the first entry in this list. The ``retransmitter`` and ``receiver`` are defined by the
     ``transmitter`` and ``receiver`` of the second entry of this list.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation).
     Note that only one bias setting is applied to the n-way observable.

 time_scale_for_observable : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the light time is to be computed (TDB by default)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings` class.

 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the two_way_range_from_one_way_links function
     from tudatpy.estimation.observable_models_setup import links, model_settings

     # two_way_range_from_one_way_links() takes a list of ObservationModelSettings objects
     # Note: as for this case, transmitter, retransmitter and receiver are required to define the Link Ends dictionary
     link_ends = dict()
     link_ends[links.transmitter] = links.body_origin_link_end_id("Earth")
     link_ends[links.retransmitter] = links.body_origin_link_end_id("Delfi-C3")
     link_ends[links.receiver] = links.body_origin_link_end_id("Earth")

     # Create the LinkDefinition object to be used as input
     Link_Definition_Object = links.LinkDefinition(link_ends) # define LinkDefinition object
     two_way_range_observation_settings_list = [model_settings.two_way_range(Link_Definition_Object)] # define (minimal) NWayRangeObservationModelSettings object
     two_way_range_one_way_link_settings = model_settings.two_way_range_from_one_way_links(two_way_range_observation_settings_list)

     # Show that two_way_range_from_one_way_links() returns an NWayRangeObservationModelSettings object.
     print(two_way_range_one_way_link_settings)



     )doc" );

    m.def( "n_way_range",
           &tom::nWayRangeSimple,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "time_scale_for_observable" ) = tba::tdb_scale,
           R"doc(

 Function for creating settings for a n-way range observable.

 Function for creating observation model settings of n-way range type observables. The associated observation model creates
 a scalar observable :math:`h_{_{\text{N-range}}}` by combining together a series :math:`n` one-way range observations
 (see :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`).

 By default, the reception time of the :math:`i^{th}` one-way range in this n-way range is set as the
 transmission time of the :math:`(i+1)^{th}` one-way range. A retransmission delay may be defined by ancillary settings
 (see :func:`~tudatpy.estimation.observations_setup.ancillary_settings.n_way_range_ancillary_settings`) when creating observation
 simulation settings (see `user guide <https://docs.tudat.space/en/latest/user-guide/state-estimation/observation-simulation/creating-observations/simulating-observations.html#defining-observation-simulation-settings>`__).

 For this function, the settings for each constituent one-way range (with the exception of the link end identifiers) are equal.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined, as well
     as a ``reflector1``, ``reflector2``, .... (with the number of reflectors to be defined by the user). For a two-way range, the
     ``retransmitter`` may be used instead of ``reflector1`` (which are identical in the role they play)

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used for each constituent one-way range. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation).
     Note that only one bias setting is applied to the n-way observable.

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 time_scale_for_observable : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the light time is to be computed (TDB by default)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings` class.


 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the n_way_range function
     from tudatpy.estimation.observable_models_setup import links, model_settings

     # Create Link Ends dictionary
     link_ends = dict()
     link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
     link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

     # n_way_range() takes a Link Definition Object as input to the function.
     # Let's create it from link_ends
     Link_Definition_Object = links.LinkDefinition(link_ends)

     # Create minimal ObservationModelSettings object (only required Link_Definition_Object argument is passed)
     # Note: other optional parameters (bias_settings, light_time_correction_settings,  light_time_convergence_settings) can be set
     observation_settings = model_settings.n_way_range(Link_Definition_Object)

     # Show that n_way_range() returns an NWayRangeObservationModelSettings object.
     print(observation_settings)





     )doc" );

    m.def( "n_way_range_from_one_way_links",
           &tom::nWayRange,
           py::arg( "one_way_range_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg( "time_scale_for_observable" ) = tba::tdb_scale,
           R"doc(

 Function for creating settings for a n-way range observable.

 Function for creating observation model settings of n-way range type observables, for a single link definition. The
 implementation is the same as :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_range`, with the difference
 that the input is provided as separate settings for the constituent one-way ranges.

 Parameters
 ----------
 one_way_range_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` ]
     List of observation model settings for each of the :math:`n` constituent one-way ranges of the n-way range observable.
     Each one-way range settings object must have ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.
     The ``LinkDefinition`` of this n-way range observable is created from this list, with the ``transmitter`` and ``retransmitter`` defined by the
     ``transmitter`` and ``receiver`` of the first entry in this list. The ``retransmitter`` (n-1) and ``receiver`` are defined by the
     ``transmitter`` and ``receiver`` of the :math:`\text{n}^{th}` entry of this list.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation).
     Note that only one bias setting is applied to the n-way observable.

 time_scale_for_observable : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the light time is to be computed (TDB by default)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived :class:`~tudatpy.estimation.observable_models_setup.model_settings.NWayRangeObservationModelSettings` class.

 Examples
 --------
 .. code-block:: python

     # Code Snippet to showcase the use of the n_way_range_from_one_way_links function
     from tudatpy.estimation.observable_models_setup import links, model_settings

     # Create Link Ends dictionary
     link_ends = dict()
     link_ends[links.receiver] = links.body_origin_link_end_id("Earth")
     link_ends[links.transmitter] = links.body_origin_link_end_id("Delfi-C3")

     # n_way_range_from_one_way_links() takes 1) a list of ObservationModelSettings objects and 2) bias as input (default is None)
     # Let's create it.
     Link_Definition_Object = links.LinkDefinition(link_ends) # define LinkDefinition object
     n_way_observation_settings_list = [model_settings.n_way_range(Link_Definition_Object)] # define (minimal) ObservationModelSettings object

     n_way_from_one_link_observation_settings = model_settings.n_way_range_from_one_way_links(n_way_observation_settings_list, bias_settings = None)

     # Show that n_way_range_from_one_way_links() returns an NWayRangeObservationModelSettings object.
     print(n_way_from_one_link_observation_settings)



     )doc" );

    m.def( "angular_position",
           &tom::angularPositionSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalize_right_ascension" ) = false,
           R"doc(

 Function for creating settings for an angular position observable.

 Function for creating observation model settings for an angular position, from right ascension :math:`\alpha` and declination :math:`\delta`. The exact
 formulation of the observable depends on the ``normalize_right_ascension`` variable (which can be set to true or false). If set to false, we have :math:`\mathbf{h}=[\alpha;\delta]` for
 the observable :math:`\mathbf{h}`. If it is set to true we have :math:`\mathbf{h}=[\alpha\cos\delta;\delta]`
 for a single link definition. The associated observation model creates the observable using the following steps (in the unbiased case):

 .. math::
    \Delta\mathbf{r}&=\mathbf{r}_{T}(t_{T})-\mathbf{r}_{R}(t_{R})\\
    \tan\alpha&=\frac{\Delta r_{y}}{\Delta r_{x}}\\
    \tan\delta&=\frac{\Delta r_{z}}{\sqrt{\Delta r_{x}^{2}+\Delta r_{y}^{2}}}\\

 The relative position vector :math:`\Delta\mathbf{r}` is computed identically as described for the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`
 The angular position observable can be used for optical astrometry, VLBI, etc. Due to the definition of this observable, the xy-plane is defined by the global frame orientation of the
 environment.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the angular position observable.






     )doc" );

    m.def( "azimuth_elevation",
           &tom::azimuthElevationSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalize_azimuth" ) = false,
           R"doc(

 Function for creating settings for an azimuth/elevation observable.

 The observable has entries :math:`[A;E]`, where :math:`A` is the local azimuth angle and :math:`E` is the local elevation angle at the receiver ground station.
 The receiver must identify a ground station. In the unbiased case, the associated observation model first computes

 .. math::
    \Delta\mathbf{r}=\mathbf{r}_{T}(t_{T})-\mathbf{r}_{R}(t_{R})

 and transforms this line-of-sight vector to the receiver station's local topocentric ENU frame at :math:`t_R`.
 This frame is constructed from the receiver station position and the receiver body's shape model; :math:`[e,n,u]^T`
 are the east, north and up components of :math:`\Delta\mathbf{r}` in this frame. The observation model then evaluates

 .. math::
    A &= \operatorname{atan2}(e,n)\\
    E &= \operatorname{atan2}(u,\sqrt{e^2+n^2})

 This is the same azimuth/elevation convention used by
 :func:`~tudatpy.estimation.observations.observations_geometry.inertial_vector_to_azimuth_elevation`.

 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires ``transmitter`` and ``receiver`` entries,
     where the ``receiver`` must identify a ground station.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation.

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time.

 normalize_azimuth : bool, default = False
     If true, normalize the azimuth angle to the interval [0, 2*pi).

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Settings object defining the azimuth/elevation observable.

     )doc" );

    m.def( "relative_angular_position",
           &tom::relativeAngularPositionSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

 Function for creating settings for a relative angular position observable.

 Function for creating observation model settings of relative angular position type observables (as right ascension difference :math:`\Delta \alpha` and declination difference :math:`\Delta \delta`).
 It computes two :func:`~tudatpy.estimation.observable_models_setup.model_settings.angular_position` observations :math:`[\alpha_{1};\delta_{1}]` and :math:`[\alpha_{2};\delta_{2}]` with the same receiver and different transmitters,
 and computes the observable :math:`\mathbf{h}_{_{\text{ang.pos.}}}` of size two as follows (in the unbiased case):

 .. math::

    \mathbf{h}_{_{\text{rel.ang.pos.}}} = [\alpha_{2}-\alpha_{1};\delta_{2}-\delta_{1}]

 The relative angular position observable can be used for optical astrometry, optical navigation, etc. Due to the definition of this observable, the xy-plane is defined by the global frame orientation of the
 environment.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter``, ``transmitter2`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the relative angular position observable.

     )doc" );

    m.def( "pixel_coordinates",
           &tom::pixelCoordinatesSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "correct_for_stellar_aberration" ) = false,
           R"doc(

Function for creating settings for a pixel coordinates observable.

Function for creating observation model settings of pixel coordinates type observables.
This observable provides the pixel coordinates of the observed object in the camera frame.
The observable has size 2, and contains the :math:`x` and :math:`y` pixel coordinates.
One of the link ends should lead to a camera object.

The observable formulation is as defined in Owen Jr, 2024 (Spacecraft Optical Navigation, Chapter 4)
This observable is computed in 3 fundamental steps (in the unbiased case):

1. The inertial position of the observed object relative to the observer is computed and transformed to the body-fixed frame of the observer (as defined by its rotational ephemeris/model).
2. The position of the observed object in the camera frame is computed from the position in the body-fixed frame, using the camera's mounting orientation (as defined by the camera's boresight angles)
3. The pixel coordinates of the observed object are computed from the position in the camera frame, using the camera's intrinsic parameters and using the following formulation:

.. math::
    \begin{bmatrix}
    u\\
    v
    \end{bmatrix}
    =
    \begin{bmatrix}
    f_{x} & 0 & c_{x}\\
    0 & f_{y} & c_{y}
    \end{bmatrix}
    \begin{bmatrix}
    x_{c}/z_{c}\\
    y_{c}/z_{c}\\
    1
    \end{bmatrix}

where :math:`(x_{c},y_{c},z_{c})` are the coordinates of the observed object in the camera frame, :math:`f_{x}` and :math:`f_{y}` are the focal
lengths of the camera in pixel units, and :math:`c_{x}` and :math:`c_{y}` are the coordinates of the principal point of the camera in pixel units.
The output observable is then :math:`\mathbf{h}_{_{\text{camera}}}=[u;v]`

 No lens distortion is modelled. Measured pixel coordinates must therefore be corrected for distortion before they
 are used as observations.

 The rotation to the camera frame includes the pointing correction of the camera, for which the model is given in
 :func:`~tudatpy.dynamics.parameters_setup.camera_pointing_correction`.


Parameters
----------
link_ends : LinkDefinition
    Set of link ends that define the geometry of the observation. This observable requires that the
    ``transmitter`` (body being observed) and ``receiver`` (body with camera) :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used. Default is none, which will result
    in the signal being modelled as moving in a straight line with the speed of light.

bias_settings : :class:`ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

light_time_convergence_settings : :class:`LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

correct_for_stellar_aberration : bool, default = False
    If true, the geometric light-time direction is converted to the apparent incoming direction using the receiver velocity before projection to pixel coordinates.

Returns
-------
:class:`ObservationModelSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the camera pixels observable.
     )doc" );

    m.def( "cartesian_position",
           &tom::positionObservableSettings,
           py::arg( "link_ends" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

 Function for creating settings for a Cartesian position observable.

 Function for creating observation model settings of Cartesian position type observables.
 Note that this observable is typically not realized in reality, but can be very useful for verification or analysis purposes.
 This observable provides the inertial (w.r.t. global frame origin) Cartesian position of the ``observed_body`` defined by the `link_ends` input.
 The observable has size 3, and contains the :math:`x`, :math:`y` and :math:`z` position


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``observed_body`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the cartesian position observable.






     )doc" );

    m.def( "relative_cartesian_position",
           &tom::relativePositionObservableSettings,
           py::arg( "link_ends" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

 Function for creating settings for a relative Cartesian position observable.

 Function for creating observation model settings of relative Cartesian position type observables.
 Note that this observable is typically not realized in reality, but can be very useful for verification or analysis purposes.
 This observable provides the inertial Cartesian position of the ``observed_body``, w.r.t. the ``observer`` defined by the `link_ends` input.
 The observable has size 3, and contains the :math:`x`, :math:`y` and :math:`z` position


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``observed_body`` and ``observer`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the relative Cartesian position observable.






     )doc" );

    m.def( "cartesian_velocity",
           &tom::velocityObservableSettings,
           py::arg( "link_ends" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

 Function for creating settings for a Cartesian velocity observable.

 Function for creating observation model settings of Cartesian position type observables.
 Note that this observable is typically not realized in reality, but can be very useful for verification or analysis purposes.
 This observable provides the inertial (w.r.t. global frame origin) Cartesian velocity of the ``observed_body`` defined by the `link_ends` input.
 The observable has size 3, and contains the :math:`x`, :math:`y` and :math:`z` velocity


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``observed_body`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the cartesian velocity observable.






     )doc" );

    m.def( "euler_angles_313",
           &tom::eulerAngle313ObservableSettings,
           py::arg( "link_ends" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

 Function for creating settings for a 3-1-3 Euler angle observable.

 Function for creating observation model settings of 3-1-3 Euler angle type observables, as obtained from e.g. star tracker data.
 This observable provides the orientation of the ``observed_body`` defined by the `link_ends` input.
 The observable has size 3, and contains the angles :math:`\alpha`, :math:`\beta` and :math:`\gamma` (in radians), where the rotation matrix from the
 inertial to the body-fixed frame is :math:`\mathbf{R}=\mathbf{R}_{z}(\alpha)\mathbf{R}_{x}(\beta)\mathbf{R}_{z}(\gamma)`.

 The partial derivatives of :math:`\alpha` and :math:`\gamma` w.r.t. the entries of the quaternion that defines the rotation of the ``observed_body`` are singular at :math:`\beta=0` and :math:`\beta=\pi`.
 Closer than :math:`10^{-8}` rad to these values, these partial derivatives are evaluated at :math:`10^{-8}` rad from them. The partial derivatives w.r.t. all estimated parameters that affect the rotation are computed from these. Observation time biases that act on the observation cannot be estimated.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``observed_body`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the 3-1-3 Euler angle observable.

     )doc" );

    m.def( "one_way_doppler_instantaneous",
           &tom::oneWayOpenLoopDoppler,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "transmitter_proper_time_rate_settings", std::shared_ptr< tom::DopplerProperTimeRateSettings >( ), "None" ),
           py::arg_v( "receiver_proper_time_rate_settings", std::shared_ptr< tom::DopplerProperTimeRateSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalized_with_speed_of_light" ) = false,
           R"doc(

 Function for creating settings for a one-way instantaneous Doppler observable.

 Function for creating settings for a one-way instantaneous Doppler observable for a single link definition. The associated observation model creates
 a scalar observable :math:`h_{_{\text{1-Dopp.}}}` as follows (in the unbiased case):

 .. math::
    h_{_{\text{1-Dopp.}}}=c\left(\frac{d\tau_{T}}{dt_{T}}\frac{dt_{T}}{dt_{R}}\frac{dt_{R}}{d\tau_{R}}-1\right)

 where :math:`t` and :math:`\tau` denote coordinate and proper time of the transmitter T and receiver R, respectively.
 The receiver and transmitter position and coordinate time are computed identically as described for the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`.

 The observable may be non-dimensionalized by the speed of light :math:`c` (using the ``normalized_with_speed_of_light`` input), which results in the observable being equal to the
 received and transmitted signal frequencies :math:`f_{R}/f_{T}-1`. For the observation model providing a model for the received
 frequency, use :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_doppler_instantaneous_frequency`.

 This observable represents the 'instantaneous (non-integrated)' Doppler observable, such as those obtained from open-loop observations.
 It should *not* be used for the modelling of the typical closed-loop observations used in deep space tracking (for which the
 :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_averaged` should be used).

 The coordinate time derivative :math:`\frac{dt_{T}}{dt_{R}}` is always computed when generating this observable as:

 .. math::
   \frac{dt_{T}}{dt_{R}}=


 Settings for the proper time
 rates :math:`\frac{d\tau}{dt}` can be specified by the user through the ``transmitter_proper_time_rate_settings`` and ``receiver_proper_time_rate_settings``
 arguments (inputs, see Parameters). Whenever these are left empty, the proper time rates are omitted (set to 1.0).

 The above formulation is sensitive to numerical noise, since two almost equal quantities are subtracted. To mitigate this, we expand each
 term in the above equation into a Taylor series. By setting :math:`\Delta\tau=\tau-t`, we have:

 .. math::
    \frac{d\tau}{dt}&=1+\frac{d\Delta\tau}{dt}\\
    \frac{dt}{d\tau}&\approx 1+\sum_{i=0}^{N}(-1)^i\frac{d\Delta\tau}{dt}

 and we set:

 .. math::
   F_{\tau}&=\frac{d\tau_{T}}{dt_{T}}\frac{dt_{R}}{d\tau_{R}}-1\\
           &\approx \frac{d\Delta\tau_{T}}{dt_{T}}\cdot\left(1+\sum_{i=0}^{N}(-1)^i\frac{d\Delta\tau}{dt}\right)

 Similarly, we can expand the coordinate time derivative as, setting :math:`T=t_{R}-t_{T}`:

 .. math::

    s_{T}&=-\frac{dT}{d\mathbf{r}_{T}}\cdot\left(\frac{\mathbf{v_{T}}}{c}\right)\\
    s_{R}&=\frac{dT}{d\mathbf{r}_{R}}\cdot\left(\frac{\mathbf{v_{R}}}{c}\right)\\
    \frac{1}{1+s_{T}}&\approx 1+\sum_{i=0}^{N}s_{T}

 then:

 .. math::

    F_{t}&=\frac{dt_{T}}{dt_{R}}-1\\
         &\approx -s_{R}+\left(\sum_{i=0}^{N}s_{T}\right)(1-s_{R}\\

 Using these approximations, the complete observable is then computed as:

 .. math::
   h_{_{\text{1-Dopp.}}} = F_{t}F_{\tau}+F_{t}+F_{\tau}

 At present, we have hardcoded :math:`N=3`, which should be sufficient for all conceivable solar system cases.

 Note that, when calculating the partial derivatives of the observables for estimation, only the first-order Taylor series terms are retained.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 transmitter_proper_time_rate_settings : :class:`~tudatpy.estimation.observable_models_setup.model_settings.DopplerProperTimeRateSettings`, default = None
     Settings for computing the transmitter proper time rate :math:`\frac{d\tau}{dt}`, default is none (:math:`\frac{d\tau}{dt}=1`)

 receiver_proper_time_rate_settings : :class:`~tudatpy.estimation.observable_models_setup.model_settings.DopplerProperTimeRateSettings`, default = None
     Settings for computing the receiver proper time rate :math:`\frac{d\tau}{dt}`, default is none (:math:`\frac{d\tau}{dt}=1`)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 normalized_with_speed_of_light : bool, default = false
     Option to non-dimensionalize the observable with speed of light :math:`c`

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.OneWayDopplerObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.OneWayDopplerObservationModelSettings` class defining the settings for the one-way instantaneous Doppler observable.






     )doc" );

    m.def( "two_way_doppler_instantaneous_from_one_way_links",
           py::overload_cast< const std::shared_ptr< tom::OneWayDopplerObservationModelSettings >,
                              const std::shared_ptr< tom::OneWayDopplerObservationModelSettings >,
                              const std::shared_ptr< tom::ObservationBiasSettings > >( &tom::twoWayOpenLoopDoppler ),
           py::arg( "uplink_doppler_settings" ),
           py::arg( "downlink_doppler_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

Function for creating settings for a two-way instantaneous Doppler observable.

Function for creating settings for a two-way instantaneous Doppler observable for a single link definition. The associated observation model creates
a scalar observable :math:`h_{_{\text{2-Dopp.}}}`

.. math::

   h_{_{\text{2-Dopp.}}}=c\left(\frac{d\tau_{T}}{dt_{T}}\frac{dt_{T}}{dt_{R}}\frac{dt_{R}}{d\tau_{R}}-1\right)

with the link end :math:`T` and :math:`R` denoting the transmitter and receiver of a two-way link. The observable is computed
from a concatenation of a one-way Doppler uplink observation
:math:`h_{_{\text{1-Dopp.}\uparrow}}` and a one-way Doppler downlink observation :math:`h_{_{\text{1-Dopp.}\downarrow}}` (see
:func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous`) as (with the term :math:`c` omitted in the 1-way computations):

.. math::

   h_{_{\text{2-Dopp.}}}&=c\left(\left(h_{_{\text{1-Dopp.}\uparrow}}+1\right)\left(h_{_{\text{1-Dopp.}\downarrow}}+1\right)-1\right)
                        &=c\left(h_{_{\text{1-Dopp.}\uparrow}}h_{_{\text{1-Dopp.}\downarrow}}+h_{_{\text{1-Dopp.}\uparrow}}+h_{_{\text{1-Dopp.}\downarrow}}\right)



 Parameters
 ----------
 uplink_doppler_settings : :class:`~tudatpy.estimation.observable_models_setup.model_settings.OneWayDopplerObservationModelSettings`
     Settings for uplink leg of one-way observable, created using :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous`
     with ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.

 downlink_doppler_settings : :class:`~tudatpy.estimation.observable_models_setup.model_settings.OneWayDopplerObservationModelSettings`
     Settings for downlink leg of one-way observable, created using :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous`
     with ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the full observation, default is none (unbiased observation). Note that,
     even if no bias is applied to the two-way observable, the constituent one-way observables may still be biased.

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the two-way instantaneous Doppler observable.

     )doc" );

    m.def( "two_way_doppler_instantaneous",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >&,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria >,
                              const bool >( &tom::twoWayOpenLoopDoppler ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalized_with_speed_of_light" ) = false,
           R"doc(


Function for creating settings for a two-way instantaneous Doppler observable.

Implementation as in :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_doppler_instantaneous_from_one_way_links`,
but without full control over the up- and downlink settings (specifically, no control over proper time rate settings: :math:`d\tau/dt=1` is used
for this factory function)


Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires that the
    ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used. Default is none, which will result
    in the signal being modelled as moving in a straight line with the speed of light

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

normalized_with_speed_of_light : bool, default = false
    Option to non-dimensionalize the observable with speed of light :math:`c`

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the two-way instantaneous Doppler observable.




)doc" );

    m.def( "one_way_doppler_averaged",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::oneWayClosedLoopDoppler ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

 Function for creating settings for a one-way averaged Doppler observable.

 Function for creating observation model settings for one-way averaged Doppler observables, for a single link definition. The associated observation model creates
 a scalar observable :math:`h_{_{1-\bar{\text{Dopp}}}}` as follows (in the unbiased case):

 .. math::
    h_{_{1-\bar{\text{Dopp}}}}&=c\int_{t-\Delta t/2}^{t+\Delta t/2}\frac{dt_{T}}{dt_{R}}d\bar{t}\\
                              &=\frac{h_{_{\text{1-range}}}(t_{R}=t+\Delta t/2,t_{T})-h_{_{\text{1-range}}}(t_{R}=t+\Delta t/2,t_{T})}{\Delta t}

 where, in the latter formulation (which is the one that is implemented), the observable is referenced to the receiver time. This averaged Doppler observable
 is computed as the difference of two one-way range observables (see :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`),
 with the reference time shifted by :math:`\Delta t` (in TDB time, with the time tag in the center of this interval). As such, it is sensitive to numerical errors for small :math:`\Delta t`

 The integration time :math:`\Delta t` is defined in the ancillary settings (see
 `user guide <https://docs.tudat.space/en/latest/user-guide/state-estimation/observation-simulation/creating-observations/simulating-observations.html#defining-observation-simulation-settings>`__)
 when simulating the observations (with 60 s as default).

 Note that this observation model is a simplified version of the Doppler data as generated by the DSN/ESTRACK, which is suitable for simulation
 studies

 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires that the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the one-way averaged Doppler observable.






     )doc" );

    m.def( "two_way_doppler_averaged",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >(
                   &tom::twoWayDifferencedRangeObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

 Function for creating settings for an n-way averaged Doppler observable.

 Function for creating observation model settings for n-way averaged Doppler observables, for a single link definition. The implementation is
 analogous to the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_averaged` observable. But, in the present case
 the observable is computed from the difference of two n-way range observables, with the reference time shifted by :math:`\Delta t`.

 The integration time :math:`\Delta t` is defined in the ancillary settings (see
 `user guide <https://docs.tudat.space/en/latest/user-guide/state-estimation/observation-simulation/creating-observations/simulating-observations.html#defining-observation-simulation-settings>`__)
 when simulating the observations (with 60 s as default).

 Note that this observation model is a simplified version of the Doppler data as generated by the DSN/ESTRACK, which is suitable for simulation
 studies

 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the two-way averaged Doppler observable.






     )doc" );

    m.def( "two_way_doppler_averaged_from_one_way_links",
           py::overload_cast< const std::vector< std::shared_ptr< tom::ObservationModelSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings > >( &tom::twoWayDifferencedRangeObservationSettings ),
           py::arg( "one_way_range_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           R"doc(

 Function for creating settings for an n-way averaged Doppler observable.

 Function for creating observation model settings for n-way averaged Doppler observables, for a single link definition. The implementation is
 analogous to the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_averaged` observable. But, in the present case
 the observable is computed from the difference of two n-way range observables, with the reference time shifted by :math:`\Delta t`.

 The integration time :math:`\Delta t` is defined in the ancillary settings when simulating the observations (with 60 s as default).

 Parameters
 ----------
 one_way_range_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` ]
     List of observation model settings of size two, with the first entry the one-way range settings for the uplink, and the second entry the one-way range settings for the downlink.
     Each one-way range settings object must have ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the two-way averaged Doppler observable.






     )doc" );

    m.def( "n_way_doppler_averaged",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::nWayDifferencedRangeObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

 Function for creating settings for an n-way averaged Doppler observable.

 Function for creating observation model settings for n-way averaged Doppler observables, for a single link definition. The implementation is
 analogous to the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_averaged` observable. But, in the present case
 the observable is computed from the difference of two n-way range observables, with the reference time shifted by :math:`\Delta t`.

 The integration time :math:`\Delta t` is defined in the ancillary settings when simulating the observations (with 60 s as default).


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined, as well
     as ``retransmitter``/``reflector1``, ``reflector2``, .... entries (with the number of intermediate link ends to be defined by the user).

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the n-way averaged Doppler observable.


     )doc" );

    m.def( "n_way_doppler_averaged_from_one_way_links",
           py::overload_cast< const std::vector< std::shared_ptr< tom::ObservationModelSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::nWayDifferencedRangeObservationSettings ),
           py::arg( "one_way_range_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

 Function for creating settings for an n-way averaged Doppler observable.

 Function for creating observation model settings for n-way averaged Doppler observables, for a single link definition.
 The implementation is the same as :func:`~tudatpy.estimation.observable_models_setup.model_settings.n_way_doppler_averaged`, with the difference
 that the constituent one-way range observables may have different settings.


 Parameters
 ----------
 one_way_range_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` ]
     List of observation model settings for each of the :math:`n` constituent one-way ranges of the n-way averaged range rate observable.
     Each one-way range settings object must have ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries.
     The ``LinkDefinition`` of this n-way range observable is created from this list, with the ``transmitter`` and ``retransmitter`` defined by the
     ``transmitter`` and ``receiver`` of the first entry in this list. The ``retransmitter`` (n-1) and ``receiver`` are defined by the
     ``transmitter`` and ``receiver`` of the :math:`\text{n}^{th}` entry of this list.

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the full n-way light-time calculation.

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the n-way averaged Doppler observable.




     )doc" );

    py::class_< tom::DsnDopplerQuadratureSettings, std::shared_ptr< tom::DsnDopplerQuadratureSettings > >(
            m,
            "DsnDopplerQuadratureSettings",
            R"doc(Settings for computing the change of the light time over a DSN averaged Doppler count from the link-end motion.

Create with :func:`~tudatpy.estimation.observable_models_setup.model_settings.dsn_doppler_quadrature_settings`.
)doc" );

    m.def(
            "dsn_doppler_quadrature_settings",
            []( const double maximumSubIntervalLength, const unsigned int numberOfNodes, const double maximumCountTime ) {
                return std::make_shared< tom::DsnDopplerQuadratureSettings >( maximumSubIntervalLength, numberOfNodes, maximumCountTime );
            },
            py::arg( "maximum_sub_interval_length" ) = 30.0,
            py::arg( "number_of_nodes" ) = 7,
            py::arg( "maximum_count_time" ) = 100.0,
            R"doc(

Function for creating settings to compute the change of the light time over a DSN averaged Doppler count from the link-end motion.

The :func:`~tudatpy.estimation.observable_models_setup.model_settings.dsn_n_way_doppler_averaged` observable needs the length of
the transmission interval (in TDB, then converted to UTC at the transmitter)

.. math::

   t_{T,e}-t_{T,s}=(t_{R,e}-t_{R,s})-(\tau_{e}-\tau_{s}),

with :math:`t_{R,s}` and :math:`t_{R,e}` the start and end of the count at the receiver, :math:`t_{T,s}` and :math:`t_{T,e}` the
transmission epochs of the signals received at these epochs, and :math:`\tau_{s}=t_{R,s}-t_{T,s}` and
:math:`\tau_{e}=t_{R,e}-t_{T,e}` their light times (all in TDB). By default,
:math:`\tau_{e}-\tau_{s}` is the difference of the two light times. Each of these (up to about :math:`10^{4}` s) has a rounding
error of about :math:`10^{-12}` s (in double precision for the states), which dominates the numerical noise of the observable at
short count times. With these settings, :math:`\tau_{e}-\tau_{s}` is instead computed using an algorithm that
suppresses the numerical noise. With link ends :math:`j=0` (transmitter) to :math:`N` (receiver), :math:`t_{j,T}` and
:math:`t_{j,R}` the transmission and reception times of link end :math:`j` (so :math:`t_{T}=t_{0,T}` and :math:`t_{R}=t_{N,R}`), and
subscripts :math:`s` and :math:`e` for the light-time solutions at the start and end of the count:

.. math::

   \tau=\sum_{j=0}^{N-1}\left(\frac{\rho_{j}}{c}+C_{j}\right),\qquad\rho_{j}=|\boldsymbol{\rho}_{j}|,\qquad
   \boldsymbol{\rho}_{j}=\mathbf{r}_{j+1}(t_{j+1,R})-\mathbf{r}_{j}(t_{j,T})

with :math:`\mathbf{r}_{j}` the position of link end :math:`j` and :math:`C_{j}` the light-time corrections from link end :math:`j`
to :math:`j+1`. The change of the light time over the count is then:

.. math::

   \tau_{e}-\tau_{s}=\sum_{j=0}^{N-1}\left(\frac{\Delta\rho_{j}}{c}+C_{j,e}-C_{j,s}\right)

.. math::

   \Delta\rho_{j}=\rho_{j,e}-\rho_{j,s}
   =\frac{2\,\boldsymbol{\rho}_{j,s}\cdot\Delta\boldsymbol{\rho}_{j}+|\Delta\boldsymbol{\rho}_{j}|^{2}}{|\boldsymbol{\rho}_{j,s}+\Delta\boldsymbol{\rho}_{j}|+\rho_{j,s}}

where :math:`\boldsymbol{\rho}_{j,s}` and :math:`C_{j,e}-C_{j,s}` are taken from the two light-time solutions, and:

.. math::

   \Delta\boldsymbol{\rho}_{j}=\boldsymbol{\rho}_{j,e}-\boldsymbol{\rho}_{j,s}=\Delta\mathbf{r}_{j+1,R}-\Delta\mathbf{r}_{j,T}

The terms :math:`\Delta\mathbf{r}_{j,X}` (:math:`X\in\{T,R\}`) are the displacements of link end :math:`j` between its
transmission (:math:`X=T`) or reception (:math:`X=R`) times in the solutions at the start and end of the count. Each is split into
the displacement of the center of mass of the link end's body and the change of the link end's position w.r.t. that center of
mass. The latter is small and is differenced directly; the former is computed by numerical quadrature of the body's velocity,
instead of as the difference of two (large) positions, which suppresses the rounding error:

.. math::

   \Delta\mathbf{r}_{j,X}=\mathbf{r}_{j}(t_{j,X,e})-\mathbf{r}_{j}(t_{j,X,s})
   =\int_{t_{j,X,s}}^{t_{j,X,e}}\mathbf{v}_{B_{j}}(t)\,dt+\mathbf{p}_{j}(t_{j,X,e})-\mathbf{p}_{j}(t_{j,X,s})

with :math:`\mathbf{v}_{B_{j}}` the velocity of the center of mass of the body of link end :math:`j`, and :math:`\mathbf{p}_{j}` the
position of its reference point (ground station or antenna) w.r.t. that center of mass. Each integral is computed by first
splitting it up into :math:`M` equal sub-intervals of length :math:`h`, and then using Gauss-Legendre quadrature on each
sub-interval to compute the total integral:

.. math::

   M=\left\lceil\frac{t_{j,X,e}-t_{j,X,s}}{h_{\max}}\right\rceil,\qquad h=\frac{t_{j,X,e}-t_{j,X,s}}{M}

with :math:`h_{\max}` = ``maximum_sub_interval_length``, and ``number_of_nodes`` nodes per sub-interval. The velocity
:math:`\mathbf{v}_{B_{j}}` must be consistent with the position of the body (its time derivative); this is not checked.

Parameters
----------
maximum_sub_interval_length : float, default = 30.0
    Maximum length (in seconds) of the equal sub-intervals into which the integration interval of each link end is split.

number_of_nodes : int, default = 7
    Number of Gauss-Legendre nodes per sub-interval.

maximum_count_time : float, default = 100.0
    Doppler count time (in seconds) below which the quadrature is used; for longer counts the two light times are differenced.

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.model_settings.DsnDopplerQuadratureSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.DsnDopplerQuadratureSettings` class,
    to be passed as the ``dsn_doppler_quadrature_settings`` input of
    :func:`~tudatpy.estimation.observable_models_setup.model_settings.dsn_n_way_doppler_averaged`.

)doc" );

    m.def( "dsn_n_way_doppler_averaged",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria >,
                              const bool,
                              const std::shared_ptr< tom::DsnDopplerQuadratureSettings > >(
                   &tom::dsnNWayAveragedDopplerObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "subtract_doppler_signature" ) = true,
           py::arg_v( "dsn_doppler_quadrature_settings", std::shared_ptr< tom::DsnDopplerQuadratureSettings >( ), "None" ),
           R"doc(

Function for creating settings for a two- or three-way Doppler observation model, as generated by DSN/ESTRACK.

Function for creating settings for a two- or three-way Doppler observation model, as generated by DSN/ESTRACK. This
model is used for processing of real radio tracking data, for instance from `ODF/TRK-2-18 <https://pds-geosciences.wustl.edu/radiosciencedocs/urn-nasa-pds-radiosci_documentation/DSN_TRK-2-18/dsn_trk-2-18.2008-02-29.pdf>`__,
`TNF/TRK-2-34 <https://pds-geosciences.wustl.edu/radiosciencedocs/urn-nasa-pds-radiosci_documentation/dsn_trk-2-34/>`__ or
`IFMS <https://archives.esac.esa.int/psa/ftp/MARS-EXPRESS/MRS/MEX-M-MRS-1-2-3-PRM-0131-V1.0/DOCUMENT/ESA_DOC/IFMS_OCCFTP_10_3_1.PDF>`__ files.
It requires a frequency calculator to be set for the transmitter.

The Doppler observable at time tag :math:`t_{R}` (in TDB) is computed as follows, based on :cite:p:`moyer2005`:

* First the time tag is computed from TDB to UTC (denoted here :math:`\bar{t}_{R}`).
* The receiver start time :math:`\bar{t}_{R,s}` and end time :math:`\bar{t}_{R,e}` (in UTC) of the observation are then computed as :math:`\bar{t}_{R,s}=\bar{t}_{R}-\Delta t/2` and :math:`\bar{t}_{R,e}=\bar{t}_{R}+\Delta t/2`.
* These times are then converted back to TDB times :math:`t_{R,s}` and :math:`t_{R,e}`.
* The two-way light time from the receiver :math:`R` to the transmitter :math:`T` is then computed, for both :math:`t_{R,s}` and :math:`t_{R,e}` as reception times, to obtain the associated signal transmission times (in TDB) :math:`t_{T,s}` and :math:`t_{T,e}`. Note that, if frequency-dependent light-time corrections (such as ionosphere) are used, the transmission frequency :math:`f_{T}` is evaluated using the transmission epoch from the first iteration of the light-time solution (this incurs a very minor error on the frequencies used in the light-time solution).
* These transmission times are converted to UTC to obtain :math:`\bar{t}_{T,s}` and :math:`\bar{t}_{T,e}`.
* The transmitter frequency integral is then computed from the following:

.. math::

   F = \int_{\bar{t}_{T,s}}^{\bar{t}_{T,e}} f_{T}(t)\, dt

* The final observable :math:`h` is then computed from:

.. math::

   h = M_{2_{R}}f_{\text{ref}} \pm \frac{M_{2}}{\Delta t} F

where the sign is defined by the ``subtract_doppler_signature`` input (negative if ``true``; positive if ``false``).

Computing this observable requires the following ancillary settings to be set:

* ``doppler_integration_time``: Defines the observable integration time at the receiver (in UTC seconds).
* ``doppler_reference_frequency``: The Doppler reference frequency :math:`f_{\text{ref}}`. If not used, must be set to 0.
* ``frequency_bands``: The frequency band for the up- and downlink, used to compute the turnaround ratio :math:`M_{2}` on the spacecraft.
* ``reception_reference_frequency_band``: The receiver reference frequency band used to compute :math:`M_{2_{R}}`.

Typically, these quantities are loaded automatically from the tracking data files.

Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires the
    ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used. Default is none, which will result
    in the signal being modelled as moving in a straight line with the speed of light

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

subtract_doppler_signature : bool, default = true
    Boolean defining if scaled frequency integral is to be subtracted or added (see formulation above)

dsn_doppler_quadrature_settings : :class:`~tudatpy.estimation.observable_models_setup.model_settings.DsnDopplerQuadratureSettings`, default = None
    If given, :math:`\bar{t}_{T,e}-\bar{t}_{T,s}` is computed using quadrature of the link end body velocities (instead of from
    the difference of the two light times) which reduces the rounding noise at short count times (see
    :func:`~tudatpy.estimation.observable_models_setup.model_settings.dsn_doppler_quadrature_settings` for details). If None
    (default), the two light times are differenced.

Returns
-------
ObservationModelSettings
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived class defining the settings for doppler observable.

)doc" );

    m.def( "two_way_doppler_instantaneous_frequency",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >&,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >(
                   &tom::dopplerMeasuredFrequencyObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(

Function for creating settings for a two-way instantaneous Doppler frequency observable.

Implementation as in :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_doppler_instantaneous`, but
with the observable in Hz rather than m/s. It requires a frequency calculator to be set for the transmitter.

Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires that the
    ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used. Default is none, which will result
    in the signal being modelled as moving in a straight line with the speed of light

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the two-way instantaneous Doppler frequency observable.



)doc" );

    m.def( "dsn_n_way_range",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::dsnNWayRangeObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(
Function for creating settings for a two-way range observation model, as generated by DSN/ESTRACK.

Function for creating settings for a two-way range observation model, as generated by DSN/ESTRACK. This
model is used for processing of real radio tracking data, for instance from `ODF/TRK-2-18 <https://pds-geosciences.wustl.edu/radiosciencedocs/urn-nasa-pds-radiosci_documentation/DSN_TRK-2-18/dsn_trk-2-18.2008-02-29.pdf>`__,
`TNF/TRK-2-34 <https://pds-geosciences.wustl.edu/radiosciencedocs/urn-nasa-pds-radiosci_documentation/dsn_trk-2-34/>`__ or
`IFMS <https://archives.esac.esa.int/psa/ftp/MARS-EXPRESS/MRS/MEX-M-MRS-1-2-3-PRM-0131-V1.0/DOCUMENT/ESA_DOC/IFMS_OCCFTP_10_3_1.PDF>`__ files.
It requires a frequency calculator to be set for the transmitter.

The range observable at time tag :math:`t_{R}` (in TDB) is computed as follows, based on :cite:p:`moyer2005`:

* First the time tag is computed from TDB to UTC (denoted here :math:`\bar{t}_{R}`).
* The two-way light time from the receiver :math:`R` to the transmitter :math:`T` is then computed to obtain :math:`t_{T}`. Note that, if frequency-dependent light-time corrections (such as ionosphere) are used, the transmission frequency :math:`f_{T}` is evaluated using the transmission epoch from the first iteration of the light-time solution (this incurs a very minor error on the frequencies used in the light-time solution).
* This transmission time is converted to UTC to obtain :math:`\bar{t}_{T}`.
* The transmitter frequency integral is then computed from the following, with :math:`K` a conversion factor that depends on the up- and downlink frequency (1/2 for S up and X down; :math:`221/(2\cdot 749)` for X up and X down; :math:`221/(3599 \cdot 2.0)` for X up and Ka down).:

.. math::

   F = K \int_{\bar{t}_{T}}^{\bar{t}_{R}} f_{T}(t)\, dt



* The final observable :math:`h` is then computed from, where :math:`n` is the lowest ranging component (defined in the ancillary settings, see below).

.. math::

   h = \mod\left(F, 2^{n+6}\right)

This observable gives the range in "range units" (RU), modulo the factor :math:`2^{n+6}`. The conversion factor from
range units to meters depends on the transmitted frequency and can therefore not (if the signal is ramped) be computed
a priori. The conversion factor is equal to:

.. math::

  \frac{c}{K \cdot f_{T}(\bar{t}_{T})}

Computing this observable requires the following ancillary settings to be set:

* ``sequential_range_lowest_ranging_component`` — The lowest sequential ranging component.
* ``frequency_bands`` — The frequency band for the up- and downlink, used to compute the turnaround ratio :math:`M_{2}` on the spacecraft.

Typically, these quantities are loaded automatically from the tracking data files.


Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires the
    ``transmitter``, ``retransmitter`` (or ``reflector1``) and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used. Default is none, which will result
    in the signal being modelled as moving in a straight line with the speed of light

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` derived class defining the settings for this range observable.

)doc" );

    m.def(
            "differenced_time_of_arrival",
            []( const tom::LinkDefinition& link_ends,
                const tba::TimeScales time_difference_time_scale = tba::tdb_scale,
                const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >& light_time_correction_settings =
                        std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
                const std::shared_ptr< tom::ObservationBiasSettings > bias_settings = nullptr,
                const std::shared_ptr< tom::LightTimeConvergenceCriteria > light_time_convergence_settings =
                        tom::lightTimeConvergenceCriteria( ) ) {
                return tom::differencedTimeOfArrivalObservationSettings( link_ends,
                                                                         light_time_correction_settings,
                                                                         time_difference_time_scale,
                                                                         bias_settings,
                                                                         light_time_convergence_settings );
            },
            py::arg( "link_ends" ),
            py::arg( "time_difference_time_scale" ) = tba::tdb_scale,
            py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
            py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
            py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
            R"doc(

 Function for creating settings for a time difference of arrival observation model

 Function for creating settings for a time difference of arrival observation model, computed from the time difference :math:`\Delta t`
 at which the same transmitted signal is received by two different link ends. For a signal transmitted at :math:`t_{T}` and received by two
 receivers at :math:`t_{R,1}` and :math:`t_{R,2}`, respectively, the observable :math:`h` is computed from:

 .. math::

    h = t_{R,1} - t_{R,2}

 From the reference link (typically :math:`t_{R,1}`), the times at the other two link ends are computed as described for the
 :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_range`. Using :math:`t_{R,1}` as reference, the time
 :math:`t_{T}` is computed from which :math:`t_{R,2}` is subsequently calculated, combining two light-time calculations (one from
 receiver to transmitter, and one from transmitter to receiver2).

 While the observation model performs all operations in TDB scale (including the time tag of the observation), the model
 can convert :math:`t_{R,1}` and :math:`t_{R,2}` to a different time scale (typically UTC) to compute :math:`h` by using the ``time_difference_time_scale`` input.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter``, ``receiver`` and ``receiver2`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 time_difference_time_scale : :class:`~tudatpy.astro.time_representation.TimeScales`, default = ``tdb_scale``
     Time scale in which the epochs :math:`t_{R,1}` and :math:`t_{R,2}` are expressed before differencing to compute the observation


 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used. Default is none, which will result
     in the signal being modelled as moving in a straight line with the speed of light

 bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation, default is none (unbiased observation)

 light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time

 Returns
 -------
 :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the differenced time of arrival model.


)doc" );

    m.def(
            "differenced_frequency_of_arrival",
            []( const tom::LinkDefinition& link_ends,
                const tba::TimeScales time_difference_time_scale = tba::tdb_scale,
                const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >& light_time_correction_settings =
                        std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
                const std::shared_ptr< tom::ObservationBiasSettings > bias_settings = nullptr,
                const std::shared_ptr< tom::LightTimeConvergenceCriteria > light_time_convergence_settings =
                        tom::lightTimeConvergenceCriteria( ) ) {
                return tom::differencedFrequencyOfArrivalObservationSettings( link_ends,
                                                                              light_time_correction_settings,
                                                                              time_difference_time_scale,
                                                                              bias_settings,
                                                                              light_time_convergence_settings );
            },
            py::arg( "link_ends" ),
            py::arg( "time_difference_time_scale" ) = tba::tdb_scale,
            py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
            py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
            py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
            R"doc(

 Function for creating settings for a differenced frequency of arrival observation model.

 Function for creating settings for a differenced frequency of arrival (FDOA) observation model. This observable
 is computed from the difference in the received frequency at two different receivers from the same transmitted signal.

 Parameters
 ----------
 link_ends : LinkDefinition
     Set of link ends that define the geometry of the observation. This observable requires the
     ``transmitter``, ``receiver`` and ``receiver2`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

 light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
     List of corrections for the light-time that are to be used.

 time_difference_time_scale : TimeScales, default = tdb_scale
     Time scale in which the differencing is performed.

 bias_settings : :class:`ObservationBiasSettings`, default = None
     Settings for the observation bias that is to be used for the observation.

 light_time_convergence_settings : :class:`LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
     Settings for convergence of the light-time.

 Returns
 -------
 :class:`ObservationModelSettings`
     Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the differenced frequency of arrival model.


)doc" );

    m.def( "doppler_measured_frequency",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >&,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >(
                   &tom::dopplerMeasuredFrequencyObservationSettings ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(
           Function for creating settings for a Doppler measured frequency observable.

              Function for creating observation model settings for Doppler measured frequency observables, for a single link definition. The implementation is
              analogous to the :func:`~tudatpy.estimation.observable_models_setup.model_settings.two_way_doppler_instantaneous` observable, but returns the measured frequency in Hz rather than a dimensionless Doppler factor. It requires a frequency calculator to be set for the transmitter.

              Parameters
              ----------
              link_ends : LinkDefinition
                  Definition of the transmitter and receiver (and any intermediate) link ends for which the observable is to be created.
              light_time_correction_settings : list[LightTimeCorrectionSettings], optional
                  Settings for relativistic and other light-time corrections to be applied to the signal propagation.
              bias_settings : ObservationBiasSettings or None, optional
                  Settings defining any systematic observation biases to be applied to the observable.
              light_time_convergence_settings : LightTimeConvergenceCriteria, default = light_time_convergence_settings()
                  Settings that define the convergence criteria for the iterative light-time solution.

              Returns
              -------
              ObservationModelSettings
                  Settings object that can be used to create a Doppler measured frequency observation model for the specified link.
           )doc" );

    m.def(
            "one_way_doppler_measured_frequency",
            []( const tom::LinkDefinition& link_ends,
                const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >& light_time_correction_settings,
                const std::shared_ptr< tom::ObservationBiasSettings > bias_settings,
                const std::shared_ptr< tom::LightTimeConvergenceCriteria > light_time_convergence_settings ) {
                return tom::oneWayDopplerMeasuredFrequencySettings(
                        link_ends, light_time_correction_settings, tba::tdb_scale, bias_settings, light_time_convergence_settings );
            },
            py::arg( "link_ends" ),
            py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
            py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
            py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
            R"doc(
           Function for creating settings for a one-way Doppler measured frequency observable.

           Function for creating observation model settings for one-way Doppler measured frequency observables, for a single link definition. The implementation is
           analogous to the :func:`~tudatpy.estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous` observable, but returns the measured frequency in Hz rather than Doppler factor. It requires a frequency calculator to be set for the transmitter.

           Parameters
           ----------
           link_ends : LinkDefinition
               Set of link ends that define the geometry of the observation. This observable requires the
               ``transmitter`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.
           light_time_correction_settings : list[LightTimeCorrectionSettings], default = list()
               List of corrections for the light-time that are to be used. Default is none, which will result
               in the signal being modelled as moving in a straight line with the speed of light.
           bias_settings : ObservationBiasSettings, default = None
               Settings for the observation bias that is to be used for the observation, default is none (unbiased observation).
           light_time_convergence_settings : LightTimeConvergenceCriteria, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
               Settings for convergence of the light-time.

           Returns
           -------
           ObservationModelSettings
               Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the one-way Doppler measured frequency observable.
           )doc" );

    m.def( "position_angle",
           &tom::positionAngleSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg( "bias_settings" ) = nullptr,
           py::arg( "light_time_convergence_settings" ) = std::make_shared< tom::LightTimeConvergenceCriteria >( ),
           R"doc(

Function for creating settings for a position angle observable.

Function for creating observation model settings of position angle type observables. This observable is the position angle
:math:`\theta` of the second transmitter w.r.t. the first transmitter, as observed by the receiver, and is identical to the first
entry of the :func:`~tudatpy.estimation.observable_models_setup.model_settings.position_angle_and_separation` observable (where the model is described in detail).
The north pole that is used to define the position angle, and the use of stellar aberration, are defined by
the ancillary settings of the observations (see :func:`~tudatpy.estimation.observations_setup.ancillary_settings.position_angle_ancillary_settings`).

Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires the
    ``transmitter``, ``transmitter2`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used.

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation.

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the position angle observable.

)doc" );

    m.def( "separation_distance",
           &tom::separationSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg( "bias_settings" ) = nullptr,
           py::arg( "light_time_convergence_settings" ) = std::make_shared< tom::LightTimeConvergenceCriteria >( ),
           R"doc(

Function for creating settings for an angular separation observable.

Function for creating observation model settings of angular separation type observables. This observable is the angle
:math:`\rho` between the directions from the receiver to the two transmitters, and is identical to the second entry of the
:func:`~tudatpy.estimation.observable_models_setup.model_settings.position_angle_and_separation` observable (where the model is described in detail).
The use of stellar aberration is defined by the ancillary settings of the observations (see
:func:`~tudatpy.estimation.observations_setup.ancillary_settings.position_angle_ancillary_settings`).

Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires the
    ``transmitter``, ``transmitter2`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used.

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation.

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the angular separation observable.

)doc" );

    m.def( "position_angle_and_separation",
           &tom::positionAngleAndSeparationSettings,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg( "bias_settings" ) = nullptr,
           py::arg( "light_time_convergence_settings" ) = std::make_shared< tom::LightTimeConvergenceCriteria >( ),
           R"doc(

Function for creating settings for a combined position angle and angular separation observable.

Function for creating observation model settings of combined position angle and angular separation type observables. This
observable consists of the position angle :math:`\theta` of the second transmitter (``transmitter2``) w.r.t. the first transmitter
(``transmitter``), and the angular separation :math:`\rho` between the two, as observed by the receiver. Each of the two
transmitters has its own light-time solution (including any light-time corrections) to the receiver, which results in emission
times :math:`t_{1}` and :math:`t_{2}` for a reception time :math:`t_{R}`. The directions from the receiver to the
transmitters are then:

.. math::

    \mathbf{u}_{i} = \frac{\mathbf{r}_{i}(t_{i})-\mathbf{r}_{R}(t_{R})}{||\mathbf{r}_{i}(t_{i})-\mathbf{r}_{R}(t_{R})||}, \qquad i=1,2

If stellar aberration is selected in the ancillary settings, these directions are corrected for (classical) stellar aberration
:cite:p:`urban2013`, using the velocity :math:`\mathbf{v}_{R}` of the receiver at :math:`t_{R}`, with
:math:`\boldsymbol{\beta}_{R}=\mathbf{v}_{R}/c`:

.. math::

    a_{i} &= -\mathbf{u}_{i}\cdot\boldsymbol{\beta}_{R}+\sqrt{1-||\boldsymbol{\beta}_{R}||^{2}+(\mathbf{u}_{i}\cdot\boldsymbol{\beta}_{R})^{2}}\\
    \mathbf{u}_{i} &\rightarrow a_{i}\mathbf{u}_{i}+\boldsymbol{\beta}_{R}

Light deflection and atmospheric refraction are not included.

With :math:`\mathbf{n}` the unit vector along the north pole (by default the ICRF/J2000 pole), expressed in the same frame as
the states, the east and north directions at the first transmitter are:

.. math::

    \mathbf{e} &= \frac{\mathbf{n}\times\mathbf{u}_{1}}{||\mathbf{n}\times\mathbf{u}_{1}||}\\
    \mathbf{m} &= \mathbf{u}_{1}\times\mathbf{e}

and the observable is computed as follows (in the unbiased case):

.. math::

    \theta &= \operatorname{atan2}(\mathbf{u}_{2}\cdot\mathbf{e},\mathbf{u}_{2}\cdot\mathbf{m})\\
    \rho &= \operatorname{atan2}(||\mathbf{u}_{1}\times\mathbf{u}_{2}||,\mathbf{u}_{1}\cdot\mathbf{u}_{2})

The position angle is measured from north through east, in the range :math:`[-\pi,\pi]`, and the separation is in the range
:math:`[0,\pi]` (both in radians).

The north pole, and the use of stellar aberration, are not part of the observation model settings, but are defined by the
ancillary settings of each set of observations (see
:func:`~tudatpy.estimation.observations_setup.ancillary_settings.position_angle_ancillary_settings`). If no such settings are
defined, the ICRF/J2000 north pole is used, without stellar aberration.

Parameters
----------
link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
    Set of link ends that define the geometry of the observation. This observable requires the
    ``transmitter``, ``transmitter2`` and ``receiver`` :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType` entries to be defined.

light_time_correction_settings : List[ :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeCorrectionSettings` ], default = list()
    List of corrections for the light-time that are to be used.

bias_settings : :class:`~tudatpy.estimation.observable_models_setup.biases.ObservationBiasSettings`, default = None
    Settings for the observation bias that is to be used for the observation.

light_time_convergence_settings : :class:`~tudatpy.estimation.observable_models_setup.light_time_corrections.LightTimeConvergenceCriteria`, default = :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.light_time_convergence_settings`
    Settings for convergence of the light-time

Returns
-------
:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`
    Instance of the :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings` class defining the settings for the combined position angle and angular separation observable.

)doc" );

    m.def( "get_observable_size",
           &tom::getObservableSize,
           py::arg( "observable_type" ),
           R"doc(
 Function to get the size of an observable of a given type.

 Parameters
 ----------
 observable_type : tudatpy.estimation.observable_models_setup.model_settings.ObservableType
     The type of the observable.

 Returns
 -------
 int
     The size of the observable (e.g., 1 for one_way_range, 2 for angular_position).
 )doc" );

    //////////////////////////////////////////// DEPRECATED
    ///////////////////////////////////////////////

    m.def( "one_way_open_loop_doppler",
           &tom::oneWayOpenLoopDoppler,
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "transmitter_proper_time_rate_settings", std::shared_ptr< tom::DopplerProperTimeRateSettings >( ), "None" ),
           py::arg_v( "receiver_proper_time_rate_settings", std::shared_ptr< tom::DopplerProperTimeRateSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalized_with_speed_of_light" ) = false,
           R"doc(
Deprecated one-way open-loop Doppler settings factory.

Parameters
----------
link_ends : links.LinkDefinition
    Link ends defining the observation geometry.
light_time_correction_settings : list[LightTimeCorrectionSettings], default = list()
    Light-time corrections applied to the signal.
bias_settings : ObservationBiasSettings, default = None
    Observation bias settings.
transmitter_proper_time_rate_settings : DopplerProperTimeRateSettings, default = None
    Proper-time-rate settings at the transmitter.
receiver_proper_time_rate_settings : DopplerProperTimeRateSettings, default = None
    Proper-time-rate settings at the receiver.
light_time_convergence_settings : LightTimeConvergenceCriteria, default = light_time_convergence_settings()
    Settings defining convergence of the iterative light-time solution.
normalized_with_speed_of_light : bool, default = False
    Whether the result is normalized by the speed of light.
)doc" );

    m.def( "two_way_open_loop_doppler_from_one_way_links",
           py::overload_cast< const std::shared_ptr< tom::OneWayDopplerObservationModelSettings >,
                              const std::shared_ptr< tom::OneWayDopplerObservationModelSettings >,
                              const std::shared_ptr< tom::ObservationBiasSettings > >( &tom::twoWayOpenLoopDoppler ),
           py::arg( "uplink_doppler_settings" ),
           py::arg( "downlink_doppler_settings" ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ) );

    m.def( "two_way_open_loop_doppler",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >&,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria >,
                              const bool >( &tom::twoWayOpenLoopDoppler ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           py::arg( "normalized_with_speed_of_light" ) = false,
           R"doc(
Deprecated two-way open-loop Doppler settings factory.

Parameters
----------
link_ends : links.LinkDefinition
    Link ends defining the observation geometry.
light_time_correction_settings : list[LightTimeCorrectionSettings], default = list()
    Light-time corrections applied to the signal.
bias_settings : ObservationBiasSettings, default = None
    Observation bias settings.
light_time_convergence_settings : LightTimeConvergenceCriteria, default = light_time_convergence_settings()
    Settings defining convergence of the iterative light-time solution.
normalized_with_speed_of_light : bool, default = False
    Whether the result is normalized by the speed of light.
)doc" );

    m.def( "one_way_closed_loop_doppler",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::oneWayClosedLoopDoppler ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(
Deprecated one-way closed-loop Doppler settings factory.

Parameters
----------
link_ends : links.LinkDefinition
    Link ends defining the observation geometry.
light_time_correction_settings : list[LightTimeCorrectionSettings], default = list()
    Light-time corrections applied to the signal.
bias_settings : ObservationBiasSettings, default = None
    Observation bias settings.
light_time_convergence_settings : LightTimeConvergenceCriteria, default = light_time_convergence_settings()
    Settings defining convergence of the iterative light-time solution.
)doc" );

    m.def( "one_way_closed_loop_doppler",
           py::overload_cast< const tom::LinkDefinition&,
                              const std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >,
                              const std::shared_ptr< tom::ObservationBiasSettings >,
                              const std::shared_ptr< tom::LightTimeConvergenceCriteria > >( &tom::oneWayClosedLoopDoppler ),
           py::arg( "link_ends" ),
           py::arg( "light_time_correction_settings" ) = std::vector< std::shared_ptr< tom::LightTimeCorrectionSettings > >( ),
           py::arg_v( "bias_settings", std::shared_ptr< tom::ObservationBiasSettings >( ), "None" ),
           py::arg_v( "light_time_convergence_settings", tom::lightTimeConvergenceCriteria( ), "..." ),
           R"doc(
Deprecated one-way closed-loop Doppler settings factory.

Parameters
----------
link_ends : links.LinkDefinition
    Link ends defining the observation geometry.
light_time_correction_settings : list[LightTimeCorrectionSettings], default = list()
    Light-time corrections applied to the signal.
bias_settings : ObservationBiasSettings, default = None
    Observation bias settings.
light_time_convergence_settings : LightTimeConvergenceCriteria, default = light_time_convergence_settings()
    Settings defining convergence of the iterative light-time solution.
)doc" );
}

}  // namespace model_settings
}  // namespace observable_models_setup
}  // namespace estimation
}  // namespace tudatpy
