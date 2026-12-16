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
#include "expose_observations_simulation_settings_bindings.h"

#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudat/simulation/estimation_setup/createObservationModelSettings.h"
#include "tudat/simulation/estimation_setup/observationSimulationSettings.h"

namespace tss = tudat::simulation_setup;
namespace tom = tudat::observation_models;

namespace tudatpy
{
namespace estimation
{
namespace observations_setup
{
namespace observations_simulation_settings
{

void expose_observation_simulation_settings_core_bindings( py::module& m )
{
    py::class_< tss::ObservationSimulationSettings< TIME_TYPE >, std::shared_ptr< tss::ObservationSimulationSettings< TIME_TYPE > > >(
            m,
            "ObservationSimulationSettings",
            R"doc(
         Base class for defining settings for simulated observations.
      )doc" )
            .def_property( "viability_settings_list",
                           &tss::ObservationSimulationSettings< TIME_TYPE >::getViabilitySettingsList,
                           &tss::ObservationSimulationSettings< TIME_TYPE >::setViabilitySettingsList,
                           R"doc(
         viability_settings_list : List[ ObservationViabilitySettings ], default = [ ]) -
         Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.
      )doc" )
            .def_property( "noise_function",
                           &tss::ObservationSimulationSettings< TIME_TYPE >::getObservationNoiseFunction,
                           py::overload_cast< const std::function< double( const double ) >& >(
                                   &tss::ObservationSimulationSettings< TIME_TYPE >::setObservationNoiseFunction ),
                           R"doc(
         noise_function : callable[ [float], numpy.ndarray[numpy.float64[m, 1]] ], default = None -
         Function providing the observation noise as a function of observation time (can be constant or time-dependent), default is None.
      )doc" )
            .def_property( "ancillary_settings",
                           &tss::ObservationSimulationSettings< TIME_TYPE >::getAncillarySettings,
                           &tss::ObservationSimulationSettings< TIME_TYPE >::setAncillarySettings,
                           R"doc(

         Observable-specific ancillary data used when simulating the observations.

         :type: ObservationAncillarySimulationSettings

      )doc" )
            .def_property_readonly( "dependent_variable_bookkeeping",
                                    &tss::ObservationSimulationSettings< TIME_TYPE >::getObservationDependentVariableBookkeeping,
                                    R"doc(

         **read-only**

         Bookkeeping that maps observation dependent variables to their saved vector entries.

         :type: ObservationDependentVariableBookkeeping

      )doc" )
            .def_property( "dependent_variable_settings_list",
                           &tss::ObservationSimulationSettings< TIME_TYPE >::getDependentVariableSettings,
                           &tss::ObservationSimulationSettings< TIME_TYPE >::setDependentVariableSettings,
                           R"doc(

         Settings for dependent variables to save during observation simulation.

         :type: list[ObservationDependentVariableSettings]

      )doc" )
            .def( "add_dependent_variables",
                  &tss::ObservationSimulationSettings< TIME_TYPE >::addDependentVariableSettings,
                  R"doc(

         Append the supplied observation dependent variable settings to the variables saved during simulation.

         Parameters
         ----------
         dependent_variable_settings : list[ObservationDependentVariableSettings]
             Dependent-variable settings to append to the simulation settings.

      )doc" )
            .def( "clear_dependent_variables",
                  &tss::ObservationSimulationSettings< TIME_TYPE >::clearDependentVariableSettings,
                  R"doc(

         Remove all observation dependent variables currently configured for this simulation.

      )doc" );
    //            .def_property("observable_type",
    //                         &tss::ObservationSimulationSettings<double>::getObservableType,
    //                         &tss::ObservationSimulationSettings<double>::setObservableType,
    //                         get_docstring("ObservationSimulationSettings.observable_type").c_str()
    //                         )
    //            .def_property_readonly("link_ends",
    //                         &tss::ObservationSimulationSettings<double>::getLinkEnds,
    //                         get_docstring("ObservationSimulationSettings.link_ends").c_str()
    //                         );

    py::class_< tss::TabulatedObservationSimulationSettings< TIME_TYPE >,
                std::shared_ptr< tss::TabulatedObservationSimulationSettings< TIME_TYPE > >,
                tss::ObservationSimulationSettings< TIME_TYPE > >( m,
                                                                   "TabulatedObservationSimulationSettings",
                                                                   R"doc(

         Class for defining settings for simulating observations at a predefined set of times.

         Class for defining settings for simulating observations at a predefined set of times.
         This type defines predefined time epochs at which applicable observations are to be simulated, stored in a rigid, "tabulated" form.
         Some observation times may be discarded due to the use of viability settings.
         Instances of this class are typically created via the :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings`
         and :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings_list` functions.

         Associated base class: :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservationModelSettings`

         Examples
         --------
         .. code-block:: python

             # Code snippet to show the creation of a TabulatedObservationSimulationSettings object
             import numpy as np
             from tudatpy.astro.time_representation import DateTime
             from tudatpy.estimation.observable_models_setup import links, model_settings
             from tudatpy.estimation.observations_setup import observations_simulation_settings

             # Set simulation start and end epochs
             simulation_start_epoch = DateTime(2000, 1, 1).epoch()
             simulation_end_epoch   = DateTime(2000, 1, 4).epoch()

             # Define the uplink link ends for one-way observable
             link_ends = dict()
             link_ends[links.transmitter] = links.body_origin_link_end_id("Earth")
             link_ends[links.receiver] = links.body_origin_link_end_id("Delfi-C3")

             # Create LinkDefinition Object and set observation settings for each link/observable
             link_definition = links.LinkDefinition(link_ends)
             observation_settings_list = [model_settings.one_way_doppler_instantaneous(link_definition)]

             # Define observation simulation times (separated by steps of 1 minute)
             observation_times = np.arange(simulation_start_epoch, simulation_end_epoch, 60.0)

             # Create TabulatedObservationSimulationSettings object
             tabulated_observation_simulation_settings = observations_simulation_settings.tabulated_simulation_settings(
                 model_settings.one_way_instantaneous_doppler_type,
                 link_definition,
                 observation_times
             )

             # Show that this is indeed a TabulatedObservationSimulationSettings object
             print(tabulated_observation_simulation_settings)



      )doc" )
            .def_property( "simulation_times",
                           &tss::TabulatedObservationSimulationSettings< TIME_TYPE >::getSimulationTimes,
                           &tss::TabulatedObservationSimulationSettings< TIME_TYPE >::setSimulationTimes,
                           R"doc(

         Requested simulation epochs, in seconds since J2000, associated with the reference link end.

         :type: list[Time]

      )doc" );

    m.def( "tabulated_simulation_settings",
           &tss::tabulatedObservationSimulationSettings< TIME_TYPE >,
           py::arg( "observable_type" ),
           py::arg( "link_ends" ),
           py::arg( "simulation_times" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           py::arg_v( "noise_function", std::function< Eigen::VectorXd( const double ) >( ), "None" ),
           py::arg_v( "ancillary_settings", std::shared_ptr< tom::ObservationAncillarySimulationSettings >( ), "None" ),
           R"doc(

 Function for creating settings object for observation simulation, using a predefined list of observation times.

 Function for creating single simulation settings object, using a predefined list of observation times.
 The list of resulting observations may be reduced compared to the ``simulation_times`` should be provided here, as
 only observations that meet the viability settings are retained during observation simulation (these may be
 provide directly here through the ``viability_settings`` input, or added later to the resulting settings object).


 Parameters
 ----------
 observable_type : :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservableType`
     Observable type of which observations are to be simulated.
 link_ends : LinkDefinition
     Link ends for which observations are to be simulated.
 simulation_times : List[:class:`~tudatpy.astro.time_representation.Time`]
     List of times at which to perform the observation simulation.
 reference_link_end_type : :class:`LinkEndType`, default = :class:`LinkEndType.receiver`
     Defines the link end (via the :class:`LinkEndType`) which is used as a reference time for the observation.
 viability_settings : List[ :class:`ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.

 noise_function : callable[ [:class:`~tudatpy.astro.time_representation.Time`], numpy.ndarray[numpy.float64[m, 1]] ], default = None
     Function providing the observation noise factors as a function of observation time.
 Returns
 -------
 :class:`TabulatedObservationSimulationSettings`
     Instance of the :class:`~tudatpy.estimation.observations_setup.observations_simulation_settings.ObservationSimulationSettings` derived :class:`~tudatpy.estimation.observations_setup.observations_simulation_settings.TabulatedObservationSimulationSettings` class.






     )doc" );

    m.def( "tabulated_simulation_settings_list",
           &tss::createTabulatedObservationSimulationSettingsList< TIME_TYPE >,
           py::arg( "link_ends_per_observable" ),
           py::arg( "simulation_times" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           R"doc(

 Function for creating a list of settings object for observation simulation, using a predefined list of observation times.

 Function for creating multiple tabulated observation simulation settings objects in a list. This function is
 equivalent to calling the :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings` repeatedly, with the different
 observables and link definition provided here through `link_ends_per_observable`.
 During a single call to this function, one simulation settings object is created for each combination of observable type and link geometry given by the `link_ends_per_observable` parameter.


 Parameters
 ----------
 link_ends_per_observable : dict[:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservableType`, list[:class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`]]
     Link geometry per observable type of which observations are to be simulated.
 simulation_times : list[ astro.time_representation.Time ]
     List of times at which to perform the observation simulation.
 reference_link_end_type : :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`, default = :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType.receiver`
     Defines the link end (via the :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`) which is used as a reference for observation times.
     The single link end specified here will be considered as the reference link end for all simulation settings object created in the function call.

 viability_settings : list[ :class:`~tudatpy.estimation.observations_setup.viability.ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.
     The single settings list given here will be considered as potential viability settings for all simulation settings object created in the function call.

 Returns
 -------
 list[TabulatedObservationSimulationSettings]
     List of :class:`~tudatpy.estimation.observations_setup.observations_simulation_settings.ObservationSimulationSettings` derived :class:`~tudatpy.estimation.observations_setup.observations_simulation_settings.TabulatedObservationSimulationSettings` objects.






     )doc" );

    m.def( "linspaced_simulation_settings",
           &tss::linspacedObservationSimulationSettings< TIME_TYPE >,
           py::arg( "observable_type" ),
           py::arg( "link_ends" ),
           py::arg( "start_time" ),
           py::arg( "end_time" ),
           py::arg( "number_of_observations" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           py::arg_v( "noise_function", std::function< Eigen::VectorXd( const double ) >( ), "None" ),
           py::arg_v( "ancillary_settings", std::shared_ptr< tom::ObservationAncillarySimulationSettings >( ), "None" ),
           R"doc(

 Function for creating settings object for observation simulation, using equally spaced observation times.

 Same as :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings`,
 with the ``simulation_times`` equally spaced between (and including) a start and end time, as in :func:`numpy.linspace`.

 Parameters
 ----------
 observable_type : :class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservableType`
     Observable type of which observations are to be simulated.
 link_ends : LinkDefinition
     Link ends for which observations are to be simulated.
 start_time : :class:`~tudatpy.astro.time_representation.Time`
     First time at which to perform the observation simulation.
 end_time : :class:`~tudatpy.astro.time_representation.Time`
     Last time at which to perform the observation simulation.
 number_of_observations : int
     Number of times at which to perform the observation simulation (at least 2).
 reference_link_end_type : :class:`LinkEndType`, default = :class:`LinkEndType.receiver`
     Defines the link end (via the :class:`LinkEndType`) which is used as a reference time for the observation.
 viability_settings : List[ :class:`ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.
 noise_function : callable[ [:class:`~tudatpy.astro.time_representation.Time`], numpy.ndarray[numpy.float64[m, 1]] ], default = None
     Function providing the observation noise factors as a function of observation time.
 ancillary_settings : ObservationAncillarySimulationSettings, default = None
     Ancillary settings for the observations.

 Returns
 -------
 :class:`TabulatedObservationSimulationSettings`
     Observation simulation settings with the equally spaced observation times.
     )doc" );

    m.def( "linspaced_simulation_settings_list",
           &tss::createLinspacedObservationSimulationSettingsList< TIME_TYPE >,
           py::arg( "link_ends_per_observable" ),
           py::arg( "start_time" ),
           py::arg( "end_time" ),
           py::arg( "number_of_observations" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           R"doc(

 Function for creating a list of settings object for observation simulation, using equally spaced observation times.

 Same as :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings_list`,
 with the ``simulation_times`` equally spaced between (and including) a start and end time, as in :func:`numpy.linspace`.

 Parameters
 ----------
 link_ends_per_observable : dict[:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservableType`, list[:class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`]]
     Link geometry per observable type of which observations are to be simulated.
 start_time : :class:`~tudatpy.astro.time_representation.Time`
     First time at which to perform the observation simulation.
 end_time : :class:`~tudatpy.astro.time_representation.Time`
     Last time at which to perform the observation simulation.
 number_of_observations : int
     Number of times at which to perform the observation simulation (at least 2).
 reference_link_end_type : :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`, default = :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType.receiver`
     Defines the link end which is used as a reference for observation times, for all settings objects.
 viability_settings : list[ :class:`~tudatpy.estimation.observations_setup.viability.ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, for all settings objects.

 Returns
 -------
 list[TabulatedObservationSimulationSettings]
     Observation simulation settings with the equally spaced observation times, for each observable type and link definition.
     )doc" );

    m.def( "continuous_arc_simulation_settings",
           &tss::perArcObservationSimulationSettings< TIME_TYPE >,
           py::arg( "observable_type" ),
           py::arg( "link_ends" ),
           py::arg( "start_time" ),
           py::arg( "end_time" ),
           py::arg( "interval_between_observations" ),
           py::arg( "arc_limiting_constraints" ),
           py::arg( "minimum_arc_duration" ),
           py::arg( "maximum_arc_duration" ),
           py::arg( "minimum_time_between_arcs" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "additional_viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           py::arg_v( "noise_function", std::function< Eigen::VectorXd( const double ) >( ), "None" ),
           R"doc(

 Function for creating settings object for observation simulation, using observation times according to a requirement for a continuous tracking arc.

 Function for creating settings object for observation simulation. Unlike the :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings`
 function, the resulting settings do not define the observation times explicitly. Instead, this settings object determines the observation times adaptively during the
 simulation of the observation, with the requirement that observations should be simulated over a set of contiguous arcs (if possible). The exact algorithm meets the following conditions:

 * Observations are only simulated within the time span of ``start_time`` and ``end_time``
 * A contiguous tracking arc has simulated observations separated by ``interval_between_observations``
 * Starting from ``start_time``, an observation is simulated each ``interval_between_observations``. Once an observation is unviable, as defined by
   the ``arc_limiting_constraints`` input, it is checked whether the arc up until that point
   is longer in duration than ``minimum_arc_duration``. If it is, the arc is added to the simulated observations. If not, the arc is discarded. In either case, a new arc is started once a
   viable is observation is encountered
 * If the current arc reaches a duration greater than ``maximum_arc_duration``, the arc is added to the existing observations, and a new arc is started
 * If defined (e.g. if not NaN), the current observation time is incremented by ``minimum_time_between_arcs`` when an arc has been added to the observations.

 Nominally, this algorithm ensures that any arc of observations has a minimum and maximum duration. In addition, it ensures that (if desired) there is a minimum time interval
 between two tracking arcs. This behaviour can be modified by adding ``additional_viability_settings``, which are *not* used when computing the tracking arcs, but which are instead only used
 to reduce the set of simulated observations afterwards.


 Parameters
 ----------
 observable_type : :class:`tudatpy.estimation.observable_models_setup.model_settings.ObservableType`
     Observable type of which observations are to be simulated.
 link_ends : LinkDefinition
     Link ends for which observations are to be simulated.
 start_time : astro.time_representation.Time
     First time at which an observation is to be simulated (and checked for viability).
 end_time : astro.time_representation.Time
     Maximum time at which an observation is to be simulated (and checked for viability).
 interval_between_observations : float
     Cadence (in seconds) of subsequent observations in an arc
 arc_limiting_constraints : :class:`ObservationViabilitySettings`
     Settings for the creation of the viability criterion calculator, which is used to check if an observation is viable, and defines
     whether an arc should be terminated.

 minimum_arc_duration : float
     Minimum permissible time for a tracking arc
 maximum_arc_duration : float
     Maximum permissible time for a tracking arc
 minimum_time_between_arcs : float
     Minimum time between two tracking arcs. If NaN, this is effectively set to the ``interval_between_observations``
 reference_link_end_type : :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`, default = :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType.receiver`
     Defines the link end (via the :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`) which is used as a reference for observation times.
 additional_viability_settings : List[ :class:`ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.
     These settings are *not* used to determine whether an arc is to be terminated, but are instead applied after the arcs have been computed.

 noise_function : callable[ [:class:`~tudatpy.astro.time_representation.Time`], numpy.ndarray[numpy.float64[m, 1]] ], default = None
     Function providing the observation noise factors as a function of observation time.
 Returns
 -------
 ObservationSimulationSettings
     Settings defining continuous observation arcs.






     )doc" );

    m.def( "continuous_arc_simulation_settings_list",
           &tss::perArcObservationSimulationSettingsList< TIME_TYPE >,
           py::arg( "link_ends_per_observable" ),
           py::arg( "start_time" ),
           py::arg( "end_time" ),
           py::arg( "interval_between_observations" ),
           py::arg( "arc_limiting_constraints" ),
           py::arg( "minimum_arc_duration" ),
           py::arg( "maximum_arc_duration" ),
           py::arg( "minimum_time_between_arcs" ),
           py::arg( "reference_link_end_type" ) = tom::receiver,
           py::arg( "additional_viability_settings" ) = std::vector< std::shared_ptr< tom::ObservationViabilitySettings > >( ),
           R"doc(

 Function for creating a list of settings object for observation simulation, using observation times according to a requirement for a continuous tracking arc.

 Function for creating multiple settings objects for observation simulation in a list. This function is
 equivalent to calling the :func:`~tudatpy.estimation.observations_setup.observations_simulation_settings.continuous_arc_simulation_settings` repeatedly, with the different
 observables and link definition provided here through `link_ends_per_observable`.
 During a single call to this function, one simulation settings object is created for each combination of observable type and link geometry given by the `link_ends_per_observable` parameter.


 Parameters
 ----------
 link_ends_per_observable : dict[:class:`~tudatpy.estimation.observable_models_setup.model_settings.ObservableType`, list[:class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`]]
     Link geometry per observable type of which observations are to be simulated.
 start_time : astro.time_representation.Time
     First time at which an observation is to be simulated (and checked for viability).
 end_time : astro.time_representation.Time
     Maximum time at which an observation is to be simulated (and checked for viability).
 interval_between_observations : float
     Cadence (in seconds) of subsequent observations in an arc
 arc_limiting_constraints : :class:`ObservationViabilitySettings`
     Settings for the creation of the viability criterion calculator, which is used to check if an observation is viable, and defines
     whether an arc should be terminated.

 minimum_arc_duration : float
     Minimum permissible time for a tracking arc
 maximum_arc_duration : float
     Maximum permissible time for a tracking arc
 minimum_time_between_arcs : float
     Minimum time between two tracking arcs. If NaN, this is effectively set to the ``interval_between_observations``
 reference_link_end_type : :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`, default = :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType.receiver`
     Defines the link end (via the :class:`~tudatpy.estimation.observable_models_setup.links.LinkEndType`) which is used as a reference for observation times.
 additional_viability_settings : List[ :class:`ObservationViabilitySettings` ], default = [ ]
     Settings for the creation of the viability criteria calculators, which conduct viability checks on the simulated observations.
     These settings are *not* used to determine whether an arc is to be terminated, but are instead applied after the arcs have been computed.

 Returns
 -------
 list[ObservationSimulationSettings]
     List of settings defining continuous observation arcs.






     )doc" );
}

}  // namespace observations_simulation_settings
}  // namespace observations_setup
}  // namespace estimation
}  // namespace tudatpy
