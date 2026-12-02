/*    Copyright (c) 2010-2019, Delft University of Technology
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
#include "expose_environment_setup.h"

#include <pybind11/complex.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <optional>
#include <tudat/astro/reference_frames/referenceFrameTransformations.h>
#include <tudat/basics/deprecationWarnings.h>
#include <tudat/simulation/environment_setup/createRelativisticTimeConverter.h>
#include <tudat/simulation/environment_setup/body.h>
#include <tudat/simulation/environment_setup/createAerodynamicCoefficientInterface.h>
#include <tudat/simulation/environment_setup/createBodiesFactory.h>
#include <tudat/simulation/environment_setup/createEphemeris.h>
#include <tudat/simulation/environment_setup/createFlightConditions.h>
#include <tudat/simulation/environment_setup/createGroundStations.h>
#include <tudat/simulation/environment_setup/createCameras.h>
#include <tudat/simulation/environment_setup/createSystemModel.h>
#include <tudat/simulation/propagation_setup/setNumericallyIntegratedStates.h>
#include <tudat/simulation/environment_setup/defaultBodies.h>

#include "aerodynamic_coefficients/expose_aerodynamic_coefficients.h"
#include "atmosphere/expose_atmosphere.h"
#include "ephemeris/expose_ephemeris.h"
#include "gravity_field/expose_gravity_field.h"
#include "gravity_field_variation/expose_gravity_field_variation.h"
#include "ground_station/expose_ground_station.h"
#include "radiation_pressure/expose_radiation_pressure.h"
#include "rigid_body/expose_rigid_body.h"
#include "rotation_model/expose_rotation_model.h"
#include "scalarTypes.h"
#include "shape/expose_shape.h"
#include "shape_deformation/expose_shape_deformation.h"
#include "space_time/expose_space_time.h"
#include "vehicle_systems/expose_vehicle_systems.h"

namespace py = pybind11;
namespace tss = tudat::simulation_setup;
namespace te = tudat::ephemerides;
namespace ti = tudat::interpolators;
namespace tba = tudat::basic_astrodynamics;
namespace ta = tudat::aerodynamics;
namespace trf = tudat::reference_frames;
namespace tg = tudat::gravitation;
namespace tcc = tudat::coordinate_conversions;
namespace tp = tudat::propagators;

namespace tudatpy
{
namespace dynamics
{
namespace environment_setup
{

void expose_environment_setup_types( py::module& m )
{
    auto aerodynamic_coefficient_setup = m.def_submodule( "aerodynamic_coefficients" );
    aerodynamic_coefficients::expose_aerodynamic_coefficient_types( aerodynamic_coefficient_setup );

    auto radiation_pressure_setup = m.def_submodule( "radiation_pressure" );
    radiation_pressure::expose_radiation_pressure_types( radiation_pressure_setup );

    auto gravity_variation_setup = m.def_submodule( "gravity_field_variation" );
    gravity_field_variation::expose_gravity_field_variation_types( gravity_variation_setup );

    auto space_time_setup = m.def_submodule( "space_time" );
    space_time::expose_space_time_types( space_time_setup );

    // Exposed before the environment module, which uses the Tle class
    auto ephemeris_setup = m.def_submodule( "ephemeris" );
    ephemeris::expose_ephemeris_types( ephemeris_setup );
}

std::shared_ptr< tss::DirectRelativisticTimeConverterSettings< STATE_SCALAR_TYPE, TIME_TYPE > > directRelativisticTimeConverterSettings(
        const std::shared_ptr< tp::RelativisticTimeStatePropagatorSettings< STATE_SCALAR_TYPE, TIME_TYPE > >&
                barycentric_to_bodycentric_settings,
        const std::shared_ptr< tudat::numerical_integrators::IntegratorSettings< TIME_TYPE > >& integrator_settings,
        const std::vector< std::shared_ptr< tp::RelativisticTimeStatePropagatorSettings< STATE_SCALAR_TYPE, TIME_TYPE > > >&
                bodycentric_to_topocentric_settings )
{
    return std::make_shared< tss::DirectRelativisticTimeConverterSettings< STATE_SCALAR_TYPE, TIME_TYPE > >(
            barycentric_to_bodycentric_settings, integrator_settings, bodycentric_to_topocentric_settings );
}

void setRelativisticTimeConverters(
        const tss::SystemOfBodies& bodies,
        const std::map< std::string, std::shared_ptr< tss::DirectRelativisticTimeConverterSettings< STATE_SCALAR_TYPE, TIME_TYPE > > >&
                settings )
{
    tss::setRelativisticTimeConverters< STATE_SCALAR_TYPE, TIME_TYPE >( bodies, settings );
}

std::shared_ptr< tss::BodySettings > bodySettings(
        const std::string& bodyName,
        const bool useDefaultSettings,
        const std::string& baseFrameOrigin,
        const std::string& baseFrameOrientation,
        const std::optional< std::shared_ptr< tss::AtmosphereSettings > >& atmosphereSettings,
        const std::optional< std::shared_ptr< tss::EphemerisSettings > >& ephemerisSettings,
        const std::optional< std::shared_ptr< tss::GravityFieldSettings > >& gravityFieldSettings,
        const std::optional< std::shared_ptr< tss::RotationModelSettings > >& rotationModelSettings,
        const std::optional< std::shared_ptr< tss::BodyShapeSettings > >& shapeSettings,
        const std::optional< std::shared_ptr< tss::AerodynamicCoefficientSettings > >& aerodynamicCoefficientSettings,
        const std::optional< std::vector< std::shared_ptr< tss::GravityFieldVariationSettings > > >& gravityFieldVariationSettings,
        const std::optional< std::vector< std::shared_ptr< tss::BodyDeformationSettings > > >& shapeDeformationSettings,
        const std::optional< std::vector< std::shared_ptr< tss::GroundStationSettings > > >& groundStationSettings,
        const std::optional< std::shared_ptr< tss::RigidBodyPropertiesSettings > >& rigidBodySettings,
        const std::optional< std::shared_ptr< tss::RadiationPressureTargetModelSettings > >& radiationPressureTargetSettings,
        const std::optional< std::shared_ptr< tss::RadiationSourceModelSettings > >& radiationSourceSettings,
        const std::optional< std::shared_ptr< tss::FullPanelledBodySettings > >& vehicleShapeSettings,
        const std::map< tba::FrequencyBands, std::map< tba::FrequencyBands, double > >& transponderTurnaroundRatios )
{
    std::shared_ptr< tss::BodySettings > settings;
    if( useDefaultSettings )
    {
        settings = tss::getDefaultBodySettings( { bodyName }, baseFrameOrigin, baseFrameOrientation ).get( bodyName );
    }
    else
    {
        settings = std::make_shared< tss::BodySettings >( );
    }

    const auto applyOverride = []( const auto& settingOverride, auto& target ) {
        if( settingOverride )
        {
            target = *settingOverride;
        }
    };
    applyOverride( atmosphereSettings, settings->atmosphereSettings );
    applyOverride( ephemerisSettings, settings->ephemerisSettings );
    applyOverride( gravityFieldSettings, settings->gravityFieldSettings );
    applyOverride( rotationModelSettings, settings->rotationModelSettings );
    applyOverride( shapeSettings, settings->shapeModelSettings );
    applyOverride( aerodynamicCoefficientSettings, settings->aerodynamicCoefficientSettings );
    applyOverride( gravityFieldVariationSettings, settings->gravityFieldVariationSettings );
    applyOverride( shapeDeformationSettings, settings->bodyDeformationSettings );
    applyOverride( groundStationSettings, settings->groundStationSettings );
    applyOverride( rigidBodySettings, settings->rigidBodyPropertiesSettings );
    applyOverride( radiationPressureTargetSettings, settings->radiationPressureTargetModelSettings );
    applyOverride( radiationSourceSettings, settings->radiationSourceModelSettings );
    applyOverride( vehicleShapeSettings, settings->bodyExteriorPanelSettings_ );
    for( const auto& [ uplinkBand, ratiosPerDownlinkBand ] : transponderTurnaroundRatios )
    {
        for( const auto& [ downlinkBand, ratio ] : ratiosPerDownlinkBand )
        {
            settings->transponderTurnaroundRatios[ std::make_pair( uplinkBand, downlinkBand ) ] = ratio;
        }
    }
    return settings;
}

std::shared_ptr< tss::BodyListSettings > bodyListSettings(
        const std::map< std::string, std::shared_ptr< tss::BodySettings > >& bodySettings,
        const std::string& globalFrameOrigin,
        const std::string& globalFrameOrientation,
        const std::optional< std::shared_ptr< tss::SpaceTimePropertiesSettings > >& spaceTimeSettings )
{
    auto settings = std::make_shared< tss::BodyListSettings >( bodySettings, globalFrameOrigin, globalFrameOrientation );
    if( spaceTimeSettings )
    {
        settings->setSpaceTimeSettings( *spaceTimeSettings );
    }
    return settings;
}

void expose_environment_setup( py::module& m )
{
    auto aerodynamic_coefficient_setup = py::module_::import( "tudatpy.kernel.dynamics.environment_setup.aerodynamic_coefficients" );
    aerodynamic_coefficients::expose_aerodynamic_coefficient_setup( aerodynamic_coefficient_setup );

    auto radiation_pressure_setup = py::module_::import( "tudatpy.kernel.dynamics.environment_setup.radiation_pressure" );
    radiation_pressure::expose_radiation_pressure_setup( radiation_pressure_setup );

    auto rotation_model_setup = m.def_submodule( "rotation_model" );
    rotation_model::expose_rotation_model_setup( rotation_model_setup );

    auto gravity_field_setup = m.def_submodule( "gravity_field" );
    gravity_field::expose_gravity_field_setup( gravity_field_setup );

    auto ephemeris_setup = m.def_submodule( "ephemeris" );
    ephemeris::expose_ephemeris_setup( ephemeris_setup );

    auto atmosphere_setup = m.def_submodule( "atmosphere" );
    atmosphere::expose_atmosphere_setup( atmosphere_setup );

    auto shape_setup = m.def_submodule( "shape" );
    shape::expose_shape_setup( shape_setup );

    auto gravity_variation_setup = py::module_::import( "tudatpy.kernel.dynamics.environment_setup.gravity_field_variation" );
    gravity_field_variation::expose_gravity_field_variation_setup( gravity_variation_setup );

    auto shape_deformation_setup = m.def_submodule( "shape_deformation" );
    shape_deformation::expose_shape_deformation_setup( shape_deformation_setup );

    auto ground_station_setup = m.def_submodule( "ground_station" );
    ground_station::expose_ground_station_setup( ground_station_setup );

    auto rigid_body_setup = m.def_submodule( "rigid_body" );
    rigid_body::expose_rigid_body_setup( rigid_body_setup );

    auto vehicle_systems_setup = m.def_submodule( "vehicle_systems" );
    vehicle_systems::expose_vehicle_systems_setup( vehicle_systems_setup );

    auto space_time_setup = py::module_::import( "tudatpy.kernel.dynamics.environment_setup.space_time" );
    space_time::expose_space_time_setup( space_time_setup );

    //        m.def("get_body_gravitational_parameter",
    //              &tss::getBodyGravitationalParameter,
    //              py::arg("body_collection"),
    //              py::arg("body_name"));

    py::class_< tss::BodySettings, std::shared_ptr< tss::BodySettings > >( m, "BodySettings", R"doc(

         Class for defining settings for the creation of a single body.

         Class for defining settings for the creation of a single body, this object is typically stored inside a
         :class:`BodyListSettings` object (see module-level description :ref:`environment_setup` for details on interfaces with rest of tudat)

      )doc" )
            .def_readwrite( "constant_mass", &tss::BodySettings::constantMass, R"doc(

         Mass that gets assigned to the vehicle. This mass does *not* automatically define a gravity field
         model, but is instead used for the calculation of non-conservative forces only. When creating a body with a gravity field,
         leave this entry empty. NOTE: this option is a shorthand for assigning a mass-only
         :func:`~tudatpy.dynamics.environment_setup.rigid_body.constant_rigid_body_properties` to ``mass_property_settings``, and will be deprecated.


         :type: float
      )doc" )
            .def_readwrite( "atmosphere_settings",
                            &tss::BodySettings::atmosphereSettings,
                            R"doc(

         Object that defines the settings of the atmosphere model that is to be created. Note that wind model settings
         may be defined inside this object. A variable of this type is typically assigned by using a function from the
         :ref:`atmosphere` module.


         :type: AtmosphereSettings
      )doc" )
            .def_readwrite( "ephemeris_settings", &tss::BodySettings::ephemerisSettings, R"doc(

         Object that defines the settings of the ephemeris model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`ephemeris` module.


         :type: EphemerisSettings
      )doc" )
            .def_readwrite( "gravity_field_settings",
                            &tss::BodySettings::gravityFieldSettings,
                            R"doc(

         Object that defines the settings of the gravity field model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`gravity_field` module.


         :type: GravityFieldSettings
      )doc" )
            .def_readwrite( "rotation_model_settings",
                            &tss::BodySettings::rotationModelSettings,
                            R"doc(

         Object that defines the settings of the rotation model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`rotation_model` module.


         :type: RotationModelSettings
      )doc" )
            .def_readwrite( "shape_settings",
                            &tss::BodySettings::shapeModelSettings,
                            R"doc(

         Object that defines the settings of the shape model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`shape` module.


         :type: BodyShapeSettings
      )doc" )
            .def_readwrite( "aerodynamic_coefficient_settings",
                            &tss::BodySettings::aerodynamicCoefficientSettings,
                            R"doc(

         Object that defines the settings of the aerodynamic coefficient model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`aerodynamic_coefficients` module.


         :type: AerodynamicCoefficientSettings
      )doc" )
            .def_readwrite( "gravity_field_variation_settings",
                            &tss::BodySettings::gravityFieldVariationSettings,
                            R"doc(

         List of objects that define the settings of time variations of the gravity field variation models that are to be created. Variables in this list are typically
         assigned by using a function from the :ref:`gravity_field_variation` module.


         :type: list[GravityFieldVariationSettings]
      )doc" )
            .def_readwrite( "shape_deformation_settings",
                            &tss::BodySettings::bodyDeformationSettings,
                            R"doc(

         List of objects that define the settings of time variations of the exterior shape of natural bodies are to be created. Variables in this list are typically
         assigned by using a function from the :ref:`shape_deformation` module.


         :type: list[BodyDeformationSettings]
      )doc" )
            .def_readwrite( "transponder_turnaround_ratios",
                            &tss::BodySettings::transponderTurnaroundRatios,
                            R"doc(
            Transponder turnaround ratios of the body, per (uplink band, downlink band) pair. Only the given band pairs
            are available; if empty (the default), the DSN default ratios are used.

            :type: dict[tuple[FrequencyBands, FrequencyBands], float]
            )doc" )
            .def_readwrite( "camera_settings",
                            &tss::BodySettings::cameraSettings,
                            R"doc(
            List of objects that define the settings of the cameras on the body, which are used as link ends of observations
            Entries in this list are typically created with
            :func:`~tudatpy.dynamics.environment_setup.vehicle_systems.pinhole_camera`.
            )doc" )
            .def_readwrite( "ground_station_settings",
                            &tss::BodySettings::groundStationSettings,
                            R"doc(

         List of objects that define the settings of the ground stations on the body, which are used as link ends of observations
         Entries in this list are  typically
         assigned by using a function from the :ref:`ground_station` module.


         :type: list[GroundStationSettings]
      )doc" )
            .def_readwrite( "rigid_body_settings",
                            &tss::BodySettings::rigidBodyPropertiesSettings,
                            R"doc(

         Object that defines the settings of the body rigid body (mass, center of mass, inertia) properties that are to be created. A variable of this type is typically
         assigned by using a function from the :ref:`rigid_body` module. Note that this setting does *not* define
         the gravity field, but rather only the mass, center of mass and inertia tensor.


         :type: RigidBodyPropertiesSettings
      )doc" )
            .def_readwrite( "radiation_pressure_target_settings",
                            &tss::BodySettings::radiationPressureTargetModelSettings,
                            R"doc(

         Object that defines the settings of the radiation pressure target model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`radiation_pressure` module.


         :type: RadiationPressureTargetModelSettings
      )doc" )
            .def_readwrite( "radiation_source_settings",
                            &tss::BodySettings::radiationSourceModelSettings,
                            R"doc(

         Object that defines the settings of the radiation source model that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`radiation_pressure` module.


         :type: RadiationSourceModelSettings
      )doc" )
            .def_readwrite( "vehicle_shape_settings", &tss::BodySettings::bodyExteriorPanelSettings_, R"doc(

         Object that defines the settings of an exterior panelled vehicle shape that is to be created. A variable of this type is typically
         assigned by using a function from the :ref:`vehicle_systems` module.


         :type: FullPanelledBodySettings
      )doc" )
            .def_readwrite( "climate_model_settings",
                            &tss::BodySettings::climateModelSettings,
                            R"doc(

         Object that defines the settings of the climate model that is to be created. Currently it only supports
         the Mars Climate Database (MCD; only available when users have a local copy and have built tudatpy locally), configured with
         :func:`~tudatpy.dynamics.environment_setup.atmosphere.mars_climate_database_climate_model`.


         :type: ClimateModelSettings
      )doc" );

    py::class_< tss::BodyListSettings, std::shared_ptr< tss::BodyListSettings > >( m, "BodyListSettings", R"doc(

         Class for defining settings for the creation of a system of bodies.

         Class for defining settings for the creation of a system of bodies. This object is typically created from default settings, and
         then adapted to the user's specific needs (see module-level description :ref:`environment_setup` for details on interfaces with rest of tudat).


      )doc" )
            .def( py::init< const std::string, const std::string >( ),
                  py::arg( "frame_origin" ),
                  py::arg( "frame_orientation" ),
                  R"doc(

         Class initialization method.

         Class method to initialize an empty BodyListSettings object.

         .. note::

             When creating BodyListSettings from this method, the settings for each body will have to be added manually.
             It is typically more convenient to use the :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings` function to create a BodyListSettings object with default settings for all bodies, and then modify the settings for specific bodies as needed.


         Parameters
         ----------
         frame_origin : str
             Definition of the global frame origin for the bodies  See the `user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/frames-in-environment.html#the-global-origin-the-current-states-in-the-bodies>`__ for more information.
         frame_orientation : str
             Definition of the global frame orientation for the bodies. See the `user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/frames-in-environment.html#frame-orientation>`__ for more information.


      )doc" )
            .def( "get", &tss::BodyListSettings::get, py::arg( "body_name" ), R"doc(

         This function extracts a single BodySettings object.


         Parameters
         ----------
         body_name : str
             Name of the body for which settings are to be retrieved


         Returns
         -------
         BodySettings
             Settings for the requested body


     )doc" )
            .def( "add_settings",
                  py::overload_cast< std::shared_ptr< tss::BodySettings >, const std::string >( &tss::BodyListSettings::addSettings ),
                  py::arg( "settings_to_add" ),
                  py::arg( "body_name" ),
                  R"doc(

         Add a single :class:`BodySettings` object to the :class:`BodyListSettings` instance.

         .. warning::

             This method is rarely called by the user, as :class:`BodySettings` objects cannot be created directly but only be extracted from a BodyListSettings instance.
             Instead, users are recommended to use the :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings` to create settings for major celestial bodies, and the :func:`~tudatpy.dynamics.environment_setup.BodyListSettings.add_empty_settings` function to create settings for custom bodies.
             See the `user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/creation_celestial_body_settings.html>`__ for more information.


         Parameters
         ----------
         settings_to_add : BodySettings
             Settings to be added
         body_name : str
             Name of the body for which settings are added




     )doc" )
            .def( "add_empty_settings",
                  py::overload_cast< const std::string >( &tss::BodyListSettings::addSettings ),
                  py::arg( "body_name" ),
                  R"doc(

         This method adds empty settings to the :class:`BodyListSettings` instance.

         Adds empty settings to the :class:`BodyListSettings` instance. This is typically used to add settings for custom bodies, for which no default settings are available.
         See the `user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/creation_celestial_body_settings.html>`__ for more information.

         Parameters
         ----------
         body_name : str
             Name of the body for which settings are added




     )doc" )
            .def_property( "space_time_settings",
                           &tss::BodyListSettings::getSpaceTimeSettings,
                           &tss::BodyListSettings::setSpaceTimeSettings,
                           R"doc(

         Settings used to initialize :attr:`SystemOfBodies.space_time_properties`
         when calling :func:`~tudatpy.dynamics.environment_setup.create_system_of_bodies`.

         :type: SpaceTimePropertiesSettings
      )doc" )
            .def_property_readonly( "frame_origin",
                                    &tss::BodyListSettings::getFrameOrigin,
                                    R"doc(

         **read-only**

         Definition of the global frame origin for the bodies. See the `user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/frames-in-environment.html#the-global-origin-the-current-states-in-the-bodies>`__ for more information.

         :type: str
      )doc" )
            .def_property_readonly( "frame_orientation", &tss::BodyListSettings::getFrameOrientation, R"doc(

         **read-only**

         Definition of the global frame orientation for the bodies. See the `user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/frames-in-environment.html#frame-orientation>`__ for more information.

         :type: str
      )doc" );

    m.def( "body_settings",
           &bodySettings,
           py::arg( "body_name" ),
           py::arg( "use_default_settings" ),
           py::arg( "base_frame_origin" ) = "SSB",
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           py::arg( "atmosphere_settings" ) = std::nullopt,
           py::arg( "ephemeris_settings" ) = std::nullopt,
           py::arg( "gravity_field_settings" ) = std::nullopt,
           py::arg( "rotation_model_settings" ) = std::nullopt,
           py::arg( "shape_settings" ) = std::nullopt,
           py::arg( "aerodynamic_coefficient_settings" ) = std::nullopt,
           py::arg( "gravity_field_variation_settings" ) = std::nullopt,
           py::arg( "shape_deformation_settings" ) = std::nullopt,
           py::arg( "ground_station_settings" ) = std::nullopt,
           py::arg( "rigid_body_settings" ) = std::nullopt,
           py::arg( "radiation_pressure_target_settings" ) = std::nullopt,
           py::arg( "radiation_source_settings" ) = std::nullopt,
           py::arg( "vehicle_shape_settings" ) = std::nullopt,
           py::arg( "transponder_turnaround_ratios" ) = std::map< tba::FrequencyBands, std::map< tba::FrequencyBands, double > >( ),
           R"doc(

Create settings for one body from Tudat defaults or an empty definition.

Any supplied model setting replaces the corresponding default. Body mass and inertia
properties are defined through ``rigid_body_settings``.

Parameters
----------
body_name : str
    Name used to retrieve Tudat defaults.
use_default_settings : bool
    Whether to start from Tudat's default settings.
base_frame_origin : str, default="SSB"
    Origin used when retrieving default settings.
base_frame_orientation : str, default="ECLIPJ2000"
    Orientation used when retrieving default settings.
rigid_body_settings : RigidBodyPropertiesSettings, optional
    Settings for mass, center of mass, and inertia properties.
transponder_turnaround_ratios : dict[FrequencyBands, dict[FrequencyBands, float]], default = {}
    Transponder turnaround ratios of the body, per uplink band and then downlink band (see
    :attr:`~tudatpy.dynamics.environment_setup.BodySettings.transponder_turnaround_ratios`).

Returns
-------
BodySettings
    Settings for the requested body.

     )doc" );

    m.def( "body_list_settings",
           &bodyListSettings,
           py::arg( "body_settings" ),
           py::arg( "global_frame_origin" ),
           py::arg( "global_frame_orientation" ),
           py::arg( "space_time_settings" ) = std::nullopt,
           R"doc(

Create body-list settings from body settings keyed by body name.

Parameters
----------
body_settings : dict[str, BodySettings]
    Body settings keyed by the name under which each body will be created.
global_frame_origin : str
    Origin of the global frame.
global_frame_orientation : str
    Orientation of the global frame.
space_time_settings : SpaceTimePropertiesSettings, optional
    Settings for the global space-time properties.

Returns
-------
BodyListSettings
    Settings from which a system of bodies can be created.

     )doc" );

    m.def( "get_default_body_settings",
           py::overload_cast< const std::vector< std::string >&, const std::string, const std::string >( &tss::getDefaultBodySettings ),
           py::arg( "bodies" ),
           py::arg( "base_frame_origin" ) = "SSB",
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function that retrieves the default settings for the given set of input bodies.

 Function that retrieves the default settings for the given set of input bodies. Default settings are described in
 detail `in the user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/default_env_models.html>`_ .
 Note that if a body is provided as input for which default settings do not exist, an exception is thrown. In addition
 to settings for each separate body, this function returns an object that defines the global frame origin and orientation.

 .. note::

     Before using this function, make sure to have the appropriate set of SPICE kernels loaded.
     Typically, this is done through the :func:`~tudatpy.data_input.environment_data.spice.load_standard_kernels` function.


 Parameters
 ----------
 bodies : list[str]
     List of name of bodies for which default settings are to be retrieved and created.
 base_frame_origin : str, default = 'SSB'
     Base frame origin of the set of bodies that is to be created. It defaults to the solar system barycenter (SSB), but it can by any of the bodies in `bodies` (provided it has an ephemeris defined).
 base_frame_orientation : str, default = 'ECLIPJ2000'
     Base frame orientation of the set of bodies that is to be created. It can be either ECLIPJ2000 (default) or J2000.
 Returns
 -------
 BodyListSettings
     Object containing the settings for the SystemOfBodies that are to be created



     )doc" );

    m.def( "get_default_body_settings_time_limited",
           py::overload_cast< const std::vector< std::string >&,
                              const double,
                              const double,
                              const std::string,
                              const std::string,
                              const double >( &tss::getDefaultBodySettings ),
           py::arg( "bodies" ),
           py::arg( "initial_time" ),
           py::arg( "final_time" ),
           py::arg( "base_frame_origin" ) = "SSB",
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           py::arg( "time_step" ) = 300.0,
           R"doc(

 Function that retrieves the default settings for the given set of input bodies, with a limited valid time interval.

 Same as :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings`, but with body settings valid over a limited time interval. This makes the
 the extraction of states from ephemerides more computationally efficient, at the expense of more RAM usage, and a
 constrained time interval over which the ephemerides are valid. See `this page <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/default_env_models/default_bodies_limited_time_range.html>`_ for more details.


 Parameters
 ----------
 bodies : list[str]
     List of name of bodies for which default settings are to be retrieved and created.
 initial_time : float
     Start time from which the environment settings should be created.
 final_time : float
     End time up to which the environment settings should be created.
 base_frame_origin : str
     Base frame origin of the set of bodies that is to be created.
 base_frame_orientation : str
     Base frame orientation of the set of bodies that is to be created.
 time_step : float, default = 300.0
     Time step to be used for the tabulated ephemeris.
 Returns
 -------
 BodyListSettings
     Object containing the settings for the SystemOfBodies that are to be created






     )doc" );

    m.def( "get_default_single_body_settings",
           py::overload_cast< const std::string&, const std::string& >( &tss::getDefaultSingleBodySettings ),
           py::arg( "body_name" ),
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function that retrieves the default settings for a single body.

 As :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings`, but for retrieving default settings of only a single body


 Parameters
 ----------
 body_name : str
     Name of body for which default settings are to be retrieved and created.
 base_frame_orientation : str, default = 'ECLIPJ2000'
     Base frame orientation of the body settings. It can be either ECLIPJ2000 (default) or J2000.
 Returns
 -------
 BodySettings
     Object containing the settings for the body that is to be created






     )doc" );

    m.def( "get_default_single_body_settings_time_limited",
           py::overload_cast< const std::string&, const double, const double, const std::string&, const double >(
                   &tss::getDefaultSingleBodySettings ),
           py::arg( "body_name" ),
           py::arg( "initial_time" ),
           py::arg( "final_time" ),
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           py::arg( "time_step" ) = 300.0,
           R"doc(

 Function that retrieves the default settings for a single body, with a limited valid time interval.

 As :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings_time_limited`, but for retrieving default settings of only a single body


 Parameters
 ----------
 body_name : str
     Name of body for which default settings are to be retrieved and created.
 initial_time : float
     Start time from which the environment settings should be created.
 final_time : float
     End time up to which the environment settings should be created.
 base_frame_orientation : str, default = 'ECLIPJ2000'
     Base frame orientation of the body settings. It can be either ECLIPJ2000 (default) or J2000.
 time_step : float, default = 300.0
     Time step to be used for the tabulated ephemeris.
 Returns
 -------
 BodySettings
     Object containing the settings for the body that is to be created






     )doc" );

    m.def( "get_default_single_alternate_body_settings",
           py::overload_cast< const std::string&, const std::string&, const std::string& >(
                   &tss::getDefaultSingleAlternateNameBodySettings ),
           py::arg( "body_name" ),
           py::arg( "source_body_name" ),
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function that retrieves the default settings for a single body, and assigns them to another body.

 As :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings`, but for retrieving default settings of only a single body,
 where the default settings of body with name ``source_body_name`` are retrieved and assigned to a body with name ``body_name``.
 For instance, if ``source_body_name`` is set to "Mars", and ````body_name`` is set to "Earth" body name Earth will be created, with all the properties
 of Mars


 Parameters
 ----------
 body_name : str
     Name of body for which default settings are to be created.
 source_body_name : str
     Name of body for which default settings are to be retrieved, and assigned to a body with name ``body_name``.
 base_frame_orientation : str, default = 'ECLIPJ2000'
     Base frame orientation of the body settings. It can be either ECLIPJ2000 (default) or J2000.
 Returns
 -------
 BodySettings
     Object containing the settings for the body that is to be created






     )doc" );

    m.def( "get_default_single_alternate_body_settings_time_limited",
           py::overload_cast< const std::string&, const std::string&, const double, const double, const std::string&, const double >(
                   &tss::getDefaultSingleAlternateNameBodySettings ),
           py::arg( "body_name" ),
           py::arg( "source_body_name" ),
           py::arg( "initial_time" ),
           py::arg( "final_time" ),
           py::arg( "base_frame_orientation" ) = "ECLIPJ2000",
           py::arg( "time_step" ) = 300.0,
           R"doc(

 Function that retrieves the default settings for a single body, with a limited valid time interval.

 As :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings_time_limited`, but for retrieving default settings of only a single body,
 where the default settings of body with name ``source_body_name`` are retrieved and assigned to a body with name ``body_name``.
 For instance, if ``source_body_name`` is set to "Mars", and ````body_name`` is set to "Earth" body name Earth will be created, with all the properties
 of Mars


 Parameters
 ----------
 body_name : str
     Name of body for which default settings are to be retrieved.
 source_body_name : str
     Name of body for which default settings are to be retrieved, and assigned to a body with name ``body_name``.
 initial_time : float
     Start time from which the environment settings should be created.
 final_time : float
     End time up to which the environment settings should be created.
 base_frame_orientation : str, default = 'ECLIPJ2000'
     Base frame orientation of the body settings. It can be either ECLIPJ2000 (default) or J2000.
 time_step : float, default = 300.0
     Time step to be used for the tabulated ephemeris.
 Returns
 -------
 BodySettings
     Object containing the settings for the body that is to be created






     )doc" );

    m.def( "create_simplified_system_of_bodies",
           &tss::createSimplifiedSystemOfBodies,
           py::arg( "initial_time" ) = 0,
           R"doc(

 Function that creates a simplified System of bodies.

 Function that creates a simplified system of bodies. The following bodies are created in this system: the Sun, all planets of the Solar system, and Pluto.
 All bodies in this system use Gtop ephemerides and point mass gravity. The Earth is setup with a spherical shape model and a simple rotation model.
 The reference frame used to setup this simplified system of bodies has its origin at the SSB, and has an ECLIPJ2000 orientation.


 Parameters
 ----------
 initial_time : float, optional, default=0
     Initial system time in seconds since J2000.
 Returns
 -------
 :class:`~tudatpy.dynamics.environment.SystemOfBodies`
     Object containing the objects for bodies and environment models constituting the physical environment



     )doc" );

    m.def( "create_system_of_bodies",
           &tss::createSystemOfBodies< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "body_settings" ),
           R"doc(

 Function that creates a System of bodies from associated settings.

 Function that creates a :class:`~tudatpy.dynamics.environment.SystemOfBodies` of bodies from associated settings in a :class:`~tudatpy.dynamics.environment_setup.BodyListSettings` object.
 This function creates the separate :class:`~tudatpy.dynamics.environment.Body`
 objects and stores them in a :class:`~tudatpy.dynamics.environment.SystemOfBodies` object. This :class:`~tudatpy.dynamics.environment.SystemOfBodies` object represents the full
 physical environment in the simulation, and this function is responsible for creating this environment from the user-defined settings.


 Parameters
 ----------
 body_settings : BodyListSettings
     Object defining the physical environment, with all properties of artificial and natural bodies.
 Returns
 -------
 :class:`~tudatpy.dynamics.environment.SystemOfBodies`
     Object containing the objects for bodies and environment models constituting the physical environment






     )doc" );

    m.def( "add_empty_tabulated_ephemeris",
           &tp::addEmptyTabulatedEphemeris< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "ephemeris_origin" ) = "",
           py::arg( "is_part_of_multi_arc" ) = false,
           R"doc(

         Function that adds an empty tabulated ephemeris to an existing body.

         Parameters
         ----------
         bodies : tudatpy.dynamics.environment.SystemOfBodies
             Object containing the physical environment.
         body_name : str
             Name of the body to which the ephemeris is assigned.
         ephemeris_origin : str, default=""
             Origin of the ephemeris frame. If empty, the global frame origin of ``bodies`` is used.
         is_part_of_multi_arc : bool, default=False
             If True, place the empty tabulated ephemeris inside a multi-arc ephemeris.

      )doc" );

    m.def( "create_tabulated_ephemeris_from_spice",
           &tss::createTabulatedEphemerisFromSpice< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "body" ),
           py::arg( "initial_time" ),
           py::arg( "end_time" ),
           py::arg( "time_step" ),
           py::arg( "observer_name" ),
           py::arg( "reference_frame_name" ),
           py::arg_v( "interpolator_settings", std::make_shared< tudat::interpolators::LagrangeInterpolatorSettings >( 8 ), "..." ),
           R"doc(
Create a tabulated ephemeris from SPICE data.

Parameters
----------
body : dynamics.environment.Body
    Body for which the tabulated ephemeris is created.
initial_time : float
    Start epoch of the tabulation.
end_time : float
    End epoch of the tabulation.
time_step : float
    Time interval between consecutive tabulated states.
observer_name : str
    Name of the SPICE observer.
reference_frame_name : str
    Name of the SPICE reference frame.
interpolator_settings : math.interpolators.InterpolatorSettings, default = math.interpolators.lagrange_interpolation(8, boundary_interpolation=math.interpolators.extrapolate_at_boundary)
    Settings used to interpolate the tabulated ephemeris.
)doc" );

    m.def( "create_body_ephemeris",
           &tss::createBodyEphemeris< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "ephemeris_settings" ),
           py::arg( "body_name" ),
           R"doc(

 Function that creates an Ephemeris object.

 Function that creates an :class:`~tudatpy.dynamics.environment.Ephemeris` object, but does *not*
 associate it with any specific body (e.g., it does not go into the environment, but can be used independently of it)


 Parameters
 ----------
 ephemeris_settings : EphemerisSettings
     Object defining the ephemeris settings.
 body_name : str
     Name of body for which the ephemeris is created. Note that this input is only relevant for some ephemeris settings (for instance, a spice ephemeris setting), and it does *not* imply that the ephemeris object is associated with a Body object of this name.
 Returns
 -------
 :class:`~tudatpy.dynamics.environment.Ephemeris`
     Ephemeris object, created according to the provided settings






     )doc" );

    m.def( "create_ground_station_ephemeris",
           py::overload_cast< const std::shared_ptr< tss::Body >, const std::string&, const tss::SystemOfBodies& >(
                   &tss::createReferencePointEphemerisFromId< TIME_TYPE, STATE_SCALAR_TYPE > ),
           "body_with_ground_station",
           "station_name" );

    m.def( "get_safe_interpolation_interval",
           &tudat::ephemerides::getSafeEphemerisEvaluationInterval,
           py::arg( "ephemeris_model" ),
           R"doc(
 Function that retrieves the time interval at which an ephemeris can be safely interrogated. For most ephemeris types,
 this function returns the full range of double values ( lowest( ) to max( ) ). For the tabulated ephemeris, the interval
 on which the interpolator inside this object is valid is checked and returned.


 Parameters
 ----------
 ephemeris_model : Ephemeris
    Ephemeris object, retrieved as get.body('BODY_NAME').ephemeris

Returns
---------
Object (tuple) containing the ephemeris epoch bounds in seconds since J2000.

    )doc" );

    m.def( "add_aerodynamic_coefficient_interface",
           &tss::addAerodynamicCoefficientInterface,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "coefficient_settings" ),
           R"doc(

 Function that creates an aerodynamic coefficient interface from settings, and adds it to an existing body.

 This function can be used to add an aerodynamic coefficient interface to an existing body. It requires
 settings for the aerodynamic coefficients, created using one of the functions from the `~tudatpy.dynamics.environment_setup.aerodynamic_coefficients` module.
 This function creates the actual coefficient interface from these settings, and assigns it to the
 selected body. In addition to the identifier for the body to which it is assigned, this function
 requires the full :class:`~tudatpy.dynamics.environment.SystemOfBodies` as input, to facilitate
 inter-body dependencies in the coefficient interface


 Parameters
 ----------
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_name : str
     Name of the body to which the aerodynamic coefficients are to be assigned
 coefficient_settings : AerodynamicCoefficientSettings
     Settings defining the coefficient interface that is to be created.

     )doc" );

    m.def( "create_aerodynamic_coefficient_interface",
           &tss::createAerodynamicCoefficientInterface,
           py::arg( "coefficient_settings" ),
           py::arg( "body" ),
           py::arg( "bodies" ),
           R"doc(

         Function for creating an aerodynamic coefficient interface from settings.

         Parameters
         ----------
         coefficient_settings : tudatpy.dynamics.environment_setup.aerodynamic_coefficients.AerodynamicCoefficientSettings
             Settings defining the aerodynamic coefficient model.
         body : str
             Name of the body for which the coefficient interface is created.
         bodies : tudatpy.dynamics.environment.SystemOfBodies
             Object containing the physical environment.

         Returns
         -------
         tudatpy.dynamics.environment.AerodynamicCoefficientInterface
             Aerodynamic coefficient interface created from the specified settings.

      )doc" );

    m.def( "add_radiation_pressure_target_model",
           &tss::addRadiationPressureTargetModel,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "radiation_pressure_target_settings" ),
           R"doc(

 Function that creates a radiation pressure target model from settings, and adds it to an existing body.

 This function can be used to add a radiation pressure target model to an existing body. It requires
 settings for the radiation pressure target model, created using one of the functions from the :ref:`radiation_pressure` module.
 This function creates the actual target model from these settings, and assigns it to the
 selected body. In addition to the identifier for the body to which it is assigned, this function
 requires the full :class:`~tudatpy.dynamics.environment.SystemOfBodies` as input, to facilitate
 inter-body dependencies in the radiation pressure interface.


 Parameters
 ----------
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_name : str
     Name of the body to which the radiation pressure interface is to be assigned
 radiation_pressure_target_settings : RadiationPressureTargetModelSettings
    Settings defining the radiation pressure target model that is to be created.

     )doc" );

    m.def( "add_rotation_model",
           &tss::addRotationModel,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "rotation_model_settings" ),
           R"doc(

 Function that creates a rotation model, and adds it to an existing body.

 This function can be used to add  a :class:`~tudatpy.dynamics.environment.RotationalEphemeris` object to an existing body.
 Typically, the ``RotationalEphemeris`` is created along with the :class:`~tudatpy.dynamics.environment.Body` itself. However, in some cases it may be useful
 to create a rotation model after the Body objects have been created. This function requires
 settings for the rotation model, created using one of the functions from the :ref:`rotation_model` module.
 This function creates the actual coefficient interface from these settings, and assigns it to the
 selected body. In addition to the identifier for the body to which it is assigned, this function
 requires the full :class:`~tudatpy.dynamics.environment.SystemOfBodies` as input, to facilitate
 inter-body dependencies in the radiation model


 Parameters
 ----------
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_name : str
     Name of the body to which the rotation model is to be assigned
 rotation_model_settings
     Settings defining the rotation model that is to be created.





     )doc" );

    m.def( "add_gravity_field_model",
           &tss::addGravityFieldModel,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "gravity_field_settings" ),
           py::arg( "gravity_field_variation_settings" ) = std::vector< std::shared_ptr< tss::GravityFieldVariationSettings > >( ),
           R"doc(

         Function that creates a gravity field model from settings, and adds it to an existing body.

         Parameters
         ----------
         bodies : tudatpy.dynamics.environment.SystemOfBodies
             Object containing the physical environment.
         body_name : str
             Name of the body to which the gravity field is assigned.
         gravity_field_settings : tudatpy.dynamics.environment_setup.gravity_field.GravityFieldSettings
             Settings defining the gravity field model.
         gravity_field_variation_settings : list[tudatpy.dynamics.environment_setup.gravity_field_variation.GravityFieldVariationSettings], default=[]
             Settings defining variations of the gravity field coefficients, such as those due to tides.

      )doc" );

    m.def(
            "add_mass_properties_model",
            []( const tss::SystemOfBodies& bodies,
                const std::string& bodyName,
                const std::shared_ptr< tss::RigidBodyPropertiesSettings >& massPropertySettings ) {
                tudat::utilities::printDeprecationWarning( "tudatpy.dynamics.environment_setup.add_mass_properties_model",
                                                           "tudatpy.dynamics.environment_setup.add_rigid_body_properties" );
                tss::addRigidBodyProperties( bodies, bodyName, massPropertySettings );
            },
            py::arg( "bodies" ),
            py::arg( "body_name" ),
            py::arg( "mass_property_settings" ) );

    m.def( "add_rigid_body_properties",
           &tss::addRigidBodyProperties,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "rigid_body_property_settings" ),
           R"doc(

 Function that creates a rigid body property model, and adds it to an existing body.

 This function can be used to add a :class:`~tudatpy.dynamics.environment.RigidBodyProperties` object to an existing body.
 Typically, the ``RigidBodyProperties`` are created along with the :class:`~tudatpy.dynamics.environment.Body` itself. However, in some cases it may be useful
 to create body mass properties after the Body objects have been created. This function requires
 settings for the rigid body properties, created using one of the functions from the :ref:`rigid_body` module.
 This function creates the actual rigid body properties from these settings, and assigns it to the
 selected body.


 Parameters
 ----------
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_name : str
     Name of the body to which the model is to be assigned
 rigid_body_property_settings : RigidBodyPropertiesSettings
     Settings defining the rigid body properties model that is to be created.

     )doc" );

    m.def( "add_engine_model",
           &tss::addEngineModel,
           py::arg( "body_name" ),
           py::arg( "engine_name" ),
           py::arg( "thrust_magnitude_settings" ),
           py::arg( "bodies" ),
           py::arg( "body_fixed_thrust_direction" ) = Eigen::Vector3d::UnitX( ),
           R"doc(

 Function that creates an engine model (to be used for thrust calculations), and adds it to an existing body.

 Function that creates an engine model (to be used for thrust calculations), and adds it to an existing body. It creates and
 object of class :class:`~tudatpy.dynamics.environment.EngineModel`, and adds it to an existing body. Properties
 assigned to this engine model are:

 * The (constant) direction in body-fixed frame in which the engine is pointing (e.g. the body-fixed thrust direction when the engine is on)
 * Settings for computing the thrust magnitude (as a function of time and/or other parameters), using a suitable function from the :ref:`thrust` submodule


 Parameters
 ----------
 body_name : str
     Name of the body to which the engine is to be added.
 engine_name : str
     Name (e.g. unique identifier) of the engine that is to be added to the body
 thrust_magnitude_settings : ThrustMagnitudeSettings
     Settings for computing the thrust magnitude (and specific impulse) as a function of time
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_fixed_thrust_direction : numpy.ndarray[numpy.float64[3, 1]], default = [1,0,0]
     Unit vector along which the thrust from the engine will point in a body-fixed frame





     )doc" );

    m.def( "add_variable_direction_engine_model",
           &tss::addVariableDirectionEngineModel,
           py::arg( "body_name" ),
           py::arg( "engine_name" ),
           py::arg( "thrust_magnitude_settings" ),
           py::arg( "bodies" ),
           py::arg( "body_fixed_thrust_direction_function" ),
           R"doc(

 Function that creates an engine model (to be used for thrust calculations), and adds it to an existing body.

 Same as :func:`add_engine_model`, but with a time-variable body-fixed thrust direction


 Parameters
 ----------
 body_name : str
     Name of the body to which the engine is to be added.
 engine_name : str
     Name (e.g. unique identifier) of the engine that is to be added to the body
 thrust_magnitude_settings : ThrustMagnitudeSettings
     Settings for computing the thrust magnitude (and specific impulse) as a function of time
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_fixed_thrust_direction_function : callable[[float], numpy.ndarray[numpy.float64[3, 1]]]
     Function returning a unit vector, as a function of time, along which the thrust from the engine will point in a body-fixed frame





     )doc" );

    m.def( "add_flight_conditions",
           &tss::addFlightConditions,
           py::arg( "bodies" ),
           py::arg( "body_name" ),
           py::arg( "central_body_name" ),
           R"doc(

 Function that creates a flight conditions, and adds it to an existing body.

 This function can be used to add  a :class:`~tudatpy.dynamics.environment.FlightConditions` object to an existing body.
 Typically, the ``FlightConditions`` are created automatically when they are required (for the calculation of an
 aerodynamic acceleration, or the saving of certain dependent variables). However, in some cases it may be useful
 to manually trigger their creation, which is done through this function. If the ``central_body_name`` input
 denotes a body that is endowed with an :class:`~tudatpy.dynamics.environment.AtmosphereModel`, this function
 automatically creates an :class:`~tudatpy.dynamics.environment.AtmosphericFlightConditions` object (capable of
 calculating density, speed of sound, etc.), instead of the more basic :class:`~tudatpy.dynamics.environment.FlightConditions`
 (which is limited to properties such as altitude, latitude, etc.)


 Parameters
 ----------
 bodies : SystemOfBodies
     Object defining the physical environment, with all properties of artificial and natural bodies.
 body_name : str
     Name of the body for which the flight conditions are to be created
 central_body_name : str
     Name of the central body w.r.t. which the flight conditions are to be created (typically, but not necessarily, the central body of propagation)/





     )doc" );

    m.def( "convert_ground_station_state_between_itrf_frames",
           &trf::convertGroundStationStateBetweenItrfFrames,
           py::arg( "ground_station_state" ),
           py::arg( "epoch" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           R"doc(

         Convert a ground station Cartesian state between two ITRF realizations.

         The transformation accounts for the frame translation, rotation and scale, including their rates. The station
         velocity is assumed constant when transferring its state to and from the transformation reference epoch.

         Parameters
         ----------
         ground_station_state : numpy.ndarray[numpy.float64[6, 1]]
             Station position in m and velocity in m/s, expressed in the input ITRF realization at ``epoch``.
         epoch : float
             Epoch at which the input station state is defined, in seconds since J2000.
         base_frame : str
             Input ITRF realization, for instance ``"ITRF2008"``.
         target_frame : str
             Output ITRF realization, for instance ``"ITRF2014"``.

         Returns
         -------
         numpy.ndarray[numpy.float64[6, 1]]
             Station position and velocity at the same epoch, expressed in the output ITRF realization.

      )doc" );

    m.def( "add_ground_station",
           py::overload_cast< const std::shared_ptr< tss::Body >,
                              const std::string,
                              const Eigen::Vector3d,
                              const tcc::PositionElementTypes,
                              const std::vector< std::shared_ptr< tss::GroundStationMotionSettings > > >( &tss::createGroundStation ),
           py::arg( "body" ),
           py::arg( "ground_station_name" ),
           py::arg( "ground_station_position" ),
           py::arg( "position_type" ) = tcc::cartesian_position,
           py::arg( "station_motion_settings" ) = std::vector< std::shared_ptr< tss::GroundStationMotionSettings > >( ),
           R"doc(

         Function that creates a ground station at a specified body-fixed position.

         Parameters
         ----------
         body : tudatpy.dynamics.environment.Body
             Body to which the ground station is added.
         ground_station_name : str
             Name by which the station is identified on the body.
         ground_station_position : numpy.ndarray[numpy.float64[3, 1]]
             Station position in the coordinate representation specified by ``position_type``. Cartesian coordinates are in m;
             spherical coordinates contain radius in m, latitude in rad and longitude in rad; geodetic coordinates contain
             altitude in m, geodetic latitude in rad and longitude in rad.
         position_type : tudatpy.astro.element_conversion.PositionElementTypes, default=cartesian_position_type
             Coordinate representation of the station position.
         station_motion_settings : list[tudatpy.dynamics.environment_setup.ground_station.GroundStationMotionSettings], default=[]
             Settings for station displacements relative to the nominal body-fixed position.

      )doc" );

    m.def( "add_ground_station",
           py::overload_cast< const std::shared_ptr< tss::Body >, const std::shared_ptr< tss::GroundStationSettings > >(
                   &tss::createGroundStation ),
           py::arg( "body" ),
           py::arg( "ground_station_settings" ),
           R"doc(

         Function that creates a ground station from settings, and adds it to a body.

         Parameters
         ----------
         body : tudatpy.dynamics.environment.Body
             Body to which the ground station is added.
         ground_station_settings : tudatpy.dynamics.environment_setup.ground_station.GroundStationSettings
             Settings defining the station name, position, motion and weather data.

      )doc" );
    //
    //
    //    .. code-block:: python
    //
    // # Create ground station settings
    //                     ground_station_settings = environment_setup.ground_station.basic_station(
    //                                                                                       "TrackingStation",
    //                                                                                       [station_altitude, delft_latitude,
    //                                                                                       delft_longitude],
    //                                                                                       element_conversion.geodetic_position_type)
    //
    // # Add the ground station to the environment
    //                                                       environment_setup.add_ground_station(
    //                                                                                bodies.get("Earth"),
    //                                                                                ground_station_settings )

    m.def( "add_camera",
           py::overload_cast< const std::shared_ptr< tss::Body >, const std::shared_ptr< tss::CameraSettings > >( &tss::createCamera ),
           py::arg( "body" ),
           py::arg( "camera_settings" ),
           R"doc(

           Function to add a camera to an existing body.

           Parameters
           ----------
           body : Body
               Body to which the camera is added. The camera is added to the vehicle systems of this body.
           camera_settings : CameraSettings
               Settings defining the camera that is to be created and added to the body.

           Examples
           --------
           In this example, we add a camera aligned with the y axis:

           .. code-block:: python

                    from tudatpy.dynamics.environment_setup import add_camera
                    from tudatpy.dynamics.environment_setup.vehicle_systems import pinhole_camera
                    camera_settings = pinhole_camera("Camera", [np.pi/2.0, 0.0, 0.0])
                    add_camera(body, camera_settings)

        )doc" );

    m.def( "add_camera",
           py::overload_cast< const std::shared_ptr< tss::Body >,
                              const std::string&,
                              const Eigen::Vector3d&,
                              const std::pair< double, double >,
                              const std::pair< double, double >,
                              const Eigen::Vector3d& >( &tss::createCamera ),
           py::arg( "body" ),
           py::arg( "camera_name" ),
           py::arg( "boresight_euler_angles" ),
           py::arg( "focal_lengths" ) = std::make_pair( 1.0, 1.0 ),
           py::arg( "optical_center" ) = std::make_pair( 0.0, 0.0 ),
           py::arg( "body_fixed_position" ) = Eigen::Vector3d::Zero( ),
           R"doc(

           Function to add a camera to an existing body.

           Parameters
           ----------
           body : Body
               Body to which the camera is added. The camera is added to the vehicle systems of this body.
           camera_name : str
               Name of the camera to be created.
           boresight_euler_angles : numpy.ndarray[numpy.float64[3, 1]]
               Euler angles (in radians) defining the camera boresight direction. The rotation sequence RA, DEC, Twist. A zero twist angle will result in the x-axis being aligned with the horizontal direction in the focal plane.
           focal_lengths : tuple[float, float], default = (1.0, 1.0)
               Focal lengths of the camera in the x and y directions, in pixels. To obtain this value from focal length in meters and pixel size, do f_px = f_m / pixel_size. Default is (1.0, 1.0).
           optical_center : tuple[float, float], default = (0.0, 0.0)
               Optical center of the camera in the x and y directions, in pixels. Default is (0.0, 0.0).
           body_fixed_position : numpy.ndarray[numpy.float64[3, 1]], default = numpy.array([0.0, 0.0, 0.0])
               Position of the camera in the body-fixed frame, in meters. Default is (0.0, 0.0, 0.0).

           Examples
           --------
           In this example, we add a camera aligned with the y axis:

           .. code-block:: python

                    from tudatpy.dynamics.environment_setup import add_camera
                    add_camera(body, "Camera", [np.pi/2.0, 0.0, 0.0])

        )doc" );

    m.def( "get_ground_station_list", &tss::getGroundStationsLinkEndList, py::arg( "body" ), R"doc(

         Retrieve the link-end identifiers of the ground stations on a body.

         Parameters
         ----------
         body : tudatpy.dynamics.environment.Body
             Body on which the ground stations are defined.

         Returns
         -------
         list[tuple[str, str]]
             List of body-name and station-name pairs, with one entry for each ground station.

      )doc" );

    // Relativistic time converter helpers
    py::class_< tss::DirectRelativisticTimeConverterSettings< STATE_SCALAR_TYPE, TIME_TYPE >,
                std::shared_ptr< tss::DirectRelativisticTimeConverterSettings< STATE_SCALAR_TYPE, TIME_TYPE > > >(
            m, "DirectRelativisticTimeConverterSettings", R"doc(

        Settings container for constructing a direct relativistic time converter.

     )doc" );

    m.def( "direct_relativistic_time_converter_settings",
           &directRelativisticTimeConverterSettings,
           py::arg( "barycentric_to_bodycentric_settings" ),
           py::arg( "integrator_settings" ),
           py::arg( "bodycentric_to_topocentric_settings" ) =
                   std::vector< std::shared_ptr< tp::RelativisticTimeStatePropagatorSettings< double, double > > >( ),
           R"doc(

 Create settings for a direct relativistic time converter.

 This function combines:

 1. One barycentric↔body-centered conversion settings object, and
 2. Zero or more body-centered↔topocentric conversion settings objects

 into a single converter-settings object for one body.

 The ``barycentric_to_bodycentric_settings`` input should be created with:

 - :func:`~tudatpy.dynamics.propagation_setup.propagator.first_order_bodycentric_relativistic_time_settings`.

 Each entry in ``bodycentric_to_topocentric_settings`` should typically be created with:

 - :func:`~tudatpy.dynamics.propagation_setup.propagator.bodycentered_to_topocentric_time_settings`.

 This function only assembles converter settings. Use
 :func:`~set_relativistic_time_converters` to attach them to bodies.

 Parameters
 ----------
 barycentric_to_bodycentric_settings : RelativisticTimePropagatorSettings
     Settings object defining the barycentric↔body-centered leg.
 integrator_settings : IntegratorSettings
     Numerical integrator settings used when creating the direct converter.
 bodycentric_to_topocentric_settings : list[RelativisticTimePropagatorSettings], optional
     Optional list of settings objects defining body-centered↔topocentric legs.
     Each list entry typically corresponds to one reference point/station.

 Returns
 -------
 DirectRelativisticTimeConverterSettings
     Settings object used by :func:`~set_relativistic_time_converters`.

        )doc" );

    m.def( "set_relativistic_time_converters",
           &setRelativisticTimeConverters,
           py::arg( "bodies" ),
           py::arg( "converter_settings" ),
           R"doc(

 Attach relativistic time converters to bodies.

 This function takes the converter settings assembled with
 :func:`~direct_relativistic_time_converter_settings` and instantiates the
 corresponding converter models in the provided system of bodies.

 For each entry in ``converter_settings``, Tudat sets up:

 - one barycentric↔body-centered conversion leg (first- or second-order), and
 - zero or more body-centered↔topocentric conversion legs.

 The key of each dictionary entry is typically the associated body name, while
 the converter content is defined by the corresponding
 :class:`~DirectRelativisticTimeConverterSettings` object.

 The converter settings used here are typically created from:

 - :func:`~tudatpy.dynamics.propagation_setup.propagator.first_order_bodycentric_relativistic_time_settings`
   for the barycentric↔body-centered leg, and
 - :func:`~tudatpy.dynamics.propagation_setup.propagator.bodycentered_to_topocentric_time_settings`
   for optional topocentric legs.

 After this function returns, each configured body can provide time-scale
 differences through
 :func:`~tudatpy.dynamics.environment.Body.get_time_scale_converter`.

 Parameters
 ----------
 bodies : SystemOfBodies
     The system of bodies to which time converters are attached.
 converter_settings : dict[str, DirectRelativisticTimeConverterSettings]
     Mapping from identifiers (typically body names) to direct converter
     settings objects. Each entry creates one relativistic time converter
     configuration.

 Returns
 -------
 None
     This function modifies ``bodies`` in place by attaching converter models.

        )doc" );

    //        m.def("get_target_elevation_angles",
    //              &tss::getTargetElevationAngles,
    //              py::arg( "observing_body" ),
    //              py::arg( "target_body" ),
    //              py::arg( "station_name" ),
    //              py::arg( "times" ) );

    //        auto system_model_setup =
    //        m.def_submodule("system_models");
    //        gravity_field_variation::expose_system_model_setup(system_model_setup);
}

}  // namespace environment_setup
}  // namespace dynamics
}  // namespace tudatpy
