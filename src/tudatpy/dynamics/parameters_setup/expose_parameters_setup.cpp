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
#include "expose_parameters_setup.h"

#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudatpy/kernelExternTemplatesParameters.h"
#include "tudat/simulation/estimation_setup/createEstimatableParametersFactory.h"

namespace py = pybind11;
namespace tep = tudat::estimatable_parameters;
namespace tom = tudat::observation_models;
namespace tp = tudat::propagators;
namespace tss = tudat::simulation_setup;
namespace tba = tudat::basic_astrodynamics;

namespace tudatpy
{
namespace dynamics
{
namespace parameters_setup
{

void expose_parameters_setup_types( py::module& m )
{
    py::enum_< tp::EnvironmentModelsToUpdate >( m, "EnvironmentModelsToUpdate", R"doc(

         Enumeration of physical environment models that can be updated.

      )doc" )
            .value( "body_translational_state_update",
                    tp::EnvironmentModelsToUpdate::body_translational_state_update,
                    R"doc(Update the body translational state model after a state or parameter perturbation.)doc" )
            .value( "body_rotational_state_update",
                    tp::EnvironmentModelsToUpdate::body_rotational_state_update,
                    R"doc(Update the body rotational state model after a state or parameter perturbation.)doc" )
            .value( "spherical_harmonic_gravity_field_update",
                    tp::EnvironmentModelsToUpdate::spherical_harmonic_gravity_field_update,
                    R"doc(Update the spherical harmonic gravity field model after a state or parameter perturbation.)doc" )
            .value( "body_mass_update",
                    tp::EnvironmentModelsToUpdate::body_mass_update,
                    R"doc(Update the body mass model after a state or parameter perturbation.)doc" )
            .value( "body_mass_distribution_update",
                    tp::EnvironmentModelsToUpdate::body_mass_distribution_update,
                    R"doc(Update the body mass distribution model after a state or parameter perturbation.)doc" )
            .value( "body_segment_orientation_update",
                    tp::EnvironmentModelsToUpdate::body_segment_orientation_update,
                    R"doc(Update the body segment orientation model after a state or parameter perturbation.)doc" )
            .value( "vehicle_flight_conditions_update",
                    tp::EnvironmentModelsToUpdate::vehicle_flight_conditions_update,
                    R"doc(Update the vehicle flight conditions model after a state or parameter perturbation.)doc" )
            .value( "radiation_source_model_update",
                    tp::EnvironmentModelsToUpdate::radiation_source_model_update,
                    R"doc(Update the radiation source model model after a state or parameter perturbation.)doc" )
            .value( "cannonball_radiation_pressure_target_model_update",
                    tp::EnvironmentModelsToUpdate::cannonball_radiation_pressure_target_model_update,
                    R"doc(

         Update the cannonball radiation pressure target model model after a state or parameter perturbation.

      )doc" )
            .value( "panelled_radiation_pressure_target_model_update",
                    tp::EnvironmentModelsToUpdate::panelled_radiation_pressure_target_model_update,
                    R"doc(Update the panelled radiation pressure target model model after a state or parameter perturbation.)doc" )
            .value( "climate_model_update",
                    tp::EnvironmentModelsToUpdate::climate_model_update,
                    R"doc(Update the climate model model after a state or parameter perturbation.)doc" )
            .value( "space_time_metric_update",
                    tp::EnvironmentModelsToUpdate::space_time_metric_update,
                    R"doc(Update the space time metric model after a state or parameter perturbation.)doc" )
            .export_values( );

    py::enum_< tep::EstimatebleParametersEnum >( m, "EstimatableParameterTypes", R"doc(

         Enumeration of model parameters that are available for estimation.
         In order to establish a parameter estimation settings for a parameter of a certain type, use the function dedicated to this parameter type.
         Note that not all of the listed types might be accessible via functions in the python interface yet.


      )doc" )
            .value( "arc_wise_initial_body_state_type",
                    tep::EstimatebleParametersEnum::arc_wise_initial_body_state,
                    R"doc(Estimatable parameter for arc-wise initial body state.)doc" )
            .value( "initial_body_state_type",
                    tep::EstimatebleParametersEnum::initial_body_state,
                    R"doc(Estimatable parameter for initial body state.)doc" )
            .value( "initial_rotational_body_state_type",
                    tep::EstimatebleParametersEnum::initial_rotational_body_state,
                    R"doc(Estimatable parameter for initial rotational body state.)doc" )
            .value( "gravitational_parameter_type",
                    tep::EstimatebleParametersEnum::gravitational_parameter,
                    R"doc(Estimatable parameter for gravitational parameter.)doc" )
            .value( "constant_drag_coefficient_type",
                    tep::EstimatebleParametersEnum::constant_drag_coefficient,
                    R"doc(Estimatable parameter for constant drag coefficient.)doc" )
            .value( "radiation_pressure_coefficient_type",
                    tep::EstimatebleParametersEnum::radiation_pressure_coefficient,
                    R"doc(Estimatable parameter for radiation pressure coefficient.)doc" )
            .value( "three_coefficient_radiation_pressure_coefficients_type",
                    tep::EstimatebleParametersEnum::three_coefficient_radiation_pressure_coefficients,
                    R"doc(Estimatable parameter for three coefficient radiation pressure coefficients.)doc" )
            .value( "marsden_acceleration_coefficients_type",
                    tep::EstimatebleParametersEnum::marsden_acceleration_coefficients,
                    R"doc(Estimatable parameter for the Marsden acceleration coefficients.)doc" )
            .value( "marsden_time_offset_type",
                    tep::EstimatebleParametersEnum::marsden_time_offset,
                    R"doc(Estimatable parameter for the Marsden acceleration time offset.)doc" )
            .value( "arc_wise_radiation_pressure_coefficient_type",
                    tep::EstimatebleParametersEnum::arc_wise_radiation_pressure_coefficient,
                    R"doc(Estimatable parameter for arc-wise radiation pressure coefficient.)doc" )
            .value( "spherical_harmonics_cosine_coefficient_block_type",
                    tep::EstimatebleParametersEnum::spherical_harmonics_cosine_coefficient_block,
                    R"doc(Estimatable parameter for spherical harmonics cosine coefficient block.)doc" )
            .value( "spherical_harmonics_sine_coefficient_block_type",
                    tep::EstimatebleParametersEnum::spherical_harmonics_sine_coefficient_block,
                    R"doc(Estimatable parameter for spherical harmonics sine coefficient block.)doc" )
            .value( "constant_rotation_rate_type",
                    tep::EstimatebleParametersEnum::constant_rotation_rate,
                    R"doc(Estimatable parameter for constant rotation rate.)doc" )
            .value( "rotation_pole_position_type",
                    tep::EstimatebleParametersEnum::rotation_pole_position,
                    R"doc(Estimatable parameter for rotation pole position.)doc" )
            .value( "constant_additive_observation_bias_type",
                    tep::EstimatebleParametersEnum::constant_additive_observation_bias,
                    R"doc(Estimatable parameter for constant additive observation bias.)doc" )
            .value( "shared_observation_bias_type",
                    tep::EstimatebleParametersEnum::shared_observation_bias,
                    R"doc(Estimatable parameter for shared observation bias.)doc" )
            .value( "relative_gravitational_parameter_rate_type",
                    tep::EstimatebleParametersEnum::relative_gravitational_parameter_rate,
                    R"doc(Estimatable parameter for the relative rate of the gravitational parameter of a body.)doc" )
            .value( "arcwise_constant_additive_observation_bias_type",
                    tep::EstimatebleParametersEnum::arcwise_constant_additive_observation_bias,
                    R"doc(Estimatable parameter for arc-wise constant additive observation bias.)doc" )
            .value( "constant_relative_observation_bias_type",
                    tep::EstimatebleParametersEnum::constant_relative_observation_bias,
                    R"doc(Estimatable parameter for constant relative observation bias.)doc" )
            .value( "arcwise_constant_relative_observation_bias_type",
                    tep::EstimatebleParametersEnum::arcwise_constant_relative_observation_bias,
                    R"doc(Estimatable parameter for arc-wise constant relative observation bias.)doc" )
            .value( "ppn_parameter_gamma_type",
                    tep::EstimatebleParametersEnum::ppn_parameter_gamma,
                    R"doc(Estimatable parameter for PPN parameter gamma.)doc" )
            .value( "ppn_parameter_beta_type",
                    tep::EstimatebleParametersEnum::ppn_parameter_beta,
                    R"doc(Estimatable parameter for PPN parameter beta.)doc" )
            .value( "displacement_love_number_type",
                    tep::EstimatebleParametersEnum::displacement_love_number,
                    R"doc(Estimatable parameter for the displacement Love number of the basic tidal deformation of a body.)doc" )
            .value( "displacement_shida_number_type",
                    tep::EstimatebleParametersEnum::displacement_shida_number,
                    R"doc(Estimatable parameter for the displacement Shida number of the basic tidal deformation of a body.)doc" )
            .value( "ground_station_position_type",
                    tep::EstimatebleParametersEnum::ground_station_position,
                    R"doc(Estimatable parameter for ground station position.)doc" )
            .value( "ground_station_linear_velocity_type",
                    tep::EstimatebleParametersEnum::ground_station_linear_velocity,
                    R"doc(Estimatable parameter for the body-fixed velocity of the linear motion of a ground station.)doc" )
            .value( "camera_pointing_correction_type",
                    tep::EstimatebleParametersEnum::camera_pointing_correction,
                    R"doc(Estimatable parameter for camera pointing correction.)doc" )
            .value( "equivalence_principle_lpi_violation_parameter_type",
                    tep::EstimatebleParametersEnum::equivalence_principle_lpi_violation_parameter,
                    R"doc(Estimatable parameter for equivalence principle lpi violation parameter.)doc" )
            .value( "empirical_acceleration_coefficients_type",
                    tep::EstimatebleParametersEnum::empirical_acceleration_coefficients,
                    R"doc(Estimatable parameter for empirical acceleration coefficients.)doc" )  // TO EXPOSE
            .value( "arc_wise_empirical_acceleration_coefficients_type",
                    tep::EstimatebleParametersEnum::arc_wise_empirical_acceleration_coefficients,
                    R"doc(Estimatable parameter for arc-wise empirical acceleration coefficients.)doc" )  // TO EXPOSE
            .value( "full_degree_tidal_love_number_type",
                    tep::EstimatebleParametersEnum::full_degree_tidal_love_number,
                    R"doc(Estimatable parameter for full degree tidal love number.)doc" )  // TO EXPOSE
            .value( "single_degree_variable_tidal_love_number_type",
                    tep::EstimatebleParametersEnum::single_degree_variable_tidal_love_number,
                    R"doc(Estimatable parameter for single degree variable tidal love number.)doc" )
            .value( "direct_dissipation_tidal_time_lag_type",
                    tep::EstimatebleParametersEnum::direct_dissipation_tidal_time_lag,
                    R"doc(Estimatable parameter for direct dissipation tidal time lag.)doc" )
            .value( "mean_moment_of_inertia_type",
                    tep::EstimatebleParametersEnum::mean_moment_of_inertia,
                    R"doc(Estimatable parameter for mean moment of inertia.)doc" )
            .value( "arc_wise_constant_drag_coefficient_type",
                    tep::EstimatebleParametersEnum::arc_wise_constant_drag_coefficient,
                    R"doc(Estimatable parameter for arc-wise constant drag coefficient.)doc" )
            .value( "periodic_spin_variation_type",
                    tep::EstimatebleParametersEnum::periodic_spin_variation,
                    R"doc(Estimatable parameter for periodic spin variation.)doc" )
            .value( "polar_motion_amplitude_type",
                    tep::EstimatebleParametersEnum::polar_motion_amplitude,
                    R"doc(Estimatable parameter for polar motion amplitude.)doc" )
            .value( "core_factor_type", tep::EstimatebleParametersEnum::core_factor, R"doc(Estimatable parameter for core factor.)doc" )
            .value( "free_core_nutation_rate_type",
                    tep::EstimatebleParametersEnum::free_core_nutation_rate,
                    R"doc(Estimatable parameter for free core nutation rate.)doc" )
            .value( "desaturation_delta_v_values_type",
                    tep::EstimatebleParametersEnum::desaturation_delta_v_values,
                    R"doc(Estimatable parameter for desaturation delta v values.)doc" )
            .value( "constant_time_drift_observation_bias_type",
                    tep::EstimatebleParametersEnum::constant_time_drift_observation_bias,
                    R"doc(Estimatable parameter for constant time drift observation bias.)doc" )
            .value( "arc_wise_time_drift_observation_bias_type",
                    tep::EstimatebleParametersEnum::arc_wise_time_drift_observation_bias,
                    R"doc(Estimatable parameter for arc-wise time drift observation bias.)doc" )
            .value( "global_polynomial_clock_corrections_type",
                    tep::EstimatebleParametersEnum::global_polynomial_clock_corrections,
                    R"doc(Estimatable parameter for global polynomial clock corrections.)doc" )
            .value( "arc_wise_polynomial_clock_corrections_type",
                    tep::EstimatebleParametersEnum::arc_wise_polynomial_clock_corrections,
                    R"doc(Estimatable parameter for arc-wise polynomial clock corrections.)doc" )
            .value( "inverse_tidal_quality_factor_type",
                    tep::EstimatebleParametersEnum::inverse_tidal_quality_factor,
                    R"doc(Estimatable parameter for inverse tidal quality factor.)doc" )
            .value( "radiation_pressure_target_perpendicular_direction_scaling_factor_type",
                    tep::EstimatebleParametersEnum::source_perpendicular_direction_radiation_pressure_scaling_factor,
                    R"doc(Estimatable parameter for radiation pressure target perpendicular direction scaling factor.)doc" )
            .value( "radiation_pressure_target_direction_scaling_factor_type",
                    tep::EstimatebleParametersEnum::source_direction_radiation_pressure_scaling_factor,
                    R"doc(Estimatable parameter for radiation pressure target direction scaling factor.)doc" )
            .value( "drag_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::drag_component_scaling_factor,
                    R"doc(Estimatable parameter for drag component scaling factor.)doc" )
            .value( "side_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::side_component_scaling_factor,
                    R"doc(Estimatable parameter for side component scaling factor.)doc" )
            .value( "lift_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::lift_component_scaling_factor,
                    R"doc(Estimatable parameter for lift component scaling factor.)doc" )
            .value( "arc_wise_drag_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::arc_wise_drag_component_scaling_factor,
                    R"doc(Estimatable parameter for arc-wise drag component scaling factor.)doc" )
            .value( "arc_wise_side_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::arc_wise_side_component_scaling_factor,
                    R"doc(Estimatable parameter for arc-wise side component scaling factor.)doc" )
            .value( "arc_wise_lift_component_scaling_factor_type",
                    tep::EstimatebleParametersEnum::arc_wise_lift_component_scaling_factor,
                    R"doc(Estimatable parameter for arc-wise lift component scaling factor.)doc" )
            .value( "rtg_force_vector_type",
                    tep::EstimatebleParametersEnum::rtg_force_vector,
                    R"doc(Estimatable parameter for RTG force vector.)doc" )
            .value( "area_to_mass_scaling_factor_type",
                    tep::EstimatebleParametersEnum::area_to_mass_scaling_factor,
                    R"doc(Estimatable parameter for area-to-mass scaling factor.)doc" )
            .value( "rtg_force_vector_magnitude_type",
                    tep::EstimatebleParametersEnum::rtg_force_vector_magnitude,
                    R"doc(Estimatable parameter for RTG force vector magnitude.)doc" )
            .value( "exponential_atmosphere_base_density_type",
                    tep::EstimatebleParametersEnum::exponential_atmosphere_base_density,
                    R"doc(Estimatable parameter for exponential atmosphere base density.)doc" )
            .value( "exponential_atmosphere_scale_height_type",
                    tep::EstimatebleParametersEnum::exponential_atmosphere_scale_height,
                    R"doc(Estimatable parameter for exponential atmosphere scale height.)doc" )
            .value( "arc_wise_exponential_atmosphere_base_density_type",
                    tep::EstimatebleParametersEnum::arc_wise_exponential_atmosphere_base_density,
                    R"doc(Estimatable parameter for arc-wise exponential atmosphere base density.)doc" )
            .value( "arc_wise_exponential_atmosphere_scale_height_type",
                    tep::EstimatebleParametersEnum::arc_wise_exponential_atmosphere_scale_height,
                    R"doc(Estimatable parameter for arc-wise exponential atmosphere scale height.)doc" )
            .value( "specular_reflectivity_type",
                    tep::EstimatebleParametersEnum::specular_reflectivity,
                    R"doc(Estimatable parameter for specular reflectivity.)doc" )
            .value( "diffuse_reflectivity_type",
                    tep::EstimatebleParametersEnum::diffuse_reflectivity,
                    R"doc(Estimatable parameter for diffuse reflectivity.)doc" )
            .value( "energy_accommodation_coefficient_type",
                    tep::EstimatebleParametersEnum::energy_accommodation_coefficient,
                    R"doc(Estimatable parameter for energy accommodation coefficient.)doc" )
            .value( "normal_accommodation_coefficient_type",
                    tep::EstimatebleParametersEnum::normal_accommodation_coefficient,
                    R"doc(Estimatable parameter for normal accommodation coefficient.)doc" )
            .value( "tangential_accommodation_coefficient_type",
                    tep::EstimatebleParametersEnum::tangential_accommodation_coefficient,
                    R"doc(Estimatable parameter for tangential accommodation coefficient.)doc" )
            .value( "normal_velocity_at_wall_ratio_type",
                    tep::EstimatebleParametersEnum::normal_velocity_at_wall_ratio,
                    R"doc(Estimatable parameter for normal velocity at wall ratio.)doc" )
            .value( "initial_mass_state_type",
                    tep::EstimatebleParametersEnum::initial_mass_state,
                    R"doc(Estimatable parameter for initial mass state.)doc" )
            .value( "scaled_longitude_libration_amplitude_type",
                    tep::EstimatebleParametersEnum::scaled_longitude_libration_amplitude,
                    R"doc(Estimatable parameter for scaled longitude libration amplitude.)doc" )
            .value( "constant_thrust_magnitude_parameter_type",
                    tep::EstimatebleParametersEnum::constant_thrust_magnitude_parameter,
                    R"doc(Estimatable parameter for constant thrust magnitude.)doc" )
            .value( "constant_specific_impulse_type",
                    tep::EstimatebleParametersEnum::constant_specific_impulse,
                    R"doc(Estimatable parameter for constant specific impulse.)doc" )
            .value( "constant_time_observation_bias_type",
                    tep::EstimatebleParametersEnum::constant_time_observation_bias,
                    R"doc(Estimatable parameter for constant time observation bias.)doc" )
            .value( "arc_wise_time_observation_bias_type",
                    tep::EstimatebleParametersEnum::arc_wise_time_observation_bias,
                    R"doc(Estimatable parameter for arc-wise time observation bias.)doc" )
            .value( "yarkovsky_parameter_type",
                    tep::EstimatebleParametersEnum::yarkovsky_parameter,
                    R"doc(Estimatable parameter for Yarkovsky acceleration parameter.)doc" )
            .value( "custom_estimated_parameter_type",
                    tep::EstimatebleParametersEnum::custom_estimated_parameter,
                    R"doc(Estimatable parameter for custom parameter.)doc" )
            .value( "reference_point_position_type",
                    tep::EstimatebleParametersEnum::reference_point_position,
                    R"doc(Estimatable parameter for reference point position.)doc" )
            .value( "polynomial_gravity_field_variation_amplitudes_type",
                    tep::EstimatebleParametersEnum::polynomial_gravity_field_variation_amplitudes,
                    R"doc(Estimatable parameter for polynomial gravity field variation amplitudes.)doc" )
            .value( "periodic_gravity_field_variation_amplitudes_type",
                    tep::EstimatebleParametersEnum::periodic_gravity_field_variation_amplitudes,
                    R"doc(Estimatable parameter for periodic gravity field variation amplitudes.)doc" )
            .value( "mode_coupled_tidal_love_numbers_type",
                    tep::EstimatebleParametersEnum::mode_coupled_tidal_love_numbers,
                    R"doc(Estimatable parameter for mode-coupled tidal Love numbers.)doc" )
            .value( "nominal_rotation_pole_position_type",
                    tep::EstimatebleParametersEnum::nominal_rotation_pole_position,
                    R"doc(Estimatable parameter for nominal rotation pole position.)doc" )
            .value( "rotation_pole_position_rate_type",
                    tep::EstimatebleParametersEnum::rotation_pole_position_rate,
                    R"doc(Estimatable parameter for rotation pole position rate.)doc" )
            .value( "rotation_longitudinal_libration_terms_type",
                    tep::EstimatebleParametersEnum::rotation_longitudinal_libration_terms,
                    R"doc(Estimatable parameter for rotation longitudinal libration terms.)doc" )
            .value( "rotation_pole_libration_terms_type",
                    tep::EstimatebleParametersEnum::rotation_pole_libration_terms,
                    R"doc(Estimatable parameter for rotation pole libration terms.)doc" )
            .value( "full_acceleration_scaling_factor_type",
                    tep::EstimatebleParametersEnum::full_acceleration_scaling_factor,
                    R"doc(Estimatable parameter for full acceleration scaling factor.)doc" )

            .export_values( );

    py::enum_< tba::EmpiricalAccelerationComponents >( m,
                                                       "EmpiricalAccelerationComponents",
                                                       R"doc(

         Enumeration of radial, along-track and cross-track empirical acceleration components.

      )doc" )
            .value( "radial_empirical_acceleration_component",
                    tba::EmpiricalAccelerationComponents::radial_empirical_acceleration_component,
                    R"doc(Radial empirical acceleration component in the local orbital frame.)doc" )
            .value( "along_track_empirical_acceleration_component",
                    tba::EmpiricalAccelerationComponents::along_track_empirical_acceleration_component,
                    R"doc(Along track empirical acceleration component in the local orbital frame.)doc" )
            .value( "across_track_empirical_acceleration_component",
                    tba::EmpiricalAccelerationComponents::across_track_empirical_acceleration_component,
                    R"doc(Across track empirical acceleration component in the local orbital frame.)doc" )
            .export_values( );

    py::enum_< tba::EmpiricalAccelerationFunctionalShapes >( m,
                                                             "EmpiricalAccelerationFunctionalShapes",
                                                             R"doc(

         Enumeration of constant, sine and cosine time dependence of an empirical acceleration component.

      )doc" )
            .value( "constant_empirical",
                    tba::EmpiricalAccelerationFunctionalShapes::constant_empirical,
                    R"doc(Constant empirical time dependence of an empirical acceleration.)doc" )
            .value( "sine_empirical",
                    tba::EmpiricalAccelerationFunctionalShapes::sine_empirical,
                    R"doc(Sine empirical time dependence of an empirical acceleration.)doc" )
            .value( "cosine_empirical",
                    tba::EmpiricalAccelerationFunctionalShapes::cosine_empirical,
                    R"doc(Cosine empirical time dependence of an empirical acceleration.)doc" )
            .export_values( );

    py::class_< tep::CustomAccelerationPartialSettings, std::shared_ptr< tep::CustomAccelerationPartialSettings > >(
            m, "CustomAccelerationPartialSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.parameters_setup.custom_analytical_partial`,
         :func:`~tudatpy.dynamics.parameters_setup.custom_numerical_partial`.

      )doc" );

    py::class_< tep::EstimatableParameterSettings, std::shared_ptr< tep::EstimatableParameterSettings > >( m,
                                                                                                           "EstimatableParameterSettings",
                                                                                                           R"doc(

         Base class to defining settings of parameter to be estimated.

         Functional (base) class for settings of model parameter to be estimated.
         Settings of simple parameters types are managed via this class, more complex parameter types are handled by specialised derivatives of this class.
         Instances of either base or derived class can be created via dedicated functions.





      )doc" )
            .def_readwrite( "custom_partial_settings",
                            &tep::EstimatableParameterSettings::customPartialSettings_,
                            R"doc(

         Custom acceleration partial settings associated with this estimatable parameter.

         :type: list[CustomAccelerationPartialSettings]

      )doc" )
            .def_readwrite( "parameter_identifier",
                            &tep::EstimatableParameterSettings::parameterType_,
                            R"doc(

Type and associated body of the parameter.

The identifier contains the type of the parameter, defined by the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterTypes` enumeration, the body and (if applicable) the reference point to which the parameter is associated.
The identifier is represented by a tuple of the form ``(parameter_type, (body_name, reference_point_name))``.
For observation bias parameters, the second string identifies the observation link instead of a single reference point:
``"<transmitter> --> <receiver> , <observable>"`` (with ``None`` for a missing link end), or, for shared observation biases,
``"<reference_point>:<link_end_type>:<observable>:<bias_type>"``. This identifier is identical to the
:attr:`~tudatpy.dynamics.parameters.EstimatableParameter.parameter_identifier` of the parameter created from these settings.

:type: tuple[ :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterTypes`, tuple[str, str] ]

                            )doc" );
}

void expose_parameters_setup( py::module& m )
{
    // # EstimatableParameterSettings --> EstimatableParameterSet #
    m.def( "create_parameter_set",
           &tss::createParametersToEstimate< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "parameter_settings" ),
           py::arg( "bodies" ),
           py::arg_v( "propagator_settings", std::shared_ptr< tp::PropagatorSettings< STATE_SCALAR_TYPE > >( ), "None" ),
           py::arg( "consider_parameters_names" ) = std::vector< std::shared_ptr< tep::EstimatableParameterSettings > >( ),
           py::arg( "print_parameter_order_warning" ) = true,
           R"doc(

 Function for creating a consolidated parameter from the given estimatable parameter settings.

 Function for creating a consolidated parameter from the given estimatable parameter settings.
 The function checks for consistency between the parameter settings and the models contained in the simulation setup (given by the `bodies` & and `propagator_settings` parameters).


 Parameters
 ----------
 parameter_settings : list[:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`]
     List of objects that define the settings for the parameters that are to be created. Each entry in this list is typically created by a call to a function in the :ref:`parameters_setup` module.

 bodies : :class:`~tudatpy.dynamics.environment.SystemOfBodies`
     Object consolidating all bodies and environment models, including ground station models, that constitute the physical environment.

 propagator_settings : :class:`~tudatpy.dynamics.propagation_setup.propagator.PropagatorSettings`
     Object containing the consolidated propagation settings of the simulation.

 consider_parameters_names : list[:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`] = []
     List of objects that define the settings for the considered parameters that are to be created. Each entry in this list is typically created by a call to a function in the :ref:`parameters_setup` module.

 print_parameter_order_warning : bool = True
     Flag to determine whether a warning is printed to the console if there are both scalar and vector parameters found.



 Returns
 -------
 :class:`~tudatpy.dynamics.parameters.EstimatableParameterSet`
     Instance of :class:`~tudatpy.dynamics.parameters.EstimatableParameterSet` class, consolidating all estimatable parameters and simulation models.

 Examples
 --------
 .. code-block:: python

     # Create bodies
     bodies = ...
     # Define parameters settings
     parameter_settings = ...
     # Create the parameters that will be estimated
     parameters_to_estimate = dynamics.parameters_setup.create_parameter_set(parameter_settings, bodies)

 This code snippet closely follows what is done in: `Full Estimation Example <https://github.com/tudat-team/tudatpy-examples/blob/master/estimation/full_estimation_example.ipynb>`_.




     )doc" );

    // ###############    Initial States
    // ################################

    m.def( "initial_states",
           &tss::getInitialStateParameterSettings< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "propagator_settings" ),
           py::arg( "bodies" ),
           py::arg( "arc_initial_times" ) = std::vector< double >( ),
           R"doc(

 Function for creating parameter settings for initial state parameters.

 Function for creating a parameter settings object for initial state parameters.
 The function uses the propagator settings to determine which type of initial state parameter (single/multi/hybrid-arc; translational/rotational/... dynamics) is to be estimated,
 e.g. if a single-arc translational state propagator is defined, the function will automatically create the parameters for the associated initial state parameter

 .. note::

    This function return lists of parameter settings objects.
    This means that the return of this function cannot simply be added to the parameter settings objects of single parameters in a list creation statement.
    Instead, list concatenation is recommended. Please see the following example:

 .. code-block:: python

    # define single estimatable parameters
    single_parameter_1 = ...
    single_parameter_2 = ...
    ...

    # bad: list creation statement --> will result in nested list, undesired!
    list_of_all_parameters = [dynamics.parameters_setup.initial_states(...), single_parameter_1, single_parameter_2, ...]

    # better: list concatenation --> will result in simple list, desired!
    list_of_all_parameters = dynamics.parameters_setup.initial_states(...) + [single_parameter_1, single_parameter_2, ...]

 Parameters
 ----------
 propagator_settings : :class:`~tudatpy.dynamics.propagation_setup.propagator.PropagatorSettings`
     Object containing the consolidated propagation settings of the simulation in the context of which the given model parameters are to be estimated.

 bodies : :class:`~tudatpy.dynamics.environment.SystemOfBodies`
     Object consolidating all bodies and environment models that constitute the physical environment.

 arc_initial_times : List[ float ] = []
     Initial times of arcs, only required if arc-wise propagation settings are passed via the `propagator_settings` object.

 Returns
 -------
 List[ :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` ]
     List of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` objects, one per component of each initial state in the simulation.

     )doc" );

    m.def( "initial_states_from_propagator_settings",
           &tep::initialStatesFromPropagatorSettings,
           R"doc(

 Function for creating parameter settings for the initial states of all propagated bodies.

 Function for creating parameter settings for the same initial states as :func:`~tudatpy.dynamics.parameters_setup.initial_states`, without
 providing the bodies and propagator settings. Which initial states are estimated (single/multi/hybrid-arc; translational/rotational/... dynamics)
 is determined from the propagator settings that are provided to :func:`~tudatpy.dynamics.parameters_setup.create_parameter_set`.
 This function returns a single settings object, which can be used directly in a list of parameter settings.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Settings for the initial states of all propagated bodies.

 Examples
 --------
 .. code-block:: python

     from tudatpy.dynamics import parameters_setup

     # Estimate the initial states of all propagated bodies, and the gravitational parameter of Jupiter
     parameter_settings = [
         parameters_setup.initial_states_from_propagator_settings(),
         parameters_setup.gravitational_parameter("Jupiter"),
     ]
     parameter_set = parameters_setup.create_parameter_set(parameter_settings, bodies, propagator_settings)

     )doc" );

    // ###############    Vehicle Model Parameters
    // ################################

    m.def( "constant_drag_coefficient",
           &tep::constantDragCoefficient,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for constant drag coefficients.

 Function for creating parameter settings object for a constant drag coefficient parameter :math:`C_{D}` (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` ).
 Using the constant drag coefficient as an estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.aerodynamic_coefficients.constant` aerodynamic interface (with :func:`~negative_aerodynamic_frame_coefficients` as input to ``force_coefficients_frame`` ) to be defined for the body specified by the ``body`` parameter
 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` acceleration

 The estimated parameter modifies the :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic`

 Parameters
 ----------
 body : str
     Name of the body, with whose drag acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's constant drag coefficient.







     )doc" );

    m.def( "arcwise_constant_drag_coefficient",
           &tep::arcwiseDragCoefficient,
           py::arg( "body" ),
           py::arg( "arc_initial_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise constant drag coefficients.

 Function for creating parameter settings object for arc-wise constant drag coefficients :math:`C_{D}`
 (arc-wise version of :func:`~tudatpy.dynamics.parameters_setup.constant_drag_coefficient`).
 Using the arc-wise constant drag coefficient as an estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.aerodynamic_coefficients.constant` aerodynamic interface to be defined for the body specified by the ``body`` parameter
 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` acceleration

 When using this parameter, whenever :math:`C_{D}` is required at a time :math:`t`, the index :math:`i` in the ``arc_initial_times`` ordered list is
 found for which :math:`t_{i}\le t<t_{i+1}` (or, if :math:`t` is larger than the largest value in the list, :math:`i` is set to be last index of the list),
 and the parameter entry representing :math:`C_{D,i}` will be used.

 .. note:: This parameter may be estimated for a single-arc propagation, or a multi-arc propagation. In the latter case, the arcs selected for the estimation of the drag coefficient may, but need not, correspond to the arcs used for a multi-arc propagation.

 Parameters
 ----------
 body : str
     Name of the body, with whose drag acceleration model the estimatable parameter is associated.
 arc_initial_times : List[ float ]
     Ordered list of times at which the arcs over which the drag coefficient is to be estimated will start.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ArcWiseDragCoefficientEstimatableParameterSettings` class
     for arc-wise treatment of the specified body's constant drag coefficient.

     )doc" );

    m.def( "drag_component_scaling",
           &tep::dragComponentScaling,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for aerodynamic drag scaling factor

 Function for creating parameter settings object for a scaling factor :math:`K` (initialized to 1.0) for the aerodynamic force along the drag direction
 (effectively scaling the drag coefficient :math:`C_{D}` (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` )

 Using the arc-wise constant drag coefficient as an estimatable parameter requires:

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` acceleration

 Note that, unlike the :func:`constant_drag_coefficient` parameter, this parameter does not modify the drag coefficient itself, but works
 regardless of the type of aerodynamic coefficients (in any frame, and with any dependencies). Using this parameter, the aerodynamic
 force along the drag direction is scaled (multiplied) by the factor :math:`K` during each function evaluation.

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class that define the settings. )doc" );

    m.def( "arcwise_drag_component_scaling",
           &tep::arcwiseDragComponentScaling,
           py::arg( "body" ),
           py::arg( "arc_initial_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise aerodynamic drag scaling factor

 Function for creating parameter settings object for an arcwise scaling factor :math:`K` (initialized to 1.0) for the aerodynamic force along the drag direction
 (effectively scaling the drag coefficient :math:`C_{D}` (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` )

 Using the arc-wise drag component scaling as an estimatable parameter requires:

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` acceleration

 Note that, unlike the :func:`constant_drag_coefficient` parameter, this parameter does not modify the drag coefficient itself, but works
 regardless of the type of aerodynamic coefficients (in any frame, and with any dependencies). Using this parameter, the aerodynamic
 force along the drag direction is scaled (multiplied) by the factor :math:`K` during each function evaluation.

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 arc_initial_times : List[ float ]
     Ordered list of starting times over which the component scaling parameters are to be applied.


 Returns
 -------
 ArcWiseAerodynamicScalingCoefficientEstimatableParameterSettings
     Settings for the arc-wise acceleration scaling parameter. )doc" );

    m.def( "side_component_scaling",
           &tep::sideComponentScaling,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for aerodynamic side force scaling factor

 As :func:`~drag_component_scaling`, but scales the force along the :math:`C_{S}` direction rather than the :math:`C_{D}` direction

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class that define the settings. )doc" );

    m.def( "arcwise_side_component_scaling",
           &tep::arcwiseSideComponentScaling,
           py::arg( "body" ),
           py::arg( "arc_initial_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise aerodynamic side force scaling factor

 As :func:`~arcwise_drag_component_scaling`, but scales the force along the :math:`C_{S}` direction rather than the :math:`C_{D}` direction

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 arc_initial_times : List[ float ]
     Ordered list of starting times over which the component scaling parameters are to be applied.


 Returns
 -------
 ArcWiseAerodynamicScalingCoefficientEstimatableParameterSettings
     Settings for the arc-wise acceleration scaling parameter. )doc" );

    m.def( "lift_component_scaling",
           &tep::liftComponentScaling,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for aerodynamic lift force scaling factor

 As :func:`~drag_component_scaling`, but scales the force along the :math:`C_{L}` direction rather than the :math:`C_{D}` direction

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class that define the settings. )doc" );

    m.def( "arcwise_lift_component_scaling",
           &tep::arcwiseLiftComponentScaling,
           py::arg( "body" ),
           py::arg( "arc_initial_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise aerodynamic lift force scaling factor

 As :func:`~arcwise_drag_component_scaling`, but scales the force along the :math:`C_{L}` direction rather than the :math:`C_{D}` direction

 Parameters
 ----------
 body : str
     Name of the body, with whose aerodynamic acceleration model the estimatable parameter is associated.

 arc_initial_times : List[ float ]
     Ordered list of starting times over which the component scaling parameters are to be applied.


 Returns
 -------
 ArcWiseAerodynamicScalingCoefficientEstimatableParameterSettings
     Settings for the arc-wise acceleration scaling parameter. )doc" );

    m.def( "radiation_pressure_coefficient",
           &tep::radiationPressureCoefficient,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for radiation pressure coefficients.

 Function for creating parameter settings object for a radiation pressure coefficient  :math:`C_{r}`.
 Using the radiation pressure coefficient as an estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target` radiation pressure target model to be defined for the body specified by the ``body`` parameter
 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure` acceleration (which, if the body has multiple target model defined, has the ``target_type`` input set to :attr:`~tudatpy.dynamics.environment_setup.radiation_pressure.RadiationPressureTargetModelType.cannonball_target`)


 Parameters
 ----------
 body : str
     Name of the body, with whose radiation pressure acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's radiation pressure coefficient.


     )doc" );

    m.def( "three_coefficient_radiation_pressure_coefficients",
           &tep::threeCoefficientRadiationPressureCoefficients,
           py::arg( "body" ),
           py::arg( "radiation_source" ),
           R"doc(

Creates settings for estimating the three constants of a three-coefficient radiation-pressure acceleration.

The resulting single vector parameter has size three and contains :math:`(A_1,A_2,A_3)` in square meters. It is
linked to every matching acceleration created with
:func:`~tudatpy.dynamics.propagation_setup.acceleration.three_coefficient_radiation_pressure` from
``radiation_source`` acting on ``body`` in the supplied propagator settings.

Parameters
----------
body : str
    Body undergoing the three-coefficient radiation-pressure acceleration.
radiation_source : str
    Body emitting the radiation and exerting the acceleration.

Returns
-------
EstimatableParameterSettings
    Settings for the size-three coefficient parameter.

)doc" );

    m.def( "arcwise_radiation_pressure_coefficient",
           &tep::arcwiseRadiationPressureCoefficient,
           py::arg( "body" ),
           py::arg( "arc_initial_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise radiation pressure coefficients.

 Function for creating parameter settings object for arc-wise radiation pressure coefficients :math:`C_{r}` (arc-wise version of :func:`~tudatpy.dynamics.parameters_setup.radiation_pressure_coefficient`).
 Using the radiation pressure coefficient as an estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target` radiation pressure target model to be defined for the body specified by the ``body`` parameter
 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure` acceleration (which, if the body has multiple target model defined, has the ``target_type`` input set to :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_target`)

 When using this parameter, whenever :math:`C_{r}` is required at a time :math:`t`, the index math:`i` in the ``arc_initial_times`` ordered list is
 found for which :math:`t_{i}\le t<t_{i+1}` (or, if :math:`t` is larger than the largest value in the list, :math:`i` is set to be last index of the list),
 and the parameter entry representing :math:`C_{r,i}` will be used.

 .. note:: This parameter may be estimated for a single-arc propagation, or a multi-arc propagation. In the latter case, the arcs selected for the estimation of the radiation pressure coefficient may, but need not, correspond to the arcs used for a multi-arc propagation.

 Parameters
 ----------
 body : str
     Name of the body, with whose radiation pressure acceleration model the estimatable parameter is associated.

 arc_initial_times : List[ float ]
     List of times at which the arcs over which the radiation pressure coefficient is to be estimated will start.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ArcWiseRadiationPressureCoefficientEstimatableParameterSettings` class
     for arc-wise treatment of the specified body's radiation pressure coefficient.

     )doc" );

    m.def( "radiation_pressure_target_direction_scaling",
           &tep::radiationPressureTargetDirectionScaling,
           py::arg( "target_body" ),
           py::arg( "source_body" ),
           R"doc(
 Function for creating parameter settings for a radiation pressure acceleration scaling factor in target direction.

 Function for creating parameter settings for scaling the radiation pressure acceleration component in the direction from the body
 undergoing the acceleration to the source model. When using this parameter, the radiation pressure :math:`\mathbf{a}` is decomposed into
 a component :math:`\mathbf{a}_{\parallel}` and :math:`\mathbf{a}_{\perp}`, such that :math:`\mathbf{a}=\mathbf{a}_{\parallel}+\mathbf{a}_{\perp}`,
 where the parallel direction is computed as the component parallel with the vector from the center of mass of the source direction to the center of mass of the target direction.
 The radiation pressure model has parameters :math:`c_{\parallel}` and :math:`c_{\perp}` (nominally set to unity) that modify the acceleration as:

 .. math::
    \mathbf{a}=c_{\parallel}\mathbf{a}_{\parallel}+c_{\perp}\mathbf{a}_{\perp}

 The present function creates settings for a parameter defining :math:`c_{\parallel}`

 Using this parameter requires:

 * The body specified by the ``target_body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure` acceleration exerted by ``source_body``

 Parameters
 ----------
 target_body : str
     Name of the body on which radiation pressure is exerted
 source_body : str
     Name of the body exerting the radiation pressure

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class defining parallel radiation pressure scaling

     )doc" );

    m.def( "radiation_pressure_target_perpendicular_direction_scaling",
           &tep::radiationPressureTargetPerpendicularDirectionScaling,
           py::arg( "target_body" ),
           py::arg( "source_body" ),
           R"doc(
 Function for creating parameter settings for a radiation pressure acceleration scaling factor perpendicular to target direction.

 Function for creating parameter settings for scaling the radiation pressure acceleration component perpendicular to the direction from the body
 undergoing the acceleration to the source model. The present function creates settings for a parameter defining :math:`c_{\perp}`,
 see :func:`~radiation_pressure_target_direction_scaling`

 Using this parameter requires:

 * The body specified by the ``target_body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure` acceleration exerted by ``source_body``

 Parameters
 ----------
 target_body : str
     Name of the body on which radiation pressure is exerted
 source_body : str
     Name of the body exerting the radiation pressure

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class defining parallel radiation pressure scaling

     )doc" );

    m.def( "specular_reflectivity",
           &tep::specularReflectivity,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the specular reflectivity of a panel group.

 Parameters
 ----------
 body : str
     Name of the body whose panel specular reflectivity is to be estimated.
 panel_group_id : str
     Identifier of the panel group.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` for specular reflectivity estimation.

     )doc" );

    m.def( "energy_accommodation_coefficient",
           &tep::energyAccommodationCoefficient,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the energy accommodation coefficient of a panel group.

 The panels selected by ``panel_group_id`` share one scalar estimated value. If their
 initial values differ, construction of the estimatable parameter replaces them by
 their arithmetic mean. This parameter affects the Sentman and Cook gas-surface
 interaction models. Its aerodynamic-coefficient partial is zero for the Storch,
 Newton, and constant-coefficient models.

 Parameters
 ----------
 body : str
     Name of the body whose panel energy accommodation coefficient is to be estimated.
 panel_group_id : str
     Panel type identifier selecting the group whose dimensionless coefficient is estimated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Settings for energy accommodation coefficient estimation.

     )doc" );

    m.def( "normal_accommodation_coefficient",
           &tep::normalAccommodationCoefficient,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the normal accommodation coefficient of a panel group.

 The panels selected by ``panel_group_id`` share one scalar estimated value. If their
 initial values differ, construction of the estimatable parameter replaces them by
 their arithmetic mean. This parameter affects the Storch gas-surface interaction
 model. Its aerodynamic-coefficient partial is zero for the Sentman, Cook, Newton,
 and constant-coefficient models.

 Parameters
 ----------
 body : str
     Name of the body whose panel normal accommodation coefficient is to be estimated.
 panel_group_id : str
     Panel type identifier selecting the group whose dimensionless coefficient is estimated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Settings for normal accommodation coefficient estimation.

     )doc" );

    m.def( "tangential_accommodation_coefficient",
           &tep::tangentialAccommodationCoefficient,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the tangential accommodation coefficient of a panel group.

 The panels selected by ``panel_group_id`` share one scalar estimated value. If their
 initial values differ, construction of the estimatable parameter replaces them by
 their arithmetic mean. This parameter affects the Storch gas-surface interaction
 model. Its aerodynamic-coefficient partial is zero for the Sentman, Cook, Newton,
 and constant-coefficient models.

 Parameters
 ----------
 body : str
     Name of the body whose panel tangential accommodation coefficient is to be estimated.
 panel_group_id : str
     Panel type identifier selecting the group whose dimensionless coefficient is estimated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Settings for tangential accommodation coefficient estimation.

     )doc" );

    m.def( "normal_velocity_at_wall_ratio",
           &tep::normalVelocityAtWallRatio,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the normal velocity at wall ratio of a panel group.

 The panels selected by ``panel_group_id`` share one scalar estimated value. If their
 initial values differ, construction of the estimatable parameter replaces them by
 their arithmetic mean. This parameter affects the Storch gas-surface interaction
 model. Its aerodynamic-coefficient partial is zero for the Sentman, Cook, Newton,
 and constant-coefficient models.

 Parameters
 ----------
 body : str
     Name of the body whose panel normal velocity at wall ratio is to be estimated.
 panel_group_id : str
     Panel type identifier selecting the group whose dimensionless ratio is estimated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Settings for normal velocity at wall ratio estimation.

     )doc" );

    m.def( "diffuse_reflectivity",
           &tep::diffuseReflectivity,
           py::arg( "body" ),
           py::arg( "panel_group_id" ),
           R"doc(
 Function for creating parameter settings for the diffuse reflectivity of a panel group.

 Parameters
 ----------
 body : str
     Name of the body whose panel diffuse reflectivity is to be estimated.
 panel_group_id : str
     Identifier of the panel group.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` for diffuse reflectivity estimation.

     )doc" );

    m.def( "empirical_accelerations",
           &tep::empiricalAccelerationMagnitudes,
           py::arg( "body" ),
           py::arg( "centralBody" ),
           py::arg( "acceleration_components" ),
           R"doc(

 Function for creating parameter settings for empirical acceleration magnitudes.

 Function for creating parameter settings object for empirical acceleration magnitudes.
 Using the empirical acceleration terms as estimatable parameters requires:

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.empirical` acceleration, which include constant (in RSW frame) terms

 Any subset of the directions and functional shapes  can be estimated. The values in the parameter
 vector are ordered first by functional shape (constant, sine, cosine) and then by component (radial, normal, cross-track)
 For instance, if all nine coefficients are estimated, they will be ordered as :math:`\mathbf{a}_{R,\text{const.}},\mathbf{a}_{R,\text{sine}},\mathbf{a}_{R,\text{cosine}},\mathbf{a}_{S,\text{const.}},\mathbf{a}_{S,\text{sine}},\mathbf{a}_{S,\text{cosine}},\mathbf{a}_{W,\text{const.}},\mathbf{a}_{W,\text{sine}},\mathbf{a}_{W,\text{cosine}}`
 Any non-estimated components will be left to the values at which they were initialized.

 Parameters
 ----------
 body : str
     Name of the body, with whose empirical acceleration model the estimatable parameter is associated.

 centralBody : str
     Name of the central body of the empirical acceleration model (of which the gravitational parameter is extracted to compute the true anomaly, and w.r.t. which the RSW directions are determined). This body is the same as the body considered to be 'exerting' the empirical acceleration

 acceleration_components : dict[ EmpiricalAccelerationComponents, list[ EmpiricalAccelerationFunctionalShapes] ]
     Dictionary of components of the empirical acceleration which are to be estimated. There are two 'degrees of freedom' in these components: the direction of the acceleration (e.g. R, S or W direction) and the temporal signature (constant, sine of true anomaly or cosine of true anomaly). With this input, any subset may be selected. This parameter is a dictionary, with the key denoting the direction of the acceleration, and the value a list of the temporal signatures to estimate for this empirical acceleration direction.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.EmpiricalAccelerationEstimatableParameterSettings` class
     for the specified body's empirical acceleration terms.

     )doc" );

    m.def( "constant_empirical_acceleration_terms",
           &tep::constantEmpiricalAccelerationMagnitudes,
           py::arg( "body" ),
           py::arg( "centralBody" ),
           R"doc(

 Function for creating parameter settings for constant empirical acceleration terms.

 As :func:`~tudatpy.dynamics.parameters_setup.empirical_accelerations`, but only using the constant R, S and W components (no sine or cosine term estimation). This function is added as a function of convenience


 Parameters
 ----------
 body : str
     Name of the body, with whose empirical acceleration model the estimatable parameter is associated.

 centralBody : str
     Name of the central body of the empirical acceleration model (of which the gravitational parameter is extracted to compute the true anomaly, and w.r.t. which the RSW directions are determined). This body is the same as the body considered to be 'exerting' the empirical acceleration

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.EmpiricalAccelerationEstimatableParameterSettings` class
     for the specified body's empirical acceleration terms.


     )doc" );

    m.def( "full_empirical_acceleration_terms",
           &tep::empiricalAccelerationMagnitudesFull,
           py::arg( "body" ),
           py::arg( "centralBody" ),
           R"doc(

 Function for creating parameter settings for empirical acceleration magnitudes for all components.

 As :func:`~tudatpy.dynamics.parameters_setup.empirical_accelerations`, but using selecting all nine components. This function is added as a function of convenience

 Parameters
 ----------
 body : str
     Name of the body, with whose empirical acceleration model the estimatable parameter is associated.

 centralBody : str
     Name of the central body of the empirical acceleration model (of which the gravitational parameter is extracted to compute the true anomaly, and w.r.t. which the RSW directions are determined). This body is the same as the body considered to be 'exerting' the empirical acceleration

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.EmpiricalAccelerationEstimatableParameterSettings` class
     for the specified body's empirical acceleration terms.

     )doc" );

    m.def( "arcwise_empirical_accelerations",
           &tep::arcWiseEmpiricalAccelerationMagnitudes,
           py::arg( "body" ),
           py::arg( "centralBody" ),
           py::arg( "acceleration_components" ),
           py::arg( "arc_start_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise empirical acceleration magnitudes.

 Function for creating parameter settings object for arc-wise empirical acceleration magnitudes (arc-wise version of :func:`~tudatpy.dynamics.parameters_setup.empirical_accelerations`).
 Using the empirical acceleration terms as estimatable parameters requires:

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.empirical` acceleration, which include constant (in RSW frame) terms

 When using this parameter, whenever an empirical acceleration is required at a time :math:`t`, the index math:`i` in the ``arc_initial_times`` ordered list is
 found for which :math:`t_{i}\le t<t_{i+1}` (or, if :math:`t` is larger than the largest value in the list, :math:`i` is set to be last index of the list),
 and the parameter values representing empirical acceleration components in arc :math:`i` will be used.

 .. note:: This parameter may be estimated for a single-arc propagation, or a multi-arc propagation. In the latter case, the arcs selected for the estimation of the radiation pressure coefficient may, but need not, correspond to the arcs used for a multi-arc propagation.


 Parameters
 ----------
 body : str
     Name of the body, with whose empirical acceleration model the estimatable parameter is associated.
 centralBody : str
     Name of the central body of the empirical acceleration model (of which the gravitational parameter is extracted to compute the true anomaly, and w.r.t. which the RSW directions are determined). This body is the same as the body considered to be 'exerting' the empirical acceleration
 acceleration_components : Dict[ EmpiricalAccelerationComponents, List[ EmpiricalAccelerationFunctionalShapes] ]
     Dictionary of components of the empirical acceleration which are to be estimated. There are two 'degrees of freedom' in these components: the direction of the acceleration (e.g. R, S or W direction) and the temporal signature (constant, sine of true anomaly or cosine of true anomaly). With this input, any subset may be selected. This parameter is a dictionary, with the key denoting the direction of the acceleration, and the value a list of the temporal signatures to estimate for this empirical acceleration direction.
 arc_initial_times : List[ float ]
     List of times at which the arcs over which the empirical accelerations are to be estimated will start.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.EmpiricalAccelerationEstimatableParameterSettings` class
     for the specified body's arc-wise empirical acceleration terms.



     )doc" );

    m.def( "arcwise_constant_empirical_acceleration_terms",
           &tep::constantArcWiseEmpiricalAccelerationMagnitudes,
           py::arg( "body" ),
           py::arg( "centralBody" ),
           py::arg( "arc_start_times" ),
           R"doc(

 Function for creating parameter settings for arc-wise constant empirical acceleration terms.

 As :func:`~tudatpy.dynamics.parameters_setup.arcwise_empirical_accelerations`, but only using the constant R, S and W components (no sine or cosine term estimation). This function is added as a function of convenience

 Parameters
 ----------
 body : str
     Name of the body, with whose empirical acceleration model the estimatable parameter is associated.

 centralBody : str
     Name of the central body of the empirical acceleration model (of which the gravitational parameter is extracted to compute the true anomaly, and w.r.t. which the RSW directions are determined). This body is the same as the body considered to be 'exerting' the empirical acceleration

 arc_initial_times : List[ float ]
     List of times at which the arcs over which the empirical accelerations are to be estimated will start.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.EmpiricalAccelerationEstimatableParameterSettings` class
     for the specified body's arc-wise constant empirical acceleration terms.


     )doc" );

    m.def( "quasi_impulsive_shots",
           &tep::quasiImpulsiveShots,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for quasi-impulsive shots.

 Function for creating parameter settings object for so-called 'quasi-impulsive shots', such as desaturation maneuvers.
 With this parameter, the total :math:`\Delta \mathbf{V}` vector of a set of such maneuvers can be estimated (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.quasi_impulsive_shots_acceleration` for mathematical details).
 Using the quasi-impulsive shots as an estimatable parameter requires:

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.quasi_impulsive_shots_acceleration` acceleration

 .. note:: this parameter considers *all* shots/maneuvers used in the above acceleration model, and estimates the value of the 'delta_v_values' input of this acceleration.

 Parameters
 ----------
 body : str
     Name of the body, with which the quasi-impulsive shot estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's quasi-impulsive shots







     )doc" );

    // ###############    Gravity Model Parameters
    // ################################

    m.def( "gravitational_parameter",
           &tep::gravitationalParameter,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a massive body's gravitational parameter.

 Function for creating parameter settings object for the gravitational parameter of massive bodies.
 Using the gravitational parameter as estimatable parameter requires:

 * The body specified by the ``body`` parameter to be endowed with a gravity field (see :ref:`gravity_field` module for options)
 * Any dynamical or observational model to depend on the gravitational parameter of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose gravitational model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's gravitational parameter.







     )doc" );

    m.def( "spherical_harmonics_c_coefficients",
           py::overload_cast< const std::string, const int, const int, const int, const int >( &tep::sphericalHarmonicsCosineBlock ),
           py::arg( "body" ),
           py::arg( "minimum_degree" ),
           py::arg( "minimum_order" ),
           py::arg( "maximum_degree" ),
           py::arg( "maximum_order" ),
           R"doc(

 Function for creating parameter settings for the cosine coefficients of body's spherical harmonics gravitational model.

 Function for creating parameter settings object for the spherical harmonics cosine-coefficients (:math:`\bar{C}_{lm}`) of a body with a spherical harmonic gravity field. Using this function, a 'full' set of spherical harmonic coefficients between an minimum/maximum degree/order are estimated. For instance, for minimum degree/order of 2/0, and maximum degree/order 4/4, all spherical harmonic cosine coefficients of degrees 2, 3 and 4 are estimated. If the maximum degree/order is set to 4/2, only coefficients with an order of 0, 1 and 2 are included. The entries in the parameter are sorted first by degree, and then by order (both ascending, i.e., :math:`\bar{C}_{20}, \bar{C}_{21}, \bar{C}_{22}, \bar{C}_{30}, \bar{C}_{31}, ...`).
 Using the spherical harmonics cosine coefficients as estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.gravity_field.spherical_harmonic` (or derived) gravity model to be defined for the body specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the estimated cosine coefficients of the body specified by the ``body`` parameter. Typically, this dependency will be a :func:`~tudatpy.dynamics.propagation_setup.acceleration.spherical_harmonic_gravity` acceleration


 Parameters
 ----------
 body : str
     Name of the body, with whose gravitational model the estimatable parameters are associated.

 minimum_degree : int
     Minimum degree of c-coefficients to be included.
 minimum_order : int
     Minimum order of c-coefficients to be included.
 maximum_degree : int
     Maximum degree of c-coefficients to be included.
 maximum_order : int
     Maximum order of c-coefficients to be included.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.SphericalHarmonicEstimatableParameterSettings` class
     for the applicable spherical harmonics c-coefficients of the specified body's gravitational model.

 Examples
 --------

 In the following example, all cosine coefficients of the Jupiter gravity field from degree/order 2/0 to 4/4 are set up as parameter:

 .. code-block:: python

        from tudatpy.dynamics import parameters_setup

        sh_parameter = parameters_setup.spherical_harmonics_c_coefficients(
            "Jupiter", minimum_degree=2, minimum_order=0, maximum_degree=4, maximum_order=4
        )

     )doc" );

    m.def( "spherical_harmonics_c_coefficients_block",
           py::overload_cast< const std::string, std::vector< std::pair< int, int > > >( &tep::sphericalHarmonicsCosineBlock ),
           py::arg( "body" ),
           py::arg( "block_indices" ),
           R"doc(

 Function for creating parameter settings for the cosine coefficients of body's spherical harmonics gravitational model.

 As :class:`~tudatpy.dynamics.parameters_setup.spherical_harmonics_c_coefficients`, but with a manually defined set of coefficients.


 Parameters
 ----------
 body : str
     Name of the body, with whose gravitational model the estimatable parameters are associated.

 block_indices : List[ tuple[int, int] ]
     List of block indices. The length of this list can be arbitrary, as long as the pairs are unique.
     For each pair, the first value is the degree and the second the order of the coefficient to be included.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.SphericalHarmonicEstimatableParameterSettings` class
     for the applicable spherical harmonics c-coefficients of the specified body's gravitational model.

 Examples
 --------

 In the following example, the cosine coefficients of degree/order 2/0, 2/1, 2/2, 3/0, and 4/0 of the Jupiter gravity field are set up as parameter:

 .. code-block:: python

        from tudatpy.dynamics import parameters_setup

        sh_parameter = parameters_setup.spherical_harmonics_c_coefficients_block(
            "Jupiter", [(2, 0), (2, 1), (2, 2), (3, 0), (4, 0)]
        )

     )doc" );

    m.def( "zonal_block_indices",
           &tep::getZonalBlockIndices,
           py::arg( "minimum_degree" ),
           py::arg( "maximum_degree" ),
           py::arg( "additional_indices" ) = std::vector< std::pair< int, int > >( ),
           R"doc(

 Function for creating the list of degrees and orders of a body's zonal gravity field coefficients.

 The list contains the zonal coefficients (order 0) from the minimum to the maximum degree, and can be used as ``block_indices`` in
 :func:`~tudatpy.dynamics.parameters_setup.spherical_harmonics_c_coefficients_block`. Other coefficients can be added after the zonal coefficients.


 Parameters
 ----------
 minimum_degree : int
     Minimum degree of the zonal coefficients.
 maximum_degree : int
     Maximum degree of the zonal coefficients.
 additional_indices : List[ tuple[int, int] ], default = []
     Degree and order of other coefficients, which are added after the zonal coefficients.

 Returns
 -------
 List[ tuple[int, int] ]
     Degree and order of each coefficient.

 Examples
 --------

 In the following example, the zonal coefficients of Jupiter from degree 2 to 24, followed by the cosine coefficients of degree/order 2/1 and 2/2, are set up as parameter:

 .. code-block:: python

        from tudatpy.dynamics import parameters_setup

        sh_parameter = parameters_setup.spherical_harmonics_c_coefficients_block(
            "Jupiter", parameters_setup.zonal_block_indices(2, 24, [(2, 1), (2, 2)])
        )

     )doc" );

    m.def( "spherical_harmonics_s_coefficients",
           py::overload_cast< const std::string, const int, const int, const int, const int >( &tep::sphericalHarmonicsSineBlock ),
           py::arg( "body" ),
           py::arg( "minimum_degree" ),
           py::arg( "minimum_order" ),
           py::arg( "maximum_degree" ),
           py::arg( "maximum_order" ),
           R"doc(

 Function for creating parameter settings for the sine coefficients of body's spherical harmonics gravitational model.

 Function for creating parameter settings object for the spherical harmonics sine-coefficients (:math:`\bar{S}_{lm}`) of a body with a spherical harmonic gravity field. Using this function, a 'full' set of spherical harmonic coefficients between an minimum/maximum degree/order are estimated. For instance, for minimum degree/order of 2/1 (there is no order 0 sine coefficient), and maximum degree/order 4/4, all spherical harmonic sine coefficients of degrees 2, 3 and 4 are estimated. If the maximum degree/order is set to 4/2, only coefficients with an order of 1 and 2 are included. The entries in the parameter are sorted first by degree, and then by order (both ascending, i.e., :math:`\bar{S}_{21}, \bar{S}_{22}, \bar{S}_{31}, ...`).
 Using the spherical harmonics cosine coefficients as estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.gravity_field.spherical_harmonic` (or derived) gravity model to be defined for the body specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the estimated cosine coefficients of the body specified by the ``body`` parameter. Typically, this dependency will be a :func:`~tudatpy.dynamics.propagation_setup.acceleration.spherical_harmonic_gravity` acceleration


 Parameters
 ----------
 body : str
     Name of the body, with whose gravitational model the estimatable parameters are associated.

 minimum_degree : int
     Minimum degree of s-coefficients to be included.
 minimum_order : int
     Minimum order of s-coefficients to be included.
 maximum_degree : int
     Maximum degree of s-coefficients to be included.
 maximum_order : int
     Maximum order of s-coefficients to be included.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.SphericalHarmonicEstimatableParameterSettings` class
     for the applicable spherical harmonics s-coefficients of the specified body's gravitational model.







     )doc" );

    m.def( "spherical_harmonics_s_coefficients_block",
           py::overload_cast< const std::string, std::vector< std::pair< int, int > > >( &tep::sphericalHarmonicsSineBlock ),
           py::arg( "body" ),
           py::arg( "block_indices" ),
           R"doc(

 Function for creating parameter settings for the sine coefficients of body's spherical harmonics gravitational model.

 As :class:`~tudatpy.dynamics.parameters_setup.spherical_harmonics_s_coefficients`, but with a manually defined set of coefficients.


 Parameters
 ----------
 body : str
     Name of the body, with whose gravitational model the estimatable parameters are associated.

 block_indices : List[ tuple[int, int] ]
     List of block indices. The length of this list can be arbitrary, as long as the pairs are unique.
     For each pair, the first value is the degree and the second the order of the coefficient to be included.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.SphericalHarmonicEstimatableParameterSettings` class
     for the applicable spherical harmonics s-coefficients of the specified body's gravitational model.







     )doc" );

    // ###############    Rotation Model Parameters
    // ################################

    m.def( "mean_moment_of_inertia",
           &tep::meanMomentOfInertia,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's mean moment of inertia.

 Function for creating parameter settings object for a body's mean moment of inertia.
 In most cases, the mean moment of inertia will not influence the dynamics/observation directly and sensitivity to this parameter will not be included. The dynamics/observation will be sensitive to this parameter if the rotational dynamics of a relevant body is estimated.
 Using the mean moment of inertia as estimatable parameter requires:

 * The estimation of an initial rotational state of the body specified by the ``body`` parameter
 * Gravity-derived rigid-body properties for that body, configured with
   :func:`~tudatpy.dynamics.environment_setup.rigid_body.from_gravity_field`,
   a spherical-harmonic gravity field including degree two, and a finite scaled mean moment of inertia.

 The estimated value is the scaled mean moment of inertia :math:`(I_{xx}+I_{yy}+I_{zz})/(3MR^2)`.
 Explicitly prescribed inertia tensors cannot be used with this parameter.


 Parameters
 ----------
 body : str
     Name of the body, with whose body model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's mean moment of inertia.







     )doc" );

    m.def( "constant_rotation_rate",
           &tep::constantRotationRate,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's constant rotation rate.

 Function for creating parameter settings object for a body's constant rotation rate parameter.
 Using the constant rotation rate as estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple` or :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple_from_spice` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's constant spin rate.

     )doc" );

    m.def( "rotation_pole_position",
           &tep::rotationPolePosition,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's rotation pole position.

 Function for creating parameter settings object for a body's rotation pole position, parameterized by the constant pole rotation angles (:math:`\alpha` and :math:`\delta`).
 Using the rotation pole position as estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple` or :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple_from_spice` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's rotation pole position.







     )doc" );

    m.def( "core_factor",
           &tep::coreFactor,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's core factor.

 Function for creating parameter settings object for a body's core factor.
 Using the core factor as estimatable parameter requires

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's core factor.







     )doc" );

    m.def( "free_core_nutation_rate",
           &tep::freeCoreNutationRate,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's free core nutation rate.

 Function for creating parameter settings object for a body's free core nutation rate.
 Using the free core nutation rate as estimatable parameter requires

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's free core nutation rate.







     )doc" );

    m.def( "periodic_spin_variations",
           &tep::periodicSpinVariations,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's periodic spin variations.

 Function for creating parameter settings object for a body's periodic spin variation parameters.
 Using the mean moment of inertia as estimatable parameter requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's periodic spin variations.







     )doc" );

    m.def( "polar_motion_amplitudes",
           &tep::polarMotionAmplitudes,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's polar motion amplitudes.

 Function for creating parameter settings object for a body's polar motion amplitudes.
 Using the polar motion amplitudes as estimatable parameter requires

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter


 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's polar motion amplitudes.
     )doc" );

    m.def( "iau_rotation_model_pole",
           &tep::iauRotationModelNominalPoleParameterSettings,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's nominal pole position in an IAU rotation model

 Function for creating parameter settings for a body's nominal pole position in an IAU rotation model
 Using this requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter

 This parameter estimates the :math:`[\alpha_{0},\delta_{0}]` variables of the :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model

 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`

     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's property

     )doc" );

    m.def( "iau_rotation_model_pole_rate",
           &tep::iauRotationModelPoleRateParameterSettings,
           py::arg( "body" ),
           R"doc(

 Function for creating parameter settings for a body's pole precession rate in an IAU rotation model

 Function for creating parameter settings for a body's pole precession rate in an IAU rotation model
 Using this requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter

 This parameter estimates the :math:`[\dot{\alpha},\dot{\delta}]` variables of the :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model

 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`

     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's property

     )doc" );

    m.def( "iau_rotation_model_longitudinal_librations",
           &tep::iauRotationModelLongitudinalLibrationParameterSettings,
           py::arg( "body" ),
           py::arg( "libration_angular_frequencies" ),
           R"doc(

 Function for creating parameter settings for a body's longitudinal libration amplitudes in an IAU rotation model

 Function for creating parameter settings for a body's longitudinal libration amplitudes in an IAU rotation model
 Using this requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter

 This parameter estimates a list of :math:`W_{i}` variables of the :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model.
 The values of :math:`i` for which :math:`W_{i}` is estimated is defined by the ``libration_angular_frequencies`` input, which defines the
 corresponding :math:`\omega_{W_i}` values for which the librations are to be estimated. Note that the parameters are ordered as in
 the ``libration_angular_frequencies`` vector.

 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.
 libration_angular_frequencies : List[ float ]
     List of angular frequencies (:math:`\omega_{W_i}`) at which longitudinal libration amplitudes (:math:`W_{i}`) are to be included in estimatable parameter.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`

     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's property

     )doc" );

    m.def( "iau_rotation_model_pole_librations",
           &tep::iauRotationModelPoleLibrationParameterSettings,
           py::arg( "body" ),
           py::arg( "libration_angular_frequencies" ),
           R"doc(

 Function for creating parameter settings for a body's pole libration amplitudes in an IAU rotation model

 Function for creating parameter settings for a body's pole libration amplitudes in an IAU rotation model
 Using this requires:

 * A :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model specified by the ``body`` parameter
 * Any dynamical or observational model to depend on the rotation model of the body specified by the ``body`` parameter

 This parameter estimates the libration amplitude :math:`\alpha_{i}` and :math:`\delta_{i}` variables of the :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model` rotation model.
 The values of :math:`i` for which the amplitudes is estimated is defined by the ``libration_angular_frequencies`` input, which defines the
 corresponding :math:`\omega_{alpha_i}` (:math:`=\omega_{\delta_i}`) values for which the amplitudes are to be estimated.
 Note that the parameters are ordered [:math:`\alpha_{i}`, :math:`\delta_{i}`, :math:`\alpha_{i+1}`, :math:`\alpha_{i+1}`, ...], where the index :math:`i` follows the order of the frequency terms provided in the ``libration_angular_frequencies`` input argument.

 Parameters
 ----------
 body : str
     Name of the body, with whose rotation model the estimatable parameter is associated.
 libration_angular_frequencies : List[ float ]
     List of angular frequencies (:math:`\omega_{alpha_i}` (:math:`=\omega_{\delta_i}`)) at which pole libration amplitudes (:math:`\alpha_{i}`, :math:`\delta_{i}`) are to be included in estimatable parameter.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`

     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's property

     )doc" );

    // ###############   Observation Model Parameters
    // ################################

    m.def(
            "shared_observation_bias",
            // Convert optional Python arguments to the defaults used by the C++ shared-bias factory.
            []( tom::ObservationBiasTypes biasType,
                tom::ObservableType observableType,
                tom::LinkEndType linkEndType,
                const tom::LinkEndId& linkEndId,
                const py::object& arcStartTimes,
                const py::object& timeLinkEnd ) {
                return tep::sharedObservationBias(
                        biasType,
                        observableType,
                        linkEndType,
                        linkEndId,
                        arcStartTimes.is_none( ) ? std::vector< double >( ) : arcStartTimes.cast< std::vector< double > >( ),
                        timeLinkEnd.is_none( ) ? tom::unidentified_link_end : timeLinkEnd.cast< tom::LinkEndType >( ) );
            },
            py::arg( "bias_type" ),
            py::arg( "observable_type" ),
            py::arg( "link_end_type" ),
            py::arg( "link_end_id" ),
            py::arg( "arc_start_times" ) = py::none( ),
            py::arg( "time_link_end" ) = py::none( ),
            R"doc(
Create one estimatable bias shared by all observation links matching a selector.

Each selected observation model must already contain exactly one bias of the
requested type, optionally within a combined bias. Initial values must agree
unless the shared parameter value is explicitly set before its first binding.
This assignment initializes the first set of models only. Reusing the parameter
set for another estimator takes initial values from the new model settings;
updates made while bound, including estimation updates, do not override them.
A bias component can be owned by only one estimated parameter: overlapping
ordinary or shared bias parameters are rejected.
The matching body and reference-point name are both compared exactly.

Parameters
----------
bias_type : tudatpy.estimation.observable_models_setup.biases.ObservationBiasTypes
    Supports constant_absolute_bias, constant_relative_bias,
    arc_wise_constant_absolute_bias, constant_time_bias, and arc_wise_time_bias.
    Relative biases are component-wise fractions.
observable_type : ObservableType
    Observable whose biases are shared.
link_end_type : LinkEndType
    Role of the shared link end, e.g. receiver.
link_end_id : LinkEndId
    Body and reference point of the shared link end.
arc_start_times : list[float], optional
    Required for arc-wise biases; finite, strictly increasing start times.
    Every matching model must use these same arcs.
time_link_end : LinkEndType, optional
    Event time used to select the active arc, defaulting to link_end_type.
    Reception and transmission times differ by the light travel time.
    For time biases, this is also the event whose time is shifted, and every
    matching model must use the same link end. Omit for other constant biases.

Returns
-------
EstimatableParameterSettings
    One vector parameter of observable size, or observable size times the number
    of arcs. Values are ordered by arc, then by observable component. Time biases
    have a single value (in seconds) per arc, independent of the observable size.
)doc" );

    m.def( "absolute_observation_bias",
           &tep::observationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           R"doc(

 Function for creating parameter settings for an absolute observation bias.

 Function for creating parameter settings object for an observation's absolute bias parameter.
 Using the absolute observation bias as estimatable parameter requires:

 * The observation model (corresponding to the `link_ends` and `observable_type`) to include an absolute bias (:func:`~tudatpy.estimation.observable_models_setup.biases.absolute_bias`)


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the biased observations.

 observable_type : ObservableType
     Observable type of the biased observations.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ConstantObservationBiasEstimatableParameterSettings`
     for the specified observation's arc-wise absolute bias.







     )doc" );

    m.def( "arcwise_absolute_observation_bias",
           &tep::arcwiseObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "arc_start_times" ),
           py::arg( "time_link_end" ),
           R"doc(

 Function for creating parameter settings for arc-wise absolute observation bias.

 Function for creating parameter settings object for the arc-wise treatment of an observation's absolute bias parameter.
 Using the arc-wise absolute observation bias as estimatable parameter requires

 * The observation model (corresponding to the `link_ends` and `observable_type`) to include an arc-wise absolute bias (:func:`~tudatpy.estimation.observable_models_setup.biases.arcwise_absolute_bias`)


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the biased observations.

 observable_type : ObservableType
     Observable type of the biased observations.
 arc_start_times : List[ float ]
     List of times at which the arcs over which the bias is to be estimated will start.
 time_link_end : LinkEndType
     The link end type (transmitter, receiver, etc.) at which the arc_start_times is evaluated.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ArcWiseConstantObservationBiasEstimatableParameterSettings`
     for the specified observation's arc-wise absolute bias.







     )doc" );

    m.def( "global_polynomial_clock_corrections",
           &tep::globalPolynomialClockCorrections,
           py::arg( "associated_body" ),
           py::arg( "associated_station" ),
           py::arg( "correction_powers" ),
           R"doc(

         Configure estimation of polynomial clock correction coefficients shared across clock arcs.

         ``associated_body`` and ``associated_station`` identify the clock; ``correction_powers`` lists the polynomial
         powers whose coefficients are estimated.

         Parameters
         ----------
         associated_body : str
             Name of the body whose clock parameters are estimated.
         associated_station : str
             Identifier of the ground station whose clock is estimated; an empty string selects the body's clock.
         correction_powers : list[int]
             Polynomial powers whose clock-correction coefficients are estimated.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "arc_wise_polynomial_clock_corrections",
           &tep::multiArcPolynomialClockCorrections,
           py::arg( "associated_body" ),
           py::arg( "associated_station" ),
           py::arg( "correction_powers" ),
           py::arg( "arc_indices" ),
           R"doc(

         Configure estimation of separate polynomial clock corrections on selected arcs.

         ``associated_body`` and ``associated_station`` identify the clock, ``correction_powers`` selects polynomial
         terms and ``arc_indices`` selects clock arcs.

         Parameters
         ----------
         associated_body : str
             Name of the body whose clock parameters are estimated.
         associated_station : str
             Identifier of the ground station whose clock is estimated; an empty string selects the body's clock.
         correction_powers : list[int]
             Polynomial powers whose clock-correction coefficients are estimated.
         arc_indices : list[int]
             Indices of the clock arcs whose correction coefficients are estimated.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "relative_observation_bias",
           &tep::relativeObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           R"doc(

 Function for creating parameter settings for an relative observation bias.

 Function for creating parameter settings object for an observation's relative bias parameter.
 Using the relative observation bias as estimatable parameter requires

 * The observation model (corresponding to the `link_ends` and `observable_type`) to include a relative bias (:func:`~tudatpy.estimation.observable_models_setup.biases.relative_bias`)

 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the biased observations.

 observable_type : ObservableType
     Observable type of the biased observations.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ConstantObservationBiasEstimatableParameterSettings`
     for the specified observation's arc-wise relative bias.







     )doc" );

    m.def( "arcwise_relative_observation_bias",
           &tep::arcwiseRelativeObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "arc_start_times" ),
           py::arg( "time_link_end" ),
           R"doc(

 Function for creating parameter settings for arc-wise absolute observation bias.

 Function for creating parameter settings object for the arc-wise treatment of an observation's relative bias parameter.
 Using the arc-wise relative observation bias as estimatable parameter requires

 * The observation model (corresponding to the `link_ends` and `observable_type`) to include an arc-wise relative bias (:func:`~tudatpy.estimation.observable_models_setup.biases.arcwise_relative_bias`)

 .. note:: This parameter may be estimated for a single-arc propagation, or a multi-arc propagation. In the latter case, the arcs selected for the estimation of the bias may, but need not, correspond to the arcs used for a multi-arc propagation.


 Parameters
 ----------
 link_ends : :class:`~tudatpy.estimation.observable_models_setup.links.LinkDefinition`
     Set of link ends that define the geometry of the biased observations.

 observable_type : ObservableType
     Observable type of the biased observations.
 arc_start_times : List[ float ]
     List of times at which the arcs over which the bias is to be estimated will start.
 time_link_end : LinkEndType
     The link end type (transmitter, receiver, etc.) at which the arc_start_times is evaluated.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` derived :class:`~tudatpy.dynamics.parameters_setup.ArcWiseConstantObservationBiasEstimatableParameterSettings`
     for the specified observation's arc-wise relative bias.

     )doc" );

    m.def( "time_drift_observation_bias",
           &tep::timeDriftObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "ref_epoch" ),
           py::arg( "time_link_end" ),
           R"doc(

         Configure estimation of an observation bias growing linearly with elapsed time from ``ref_epoch``.

         ``link_ends`` and ``observable_type`` identify the observations. ``time_link_end`` specifies the link end at
         which times are evaluated; ``ref_epoch`` is in seconds since J2000.

         Parameters
         ----------
         link_ends : dict[LinkEndType, LinkEndId]
             Definition of the bodies and reference points participating in the observation link.
         observable_type : ObservableType
             Type of observable to which the settings or measurements apply.
         ref_epoch : float
             Reference epoch for the linear bias drift, in seconds since J2000.
         time_link_end : LinkEndType
             Link end whose time is used when evaluating the bias drift.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "arcwise_time_drift_observation_bias",
           &tep::arcwiseTimeDriftObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "arc_start_times" ),
           py::arg( "ref_epochs" ),
           py::arg( "time_link_end" ),
           R"doc(

         Configure estimation of a separate linear observation-bias drift on each time arc.

         ``link_ends`` and ``observable_type`` identify the observations. ``arc_start_times`` and ``ref_epochs`` give
         arc boundaries and drift reference epochs in seconds since J2000; ``time_link_end`` defines their time
         reference.

         Parameters
         ----------
         link_ends : dict[LinkEndType, LinkEndId]
             Definition of the bodies and reference points participating in the observation link.
         observable_type : ObservableType
             Type of observable to which the settings or measurements apply.
         arc_start_times : list[float]
             Start epochs of the bias arcs, in seconds since J2000.
         ref_epochs : list[float]
             Reference epoch for the linear bias drift in each arc, in seconds since J2000.
         time_link_end : LinkEndType
             Link end whose time is used when evaluating the bias drift.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "constant_time_bias",
           &tep::timeObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "reference_link_end" ),
           R"doc(

         Configure estimation of a constant time-tag bias for ``link_ends`` and ``observable_type``.

         ``reference_link_end`` identifies the link end whose observation time tags are shifted.

         Parameters
         ----------
         link_ends : dict[LinkEndType, LinkEndId]
             Definition of the bodies and reference points participating in the observation link.
         observable_type : ObservableType
             Type of observable to which the settings or measurements apply.
         reference_link_end : LinkEndType
             Link end at which the observation epochs are defined.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "arcwise_time_bias",
           &tep::arcwiseTimeObservationBias,
           py::arg( "link_ends" ),
           py::arg( "observable_type" ),
           py::arg( "arc_start_times" ),
           py::arg( "reference_link_end" ),
           R"doc(

         Configure estimation of a separate time-tag bias on each arc for ``link_ends`` and ``observable_type``.

         ``arc_start_times`` gives arc boundaries in seconds since J2000, referenced to ``reference_link_end``.

         Parameters
         ----------
         link_ends : dict[LinkEndType, LinkEndId]
             Definition of the bodies and reference points participating in the observation link.
         observable_type : ObservableType
             Type of observable to which the settings or measurements apply.
         arc_start_times : list[float]
             Start epochs of the bias arcs, in seconds since J2000.
         reference_link_end : LinkEndType
             Link end at which the observation epochs are defined.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "ground_station_position",
           &tep::groundStationPosition,
           py::arg( "body" ),
           py::arg( "ground_station_name" ),
           R"doc(

 Function for creating parameter settings for ground station position bias.

 Function for creating parameter settings object for a ground station's body-fixed Cartesian position.
 Using the ground station position bias as estimatable parameter requires:

 * At least one observation model to rely on the specified ground station


 Parameters
 ----------
 body : str
     Body name identifying the body, with which the ground station is associated.
 ground_station_name : str
     Name which identifies the position-biased ground station.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified ground station's position bias.


     )doc" );

    m.def( "ground_station_linear_velocity",
           &tep::groundStationLinearVelocity,
           py::arg( "body" ),
           py::arg( "ground_station_name" ),
           R"doc(

 Function for creating parameter settings for ground station linear velocity.

 Function for creating parameter settings object for the body-fixed Cartesian velocity (in m/s) of a ground station's linear motion model.
 Using the ground station linear velocity as estimatable parameter requires:

 * The ground station to have a linear motion model (see :func:`~tudatpy.dynamics.environment_setup.ground_station.linear_station_motion`)
 * At least one observation model to rely on the specified ground station


 Parameters
 ----------
 body : str
     Body name identifying the body, with which the ground station is associated.
 ground_station_name : str
     Name which identifies the ground station with the linear motion model.
 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified ground station's linear velocity.


     )doc" );

    m.def( "displacement_love_number",
           &tep::displacementLoveNumber,
           py::arg( "deformed_body" ),
           py::arg( "degrees" ),
           R"doc(

Function for creating parameter settings for a body's displacement Love number :math:`h_{n}`.

Function for creating parameter settings for the displacement Love number :math:`h_{n}` of each of the given degrees :math:`n` of
a body's basic tidal deformation. The parameter has one entry per degree, and its value is used in all basic tidal deformation
models of the body. The displacement Shida number :math:`l_{n}` is estimated with a separate parameter
(see :func:`~tudatpy.dynamics.parameters_setup.displacement_shida_number`).

Using the displacement Love number as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.shape_deformation.basic_solid_body_tidal` shape deformation model of the ``deformed_body``, which includes each of the given degrees
* At least one observation model to rely on a ground station on the ``deformed_body``, of which the motion includes the body deformation


Parameters
----------
deformed_body : str
    Name of the body that is undergoing tidal deformation
degrees : list[int]
    Degree :math:`n` (2 or 3) of each Love number :math:`h_{n}` that is to be estimated

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's displacement Love number :math:`h_{n}` of each given degree


    )doc" );

    m.def( "displacement_shida_number",
           &tep::displacementShidaNumber,
           py::arg( "deformed_body" ),
           py::arg( "degrees" ),
           R"doc(

Function for creating parameter settings for a body's displacement Shida number :math:`l_{n}`.

Function for creating parameter settings for the displacement Shida number :math:`l_{n}` of each of the given degrees :math:`n` of
a body's basic tidal deformation. The parameter has one entry per degree, and its value is used in all basic tidal deformation
models of the body. The displacement Love number :math:`h_{n}` is estimated with a separate parameter
(see :func:`~tudatpy.dynamics.parameters_setup.displacement_love_number`).

Using the displacement Shida number as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.shape_deformation.basic_solid_body_tidal` shape deformation model of the ``deformed_body``, which includes each of the given degrees
* At least one observation model to rely on a ground station on the ``deformed_body``, of which the motion includes the body deformation


Parameters
----------
deformed_body : str
    Name of the body that is undergoing tidal deformation
degrees : list[int]
    Degree :math:`n` (2 or 3) of each Shida number :math:`l_{n}` that is to be estimated

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's displacement Shida number :math:`l_{n}` of each given degree


    )doc" );

    m.def( "reference_point_position",
           &tep::referencePointPosition,
           py::arg( "body" ),
           py::arg( "reference_point_name" ),
           R"doc(

         Configure estimation of the body-fixed Cartesian position of ``reference_point_name`` on ``body``, in meters.

         Parameters
         ----------
         body : str
             Name of the body for which the settings are created.
         reference_point_name : str
             Identifier of the body-fixed reference point whose position is estimated.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "camera_pointing_correction",
           &tep::cameraPointingCorrection,
           py::arg( "body" ),
           py::arg( "camera_name" ),
           R"doc(

 Function for creating parameter settings for a per-image camera pointing correction.

 Function for creating parameter settings object for the pointing corrections of a camera registered on a
 body. One correction, with three components, is estimated for each image taken with this camera. The images are
 known to the camera if it is created from tracking supplementary data, such as SUM or PSF data. Any other camera
 has a single correction, which applies to all its observations.

 The correction :math:`\boldsymbol{\theta}_{i}` of image :math:`i` modifies the rotation from the inertial frame
 :math:`I` to the camera frame :math:`C` as follows:

 .. math::
    \mathbf{R}^{(C/I)}_{i}=\Delta\mathbf{R}_{i}\mathbf{R}^{(C/I)}_{i,0}

 where :math:`\mathbf{R}^{(C/I)}_{i,0}` is the rotation of image :math:`i` without correction. The rotation matrix
 :math:`\Delta\mathbf{R}_{i}` rotates a position :math:`\mathbf{r}_{C}` in the camera frame by the angle
 :math:`\alpha_{i}=|\boldsymbol{\theta}_{i}|` about the axis
 :math:`\mathbf{e}_{i}=\boldsymbol{\theta}_{i}/|\boldsymbol{\theta}_{i}|`, expressed in the camera frame:

 .. math::
    \Delta\mathbf{R}_{i}\mathbf{r}_{C}=\mathbf{r}_{C}\cos\alpha_{i}+(\mathbf{e}_{i}\times\mathbf{r}_{C})\sin\alpha_{i}+\mathbf{e}_{i}(\mathbf{e}_{i}\cdot\mathbf{r}_{C})(1-\cos\alpha_{i})

 For small corrections, this reduces to :math:`\Delta\mathbf{R}_{i}\mathbf{r}_{C}\approx\mathbf{r}_{C}+\boldsymbol{\theta}_{i}\times\mathbf{r}_{C}`.

 The parameter values are the components of all corrections, in radians, with the :math:`N` images in time order
 (see :attr:`~tudatpy.dynamics.environment.Camera.picture_epochs`), so that the parameter has size :math:`3N`
 (with :math:`N=1` for a camera with a single correction):

 .. math::
    \mathbf{p}=[\theta_{0,x},\theta_{0,y},\theta_{0,z},\ldots,\theta_{N-1,x},\theta_{N-1,y},\theta_{N-1,z}]^{T}

 These values are stored in :attr:`~tudatpy.dynamics.environment.Camera.pointing_correction`, and are zero by default.

 Using it as estimatable parameter requires:

 * The body to carry a ``VehicleSystems`` with the named camera.
 * At least one pixel-coordinate observation model to rely on the specified camera.


 Parameters
 ----------
 body : str
     Body name identifying the body (spacecraft) carrying the camera.
 camera_name : str
     Name which identifies the camera whose pointing is corrected.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the camera pointing correction.


     )doc" );

    // ###############  Tidal Model Parameters
    // ################################

    m.def( "direct_tidal_dissipation_time_lag",
           py::overload_cast< const std::string&, const std::string& >( &tep::directTidalDissipationLagTime ),
           py::arg( "body" ),
           py::arg( "deforming_body" ),
           R"doc(

         Configure estimation of the direct tidal dissipation time lag of ``body``, in seconds.

         ``deforming_body`` is the name, or list of names, of bodies raising the tides associated with the estimated
         lag.

         Parameters
         ----------
         body : str
             Name of the body for which the settings are created.
         deforming_body : str
             Name of the body raising the tide.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "direct_tidal_dissipation_time_lag",
           py::overload_cast< const std::string&, const std::vector< std::string >& >( &tep::directTidalDissipationLagTime ),
           py::arg( "body" ),
           py::arg( "deforming_body" ),
           R"doc(

         Configure estimation of the direct tidal dissipation time lag of ``body``, in seconds.

         ``deforming_body`` is the name, or list of names, of bodies raising the tides associated with the estimated
         lag.

         Parameters
         ----------
         body : str
             Name of the body for which the settings are created.
         deforming_body : str
             Name of the body raising the tide.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "inverse_tidal_quality_factor",
           py::overload_cast< const std::string&, const std::string& >( &tep::inverseTidalQualityFactor ),
           py::arg( "body" ),
           py::arg( "deforming_body" ),
           R"doc(

         Configure estimation of the dimensionless inverse tidal quality factor of ``body``.

         ``deforming_body`` is the name, or list of names, of bodies raising the associated tides.

         Parameters
         ----------
         body : str
             Name of the body for which the settings are created.
         deforming_body : str
             Name of the body raising the tide.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "inverse_tidal_quality_factor",
           py::overload_cast< const std::string&, const std::vector< std::string >& >( &tep::inverseTidalQualityFactor ),
           py::arg( "body" ),
           py::arg( "deforming_body" ),
           R"doc(

         Configure estimation of the dimensionless inverse tidal quality factor of ``body``.

         ``deforming_body`` is the name, or list of names, of bodies raising the associated tides.

         Parameters
         ----------
         body : str
             Name of the body for which the settings are created.
         deforming_body : str
             Name of the body raising the tide.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "order_invariant_k_love_number",
           py::overload_cast< const std::string&, const int, const std::vector< std::string >&, const bool >(
                   &tep::orderInvariantKLoveNumber ),
           py::arg( "deformed_body" ),
           py::arg( "degree" ),
           py::arg( "deforming_bodies" ),
           py::arg( "use_complex_love_number" ) = 0,
           R"doc(

Function for creating parameter settings for a body's :math:`k_{l}` Love number.

Function for creating parameter settings for a body's :math:`k_{l}` Love number. When using this function,
we assume (for the case of degree 2 Love number) that :math:`k_{20}=k_{21}=k_{22}`. The estimation of
the Love number can be limited to a subset of the bodies that raise a tide on the body undergoing tidal deformation.

Using the :math:`k_{l}` Love number as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.solid_body_tide` gravity field variation model in the ``deformed_body`` (or one the more complex ones such as :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.solid_body_tide_degree_order_variable_k`). The parameter settings have to match the specifics of the variation model. For instance, if ``use_complex_love_number`` is set to true, the gravity field variation has to have been created using a complex Love number
* Any dynamical model to depend on the gravity field of the body specified by the ``deformed_body`` parameter


Parameters
----------
deformed_body : str
    Name of the body that is undergoing tidal deformation
degree : int
    Degree :math:`l` of the Love number :math:`k_{l}` that is to be estimated
deforming_bodies : list[str]
    List of bodies that raise a tide on ``deformed_body`` for which the single Love number defined by this setting is to be used.
    The bodies may belong to one or more separate ``solid_body_tide`` variation models.
    If the list is left empty, all compatible basic solid-body tide-raising bodies/models of ``deformed_body`` will be used.
    By using this parameter, the value of :math:`k_{l}` will be identical for the tides raised by each body in this list once
    parameter values are reset, even if they were different upon environment initialization
use_complex_love_number: bool
    Boolean defining whether the estimated Love number is real or imaginary

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's Love number :math:`k_{l}` for the tides raised by the specified bodies


    )doc" );

    m.def( "order_varying_k_love_number",
           py::overload_cast< const std::string&, const int, const std::vector< int >&, const std::vector< std::string >&, const bool >(
                   &tep::orderVaryingKLoveNumber ),
           py::arg( "deformed_body" ),
           py::arg( "degree" ),
           py::arg( "orders" ),
           py::arg( "deforming_bodies" ),
           py::arg( "use_complex_love_number" ),
           R"doc(

Function for creating parameter settings for a body's :math:`k_{lm}` Love numbers.

Function for creating parameter settings for a body's :math:`k_{lm}` Love numbers. When using this function,
we assume (for the case of degree 2 Love number) that :math:`k_{20}\neq k_{21}\neq k_{22}`. The estimation of
the Love numbers can be limited to a subset of the bodies that raise a tide on the body undergoing tidal deformation.

Using the :math:`k_{lm}` Love number as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.solid_body_tide_degree_order_variable_k` gravity field variation model in the ``deformed_body`` (or :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.solid_body_tide_degree_order_variable_complex_k` if ``use_complex_love_number`` is set to true)
* Any dynamical model to depend on the gravity field of the body specified by the ``deformed_body`` parameter


Parameters
----------
deformed_body : str
    Name of the body that is undergoing tidal deformation
degree : int
    Degree :math:`l` of the Love numbers :math:`k_{lm}` that are to be estimated
orders : list[int]
    Orders :math:`m` of the Love numbers :math:`k_{lm}` that are to be estimated
deforming_bodies : list[str]
    List of bodies that raise a tide on ``deformed_body`` for which the Love numbers defined by this setting is to be used. If the list is left empty, all tide-raising bodies will be used. By using this parameter, the values of :math:`k_{lm}` will be identical for the tides raised by each body in this list once parameter values are reset, even if they were different upon environment initialization
use_complex_love_number: bool
    Boolean defining whether the estimated Love number is real or imaginary

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's Love numbers :math:`k_{lm}` for the tides raised by the specified bodies


    )doc" );

    m.def( "mode_coupled_k_love_numbers",
           &tep::modeCoupledTidalLoveNumberEstimatableParameterSettings,
           py::arg( "deformed_body" ),
           py::arg( "love_number_indices" ),
           py::arg( "deforming_bodies" ),
           R"doc(

Function for creating parameter settings for a body's mode-coupled :math:`k_{lm}^{l'm'}` Love numbers.

Function for creating parameter settings for a body's :math:`k_{lm}^{l'm'}` Love numbers (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.mode_coupled_solid_body_tide model` details). The estimation of
the Love numbers can be limited to a subset of the bodies that raise a (mode-coupled) tide on the body undergoing tidal deformation.

Using the :math:`k_{lm}` Love number as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.mode_coupled_solid_body_tide` gravity field variation model in the ``deformed_body``.
* Any dynamical model to depend on the gravity field of the body specified by the ``deformed_body`` parameter


Parameters
----------
deformed_body : str
    Name of the body that is undergoing tidal deformation
love_number_indices : dict[tuple[int, int], list[tuple[int, int]]]
    Dictionary of Love number indices for each combination for forcing and response degree and order.
    The first tuple (key) is the forcing degree and order :math:`l,m`, the list of tuples (key) is the list of associated response degrees and orders :math:`l',m'`
    for which the Love numbers are to be estimated (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.mode_coupled_solid_body_tide` for mathematical definition))
deforming_bodies : list[str]
    List of bodies that raise a tide on ``deformed_body`` for which the Love numbers defined by this setting is to be used. If the list is left empty, all tide-raising bodies will be used. By using this parameter, the values of :math:`k_{lm}` will be identical for the tides raised by each body in this list once parameter values are reset, even if they were different upon environment initialization

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's mode-coupled Love numbers :math:`k_{lm}^{l'm'}` for the tides raised by the specified bodies

    )doc" );

    m.def( "polynomial_gravity_field_variation_amplitudes",
           &tep::polynomialGravityFieldVariationParameter,
           py::arg( "body_name" ),
           py::arg( "cosine_indices_per_power" ),
           py::arg( "sine_indices_per_power" ),
           R"doc(

Function for creating parameter settings for a body's polynomial gravity field amplitudes.

Function for creating parameter settings for a body's polynomial gravity field amplitudes :math:`K_{i,\bar{C}_{lm}}` and :math:`K_{i,\bar{S}_{lm}}`,
as defined in :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial`.

Using this settings as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` (or :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.single_power_polynomial`) gravity field variation model in the ``body_name``.
* Any dynamical model to depend on the gravity field of the body specified by the ``deformed_body`` parameter

When using this parameter, a subset of all the variation amplitudes defined in the gravity field variation model can be estimated. These are defined in the ``cosine_indices_per_power`` and ``sine_indices_per_power`` inputs

Parameters
----------
body_name : str
    Name of the body that is undergoing gravity field variation
cosine_indices_per_power : dict[int, list[tuple[int, int]]]
    Dictionary of powers :math:`i` (as keys) with list of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`K_{i,\bar{C}_{lm}}` as values (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)
sine_indices_per_power : dict[int, list[tuple[int, int]]]
    Dictionary of powers :math:`i` (as keys) with list of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`K_{i,\bar{S}_{lm}}` as values (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's polynomial gravity field variations

    )doc" );

    m.def( "periodic_gravity_field_variation_amplitudes",
           &tep::periodicGravityFieldVariationParameter,
           py::arg( "body_name" ),
           py::arg( "cosine_indices_per_period" ),
           py::arg( "sine_indices_per_period" ),
           R"doc(

Function for creating parameter settings for a body's polynomial gravity field variation amplitudes

Function for creating parameter settings for a body's polynomial gravity field variation amplitudes
:math:`A_{i,\bar{C}_{lm}}`, :math:`B_{i,\bar{C}_{lm}}`, :math:`A_{i,\bar{S}_{lm}}` and :math:`B_{i,\bar{S}_{lm}}`
as defined in :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.single_period_periodic`.

Using this settings as estimatable parameter requires:

* A :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.periodic` (or :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.single_period_periodic`) gravity field variation model in the ``body_name``.
* Any dynamical model to depend on the gravity field of the body specified by the ``deformed_body`` parameter

When using this parameter, a subset of all the variation amplitudes defined in the gravity field variation model can be estimated.
These are defined in the ``cosine_indices_per_period`` and ``sine_indices_per_period`` inputs

Parameters
----------
body_name : str
    Name of the body that is undergoing gravity field variation
cosine_indices_per_period : dict[int, list[tuple[int, int]]]
    Dictionary of frequency index :math:`i` (as keys; corresponding to frequency :math:`f_{i}`) with list of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`A_{i,\bar{C}_{lm}}` and :math:`B_{i,\bar{C}_{lm}}` as values (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.periodic` for mathematical definition)
sine_indices_per_period : dict[int, list[tuple[int, int]]]
    Dictionary of frequency index :math:`i` (as keys; corresponding to frequency :math:`f_{i}`) with list of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`A_{i,\bar{S}_{lm}}` and :math:`B_{i,\bar{S}_{lm}}` as values (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.periodic` for mathematical definition)

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's periodic gravity field variations

    )doc" );

    m.def( "monomial_gravity_field_variation_amplitudes",
           &tep::polynomialSinglePowerGravityFieldVariationParameter,
           py::arg( "body_name" ),
           py::arg( "power" ),
           py::arg( "cosine_indices" ),
           py::arg( "sine_indices" ),
           R"doc(
Function for creating parameter settings for a body's polynomial gravity field amplitudes at a single power.

Identical to :func:`~polynomial`, but for only a single power.

Parameters
----------
body_name : str
    Name of the body that is undergoing gravity field variation
power: int
    Power :math:`i` for which to estimate polynomial gravity field variations
cosine_indices: list[tuple[int, int]]
    List of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`K_{i,\bar{C}_{lm}}` (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)
sine_indices: list[tuple[int, int]]
    List of combinations of degrees :math:`l` and orders :math:`m` for which to estimate :math:`K_{i,\bar{S}_{lm}}` (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's polynomial gravity field variations

    )doc" );

    m.def( "monomial_full_block_gravity_field_variation_amplitudes",
           &tep::polynomialSinglePowerFullBlockGravityFieldVariationParameter,
           py::arg( "body_name" ),
           py::arg( "power" ),
           py::arg( "minimum_degree" ),
           py::arg( "minimum_order" ),
           py::arg( "maximum_degree" ),
           py::arg( "maximum_order" ),
           R"doc(

Function for creating parameter settings for a body's polynomial gravity field amplitudes at a single power.

Identical to :func:`~polynomial`, but for only a single power, and a full block of spherical harmonic coefficient degrees :math:`l` and orders :math`m`
For each degree :math:`l_{\text{min}}\le l \le l_{\text{max}}`, variations are estimated for all orders :math:`m_{\text{min}}\le m \le \left( \text{min}(m_{\text{max}},l) \right)`

Parameters
----------
body_name : str
    Name of the body that is undergoing gravity field variation
power: int
    Power :math:`i` for which to estimate polynomial gravity field variations
minimum_degree: int
    Minimum degree :math:`l_{\text{min}}` for which :math:`K_{i,\bar{C}_{lm}}` and :math:`K_{i,\bar{S}_{lm}}` are to be estimated (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)
minimum_order: int
    Minimum order :math:`m_{\text{min}}` for which :math:`K_{i,\bar{C}_{lm}}` and :math:`K_{i,\bar{S}_{lm}}` are to be estimated (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)
maximum_degree: int
    Maximum degree :math:`l_{\text{max}}` for which :math:`K_{i,\bar{C}_{lm}}` and :math:`K_{i,\bar{S}_{lm}}` are to be estimated (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)
maximum_order: int
    Maximum degree :math:`m_{\text{max}}` for which :math:`K_{i,\bar{C}_{lm}}` and :math:`K_{i,\bar{S}_{lm}}` are to be estimated (see :func:`~tudatpy.dynamics.environment_setup.gravity_field_variation.polynomial` for mathematical definition)

Returns
-------
:class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
    Object for the specified body's polynomial gravity field variations

    )doc" );

    m.def( "scaled_longitude_libration_amplitude",
           &tep::scaledLongitudeLibrationAmplitude,
           py::arg( "body_name" ),
           R"doc(

         Configure estimation of the scaled longitude libration amplitude of ``body_name``.

         Parameters
         ----------
         body_name : str
             Name of the body in the system of bodies.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    m.def( "yarkovsky_parameter",
           &tep::yarkovskyParameter,
           py::arg( "body_name" ),
           py::arg( "central_body_name" ) = "Sun",
           R"doc(

 Function for creating parameter settings for Yarkovsky parameter.

 Function for creating parameter settings for Yarkovsky acceleration parameter :math:`A_{2}` (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.yarkovsky`).

 * The body specified by the ``body`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.yarkovsky` acceleration with ``central_body_name`` as body exerting the acceleration

 Parameters
 ----------
 body : str
     Name of the body, with whose radiation pressure acceleration model the estimatable parameter is associated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the specified body's radiation pressure coefficient.


     )doc" );

    m.def( "relative_gravitational_parameter_rate",
           &tep::relativeGravitationalParameterRate,
           py::arg( "body_name" ),
           R"doc(

 Function for creating parameter settings for the relative rate of the gravitational parameter of a body.

 Function for creating parameter settings for the relative rate :math:`\rho=\dot{\mu}/\mu` [1/s] of the gravitational parameter
 of a body, in all :func:`~tudatpy.dynamics.propagation_setup.acceleration.gravitational_parameter_rate` accelerations that it
 exerts :cite:p:`Genova2018`. The rate applies to these accelerations only: the gravitational parameter of the gravity field of the
 body, used by all other models, remains constant.

 Parameters
 ----------
 body_name : str
     Name of the body exerting the accelerations.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the relative gravitational parameter rate.

     )doc" );

    m.def( "marsden_acceleration_coefficients",
           &tep::marsdenAccelerationCoefficients,
           py::arg( "body_name" ),
           py::arg( "central_body_name" ) = "Sun",
           py::arg( "use_a1" ) = true,
           py::arg( "use_a2" ) = true,
           py::arg( "use_a3" ) = true,
           R"doc(

 Function for creating parameter settings for the Marsden acceleration coefficients.

 Function for creating parameter settings for the radial, transverse and normal coefficients :math:`A_{1}`, :math:`A_{2}`, :math:`A_{3}` of the Marsden non-gravitational acceleration (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.marsden`).
 The parameter contains the selected coefficients, in the order :math:`A_{1}`, :math:`A_{2}`, :math:`A_{3}`.

 * The body specified by the ``body_name`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.marsden` acceleration with ``central_body_name`` as body exerting the acceleration

 Parameters
 ----------
 body_name : str
     Name of the body, with whose Marsden acceleration model the estimatable parameter is associated.
 central_body_name : str, default = "Sun"
     Name of the body exerting the acceleration.
 use_a1 : bool, default = True
     Whether the radial coefficient :math:`A_{1}` is estimated.
 use_a2 : bool, default = True
     Whether the transverse coefficient :math:`A_{2}` is estimated.
 use_a3 : bool, default = True
     Whether the normal coefficient :math:`A_{3}` is estimated.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the Marsden coefficients of the specified body.


     )doc" );

    m.def( "marsden_time_offset",
           &tep::marsdenTimeOffset,
           py::arg( "body_name" ),
           py::arg( "central_body_name" ) = "Sun",
           R"doc(

 Function for creating parameter settings for the Marsden time offset.

 Function for creating parameter settings for the time offset :math:`\tau` (in seconds) between perihelion and peak activity of the Marsden non-gravitational acceleration (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.marsden`). Note that the model uses a linear motion approximation of the heliocentric distance at :math:`t-\tau`, which is only accurate for small time offsets.

 * The body specified by the ``body_name`` parameter to undergo :func:`~tudatpy.dynamics.propagation_setup.acceleration.marsden` acceleration with ``central_body_name`` as body exerting the acceleration

 Parameters
 ----------
 body_name : str
     Name of the body, with whose Marsden acceleration model the estimatable parameter is associated.
 central_body_name : str, default = "Sun"
     Name of the body exerting the acceleration.

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for the Marsden time offset :math:`\tau` of the specified body.


     )doc" );

    m.def( "rtg_force_vector",
           &tep::rtgForceVector,
           py::arg( "body_name" ),
           R"doc(Force model parameter associated with the RTG radiation acceleration. This parameter allows for estimation of RTG force direction (in body-fixed frame) and magnitude at the acceleration model reference epoch.)doc" );

    m.def( "rtg_force_vector_magnitude",
           &tep::rtgForceVectorMagnitude,
           py::arg( "body_name" ),
           R"doc(Force model parameter associated with the RTG radiation acceleration. This parameter allows for estimation of RTG force magnitude at the acceleration model reference epoch.)doc" );

    m.def( "exponential_atmosphere_base_density",
           &tep::exponentialAtmosphereBaseDensity,
           py::arg( "body_name" ),
           R"doc(Environment model parameter associated with the exponential atmosphere model of given body. This parameter allows for estimation of the base density in an exponential atmosphere model of the given body.)doc" );

    m.def( "exponential_atmosphere_scale_height",
           &tep::exponentialAtmosphereScaleHeight,
           py::arg( "body_name" ),
           R"doc(Environment model parameter associated with the exponential atmosphere model of given body. This parameter allows for estimation of the scale height in an exponential atmosphere model of the given body.)doc" );

    m.def( "arcwise_exponential_atmosphere_base_density",
           &tep::arcwiseExponentialAtmosphereBaseDensity,
           py::arg( "body_name" ),
           py::arg( "arc_start_times" ),
           R"doc(Environment model parameter associated with the exponential atmosphere model of given body. This parameter allows for arc-wise estimation of the base density in an exponential atmosphere model of the given body.)doc" );

    m.def( "arcwise_exponential_atmosphere_scale_height",
           &tep::arcwiseExponentialAtmosphereScaleHeight,
           py::arg( "body_name" ),
           py::arg( "arc_start_times" ),
           R"doc(Environment model parameter associated with the exponential atmosphere model of given body. This parameter allows for arc-wise estimation of the scale height in an exponential atmosphere model of the given body.)doc" );

    m.def( "area_to_mass_ratio_scaling_parameter",
           &tep::areaToMassScaling,
           py::arg( "body_name" ),
           R"doc(

 Function for creating parameter settings for a scaling factor for a body's area to mass ratio(s)

 Using these parameter settings, a scaling factor for the all acceleration models that contain an area-to-mass scaling factor :math:`A/m`, specifically radiation pressure or aerodynamics.
 Upon initialization, the value of this parameter :math:`p` is equal to 1. When using it, it effectively scales the acceleration formulation such that
 :math:`A/m\rightarrow p(A/m)`. Estimating an area-to-mass ratio is typical in, for instance, orbit estimation of near-Earth space debris.

 However, since the mass of a body is not (necessarily) a constant, and the reference area of a body is not (necessarily) related to a physical surface area, so
 we have opted to implement an :math:`A/m` scaling factor as parameter instead. This scaling factor applies to both aerodynamics and radiation pressure, regardless of
 whether their reference areas are identical. It is also by definition comaptible with an object of varying mass.

 Using this settings as estimatable parameter requires:

 * The acceleration models of body ``body_name`` to include one or more accelerations that contains an area to mass ratio :math:`A/m` in its formulation, either :func:`~tudatpy.dynamics.propagation_setup.acceleration.aerodynamic` or :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure`. Each such acceleration will be scaled (multiplied) by the value of the parameter during the propagation

 Parameters
 ----------
 body_undergoing_acceleration : str
     Name of the body for which the area-to-mass scaling factor is applied

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class for the specified scaling factor
)doc" );

    m.def( "full_acceleration_scaling_parameter",
           &tep::fullAccelerationScaling,
           py::arg( "body_name_undergoing_acceleration" ),
           py::arg( "body_name_exerting_acceleration" ),
           py::arg( "acceleration_type" ),
           R"doc(

 Function for creating parameter settings for a scaling factor for a single acceleration acting on a body

 Using these parameter settings, a scaling factor :math:`p` is applied to a single acceleration :math:`\mathbf{a}`, increasing or decreasing it according
 to the value of the parameter :math:`p` as :math:`\mathbf{a}\rightarrow p\mathbf{a}`. This parameter is typically used in an estimation
 to absorb a (constant scaling) mismodelling in a single acceleration. The value of :math:`p` is initialized to 1 upon parameter creation

 Using this settings as estimatable parameter requires:

 * The body ``body_undergoing_acceleration`` undergoing an acceleration of exerted by ``body_exerting_acceleration`` of type ``acceleration_type``

 Parameters
 ----------
 body_undergoing_acceleration : str
     Name of the body undergoing the acceleration
 body_exerting_acceleration : str
     Name of the body exerting the acceleration
 acceleration_type : AvailableAcceleration
    Type of exerted acceleration

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     Instance of the :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` class for the specified scaling factor
)doc" );

    m.def( "custom_parameter",
           &tep::customParameterSettings,
           py::arg( "custom_id" ),
           py::arg( "parameter_size" ),
           py::arg( "get_parameter_function" ),
           py::arg( "set_parameter_function" ),
           R"doc(

         Configure a custom estimatable parameter vector identified by ``custom_id``.

         ``parameter_size`` is the vector length. ``get_parameter_function`` returns its current values and
         ``set_parameter_function`` assigns a supplied vector.

         Parameters
         ----------
         custom_id : str
             Identifier of the user-defined estimatable parameter.
         parameter_size : int
             Number of scalar entries in the parameter vector.
         get_parameter_function : Callable[[], numpy.ndarray[numpy.float64[m, 1]]]
             Function without arguments returning the current parameter vector.
         set_parameter_function : Callable[[numpy.ndarray[numpy.float64[m, 1]]], None]
             Function that applies the supplied parameter vector to the environment.

         Returns
         -------
         EstimatableParameterSettings
             Settings for the requested estimatable parameter.

      )doc" );

    // ###############  Global (GR) Model Parameters
    // ################################

    m.def( "ppn_parameter_gamma",
           &tep::ppnParameterGamma,
           R"doc(

 Function for creating parameter settings for post-newtonian gamma parameter.

 Function for creating parameter settings object for a global PPN :math:`\gamma` parameter.
 Using the post-newtonian gamma parameter as estimatable parameter requires at least one of the following:

 * An acceleration model depending on this parameter, such as :func:`~tudatpy.dynamics.propagation_setup.acceleration.relativistic_correction`
 * An observation model with a light-time correction depending on this parameter, such as :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.first_order_relativistic_light_time_correction`

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for a global post-newtonian :math:`\gamma` parameter.







     )doc" );

    m.def( "ppn_parameter_beta",
           &tep::ppnParameterBeta,
           R"doc(

 Function for creating parameter settings for post-newtonian beta parameter.

 Function for creating parameter settings object for a global PPN :math:`\beta` parameter.
 Using the post-newtonian gamma parameter as estimatable parameter requires at least one of the following:

 * An acceleration model depending on this parameter, such as :func:`~tudatpy.dynamics.propagation_setup.acceleration.relativistic_correction`
 * An observation model with a light-time correction depending on this parameter (none yet implemented)

 Returns
 -------
 :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings`
     :class:`~tudatpy.dynamics.parameters_setup.EstimatableParameterSettings` object for a global post-newtonian :math:`\beta` parameter.







     )doc" );

    // CUSTOM AND ANALYTICAL ACCELERATION PARTIALS

    m.def( "custom_analytical_partial",
           &tep::analyticalAccelerationPartialSettings,
           py::arg( "analytical_partial_function" ),
           py::arg( "body_undergoing_acceleration" ),
           py::arg( "body_exerting_acceleration" ),
           py::arg( "acceleration_type" ),
           R"doc(

         Configure a user-supplied acceleration partial for the specified accelerating body, source body and
         acceleration type.

         ``analytical_partial_function`` receives the epoch in seconds since J2000 and the current three-component
         acceleration, and returns the acceleration derivative matrix.

         Parameters
         ----------
         analytical_partial_function : Callable[[float, numpy.ndarray[numpy.float64[3, 1]]], numpy.ndarray[numpy.float64[m, n]]]
             Function of time returning the analytical acceleration partial with respect to the parameter.
         body_undergoing_acceleration : str
             Name of the body undergoing the acceleration.
         body_exerting_acceleration : str
             Name of the body exerting the acceleration.
         acceleration_type : AvailableAcceleration
             Type of acceleration to which the settings apply.

         Returns
         -------
         CustomAccelerationPartialSettings
             Settings defining how to compute the acceleration partial with respect to the parameter.

      )doc" );

    m.def( "custom_numerical_partial",
           &tep::numericalAccelerationPartialSettings,
           py::arg( "parameter_perturbation" ),
           py::arg( "body_undergoing_acceleration" ),
           py::arg( "body_exerting_acceleration" ),
           py::arg( "acceleration_type" ),
           py::arg( "environment_updates" ) = std::map< tp::EnvironmentModelsToUpdate, std::vector< std::string > >( ),
           R"doc(

         Configure numerical acceleration partials using the component-wise ``parameter_perturbation`` vector.

         ``body_undergoing_acceleration``, ``body_exerting_acceleration`` and ``acceleration_type`` identify the model.
         ``environment_updates`` maps environment model types to bodies to refresh after a perturbation.

         Parameters
         ----------
         parameter_perturbation : numpy.ndarray[numpy.float64[m, 1]]
             Perturbation magnitude used to compute the numerical partial derivative.
         body_undergoing_acceleration : str
             Name of the body undergoing the acceleration.
         body_exerting_acceleration : str
             Name of the body exerting the acceleration.
         acceleration_type : AvailableAcceleration
             Type of acceleration to which the settings apply.
         environment_updates : dict[EnvironmentModelsToUpdate, list[str]], default = {}
             Environment models to refresh for each perturbed parameter value, with the corresponding body names.

         Returns
         -------
         CustomAccelerationPartialSettings
             Settings defining how to compute the acceleration partial with respect to the parameter.

      )doc" );
}

}  // namespace parameters_setup
}  // namespace dynamics
}  // namespace tudatpy
