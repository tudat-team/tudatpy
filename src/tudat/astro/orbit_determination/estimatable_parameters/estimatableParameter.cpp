/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/orbit_determination/estimatable_parameters/estimatableParameter.h"

namespace tudat
{

namespace estimatable_parameters
{

std::string getParameterTypeString( const EstimatebleParametersEnum parameterType )
{
    std::string parameterDescription;
    switch( parameterType )
    {
        case arc_wise_initial_body_state:
            parameterDescription = "arc-wise translational state ";
            break;
        case initial_body_state:
            parameterDescription = "translational state ";
            break;
        case initial_rotational_body_state:
            parameterDescription = "rotational state ";
            break;
        case initial_mass_state:
            parameterDescription = "rotational state ";
            break;
        case gravitational_parameter:
            parameterDescription = "gravitational parameter ";
            break;
        case constant_drag_coefficient:
            parameterDescription = "constant drag coefficient ";
            break;
        case radiation_pressure_coefficient:
            parameterDescription = "radiation pressure coefficient ";
            break;
        case three_coefficient_radiation_pressure_coefficients:
            parameterDescription = "three-coefficient radiation-pressure areas ";
            break;
        case arc_wise_radiation_pressure_coefficient:
            parameterDescription = "arc-wise radiation pressure coefficient ";
            break;
        case arc_wise_constant_drag_coefficient:
            parameterDescription = "arc-wise drag coefficient ";
            break;
        case spherical_harmonics_cosine_coefficient_block:
            parameterDescription = "cosine spherical harmonic coefficient block ";
            break;
        case spherical_harmonics_sine_coefficient_block:
            parameterDescription = "sine spherical harmonic coefficient block ";
            break;
        case constant_rotation_rate:
            parameterDescription = "constant rotation rate ";
            break;
        case rotation_pole_position:
            parameterDescription = "pole position ";
            break;
        case shared_observation_bias:
            parameterDescription = "shared observation bias ";
            break;
        case constant_additive_observation_bias:
            parameterDescription = "absolute observation bias ";
            break;
        case arcwise_constant_additive_observation_bias:
            parameterDescription = "absolute arc-wise observation bias ";
            break;
        case constant_relative_observation_bias:
            parameterDescription = "relative observation bias ";
            break;
        case arcwise_constant_relative_observation_bias:
            parameterDescription = "relative arc-wise observation bias ";
            break;
        case ground_station_position:
            parameterDescription = "ground station position ";
            break;
        case reference_point_position:
            parameterDescription = "reference point position ";
            break;
        case equivalence_principle_lpi_violation_parameter:
            parameterDescription = " equivalence principle violation parameter ";
            break;
        case empirical_acceleration_coefficients:
            parameterDescription = " empirical acceleration coefficients ";
            break;
        case arc_wise_empirical_acceleration_coefficients:
            parameterDescription = " arc-wise empirical acceleration coefficients ";
            break;
        case full_degree_tidal_love_number:
            parameterDescription = " tidal Love number at full degree ";
            break;
        case single_degree_variable_tidal_love_number:
            parameterDescription = " tidal Love number at separate orders of single degree ";
            break;
        case ppn_parameter_gamma:
            parameterDescription = "PPN parameter gamma ";
            break;
        case ppn_parameter_beta:
            parameterDescription = "PPN parameter beta ";
            break;
        case direct_dissipation_tidal_time_lag:
            parameterDescription = " direct tidal time-lag ";
            break;
        case mean_moment_of_inertia:
            parameterDescription = " mean moment of inertia ";
            break;
        case periodic_spin_variation:
            parameterDescription = " periodic spin variation for full planetary rotational model ";
            break;
        case polar_motion_amplitude:
            parameterDescription = " polar motion amplitude for full planetary rotational model";
            break;
        case core_factor:
            parameterDescription = " core factor of the celestial body ";
            break;
        case free_core_nutation_rate:
            parameterDescription = " free core nutation rate of the celestial body";
            break;
        case desaturation_delta_v_values:
            parameterDescription = " momentum wheel desaturation Delta V ";
            break;
        case scaled_longitude_libration_amplitude:
            parameterDescription = " scaled longitude libration amplitude ";
            break;
        case constant_thrust_magnitude_parameter:
            parameterDescription = " constant thrust magnitude ";
            break;
        case constant_specific_impulse:
            parameterDescription = " constant specific impulse ";
            break;
        case constant_time_drift_observation_bias:
            parameterDescription = "time drift observation bias ";
            break;
        case arc_wise_time_drift_observation_bias:
            parameterDescription = "arc-wise time drift observation bias ";
            break;
        case constant_time_observation_bias:
            parameterDescription = "time observation bias ";
            break;
        case arc_wise_time_observation_bias:
            parameterDescription = "arc-wise time observation bias ";
            break;
        case global_polynomial_clock_corrections:
            parameterDescription = "global polynomial clock corrections ";
            break;
        case arc_wise_polynomial_clock_corrections:
            parameterDescription = "arc-wise polynomial clock corrections ";
            break;
        case inverse_tidal_quality_factor:
            parameterDescription = " inverse of tidal quality factor ";
            break;
        case yarkovsky_parameter:
            parameterDescription = " Yarkovsky parameter A2 ";
            break;
        case relative_gravitational_parameter_rate:
            parameterDescription = " relative gravitational parameter rate ";
            break;
        case custom_estimated_parameter:
            parameterDescription = " Custom parameter ";
            break;
        case polynomial_gravity_field_variation_amplitudes:
            parameterDescription = " Polynomial gravity field variations ";
            break;
        case source_direction_radiation_pressure_scaling_factor:
            parameterDescription = " Radiation pressure acceleration scaling factor to source ";
            break;
        case source_perpendicular_direction_radiation_pressure_scaling_factor:
            parameterDescription = " Radiation pressure acceleration scaling factor perpendicular to source ";
            break;
        case specular_reflectivity:
            parameterDescription = " specular reflectivity for panel group ";
            break;
        case diffuse_reflectivity:
            parameterDescription = " diffuse reflectivity for panel group ";
            break;
        case energy_accommodation_coefficient:
            parameterDescription = " energy accommodation coefficient for panel group ";
            break;
        case normal_accommodation_coefficient:
            parameterDescription = " normal accommodation coefficient for panel group ";
            break;
        case tangential_accommodation_coefficient:
            parameterDescription = " tangential accommodation coefficient for panel group ";
            break;
        case normal_velocity_at_wall_ratio:
            parameterDescription = " normal velocity at wall ratio for panel group ";
            break;
        case mode_coupled_tidal_love_numbers:
            parameterDescription = " Mode-coupled tidal Love numbers";
            break;
        case nominal_rotation_pole_position:
            parameterDescription = "nominal pole position ";
            break;
        case rotation_pole_position_rate:
            parameterDescription = "pole position rate ";
            break;
        case rotation_longitudinal_libration_terms:
            parameterDescription = "longitudinal libration terms ";
            break;
        case rotation_pole_libration_terms:
            parameterDescription = "rotation pole libration terms ";
            break;
        case drag_component_scaling_factor:
            parameterDescription = "drag component scaling factor ";
            break;
        case side_component_scaling_factor:
            parameterDescription = "side component scaling factor ";
            break;
        case lift_component_scaling_factor:
            parameterDescription = "lift component scaling factor ";
            break;
        case arc_wise_drag_component_scaling_factor:
            parameterDescription = "arc-wise drag component scaling factor ";
            break;
        case arc_wise_side_component_scaling_factor:
            parameterDescription = "arc-wise side component scaling factor ";
            break;
        case arc_wise_lift_component_scaling_factor:
            parameterDescription = "arc-wise lift component scaling factor ";
            break;
        case rtg_force_vector:
            parameterDescription = "force vector from anisotropic RTG radiation in body-fixed frame ";
            break;
        case rtg_force_vector_magnitude:
            parameterDescription = "magnitude of force vector from anisotropic RTG radiation ";
            break;
        case area_to_mass_scaling_factor:
            parameterDescription = "area-to-mass scaling factor ";
            break;
        case full_acceleration_scaling_factor:
            parameterDescription = "full acceleration scaling factor ";
            break;
        case exponential_atmosphere_base_density:
            parameterDescription = "base density of exponential atmosphere model ";
            break;
        case exponential_atmosphere_scale_height:
            parameterDescription = "scale height of exponential atmosphere model ";
            break;
        case arc_wise_exponential_atmosphere_base_density:
            parameterDescription = "arc-wise base density of exponential atmosphere model ";
            break;
        case arc_wise_exponential_atmosphere_scale_height:
            parameterDescription = "arc-wise scale height of exponential atmosphere model ";
            break;
        case camera_pointing_correction:
            parameterDescription = "camera pointing correction ";
            break;
        case ground_station_linear_velocity:
            parameterDescription = "ground station linear velocity ";
            break;
        case displacement_love_number:
            parameterDescription = "displacement Love number ";
            break;
        case displacement_shida_number:
            parameterDescription = "displacement Shida number ";
            break;
        case marsden_acceleration_coefficients:
            parameterDescription = "Marsden acceleration coefficients ";
            break;
        case marsden_time_offset:
            parameterDescription = "Marsden acceleration time offset ";
            break;
        case ellipsoidal_harmonics_cosine_coefficient_block:
            parameterDescription = "cosine ellipsoidal harmonic coefficient block ";
            break;
        case ellipsoidal_harmonics_sine_coefficient_block:
            parameterDescription = "sine ellipsoidal harmonic coefficient block ";
            break;
        default:
            std::string errorMessage =
                    "Error when getting parameter string, did not recognize parameter " + std::to_string( parameterType );
            throw std::runtime_error( errorMessage );
    }
    return parameterDescription;
}

//! Function to determine whether the given parameter represents an initial dynamical state, or a static parameter.
bool isParameterDynamicalPropertyInitialState( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case arc_wise_initial_body_state:
            flag = true;
            break;
        case initial_body_state:
            flag = true;
            break;
        case initial_rotational_body_state:
            flag = true;
            break;
        case initial_mass_state:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given (non-dynamical) parameter is a double or vector parameter.
bool isDoubleParameter( const EstimatebleParametersEnum parameterType )
{
    bool isDoubleParameter;
    switch( parameterType )
    {
        case gravitational_parameter:
            isDoubleParameter = true;
            break;
        case constant_drag_coefficient:
            isDoubleParameter = true;
            break;
        case radiation_pressure_coefficient:
            isDoubleParameter = true;
            break;
        case three_coefficient_radiation_pressure_coefficients:
            isDoubleParameter = false;
            break;
        case arc_wise_radiation_pressure_coefficient:
            isDoubleParameter = false;
            break;
        case arc_wise_constant_drag_coefficient:
            isDoubleParameter = false;
            break;
        case spherical_harmonics_cosine_coefficient_block:
            isDoubleParameter = false;
            break;
        case spherical_harmonics_sine_coefficient_block:
            isDoubleParameter = false;
            break;
        case constant_rotation_rate:
            isDoubleParameter = true;
            break;
        case rotation_pole_position:
            isDoubleParameter = false;
            break;
        case shared_observation_bias:
        case constant_additive_observation_bias:
            isDoubleParameter = false;
            break;
        case arcwise_constant_additive_observation_bias:
            isDoubleParameter = false;
            break;
        case constant_relative_observation_bias:
            isDoubleParameter = false;
            break;
        case arcwise_constant_relative_observation_bias:
            isDoubleParameter = false;
            break;
        case ppn_parameter_gamma:
            isDoubleParameter = true;
            break;
        case ppn_parameter_beta:
            isDoubleParameter = true;
            break;
        case ground_station_position:
            isDoubleParameter = false;
            break;
        case reference_point_position:
            isDoubleParameter = false;
            break;
        case equivalence_principle_lpi_violation_parameter:
            isDoubleParameter = true;
            break;
        case full_degree_tidal_love_number:
            isDoubleParameter = false;
            break;
        case single_degree_variable_tidal_love_number:
            isDoubleParameter = false;
            break;
        case empirical_acceleration_coefficients:
            isDoubleParameter = false;
            break;
        case arc_wise_empirical_acceleration_coefficients:
            isDoubleParameter = false;
            break;
        case direct_dissipation_tidal_time_lag:
            isDoubleParameter = true;
            break;
        case mean_moment_of_inertia:
            isDoubleParameter = true;
            break;
        case desaturation_delta_v_values:
            isDoubleParameter = false;
            break;
        case periodic_spin_variation:
            isDoubleParameter = false;
            break;
        case polar_motion_amplitude:
            isDoubleParameter = false;
            break;
        case core_factor:
            isDoubleParameter = true;
            break;
        case free_core_nutation_rate:
            isDoubleParameter = true;
            break;
        case scaled_longitude_libration_amplitude:
            isDoubleParameter = true;
            break;
        case constant_thrust_magnitude_parameter:
            isDoubleParameter = true;
            break;
        case constant_specific_impulse:
            isDoubleParameter = true;
            break;
        case constant_time_drift_observation_bias:
            isDoubleParameter = false;
            break;
        case arc_wise_time_drift_observation_bias:
            isDoubleParameter = false;
            break;
        case constant_time_observation_bias:
            isDoubleParameter = false;
            break;
        case arc_wise_time_observation_bias:
            isDoubleParameter = false;
            break;
        case global_polynomial_clock_corrections:
            isDoubleParameter = false;
            break;
        case arc_wise_polynomial_clock_corrections:
            isDoubleParameter = false;
            break;
        case inverse_tidal_quality_factor:
            isDoubleParameter = true;
            break;
        case yarkovsky_parameter:
        case relative_gravitational_parameter_rate:
            isDoubleParameter = true;
            break;
        case custom_estimated_parameter:
            isDoubleParameter = false;
            break;
        case polynomial_gravity_field_variation_amplitudes:
            isDoubleParameter = false;
            break;
        case periodic_gravity_field_variation_amplitudes:
            isDoubleParameter = false;
            break;
        case source_direction_radiation_pressure_scaling_factor:
            isDoubleParameter = true;
            break;
        case source_perpendicular_direction_radiation_pressure_scaling_factor:
            isDoubleParameter = true;
            break;
        case specular_reflectivity:
            isDoubleParameter = true;
            break;
        case diffuse_reflectivity:
            isDoubleParameter = true;
            break;
        case energy_accommodation_coefficient:
            isDoubleParameter = true;
            break;
        case normal_accommodation_coefficient:
            isDoubleParameter = true;
            break;
        case tangential_accommodation_coefficient:
            isDoubleParameter = true;
            break;
        case normal_velocity_at_wall_ratio:
            isDoubleParameter = true;
            break;
        case mode_coupled_tidal_love_numbers:
            isDoubleParameter = false;
            break;
        case nominal_rotation_pole_position:
            isDoubleParameter = false;
            break;
        case rotation_pole_position_rate:
            isDoubleParameter = false;
            break;
        case rotation_longitudinal_libration_terms:
            isDoubleParameter = false;
            break;
        case rotation_pole_libration_terms:
            isDoubleParameter = false;
            break;
        case drag_component_scaling_factor:
        case side_component_scaling_factor:
        case lift_component_scaling_factor:
            isDoubleParameter = true;
            break;
        case arc_wise_drag_component_scaling_factor:
        case arc_wise_side_component_scaling_factor:
        case arc_wise_lift_component_scaling_factor:
            isDoubleParameter = false;
            break;
        case rtg_force_vector:
            isDoubleParameter = false;
            break;
        case rtg_force_vector_magnitude:
            isDoubleParameter = true;
            break;
        case area_to_mass_scaling_factor:
            isDoubleParameter = true;
            break;
        case full_acceleration_scaling_factor:
            isDoubleParameter = true;
            break;
        case exponential_atmosphere_base_density:
            isDoubleParameter = true;
            break;
        case exponential_atmosphere_scale_height:
            isDoubleParameter = true;
            break;
        case arc_wise_exponential_atmosphere_base_density:
            isDoubleParameter = false;
            break;
        case arc_wise_exponential_atmosphere_scale_height:
            isDoubleParameter = false;
            break;
        case camera_pointing_correction:
            isDoubleParameter = false;
            break;
        case ground_station_linear_velocity:
        case displacement_love_number:
        case displacement_shida_number:
            isDoubleParameter = false;
            break;
        case marsden_acceleration_coefficients:
            isDoubleParameter = false;
            break;
        case marsden_time_offset:
            isDoubleParameter = true;
            break;
        case ellipsoidal_harmonics_cosine_coefficient_block:
        case ellipsoidal_harmonics_sine_coefficient_block:
            isDoubleParameter = false;
            break;
        default:
            throw std::runtime_error( "Error, parameter type " + std::to_string( parameterType ) +
                                      " not found when getting parameter type" );
    }
    return isDoubleParameter;
}

//! Function to determine whether the given (non-dynamical) parameter influences a body's orientation.
bool isParameterRotationMatrixProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case constant_rotation_rate:
            flag = true;
            break;
        case rotation_pole_position:
            flag = true;
            break;
        case initial_rotational_body_state:
            flag = true;
            break;
        case periodic_spin_variation:
            flag = true;
            break;
        case polar_motion_amplitude:
            flag = true;
            break;
        case core_factor:
            flag = true;
            break;
        case free_core_nutation_rate:
            flag = true;
            break;
        case scaled_longitude_libration_amplitude:
            flag = true;
            break;
        case nominal_rotation_pole_position:
            flag = true;
            break;
        case rotation_pole_position_rate:
            flag = true;
            break;
        case rotation_longitudinal_libration_terms:
            flag = true;
            break;
        case rotation_pole_libration_terms:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter influences an observation link directly
bool isParameterObservationLinkProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case shared_observation_bias:
        case constant_additive_observation_bias:
            flag = true;
            break;
        case arcwise_constant_additive_observation_bias:
            flag = true;
            break;
        case constant_relative_observation_bias:
            flag = true;
            break;
        case arcwise_constant_relative_observation_bias:
            flag = true;
            break;
        case constant_time_drift_observation_bias:
            flag = true;
            break;
        case arc_wise_time_drift_observation_bias:
            flag = true;
            break;
        case constant_time_observation_bias:
            flag = true;
            break;
        case arc_wise_time_observation_bias:
            flag = true;
            break;
        case global_polynomial_clock_corrections:
            flag = true;
            break;
        case arc_wise_polynomial_clock_corrections:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter influences an observation link directly
bool isParameterObservationLinkTimeProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case constant_time_observation_bias:
            flag = true;
            break;
        case arc_wise_time_observation_bias:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter influences a body's tidal gravity field variations.
bool isParameterTidalProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case full_degree_tidal_love_number:
            flag = true;
            break;
        case single_degree_variable_tidal_love_number:
            flag = true;
            break;
        case mode_coupled_tidal_love_numbers:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter influences a body's tidal gravity field variations.
bool isParameterNonTidalGravityFieldVariationProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case polynomial_gravity_field_variation_amplitudes:
            flag = true;
            break;
        case periodic_gravity_field_variation_amplitudes:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter represents an arc-wise initial dynamical state.
bool isParameterArcWiseInitialStateProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case arc_wise_initial_body_state:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

bool isParameterClockProperty( const EstimatebleParametersEnum parameterType )
{
    bool flag;
    switch( parameterType )
    {
        case global_polynomial_clock_corrections:
            flag = true;
            break;
        case arc_wise_polynomial_clock_corrections:
            flag = true;
            break;
        default:
            flag = false;
            break;
    }
    return flag;
}

//! Function to determine whether the given parameter is an arc-wise (time-limited) property of the dynamics
bool isParameterArcWiseDynamicalProperty( const EstimatebleParametersEnum parameterType )
{
    // No default case is used, so that a compiler warning is given if a (new) parameter type is not included here
    switch( parameterType )
    {
        case arc_wise_radiation_pressure_coefficient:
        case arc_wise_empirical_acceleration_coefficients:
        case arc_wise_constant_drag_coefficient:
        case desaturation_delta_v_values:
        case arc_wise_drag_component_scaling_factor:
        case arc_wise_side_component_scaling_factor:
        case arc_wise_lift_component_scaling_factor:
        case arc_wise_exponential_atmosphere_base_density:
        case arc_wise_exponential_atmosphere_scale_height:
            return true;
        case arc_wise_initial_body_state:
        case initial_body_state:
        case initial_rotational_body_state:
        case initial_mass_state:
        case gravitational_parameter:
        case constant_drag_coefficient:
        case radiation_pressure_coefficient:
        case spherical_harmonics_cosine_coefficient_block:
        case spherical_harmonics_sine_coefficient_block:
        case constant_rotation_rate:
        case rotation_pole_position:
        case constant_additive_observation_bias:
        case arcwise_constant_additive_observation_bias:
        case constant_relative_observation_bias:
        case arcwise_constant_relative_observation_bias:
        case ppn_parameter_gamma:
        case ppn_parameter_beta:
        case ground_station_position:
        case equivalence_principle_lpi_violation_parameter:
        case empirical_acceleration_coefficients:
        case full_degree_tidal_love_number:
        case single_degree_variable_tidal_love_number:
        case direct_dissipation_tidal_time_lag:
        case mean_moment_of_inertia:
        case periodic_spin_variation:
        case polar_motion_amplitude:
        case core_factor:
        case free_core_nutation_rate:
        case scaled_longitude_libration_amplitude:
        case constant_thrust_magnitude_parameter:
        case constant_specific_impulse:
        case constant_time_drift_observation_bias:
        case arc_wise_time_drift_observation_bias:
        case constant_time_observation_bias:
        case arc_wise_time_observation_bias:
        case global_polynomial_clock_corrections:
        case arc_wise_polynomial_clock_corrections:
        case inverse_tidal_quality_factor:
        case yarkovsky_parameter:
        case custom_estimated_parameter:
        case reference_point_position:
        case polynomial_gravity_field_variation_amplitudes:
        case periodic_gravity_field_variation_amplitudes:
        case source_direction_radiation_pressure_scaling_factor:
        case source_perpendicular_direction_radiation_pressure_scaling_factor:
        case specular_reflectivity:
        case diffuse_reflectivity:
        case mode_coupled_tidal_love_numbers:
        case nominal_rotation_pole_position:
        case rotation_pole_position_rate:
        case rotation_longitudinal_libration_terms:
        case rotation_pole_libration_terms:
        case drag_component_scaling_factor:
        case side_component_scaling_factor:
        case lift_component_scaling_factor:
        case rtg_force_vector:
        case rtg_force_vector_magnitude:
        case area_to_mass_scaling_factor:
        case full_acceleration_scaling_factor:
        case exponential_atmosphere_base_density:
        case exponential_atmosphere_scale_height:
        case energy_accommodation_coefficient:
        case normal_accommodation_coefficient:
        case tangential_accommodation_coefficient:
        case normal_velocity_at_wall_ratio:
        case three_coefficient_radiation_pressure_coefficients:
        case shared_observation_bias:
        case relative_gravitational_parameter_rate:
        case camera_pointing_correction:
        case ground_station_linear_velocity:
        case displacement_love_number:
        case displacement_shida_number:
        case marsden_acceleration_coefficients:
        case marsden_time_offset:
        case ellipsoidal_harmonics_cosine_coefficient_block:
        case ellipsoidal_harmonics_sine_coefficient_block:
            return false;
    }
    throw std::runtime_error( "Error, parameter type " + std::to_string( parameterType ) +
                              " not recognized when checking whether parameter is arc-wise" );
}
//! Function to check whether the time intervals of influence of a parameter are consistent with its type
void checkParameterTimeIntervalsOfInfluence( const std::shared_ptr< EstimatableParameterBase > parameter )
{
    int numberOfTimeIntervals = static_cast< int >( parameter->getTimeIntervalsOfInfluencePerEntry( ).size( ) );
    if( isParameterArcWiseDynamicalProperty( parameter->getParameterName( ).first ) )
    {
        if( numberOfTimeIntervals != parameter->getParameterSize( ) )
        {
            throw std::runtime_error( "Error, arc-wise parameter " + parameter->getParameterDescription( ) +
                                      " does not provide a time interval of influence for each entry" );
        }
    }
    else if( numberOfTimeIntervals > 0 )
    {
        throw std::runtime_error( "Error, parameter " + parameter->getParameterDescription( ) +
                                  " provides time intervals of influence, but is not defined as arc-wise parameter "
                                  "(see isParameterArcWiseDynamicalProperty)" );
    }
}

//! Function to retrieve the time intervals in which each entry of an arc-wise (piecewise constant) parameter is active
std::vector< std::pair< double, double > > getArcWiseParameterTimeIntervalsOfInfluence( const std::vector< double >& arcStartTimes,
                                                                                        const int numberOfArcs,
                                                                                        const int entriesPerArc )
{
    if( static_cast< int >( arcStartTimes.size( ) ) <= numberOfArcs )
    {
        throw std::runtime_error( "Error when getting arc-wise parameter time intervals, number of arc start times is inconsistent" );
    }

    std::vector< std::pair< double, double > > timeIntervals;
    for( int i = 0; i < numberOfArcs; i++ )
    {
        for( int j = 0; j < entriesPerArc; j++ )
        {
            timeIntervals.push_back( std::make_pair( arcStartTimes.at( i ), arcStartTimes.at( i + 1 ) ) );
        }
    }
    return timeIntervals;
}

}  // namespace estimatable_parameters

}  // namespace tudat
