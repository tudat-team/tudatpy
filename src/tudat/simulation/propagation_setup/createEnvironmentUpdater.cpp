/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/aerodynamics/aerodynamicAcceleration.h"
#include "tudat/astro/basic_astro/accelerationModelTypes.h"
#include "tudat/astro/basic_astro/torqueModelTypes.h"
#include "tudat/astro/ephemerides/frameManager.h"
#include "tudat/astro/gravitation/basicSolidBodyTideGravityFieldVariations.h"
#include "tudat/astro/gravitation/thirdBodyPerturbation.h"
#include "tudat/astro/propulsion/thrustAccelerationModel.h"
#include "tudat/simulation/propagation_setup/createEnvironmentUpdater.h"
#include "tudat/simulation/environment_setup/createFlightConditions.h"
#include "tudat/astro/aerodynamics/panelledAerodynamicCoefficientInterface.h"
#include "tudat/astro/basic_astro/climateModel.h"
#include "tudat/astro/aerodynamics/comaModel.h"
#include "tudat/astro/electromagnetism/threeCoefficientRadiationPressureAcceleration.h"
#include "tudat/astro/relativity/einsteinInfeldHoffmannAcceleration.h"
#include "tudat/astro/relativity/relativisticAccelerationCorrection.h"
#include "tudat/astro/relativity/relativisticEquationsOfMotion.h"

#include "tudat/astro/relativity/metric.h"
#include "tudat/astro/relativity/schwarzschildMetric.h"
#include "tudat/astro/relativity/solarSystemMetric.h"
#include "tudat/simulation/environment_setup/createMetric.h"
#include <stdexcept>

namespace tudat
{

namespace propagators
{

//! Function to check whether the requested environment updates are
//! possible with the existing environment.
void checkValidityOfRequiredEnvironmentUpdates(
        const std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >& requestedUpdates,
        const simulation_setup::SystemOfBodies& bodies )
{
    using namespace propagators;

    // Iterate over all environment update types.
    for( std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >::const_iterator updateIterator =
                 requestedUpdates.begin( );
         updateIterator != requestedUpdates.end( );
         updateIterator++ )
    {
        // Iterate over all updated bodies.
        for( unsigned int i = 0; i < updateIterator->second.size( ); i++ )
        {
            // Ignore global required updates.
            if( updateIterator->second.at( i ) != "" )
            {
                // Check if body exists.
                if( bodies.count( updateIterator->second.at( i ) ) == 0 )
                {
                    throw std::runtime_error( "Error when making environment model update settings, could not find body " +
                                              updateIterator->second.at( i ) );
                }

                // Check if requested environment model exists.
                switch( updateIterator->first )
                {
                    case body_translational_state_update: {
                        if( bodies.at( updateIterator->second.at( i ) )->getEphemeris( ) == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find ephemeris of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case body_rotational_state_update: {
                        if( ( bodies.at( updateIterator->second.at( i ) )->getRotationalEphemeris( ) == nullptr )
                            //                            &&
                            //                            ( bodies.at( updateIterator->second.at( i ) )->getDependentOrientationCalculator(
                            //                            ) == nullptr )
                        )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find rotational ephemeris of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case spherical_harmonic_gravity_field_update: {
                        std::shared_ptr< gravitation::SphericalHarmonicsGravityField > gravityFieldModel =
                                std::dynamic_pointer_cast< gravitation::SphericalHarmonicsGravityField >(
                                        bodies.at( updateIterator->second.at( i ) )->getGravityFieldModel( ) );
                        if( gravityFieldModel == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find spherical harmonic gravity field "
                                    "of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case vehicle_flight_conditions_update: {
                        std::shared_ptr< aerodynamics::FlightConditions > flightConditions =
                                bodies.at( updateIterator->second.at( i ) )->getFlightConditions( );
                        if( flightConditions == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find flight conditions of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case body_mass_update: {
                        if( bodies.at( updateIterator->second.at( i ) )->getMassProperties( ) == nullptr )
                        {
                            throw std::runtime_error( "Error when making environment model update settings, no mass properties of body " +
                                                      updateIterator->second.at( i ) );
                        }

                        break;
                    }
                    case body_mass_distribution_update: {
                        if( bodies.at( updateIterator->second.at( i ) )->getMassProperties( ) == nullptr )
                        {
                            throw std::runtime_error( "Error when making environment model update settings, no mass properties of body " +
                                                      updateIterator->second.at( i ) );
                        }

                        break;
                    }
                    case radiation_source_model_update: {
                        std::shared_ptr< electromagnetism::RadiationSourceModel > radiationSourceModel =
                                bodies.at( updateIterator->second.at( i ) )->getRadiationSourceModel( );
                        if( radiationSourceModel == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find radiation source model of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case cannonball_radiation_pressure_target_model_update: {
                        std::shared_ptr< electromagnetism::RadiationPressureTargetModel > radiationPressureTargetModel =
                                simulation_setup::getRadiationPressureTargetModelOfType( bodies.at( updateIterator->second.at( i ) ),
                                                                                         simulation_setup::cannonball_target,
                                                                                         " when creating environment update function " );
                        if( radiationPressureTargetModel == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find cannonball radiation pressure "
                                    "target model of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case panelled_radiation_pressure_target_model_update: {
                        std::shared_ptr< electromagnetism::RadiationPressureTargetModel > radiationPressureTargetModel =
                                simulation_setup::getRadiationPressureTargetModelOfType( bodies.at( updateIterator->second.at( i ) ),
                                                                                         simulation_setup::paneled_target,
                                                                                         " when creating environment update function " );
                        if( radiationPressureTargetModel == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find paneled radiation pressure target "
                                    "model of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case body_segment_orientation_update: {
                        std::shared_ptr< system_models::VehicleSystems > systemModels =
                                bodies.at( updateIterator->second.at( i ) )->getVehicleSystems( );
                        if( systemModels == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find vehicle systems of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case climate_model_update: {
                        std::shared_ptr< environment::ClimateModel > climateModel =
                                bodies.at( updateIterator->second.at( i ) )->getClimateModel( );
                        if( climateModel == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when making environment model update settings, could not find climate model of body " +
                                    updateIterator->second.at( i ) );
                        }
                        break;
                    }
                    case space_time_metric_update: {
                        break;
                    }
                }
            }
        }
    }
}

//! Function that removes propagated states from the updated environment variables
void removePropagatedStatesFomEnvironmentUpdates(
        std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >& environmentModelsToUpdate,
        const std::map< IntegratedStateType, std::vector< std::tuple< std::string, std::string, PropagatorType > > >& integratedStateList )
{
    // Iterate over all propagated states
    for( auto it = integratedStateList.begin( ); it != integratedStateList.end( ); it++ )
    {
        // Iterate over all propagated bodies for current state
        for( unsigned int i = 0; i < it->second.size( ); i++ )
        {
            switch( it->first )
            {
                // Check for propagated translational states in update list, and remove if necessary
                case translational_state:
                    if( environmentModelsToUpdate.count( body_translational_state_update ) > 0 )
                    {
                        std::vector< std::string > bodiesToUpdate = environmentModelsToUpdate.at( body_translational_state_update );
                        std::vector< std::string >::iterator findIterator =
                                std::find( bodiesToUpdate.begin( ), bodiesToUpdate.end( ), std::get< 0 >( it->second.at( i ) ) );

                        if( findIterator != bodiesToUpdate.end( ) )
                        {
                            bodiesToUpdate.erase( findIterator );
                            environmentModelsToUpdate[ body_translational_state_update ] = bodiesToUpdate;
                        }
                    }
                    break;
                    // Check for propagated rotational states in update list, and remove if necessary
                case rotational_state:
                    if( environmentModelsToUpdate.count( body_rotational_state_update ) > 0 )
                    {
                        std::vector< std::string > bodiesToUpdate = environmentModelsToUpdate.at( body_rotational_state_update );
                        std::vector< std::string >::iterator findIterator =
                                std::find( bodiesToUpdate.begin( ), bodiesToUpdate.end( ), std::get< 0 >( it->second.at( i ) ) );

                        if( findIterator != bodiesToUpdate.end( ) )
                        {
                            bodiesToUpdate.erase( findIterator );
                            environmentModelsToUpdate[ body_rotational_state_update ] = bodiesToUpdate;
                        }
                    }
                    break;
                    // Check for propagated mass states in update list, and remove if necessary
                case body_mass_state:
                    //                if( environmentModelsToUpdate.count( body_mass_update ) > 0 )
                    //                {
                    //                    std::vector< std::string > bodiesToUpdate = environmentModelsToUpdate.at( body_mass_update );
                    //                    std::vector< std::string >::iterator findIterator =
                    //                            std::find( bodiesToUpdate.begin( ), bodiesToUpdate.end( ), std::get< 0 >( it->second.at( i
                    //                            ) ) );
                    //
                    //                    if( findIterator != bodiesToUpdate.end( ) )
                    //                    {
                    //                        bodiesToUpdate.erase( findIterator );
                    //                        environmentModelsToUpdate[ body_mass_update ] = bodiesToUpdate;
                    //
                    //                    }
                    //                }
                    break;
                case custom_state:
                    break;
                case proper_time:
                    break;
                default:
                    throw std::runtime_error( "Error when removing propagated states from environment updates, state type " +
                                              std::to_string( it->first ) + " not recognized." );
            }
        }
    }
}

//! Function that adds the environment updates required by the solid-body tide variations of updated gravity fields
void addSolidBodyTideEnvironmentUpdates(
        std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >& environmentModelsToUpdate,
        const simulation_setup::SystemOfBodies& bodies )
{
    if( environmentModelsToUpdate.count( spherical_harmonic_gravity_field_update ) == 0 )
    {
        return;
    }

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > tideUpdateNeeds;
    for( const std::string& bodyName : environmentModelsToUpdate.at( spherical_harmonic_gravity_field_update ) )
    {
        const std::shared_ptr< gravitation::GravityFieldVariationsSet > variationSet =
                bodies.at( bodyName )->getGravityFieldVariationSet( );
        if( variationSet != nullptr )
        {
            for( const std::shared_ptr< gravitation::GravityFieldVariations >& variation : variationSet->getVariationObjects( ) )
            {
                const std::shared_ptr< gravitation::SolidBodyTideGravityFieldVariations > tideVariation =
                        std::dynamic_pointer_cast< gravitation::SolidBodyTideGravityFieldVariations >( variation );
                if( tideVariation != nullptr )
                {
                    tideUpdateNeeds[ body_translational_state_update ].push_back( bodyName );
                    tideUpdateNeeds[ body_rotational_state_update ].push_back( bodyName );
                    for( const std::string& deformingBody : tideVariation->getDeformingBodies( ) )
                    {
                        tideUpdateNeeds[ body_translational_state_update ].push_back( deformingBody );
                    }
                }
            }
        }
    }
    addEnvironmentUpdates( environmentModelsToUpdate, tideUpdateNeeds );
}

//! Function that adds the gravity field updates required by the mass distribution updates of bodies with rigid body properties
//! derived from a time-dependent spherical harmonic gravity field
void addGravityDerivedMassDistributionEnvironmentUpdates(
        std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >& environmentModelsToUpdate,
        const simulation_setup::SystemOfBodies& bodies )
{
    if( environmentModelsToUpdate.count( body_mass_distribution_update ) == 0 )
    {
        return;
    }

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > gravityFieldUpdateNeeds;
    for( const std::string& bodyName : environmentModelsToUpdate.at( body_mass_distribution_update ) )
    {
        // A center of mass and inertia tensor derived from a time-dependent gravity field require the current coefficients
        const std::shared_ptr< simulation_setup::Body > body = bodies.at( bodyName );
        if( std::dynamic_pointer_cast< simulation_setup::FromGravityFieldRigidBodyProperties >( body->getMassProperties( ) ) != nullptr &&
            std::dynamic_pointer_cast< gravitation::TimeDependentSphericalHarmonicsGravityField >( body->getGravityFieldModel( ) ) !=
                    nullptr )
        {
            gravityFieldUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back( bodyName );
        }
    }
    addEnvironmentUpdates( environmentModelsToUpdate, gravityFieldUpdateNeeds );
}

//! Function that adds the ephemeris origins between updated bodies and a propagated body to the updated environment variables
void addEphemerisOriginsOfUpdatedStates(
        std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >& environmentModelsToUpdate,
        const std::map< IntegratedStateType, std::vector< std::tuple< std::string, std::string, PropagatorType > > >& integratedStateList,
        const simulation_setup::SystemOfBodies& bodies )
{
    if( integratedStateList.count( translational_state ) == 0 || environmentModelsToUpdate.count( body_translational_state_update ) == 0 )
    {
        return;
    }

    std::map< std::string, std::string > ephemerisOrigins = simulation_setup::getEphemerisOrigins( bodies );
    std::map< std::string, std::string > ephemerisDependentBodies = ephemerides::getEphemerisDependentBodies(
            ephemerisOrigins, utilities::getFirstTupleEntryVector( integratedStateList.at( translational_state ) ) );

    // The state of these origins depends on the propagated state, so it must be recomputed at each update (not only at each new time)
    std::vector< std::string >& bodiesToUpdate = environmentModelsToUpdate.at( body_translational_state_update );
    for( unsigned int i = 0; i < bodiesToUpdate.size( ); i++ )
    {
        if( ephemerisDependentBodies.count( bodiesToUpdate.at( i ) ) > 0 )
        {
            std::string currentOrigin = ephemerisOrigins.at( bodiesToUpdate.at( i ) );
            while( currentOrigin != ephemerisDependentBodies.at( bodiesToUpdate.at( i ) ) )
            {
                if( std::find( bodiesToUpdate.begin( ), bodiesToUpdate.end( ), currentOrigin ) == bodiesToUpdate.end( ) )
                {
                    bodiesToUpdate.push_back( currentOrigin );
                }
                currentOrigin = ephemerisOrigins.at( currentOrigin );
            }
        }
    }
}

//! Get list of required environment model update settings from torque models.
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createRotationalEquationsOfMotionEnvironmentUpdaterSettings(
        const basic_astrodynamics::TorqueModelMap& torqueModels,
        const simulation_setup::SystemOfBodies& bodies,
        const std::vector< std::string > bodiesToIntegrate )
{
    using namespace basic_astrodynamics;

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > singleTorqueUpdateNeeds;

    for( unsigned int i = 0; i < bodiesToIntegrate.size( ); i++ )
    {
        singleTorqueUpdateNeeds[ body_mass_distribution_update ].push_back( bodiesToIntegrate.at( i ) );
    }
    addEnvironmentUpdates( environmentModelsToUpdate, singleTorqueUpdateNeeds );

    // Iterate over all bodies on which torques are being exerting
    for( TorqueModelMap::const_iterator acceleratedBodyIterator = torqueModels.begin( ); acceleratedBodyIterator != torqueModels.end( );
         acceleratedBodyIterator++ )
    {
        // Iterate over all bodies exerting on current body
        for( SingleBodyTorqueModelMap::const_iterator torqueModelIterator = acceleratedBodyIterator->second.begin( );
             torqueModelIterator != acceleratedBodyIterator->second.end( );
             torqueModelIterator++ )
        {
            singleTorqueUpdateNeeds.clear( );
            for( unsigned int i = 0; i < torqueModelIterator->second.size( ); i++ )
            {
                AvailableTorque currentTorqueModelType = getTorqueModelType( torqueModelIterator->second.at( i ) );

                switch( currentTorqueModelType )
                {
                    case second_order_gravitational_torque:
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( acceleratedBodyIterator->first );
                        break;
                    case spherical_harmonic_gravitational_torque:
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back( acceleratedBodyIterator->first );
                        break;
                    case full_two_body_spherical_harmonic_gravitational_torque:
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_rotational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back( acceleratedBodyIterator->first );
                        break;
                    case fourth_degree_full_two_body_gravitational_torque:
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_rotational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_distribution_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_distribution_update ].push_back( acceleratedBodyIterator->first );
                        break;
                    case radiation_pressure_torque:
                        throw std::runtime_error( "Error, environment updates for radiation pressure torque not yet implemented" );
                        break;
                    case aerodynamic_torque:
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ body_translational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_rotational_state_update ].push_back( torqueModelIterator->first );
                        singleTorqueUpdateNeeds[ vehicle_flight_conditions_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );
                        singleTorqueUpdateNeeds[ body_mass_distribution_update ].push_back( acceleratedBodyIterator->first );
                        break;
                    case inertial_torque:
                        break;
                    case dissipative_torque:
                        break;
                    case custom_torque:
                        break;
                    default:
                        std::cerr << "Error, update information not found for torque model " << currentTorqueModelType << std::endl;
                        break;
                }
            }

            addEnvironmentUpdates( environmentModelsToUpdate, singleTorqueUpdateNeeds );
        }
    }

    return environmentModelsToUpdate;
}

template< typename StateScalarType, typename TimeType >
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createProperTimeEquationEnvironmentUpdaterSettings(
        const std::shared_ptr< RelativisticTimeStatePropagatorSettings< StateScalarType, TimeType > > stateDerivativeModel,
        const simulation_setup::SystemOfBodies& bodyMap )
{
    using namespace relativity;

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    environmentModelsToUpdate[ body_translational_state_update ].push_back( stateDerivativeModel->getReferencePointId( ).first );

    switch( stateDerivativeModel->getRelativisticStateDerivativeType( ) )
    {
        case first_order_barycentric_to_bodycentric: {
            std::shared_ptr< FirstOrderBodycentricRelativisticTimePropagatorSettings< StateScalarType, TimeType > > firstOrderSettings =
                    std::dynamic_pointer_cast< FirstOrderBodycentricRelativisticTimePropagatorSettings< StateScalarType, TimeType > >(
                            stateDerivativeModel );
            for( unsigned int i = 0; i < firstOrderSettings->getExternalBodyList( ).size( ); i++ )
            {
                environmentModelsToUpdate[ body_translational_state_update ].push_back(
                        firstOrderSettings->getExternalBodyList( ).at( i ) );
            }

            std::map< std::string, std::pair< int, int > > shOrders = firstOrderSettings->getSphericalHarmonicGravityExpansions( );
            for( std::map< std::string, std::pair< int, int > >::const_iterator shIterator = shOrders.begin( );
                 shIterator != shOrders.end( );
                 shIterator++ )
            {
                environmentModelsToUpdate[ spherical_harmonic_gravity_field_update ].push_back( shIterator->first );
            }

            break;
        }
        case second_order_barycentric_to_bodycentric: {
            std::shared_ptr< SecondOrderBodyCenteredRelativisticTimeConverterSettings< StateScalarType, TimeType > > secondOrderSettings =
                    std::dynamic_pointer_cast< SecondOrderBodyCenteredRelativisticTimeConverterSettings< StateScalarType, TimeType > >(
                            stateDerivativeModel );
            for( unsigned int i = 0; i < secondOrderSettings->getExternalBodyList( ).size( ); i++ )
            {
                environmentModelsToUpdate[ body_translational_state_update ].push_back(
                        secondOrderSettings->getExternalBodyList( ).at( i ) );
            }

            std::map< std::string, std::pair< int, int > > shOrders = secondOrderSettings->getSphericalHarmonicGravityExpansions( );
            for( std::map< std::string, std::pair< int, int > >::const_iterator shIterator = shOrders.begin( );
                 shIterator != shOrders.end( );
                 shIterator++ )
            {
                environmentModelsToUpdate[ spherical_harmonic_gravity_field_update ].push_back( shIterator->first );
            }

            break;
        }
        case first_order_bodycentric_to_topocentric: {
            std::shared_ptr< BodycenteredToTopocentricTimePropagatorSettings< StateScalarType, TimeType > > firstOrderSettings =
                    std::dynamic_pointer_cast< BodycenteredToTopocentricTimePropagatorSettings< StateScalarType, TimeType > >(
                            stateDerivativeModel );
            for( unsigned int i = 0; i < firstOrderSettings->getTopocentricExternalBodies( ).size( ); i++ )
            {
                environmentModelsToUpdate[ body_translational_state_update ].push_back(
                        firstOrderSettings->getTopocentricExternalBodies( ).at( i ) );
            }

            if( firstOrderSettings->getMaximumSphericalHarmonicDegree( ) > 0 )
            {
                environmentModelsToUpdate[ spherical_harmonic_gravity_field_update ].push_back(
                        firstOrderSettings->getReferencePointId( ).first );
            }

            break;
        }
        case direct_from_metric: {
            if( evaluatedMetricObjects.count( stateDerivativeModel->getReferencePointId( ) ) == 0 )
            {
                std::shared_ptr< Metric > baseMetric = bodyMap.getSpaceTimeProperties( )->getBaseMetric( );
                if( baseMetric == nullptr )
                {
                    throw std::runtime_error( "Error when making proper-time updater direct from metric: baseMetric is nullptr." );
                }
                evaluatedMetricObjects[ stateDerivativeModel->getReferencePointId( ) ] = baseMetric->Clone( );
            }
            std::shared_ptr< Metric > metricToUse = evaluatedMetricObjects[ stateDerivativeModel->getReferencePointId( ) ];

            std::vector< std::string > bodyList;
            std::vector< std::string > shList;

            if( std::dynamic_pointer_cast< SolarSystemMetric >( metricToUse ) != nullptr )
            {
                std::shared_ptr< SolarSystemMetric > solarSystemMetric = std::dynamic_pointer_cast< SolarSystemMetric >( metricToUse );
                bodyList = solarSystemMetric->getBodyList( );
                std::map< int, std::shared_ptr< SphericalHarmonicWrapper > > shFunctionList =
                        solarSystemMetric->getBodySphericalHarmonicGravityWrappers( );
                for( std::map< int, std::shared_ptr< SphericalHarmonicWrapper > >::const_iterator shIterator = shFunctionList.begin( );
                     shIterator != shFunctionList.end( );
                     shIterator++ )
                {
                    if( shIterator->first < static_cast< int >( bodyList.size( ) ) )
                    {
                        shList.push_back( bodyList.at( shIterator->first ) );
                    }
                    else
                    {
                        throw std::runtime_error( "Error when making proper time updater direct from metric, sh index is too high" );
                    }
                }
            }
            else if( std::dynamic_pointer_cast< HarmonicSchwarzschildMetric >( metricToUse ) != nullptr )
            {
            }
            else
            {
                throw std::runtime_error( "Error when making proper time updater direct from metric, did not recognize metric type" );
            }

            for( unsigned int i = 0; i < bodyList.size( ); i++ )
            {
                environmentModelsToUpdate[ body_translational_state_update ].push_back( bodyList.at( i ) );
            }

            for( unsigned int i = 0; i < shList.size( ); i++ )
            {
                environmentModelsToUpdate[ spherical_harmonic_gravity_field_update ].push_back( shList.at( i ) );
            }

            // When the reference point is a ground station, the direct-from-metric path evaluates the
            // metric at the station's inertial BCRS state, which is built from the central body's
            // *stored* rotation (Body::getCurrentRotationToGlobalFrame, see
            // createReferencePointStateFunctionDuringPropagation). That stored rotation is only
            // refreshed by a body_rotational_state_update; without it the station's body-fixed->inertial
            // rotation is frozen at the initial epoch and the integrated proper time picks up a ~us
            // diurnal error. (A spherical-harmonic central body masks this because the SH-field update
            // already pulls in the rotation; a point-mass central body does not.)
            if( stateDerivativeModel->getReferencePointId( ).second != "" )
            {
                environmentModelsToUpdate[ body_rotational_state_update ].push_back( stateDerivativeModel->getReferencePointId( ).first );
            }

            break;
        }
        default:
            throw std::runtime_error( "Error when making proper time updater, did not recognize equation type: " +
                                      std::to_string( static_cast< int >( stateDerivativeModel->getRelativisticStateDerivativeType( ) ) ) );
    }
    checkValidityOfRequiredEnvironmentUpdates( environmentModelsToUpdate, bodyMap );

    return environmentModelsToUpdate;
}

//! Get list of required environment model update settings from translational acceleration models.
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >
createTranslationalEquationsOfMotionEnvironmentUpdaterSettings( const basic_astrodynamics::AccelerationMap& translationalAccelerationModels,
                                                                const simulation_setup::SystemOfBodies& bodies )
{
    using namespace basic_astrodynamics;
    using namespace propagators;

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > singleAccelerationUpdateNeeds;

    // Iterate over all bodies being accelerated
    for( AccelerationMap::const_iterator acceleratedBodyIterator = translationalAccelerationModels.begin( );
         acceleratedBodyIterator != translationalAccelerationModels.end( );
         acceleratedBodyIterator++ )
    {
        // Iterate over all bodies exerting acceleration.
        for( SingleBodyAccelerationMap::const_iterator accelerationModelIterator = acceleratedBodyIterator->second.begin( );
             accelerationModelIterator != acceleratedBodyIterator->second.end( );
             accelerationModelIterator++ )
        {
            singleAccelerationUpdateNeeds.clear( );
            for( unsigned int i = 0; i < accelerationModelIterator->second.size( ); i++ )
            {
                AvailableAcceleration currentAccelerationModelType = getAccelerationModelType( accelerationModelIterator->second.at( i ) );

                // Add translational state of both bodies to update list for current acceleration model.
                if( translationalAccelerationModels.count( accelerationModelIterator->first ) == 0 )
                {
                    singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( accelerationModelIterator->first );
                }

                // Check acceleration model type and change environment update list accordingly.
                switch( currentAccelerationModelType )
                {
                    case point_mass_gravity:
                        break;
                    case third_body_point_mass_gravity: {
                        std::shared_ptr< gravitation::ThirdBodyCentralGravityAcceleration > thirdBodyAcceleration =
                                std::dynamic_pointer_cast< gravitation::ThirdBodyCentralGravityAcceleration >(
                                        accelerationModelIterator->second.at( i ) );
                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            if( translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                            {
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                        thirdBodyAcceleration->getCentralBodyName( ) );
                            }
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error( std::string( "Error, incompatible input (ThirdBodyCentralGravityAcceleration) to" ) +
                                                      std::string( "createTranslationalEquationsOfMotionEnvironmentUpdaterSettings" ) );
                        }
                        break;
                    }
                    case aerodynamic: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ vehicle_flight_conditions_update ].push_back( acceleratedBodyIterator->first );
                        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );
                        std::shared_ptr< aerodynamics::AerodynamicAcceleration > aerodynamicAcceleration =
                                std::dynamic_pointer_cast< aerodynamics::AerodynamicAcceleration >(
                                        accelerationModelIterator->second.at( i ) );
                        auto panelledAerodynamicCoefficientInterface =
                                aerodynamics::getPanelledCoefficientInterface( aerodynamicAcceleration->getCoefficientInterface( ) );
                        if( panelledAerodynamicCoefficientInterface != nullptr )
                        {
                            singleAccelerationUpdateNeeds[ body_segment_orientation_update ].push_back( acceleratedBodyIterator->first );
                        }

                        // Check if atmosphere model is a ComaModel (requires Sun state for solar longitude calculation)
                        auto atmosphericFlightConditions = aerodynamicAcceleration->getFlightConditions( );
                        if( atmosphericFlightConditions != nullptr )
                        {
                            auto comaModel = std::dynamic_pointer_cast< aerodynamics::ComaModel >(
                                    atmosphericFlightConditions->getAtmosphereModel( ) );
                            if( comaModel != nullptr )
                            {
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( "Sun" );
                            }
                        }
                        break;
                    }
                    case three_coefficient_radiation_pressure: {
                        const auto threeCoefficientAcceleration =
                                std::dynamic_pointer_cast< electromagnetism::ThreeCoefficientRadiationPressureAcceleration >(
                                        accelerationModelIterator->second.at( i ) );
                        if( threeCoefficientAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when creating environment updates for three-coefficient radiation pressure: model type is "
                                    "inconsistent." );
                        }

                        const std::string& sourceName = accelerationModelIterator->first;
                        const std::string& targetName = acceleratedBodyIterator->first;
                        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( targetName );
                        singleAccelerationUpdateNeeds[ radiation_source_model_update ].push_back( sourceName );
                        singleAccelerationUpdateNeeds[ cannonball_radiation_pressure_target_model_update ].push_back( targetName );

                        if( translationalAccelerationModels.count( threeCoefficientAcceleration->getReferenceBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    threeCoefficientAcceleration->getReferenceBodyName( ) );
                        }
                        for( const std::string& occultingBody :
                             threeCoefficientAcceleration->getSourceToTargetOccultationModel( )->getOccultingBodyNames( ) )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( occultingBody );
                        }
                        break;
                    }
                    case radiation_pressure: {
                        const auto sourceName = accelerationModelIterator->first;
                        const auto targetName = acceleratedBodyIterator->first;

                        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( targetName );
                        singleAccelerationUpdateNeeds[ radiation_source_model_update ].push_back( sourceName );

                        auto radiationPressureAcceleration = std::dynamic_pointer_cast< electromagnetism::RadiationPressureAcceleration >(
                                accelerationModelIterator->second.at( i ) );

                        // Update original source in case of paneled source
                        auto paneledRadiationSourceModel = std::dynamic_pointer_cast< electromagnetism::PaneledRadiationSourceModel >(
                                radiationPressureAcceleration->getSourceModel( ) );
                        if( paneledRadiationSourceModel != nullptr )
                        {
                            // Only paneled source, not point source needs rotational state and has original source
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( sourceName );

                            for( const auto& originalSourceName :
                                 paneledRadiationSourceModel->getSourcePanelRadiosityModelUpdater( )->getOriginalSourceBodyNames( ) )
                            {
                                singleAccelerationUpdateNeeds[ radiation_source_model_update ].push_back( originalSourceName );
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( originalSourceName );
                                // No original source rotational state update necessary because only isotropic point sources
                                // are supported, which are rotation-invariant
                            }

                            for( const auto& bodyName : paneledRadiationSourceModel->getSourcePanelRadiosityModelUpdater( )
                                                                ->getOriginalSourceToSourceOccultingBodyNames( ) )
                            {
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( bodyName );
                            }
                        }

                        // Update target rotation in case of paneled target
                        auto paneledRadiationPressureTargetModel =
                                std::dynamic_pointer_cast< electromagnetism::PaneledRadiationPressureTargetModel >(
                                        radiationPressureAcceleration->getTargetModel( ) );
                        if( paneledRadiationPressureTargetModel != nullptr )
                        {
                            singleAccelerationUpdateNeeds[ panelled_radiation_pressure_target_model_update ].push_back( targetName );

                            // Only paneled target, not cannonball target needs rotational state
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( targetName );

                            // Positions of bodies tracked by panel normal need to be updated
                            for( unsigned int j = 0; j < paneledRadiationPressureTargetModel->getBodyFixedPanels( ).size( ); j++ )
                            {
                                std::string bodyTrackedByPanel =
                                        paneledRadiationPressureTargetModel->getBodyFixedPanels( ).at( j )->getTrackedBody( );
                                if( bodyTrackedByPanel != "" )
                                {
                                    singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( bodyTrackedByPanel );
                                }
                            }

                            if( paneledRadiationPressureTargetModel->getTotalNumberOfPanels( ) > 0 )
                            {
                                singleAccelerationUpdateNeeds[ body_segment_orientation_update ].push_back( targetName );
                            }
                            for( auto it : paneledRadiationPressureTargetModel->getSegmentFixedPanels( ) )
                            {
                                for( unsigned int j = 0; j < it.second.size( ); j++ )
                                {
                                    std::string bodyTrackedByPanel = it.second.at( j )->getTrackedBody( );
                                    if( bodyTrackedByPanel != "" )
                                    {
                                        singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( bodyTrackedByPanel );
                                    }
                                }
                            }
                        }
                        else
                        {
                            singleAccelerationUpdateNeeds[ cannonball_radiation_pressure_target_model_update ].push_back( targetName );
                        }

                        // Update occulting body positions
                        auto sourceToTargetOccultingBodyNames =
                                radiationPressureAcceleration->getSourceToTargetOccultationModel( )->getOccultingBodyNames( );
                        for( auto bodyName : sourceToTargetOccultingBodyNames )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( bodyName );
                        }

                        break;
                    }
                    case spherical_harmonic_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        break;
                    case mutual_spherical_harmonic_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        // Accelerated body without spherical harmonic gravity field is a point mass in this model
                        if( std::dynamic_pointer_cast< gravitation::SphericalHarmonicsGravityField >(
                                    bodies.at( acceleratedBodyIterator->first )->getGravityFieldModel( ) ) != nullptr )
                        {
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                            singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                    acceleratedBodyIterator->first );
                        }
                        break;
                    case full_two_body_spherical_harmonic_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                acceleratedBodyIterator->first );
                        break;
                    case polyhedron_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        break;
                    case ring_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        break;
                    case ellipsoidal_harmonic_gravity:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        break;
                    case third_body_spherical_harmonic_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );

                        std::shared_ptr< gravitation::ThirdBodySphericalHarmonicsGravitationalAccelerationModel > thirdBodyAcceleration =
                                std::dynamic_pointer_cast< gravitation::ThirdBodySphericalHarmonicsGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );
                        ;
                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error( std::string( "Error, incompatible input (ThirdBodySphericalHarmonicsGravitational" ) +
                                                      std::string( "AccelerationModel) to createTranslationalEquationsOfMotion " ) +
                                                      std::string( "EnvironmentUpdaterSettings" ) );
                        }
                        break;
                    }
                    case third_body_mutual_spherical_harmonic_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        // Accelerated body without spherical harmonic gravity field is a point mass in this model
                        if( std::dynamic_pointer_cast< gravitation::SphericalHarmonicsGravityField >(
                                    bodies.at( acceleratedBodyIterator->first )->getGravityFieldModel( ) ) != nullptr )
                        {
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                            singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                    acceleratedBodyIterator->first );
                        }

                        std::shared_ptr< gravitation::ThirdBodyMutualSphericalHarmonicsGravitationalAccelerationModel >
                                thirdBodyAcceleration = std::dynamic_pointer_cast<
                                        gravitation::ThirdBodyMutualSphericalHarmonicsGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );
                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                            singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    std::string( "Error, incompatible input (ThirdBodyMutualSphericalHarmonicsGravitational" ) +
                                    std::string( "AccelerationModel) to createTranslationalEquationsOfMotion " ) +
                                    std::string( "EnvironmentUpdaterSettings" ) );
                        }
                        break;
                    }
                    case third_body_full_two_body_spherical_harmonic_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                acceleratedBodyIterator->first );

                        std::shared_ptr< gravitation::ThirdBodyFullTwoBodySphericalHarmonicsGravitationalAccelerationModel >
                                thirdBodyAcceleration = std::dynamic_pointer_cast<
                                        gravitation::ThirdBodyFullTwoBodySphericalHarmonicsGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );
                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                            singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    std::string( "Error, incompatible input (ThirdBodyFullTwoBodySphericalHarmonicsGravitational" ) +
                                    std::string( "AccelerationModel) to createTranslationalEquationsOfMotion " ) +
                                    std::string( "EnvironmentUpdaterSettings" ) );
                        }
                        break;
                    }
                    case third_body_polyhedron_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );

                        std::shared_ptr< gravitation::ThirdBodyPolyhedronGravitationalAccelerationModel > thirdBodyAcceleration =
                                std::dynamic_pointer_cast< gravitation::ThirdBodyPolyhedronGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );

                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error( std::string( "Error, incompatible input (ThirdBodyPolyhedronGravitational" ) +
                                                      std::string( "AccelerationModel) to createTranslationalEquationsOfMotion " ) +
                                                      std::string( "EnvironmentUpdaterSettings" ) );
                        }
                        break;
                    }
                    case third_body_ring_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );

                        std::shared_ptr< gravitation::ThirdBodyRingGravitationalAccelerationModel > thirdBodyAcceleration =
                                std::dynamic_pointer_cast< gravitation::ThirdBodyRingGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );

                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error, incompatible input (ThirdBodyRingGravitationalAccelerationModel "
                                    "to createTranslationalEquationsOfMotion EnvironmentUpdaterSettings" );
                        }
                        break;
                    }
                    case third_body_ellipsoidal_harmonic_gravity: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );

                        std::shared_ptr< gravitation::ThirdBodyEllipsoidalHarmonicsGravitationalAccelerationModel > thirdBodyAcceleration =
                                std::dynamic_pointer_cast< gravitation::ThirdBodyEllipsoidalHarmonicsGravitationalAccelerationModel >(
                                        accelerationModelIterator->second.at( i ) );

                        if( thirdBodyAcceleration != nullptr &&
                            translationalAccelerationModels.count( thirdBodyAcceleration->getCentralBodyName( ) ) == 0 )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    thirdBodyAcceleration->getCentralBodyName( ) );
                        }
                        else if( thirdBodyAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when creating environment updater settings, incompatible input "
                                    "(ThirdBodyEllipsoidalHarmonicsGravitationalAccelerationModel)." );
                        }
                        break;
                    }
                    case thrust_acceleration: {
                        std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > thrustModelUpdates =
                                std::dynamic_pointer_cast< propulsion::ThrustAcceleration >( accelerationModelIterator->second.at( i ) )
                                        ->getRequiredModelUpdates( );
                        addEnvironmentUpdates( singleAccelerationUpdateNeeds, thrustModelUpdates );

                        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );

                        break;
                    }
                    case rtg_acceleration: {
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( acceleratedBodyIterator->first );
                        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( acceleratedBodyIterator->first );

                        break;
                    }
                    case relativistic_correction_acceleration: {
                        std::shared_ptr< relativity::RelativisticAccelerationCorrection > accelerationCorrection =
                                std::dynamic_pointer_cast< relativity::RelativisticAccelerationCorrection >(
                                        accelerationModelIterator->second.at( i ) );
                        if( accelerationCorrection->getCalculateDeSitterCorrection( ) )
                        {
                            std::string primaryBody = accelerationCorrection->getPrimaryBodyName( );
                            if( translationalAccelerationModels.count( primaryBody ) == 0 )
                            {
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( primaryBody );
                            }
                        }
                        break;
                    }
                    case relativistic_acceleration_from_metric: {
                        std::shared_ptr< relativity::DirectRelativisticAcceleration > directRelativisticAcceleration =
                                std::dynamic_pointer_cast< relativity::DirectRelativisticAcceleration >(
                                        accelerationModelIterator->second.at( i ) );
                        if( directRelativisticAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when getting environment updates for relativistic_acceleration_from_metric: "
                                    "acceleration object is incompatible." );
                        }

                        std::shared_ptr< relativity::Metric > metricToUse = directRelativisticAcceleration->getSpaceTimeMetric( );
                        if( metricToUse == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when getting environment updates for relativistic_acceleration_from_metric: "
                                    "metric pointer is null." );
                        }

                        if( std::dynamic_pointer_cast< relativity::SolarSystemMetric >( metricToUse ) != nullptr )
                        {
                            std::shared_ptr< relativity::SolarSystemMetric > solarSystemMetric =
                                    std::dynamic_pointer_cast< relativity::SolarSystemMetric >( metricToUse );
                            std::vector< std::string > bodyList = solarSystemMetric->getBodyList( );
                            for( const auto& bodyName : bodyList )
                            {
                                singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back( bodyName );
                            }

                            std::map< int, std::shared_ptr< SphericalHarmonicWrapper > > shFunctionList =
                                    solarSystemMetric->getBodySphericalHarmonicGravityWrappers( );
                            for( auto shIterator = shFunctionList.begin( ); shIterator != shFunctionList.end( ); ++shIterator )
                            {
                                if( shIterator->first < static_cast< int >( bodyList.size( ) ) )
                                {
                                    singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                            bodyList.at( shIterator->first ) );
                                }
                                else
                                {
                                    throw std::runtime_error(
                                            "Error when getting environment updates for relativistic_acceleration_from_metric: "
                                            "spherical-harmonic index exceeds body list size." );
                                }
                            }
                        }
                        else if( std::dynamic_pointer_cast< relativity::HarmonicSchwarzschildMetric >( metricToUse ) != nullptr )
                        {
                            std::shared_ptr< relativity::HarmonicSchwarzschildMetric > schwarzschildMetric =
                                    std::dynamic_pointer_cast< relativity::HarmonicSchwarzschildMetric >( metricToUse );
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    schwarzschildMetric->getCentralBodyName( ) );
                        }
                        else
                        {
                            throw std::runtime_error(
                                    "Error when getting environment updates for relativistic_acceleration_from_metric: "
                                    "metric type is not recognized." );
                        }
                        break;
                    }
                    case direct_tidal_dissipation_in_central_body_acceleration:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        break;
                    case direct_tidal_dissipation_in_orbiting_body_acceleration:
                        singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( accelerationModelIterator->first );
                        singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back(
                                accelerationModelIterator->first );
                        break;
                    case empirical_acceleration:
                        break;
                    case momentum_wheel_desaturation_acceleration:
                        break;
                    case yarkovsky_acceleration:
                        break;
                    case gravitational_parameter_rate_acceleration:
                        break;
                    case marsden_acceleration:
                        break;
                    case custom_acceleration:
                        break;
                    case einstein_infeld_hoffmann_acceleration: {
                        std::shared_ptr< relativity::EinsteinInfeldHoffmannAcceleration > eihAcceleration =
                                std::dynamic_pointer_cast< relativity::EinsteinInfeldHoffmannAcceleration >(
                                        accelerationModelIterator->second.at( i ) );
                        if( eihAcceleration == nullptr )
                        {
                            throw std::runtime_error(
                                    "Error when getting environment updates for EIH acceleration, acceleration object is incompatible" );
                        }
                        std::vector< std::string > bodiesExertingEihAcceleration = eihAcceleration->getBodiesExertingAcceleration( );
                        for( unsigned int j = 0; j < bodiesExertingEihAcceleration.size( ); j++ )
                        {
                            singleAccelerationUpdateNeeds[ body_translational_state_update ].push_back(
                                    bodiesExertingEihAcceleration.at( j ) );
                        }
                        break;
                    }
                    default:
                        throw std::runtime_error(
                                std::string( "Error when setting acceleration model update needs, model type not recognized: " ) +
                                std::to_string( currentAccelerationModelType ) );
                        break;
                }
            }

            // Add requested updates of current acceleration model to
            // full list of environment updates.
            addEnvironmentUpdates( environmentModelsToUpdate, singleAccelerationUpdateNeeds );
        }
    }

    return environmentModelsToUpdate;
}

//! Get list of required environment model update settings from mass rate models.
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createMassPropagationEnvironmentUpdaterSettings(
        const std::map< std::string, std::vector< std::shared_ptr< basic_astrodynamics::MassRateModel > > > massRateModels,
        const simulation_setup::SystemOfBodies& bodies )
{
    using namespace basic_astrodynamics;
    using namespace propagators;

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > singleRateModelUpdateNeeds;

    // Iterate over all bodies with mass rate model.
    for( std::map< std::string, std::vector< std::shared_ptr< MassRateModel > > >::const_iterator massRateModelIterator =
                 massRateModels.begin( );
         massRateModelIterator != massRateModels.end( );
         massRateModelIterator++ )
    {
        for( unsigned int i = 0; i < massRateModelIterator->second.size( ); i++ )
        {
            singleRateModelUpdateNeeds.clear( );

            // Identify mass rate type and set required environment update settings.
            AvailableMassRateModels currentAccelerationModelType = getMassRateModelType( massRateModelIterator->second.at( i ) );
            switch( currentAccelerationModelType )
            {
                case custom_mass_rate_model:
                    break;
                case from_thrust_mass_rate_model:
                    break;
                default:
                    throw std::runtime_error(
                            std::string( "Error when setting mass rate model update needs, model type not recognized: " ) +
                            std::to_string( currentAccelerationModelType ) );
            }

            // Add requested updates of current acceleration model to
            // full list of environment updates.
            addEnvironmentUpdates( environmentModelsToUpdate, singleRateModelUpdateNeeds );
        }
    }

    return environmentModelsToUpdate;
}

//! Function to update environment to allow all required updates to be made
void checkAndModifyEnvironmentForDependentVariableSaving(
        const EnvironmentModelsToUpdate updateType,
        const std::shared_ptr< SingleDependentVariableSaveSettings > dependentVariableSaveSettings,
        const simulation_setup::SystemOfBodies& bodies )
{
    if( bodies.count( dependentVariableSaveSettings->associatedBody_ ) == 0 )
    {
        throw std::runtime_error( "Error when setting update for computation of dependent variable: " +
                                  getDependentVariableId( dependentVariableSaveSettings ) + ". Body <" +
                                  dependentVariableSaveSettings->associatedBody_ + "> does not exist" );
    }

    switch( updateType )
    {
        case vehicle_flight_conditions_update:
            if( bodies.at( dependentVariableSaveSettings->associatedBody_ )->getFlightConditions( ) == nullptr )
            {
                if( ( dependentVariableSaveSettings->secondaryBody_ != "" ) && ( dependentVariableSaveSettings->secondaryBody_ != "SSB" ) &&
                    bodies.count( dependentVariableSaveSettings->secondaryBody_ ) == 0 )
                {
                    throw std::runtime_error( "Error when setting update for computation of dependent variable " +
                                              getDependentVariableId( dependentVariableSaveSettings ) + ". PROBLEM: Body <" +
                                              dependentVariableSaveSettings->secondaryBody_ + "> does not exist" );
                }
                simulation_setup::addFlightConditions(
                        bodies, dependentVariableSaveSettings->associatedBody_, dependentVariableSaveSettings->secondaryBody_ );
            }
            break;
        default:
            break;
    }
}

//! Function to create environment update settings for a single dependent variable
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createEnvironmentUpdaterSettingsForDependentVariables(
        const std::shared_ptr< SingleDependentVariableSaveSettings > dependentVariableSaveSettings,
        const simulation_setup::SystemOfBodies& bodies )
{
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > variablesToUpdate;
    switch( dependentVariableSaveSettings->dependentVariableType_ )
    {
        case mach_number_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case altitude_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case airspeed_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case local_density_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case relative_speed_dependent_variable:
            if( dependentVariableSaveSettings->associatedBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            }
            if( dependentVariableSaveSettings->secondaryBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            }
            break;
        case relative_position_dependent_variable:
            if( dependentVariableSaveSettings->associatedBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            }
            if( dependentVariableSaveSettings->secondaryBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            }
            break;
        case relative_distance_dependent_variable:
            if( dependentVariableSaveSettings->associatedBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            }
            if( dependentVariableSaveSettings->secondaryBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            }
            break;
        case relative_velocity_dependent_variable:
            if( dependentVariableSaveSettings->associatedBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            }
            if( dependentVariableSaveSettings->secondaryBody_ != "SSB" )
            {
                variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            }
            break;
        case total_acceleration_norm_dependent_variable:
            break;
        case single_acceleration_norm_dependent_variable:
            break;
        case total_acceleration_dependent_variable:
            break;
        case single_acceleration_dependent_variable:
            break;
        case aerodynamic_force_coefficients_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case aerodynamic_moment_coefficients_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case aerodynamic_control_surface_free_force_coefficients_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case aerodynamic_control_surface_free_moment_coefficients_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case aerodynamic_control_surface_force_coefficients_increment_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case aerodynamic_control_surface_moment_coefficients_increment_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case inertial_to_body_fixed_rotation_matrix_variable:
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case vehicle_part_rotation_matrix_dependent_variable:
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case intermediate_aerodynamic_rotation_matrix_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case relative_body_aerodynamic_orientation_angle_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case body_fixed_airspeed_based_velocity_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case total_aerodynamic_g_load_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case stagnation_point_heat_flux_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case local_temperature_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case local_dynamic_pressure_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case local_aerodynamic_heat_rate_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case geodetic_latitude_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case body_fixed_groundspeed_based_velocity_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case local_wind_velocity_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case total_mass_rate_dependent_variables:
            break;
        case total_torque_norm_dependent_variable:
            break;
        case single_torque_norm_dependent_variable:
            break;
        case total_torque_dependent_variable:
            break;
        case single_torque_dependent_variable:
            break;
        case keplerian_state_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case modified_equinocial_state_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case spherical_harmonic_acceleration_terms_dependent_variable:
            break;
        case spherical_harmonic_acceleration_norm_terms_dependent_variable:
            break;
        case body_fixed_relative_cartesian_position:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case body_fixed_relative_spherical_position:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case euler_angles_to_body_fixed_313:
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case tnw_to_inertial_frame_rotation_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case rsw_to_inertial_frame_rotation_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case control_surface_deflection_dependent_variable:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case radiation_pressure_dependent_variable:
            variablesToUpdate[ radiation_source_model_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case periapsis_altitude_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case apoapsis_altitude_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case total_gravity_field_variation_acceleration:
            break;
        case single_gravity_field_variation_acceleration:
            break;
        case single_gravity_field_variation_acceleration_terms:
            break;
        case acceleration_partial_wrt_body_translational_state:
            break;
        case total_acceleration_partial_wrt_body_translational_state:
            break;
        case acceleration_derivative_partial_wrt_parameter:
            break;
        case total_acceleration_derivative_partial_wrt_parameter:
            break;
        case total_spherical_harmonic_cosine_coefficient_variation:
            variablesToUpdate[ spherical_harmonic_gravity_field_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case total_spherical_harmonic_sine_coefficient_variation:
            variablesToUpdate[ spherical_harmonic_gravity_field_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case current_body_mass_dependent_variable:
            variablesToUpdate[ body_mass_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case radiation_pressure_coefficient_dependent_variable:
            variablesToUpdate[ cannonball_radiation_pressure_target_model_update ].push_back(
                    dependentVariableSaveSettings->associatedBody_ );
            break;
        case custom_dependent_variable:
            break;
        case gravity_field_potential_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case gravity_field_laplacian_of_potential_dependent_variable:
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case minimum_constellation_distance: {
            std::shared_ptr< MinimumConstellationDistanceDependentVariableSaveSettings > minimumDistanceDependentVariable =
                    std::dynamic_pointer_cast< MinimumConstellationDistanceDependentVariableSaveSettings >( dependentVariableSaveSettings );
            if( minimumDistanceDependentVariable == nullptr )
            {
                throw std::runtime_error(
                        "Error when getting environment updates for dependent variables, type for minimum_constellation_distance not "
                        "consistent" );
            }
            else
            {
                variablesToUpdate[ body_translational_state_update ].push_back( minimumDistanceDependentVariable->associatedBody_ );
                for( unsigned int i = 0; i < minimumDistanceDependentVariable->bodiesToCheck_.size( ); i++ )
                {
                    variablesToUpdate[ body_translational_state_update ].push_back(
                            minimumDistanceDependentVariable->bodiesToCheck_.at( i ) );
                }
            }
            break;
        }
        case minimum_constellation_ground_station_distance: {
            std::shared_ptr< MinimumConstellationStationDistanceDependentVariableSaveSettings > minimumDistanceDependentVariable =
                    std::dynamic_pointer_cast< MinimumConstellationStationDistanceDependentVariableSaveSettings >(
                            dependentVariableSaveSettings );
            if( minimumDistanceDependentVariable == nullptr )
            {
                throw std::runtime_error(
                        "Error when getting environment updates for dependent variables, type for "
                        "minimum_constellation_ground_station_distance not consistent" );
            }
            else
            {
                variablesToUpdate[ body_translational_state_update ].push_back( minimumDistanceDependentVariable->associatedBody_ );
                variablesToUpdate[ body_rotational_state_update ].push_back( minimumDistanceDependentVariable->associatedBody_ );

                for( unsigned int i = 0; i < minimumDistanceDependentVariable->bodiesToCheck_.size( ); i++ )
                {
                    variablesToUpdate[ body_translational_state_update ].push_back(
                            minimumDistanceDependentVariable->bodiesToCheck_.at( i ) );
                }
            }
            break;
        }
        case received_irradiance:
        case received_fraction:
        case visible_and_emitting_source_panel_count:
        case visible_source_area: {
            // Update target position, this should also update the source position
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        }
        case body_center_of_mass:
            variablesToUpdate[ body_mass_distribution_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case body_inertia_tensor:
            variablesToUpdate[ body_mass_distribution_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case solar_longitude:
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( "Sun" );
            break;
        case number_density:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_translational_state_update ].push_back( dependentVariableSaveSettings->secondaryBody_ );
            break;
        case vehicle_panel_inertial_surface_normals:
            variablesToUpdate[ body_segment_orientation_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            variablesToUpdate[ body_rotational_state_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case vehicle_panel_body_fixed_surface_normals:
            variablesToUpdate[ body_segment_orientation_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case vehicle_surface_panel_radiation_pressure_force:
            variablesToUpdate[ panelled_radiation_pressure_target_model_update ].push_back(
                    dependentVariableSaveSettings->associatedBody_ );
            break;
        case paneled_radiation_source_per_panel_irradiance:
            break;
        case paneled_radiation_source_geometry:
            break;
        case nrlmsise_input_data:
            variablesToUpdate[ vehicle_flight_conditions_update ].push_back( dependentVariableSaveSettings->associatedBody_ );
            break;
        case illuminated_panel_fraction:
            break;
        case cross_section_change:
            break;
        case actual_cross_section:
            break;
        case full_body_paneled_geometry:
            break;
        case aerodynamic_coefficients:
            break;
        case proper_time_rate_kinematic_term:
        case proper_time_rate_potential_term:
            break;
        default:
            throw std::runtime_error( "Error when getting environment updates for dependent variables, parameter " +
                                      std::to_string( dependentVariableSaveSettings->dependentVariableType_ ) + " not found." );
    }

    if( variablesToUpdate.count( vehicle_flight_conditions_update ) > 0 )
    {
        checkAndModifyEnvironmentForDependentVariableSaving( vehicle_flight_conditions_update, dependentVariableSaveSettings, bodies );
    }

    return variablesToUpdate;
}

//! Create environment update settings for dependent variables
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createEnvironmentUpdaterSettings(
        const std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > >& dependentVariableList,
        const simulation_setup::SystemOfBodies& bodies )
{
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;

    if( dependentVariableList.size( ) > 0 )
    {
        for( unsigned int i = 0; i < dependentVariableList.size( ); i++ )
        {
            std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > currentEnvironmentModelsToUpdate =
                    createEnvironmentUpdaterSettingsForDependentVariables( dependentVariableList.at( i ), bodies );
            addEnvironmentUpdates( environmentModelsToUpdate, currentEnvironmentModelsToUpdate );
        }
    }
    return environmentModelsToUpdate;
}

//! Create environment update settings for termination settings
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createEnvironmentUpdaterSettings(
        const std::shared_ptr< PropagationTerminationSettings > terminationSettings,
        const simulation_setup::SystemOfBodies& bodies )
{
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    switch( terminationSettings->terminationType_ )
    {
        case time_stopping_condition:
            break;
        case cpu_time_stopping_condition:
            break;
        case dependent_variable_stopping_condition: {
            std::shared_ptr< PropagationDependentVariableTerminationSettings > dependentVariableTerminationSettings =
                    std::dynamic_pointer_cast< PropagationDependentVariableTerminationSettings >( terminationSettings );
            std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >
                    environmentModelsToUpdateForSingleTerminationSetting = createEnvironmentUpdaterSettingsForDependentVariables(
                            dependentVariableTerminationSettings->dependentVariableSettings_, bodies );
            addEnvironmentUpdates( environmentModelsToUpdate, environmentModelsToUpdateForSingleTerminationSetting );
            break;
        }
        case hybrid_stopping_condition: {
            std::shared_ptr< PropagationHybridTerminationSettings > hybridTerminationSettings =
                    std::dynamic_pointer_cast< PropagationHybridTerminationSettings >( terminationSettings );
            for( unsigned int i = 0; i < hybridTerminationSettings->terminationSettings_.size( ); i++ )
            {
                std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > >
                        environmentModelsToUpdateForSingleTerminationSetting =
                                createEnvironmentUpdaterSettings( hybridTerminationSettings->terminationSettings_.at( i ), bodies );
                addEnvironmentUpdates( environmentModelsToUpdate, environmentModelsToUpdateForSingleTerminationSetting );
            }
            break;
        }
        case custom_stopping_condition:
            break;
        case non_sequential_stopping_condition:
            break;
        default:
            throw std::runtime_error( "Error when creating environment updater settings for termination conditions, type not found" );
    }

    return environmentModelsToUpdate;
}

//! Function to create 'brute-force' update settings, in which each environment model is updated.
std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > createFullEnvironmentUpdaterSettings(
        const simulation_setup::SystemOfBodies& bodies )
{
    using namespace basic_astrodynamics;
    using namespace electromagnetism;
    using namespace gravitation;
    using namespace propagators;

    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > environmentModelsToUpdate;
    std::map< propagators::EnvironmentModelsToUpdate, std::vector< std::string > > singleAccelerationUpdateNeeds;

    // Iterate over all bodies.
    for( auto bodyIterator : bodies.getMap( ) )
    {
        singleAccelerationUpdateNeeds.clear( );

        // Check if current body is a vehicle.

        // Check if current body has flight conditions set.
        if( bodyIterator.second->getFlightConditions( ) != nullptr )
        {
            // If vehicle has flight conditions, add flight conditions update function to update list.
            singleAccelerationUpdateNeeds[ vehicle_flight_conditions_update ].push_back( bodyIterator.first );
        }

        // If body has radiation source model, add its update to update list
        if( bodyIterator.second->getRadiationSourceModel( ) != nullptr )
        {
            singleAccelerationUpdateNeeds[ radiation_source_model_update ].push_back( bodyIterator.first );
        }

        // If body has radiation pressure target model, add its update to update list
        for( unsigned int i = 0; i < bodyIterator.second->getRadiationPressureTargetModels( ).size( ); i++ )
        {
            if( std::dynamic_pointer_cast< CannonballRadiationPressureTargetModel >(
                        bodyIterator.second->getRadiationPressureTargetModels( ).at( i ) ) != nullptr )
            {
                singleAccelerationUpdateNeeds[ cannonball_radiation_pressure_target_model_update ].push_back( bodyIterator.first );
            }
            else if( std::dynamic_pointer_cast< PaneledRadiationPressureTargetModel >(
                             bodyIterator.second->getRadiationPressureTargetModels( ).at( i ) ) != nullptr )
            {
                singleAccelerationUpdateNeeds[ panelled_radiation_pressure_target_model_update ].push_back( bodyIterator.first );
            }
        }

        // If body has rotation model, update rotational state in each time step.;
        if( ( bodyIterator.second->getRotationalEphemeris( ) != nullptr )
            //                ||
            //                ( bodyIterator.second->getDependentOrientationCalculator( ) != nullptr )
        )
        {
            singleAccelerationUpdateNeeds[ body_rotational_state_update ].push_back( bodyIterator.first );
        }

        std::shared_ptr< TimeDependentSphericalHarmonicsGravityField > gravityField =
                std::dynamic_pointer_cast< TimeDependentSphericalHarmonicsGravityField >( bodyIterator.second->getGravityFieldModel( ) );
        if( gravityField != nullptr )
        {
            singleAccelerationUpdateNeeds[ spherical_harmonic_gravity_field_update ].push_back( bodyIterator.first );
        }

        singleAccelerationUpdateNeeds[ body_mass_update ].push_back( bodyIterator.first );

        // Check whether requested updates are possible.
        checkValidityOfRequiredEnvironmentUpdates( singleAccelerationUpdateNeeds, bodies );

        // Add requested updates of current acceleration model to full list of environment updates.
        addEnvironmentUpdates( environmentModelsToUpdate, singleAccelerationUpdateNeeds );
    }
    return environmentModelsToUpdate;
}

// Explicit instantiation
template std::map< EnvironmentModelsToUpdate, std::vector< std::string > >
createProperTimeEquationEnvironmentUpdaterSettings< double, double >(
        const std::shared_ptr< RelativisticTimeStatePropagatorSettings< double, double > >,
        const simulation_setup::SystemOfBodies& );
template std::map< EnvironmentModelsToUpdate, std::vector< std::string > >
createProperTimeEquationEnvironmentUpdaterSettings< double, tudat::Time >(
        const std::shared_ptr< RelativisticTimeStatePropagatorSettings< double, tudat::Time > >,
        const simulation_setup::SystemOfBodies& );
template std::map< EnvironmentModelsToUpdate, std::vector< std::string > >
createProperTimeEquationEnvironmentUpdaterSettings< long double, double >(
        const std::shared_ptr< RelativisticTimeStatePropagatorSettings< long double, double > >,
        const simulation_setup::SystemOfBodies& );
template std::map< tudat::propagators::EnvironmentModelsToUpdate, std::vector< std::string > >
createProperTimeEquationEnvironmentUpdaterSettings< long double, tudat::Time >(
        const std::shared_ptr< tudat::propagators::RelativisticTimeStatePropagatorSettings< long double, tudat::Time > >,
        const tudat::simulation_setup::SystemOfBodies& );

}  // namespace propagators

}  // namespace tudat
