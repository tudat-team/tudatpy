/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#define BOOST_TEST_MAIN

#include <algorithm>
#include <limits>
#include <memory>
#include <boost/test/included/unit_test.hpp>

#include <Eigen/Core>

#include "tudat/basics/testMacros.h"
#include "tudat/interface/spice/spiceInterface.h"
#include "tudat/astro/basic_astro/unitConversions.h"
#include "tudat/astro/basic_astro/orbitalElementConversions.h"
#include "tudat/astro/electromagnetism/threeCoefficientRadiationPressureAcceleration.h"
#include "tudat/math/integrators/createNumericalIntegrator.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/environment_setup/createSystemModel.h"
#include "tudat/simulation/environment_setup/createEphemeris.h"
#include "tudat/simulation/environment_setup/createRotationModel.h"
#include "tudat/simulation/environment_setup/createGravityField.h"
#include "tudat/simulation/propagation_setup/accelerationSettings.h"
#include "tudat/simulation/propagation_setup/createAccelerationModels.h"
#include "tudat/simulation/propagation_setup/propagationSettings.h"
#include "tudat/simulation/propagation_setup/singleArcDynamicsSimulator.h"
#include "tudat/simulation/estimation_setup/createEstimatableParametersFactory.h"
#include "tudat/simulation/estimation_setup/variationalEquationsSolver.h"

namespace tudat
{

namespace unit_tests
{

using namespace tudat;
using namespace tudat::propagators;
using namespace tudat::simulation_setup;
using namespace tudat::numerical_integrators;
using namespace tudat::basic_astrodynamics;
using namespace tudat::orbital_element_conversions;

BOOST_AUTO_TEST_SUITE( test_propagation_radiation_pressure )

BOOST_AUTO_TEST_CASE( testThreeCoefficientRadiationPressurePropagationAndDependentVariables )
{
    spice_interface::loadStandardSpiceKernels( );

    const double initialTime = 1.0E7;
    const double finalTime = initialTime + 3600.0;
    const double vehicleMass = 2800.0;
    const Eigen::Vector3d coefficients( -48.282, 2.3, -0.7 );

    BodyListSettings bodySettings = getDefaultBodySettings( { "Earth", "Sun" }, "Earth", "ECLIPJ2000" );
    bodySettings.addSettings( "Vehicle" );
    bodySettings.at( "Vehicle" )->rigidBodyPropertiesSettings = constantRigidBodyPropertiesSettings( vehicleMass );
    SystemOfBodies bodies = createSystemOfBodies( bodySettings );
    addRadiationPressureTargetModel( bodies, "Vehicle", cannonballRadiationPressureTargetModelSettings( 1.0, 1.0 ) );

    SelectedAccelerationMap accelerationSettings;
    accelerationSettings[ "Vehicle" ][ "Sun" ].push_back( threeCoefficientRadiationPressureAcceleration( coefficients ) );
    const std::vector< std::string > bodiesToPropagate = { "Vehicle" };
    const std::vector< std::string > centralBodies = { "Earth" };
    const AccelerationMap accelerationModels =
            createAccelerationModelsMap( bodies, accelerationSettings, bodiesToPropagate, centralBodies );
    const auto accelerationModel = std::dynamic_pointer_cast< electromagnetism::ThreeCoefficientRadiationPressureAcceleration >(
            accelerationModels.at( "Vehicle" ).at( "Sun" ).front( ) );
    BOOST_REQUIRE( accelerationModel != nullptr );
    BOOST_CHECK_EQUAL( accelerationModel->getReferenceBodyName( ), "Earth" );

    Eigen::Vector6d initialState;
    initialState << 4.2164E7, 2.0E5, -3.0E5, -20.0, 3074.0, 15.0;
    const auto integratorSettings = std::make_shared< IntegratorSettings<> >( rungeKutta4, 300.0 );

    const auto singleAccelerationSettings = singleAccelerationDependentVariable( three_coefficient_radiation_pressure, "Vehicle", "Sun" );
    const auto totalAccelerationSettings = totalAccelerationDependentVariable( "Vehicle" );
    const auto vehicleToSunPositionSettings = relativePositionDependentVariable( "Vehicle", "Sun" );
    const auto earthToSunPositionSettings = relativePositionDependentVariable( "Earth", "Sun" );
    const auto earthToSunVelocitySettings = relativeVelocityDependentVariable( "Earth", "Sun" );
    const auto vehicleMassSettings = bodyMassVariable( "Vehicle" );
    const auto receivedIrradianceSettings = receivedIrradianceDependentVariable( "Vehicle", "Sun" );
    const std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariables = {
        singleAccelerationSettings, totalAccelerationSettings, vehicleToSunPositionSettings, earthToSunPositionSettings,
        earthToSunVelocitySettings, vehicleMassSettings,       receivedIrradianceSettings
    };

    const auto propagatorSettings = std::make_shared< TranslationalStatePropagatorSettings< double > >(
            centralBodies,
            accelerationModels,
            bodiesToPropagate,
            initialState,
            initialTime,
            integratorSettings,
            std::make_shared< PropagationTimeTerminationSettings >( finalTime ),
            cowell,
            dependentVariables );

    SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );
    const auto dependentVariableHistory = dynamicsSimulator.getDependentVariableHistory( );
    BOOST_REQUIRE( !dependentVariableHistory.empty( ) );
    const auto dependentVariablesInterface =
            dynamicsSimulator.getSingleArcPropagationResults( )->getSingleArcDependentVariablesInterface( );
    const auto singleAccelerationIndices = dependentVariablesInterface->getSingleDependentVariableIndices( singleAccelerationSettings );
    const auto totalAccelerationIndices = dependentVariablesInterface->getSingleDependentVariableIndices( totalAccelerationSettings );
    const auto vehicleToSunPositionIndices = dependentVariablesInterface->getSingleDependentVariableIndices( vehicleToSunPositionSettings );
    const auto earthToSunPositionIndices = dependentVariablesInterface->getSingleDependentVariableIndices( earthToSunPositionSettings );
    const auto earthToSunVelocityIndices = dependentVariablesInterface->getSingleDependentVariableIndices( earthToSunVelocitySettings );
    const auto vehicleMassIndices = dependentVariablesInterface->getSingleDependentVariableIndices( vehicleMassSettings );
    const auto receivedIrradianceIndices = dependentVariablesInterface->getSingleDependentVariableIndices( receivedIrradianceSettings );

    const double obliquity = unit_conversions::convertDegreesToRadians( 23.4 );
    for( const auto& dependentVariableEntry : dependentVariableHistory )
    {
        const Eigen::VectorXd& savedVariables = dependentVariableEntry.second;
        const Eigen::Vector3d singleAcceleration =
                savedVariables.segment( singleAccelerationIndices.first, singleAccelerationIndices.second );
        const Eigen::Vector3d totalAcceleration = savedVariables.segment( totalAccelerationIndices.first, totalAccelerationIndices.second );
        const Eigen::Vector3d sourceToTarget =
                savedVariables.segment( vehicleToSunPositionIndices.first, vehicleToSunPositionIndices.second );
        const Eigen::Vector3d sourceToReference =
                savedVariables.segment( earthToSunPositionIndices.first, earthToSunPositionIndices.second );
        const Eigen::Vector3d sourceToReferenceVelocity =
                savedVariables.segment( earthToSunVelocityIndices.first, earthToSunVelocityIndices.second );
        const double savedMass = savedVariables( vehicleMassIndices.first );
        const double receivedIrradiance = savedVariables( receivedIrradianceIndices.first );

        BOOST_CHECK_GT( sourceToTarget.norm( ), 0.0 );
        BOOST_CHECK_GT( receivedIrradiance, 0.0 );
        BOOST_CHECK_CLOSE_FRACTION( savedMass, vehicleMass, 1.0E-15 );

        const Eigen::Vector3d uDirection = -sourceToReference.normalized( );
        const Eigen::Vector3d orbitNormal = sourceToReference.cross( sourceToReferenceVelocity ).normalized( );
        const Eigen::Vector3d wDirection = std::cos( obliquity ) * orbitNormal - std::sin( obliquity ) * orbitNormal.cross( uDirection );
        const Eigen::Vector3d vDirection = wDirection.cross( uDirection );
        Eigen::Matrix3d basis;
        basis.col( 0 ) = uDirection;
        basis.col( 1 ) = vDirection;
        basis.col( 2 ) = wDirection;
        const Eigen::Vector3d expectedAcceleration =
                receivedIrradiance / ( physical_constants::SPEED_OF_LIGHT * savedMass ) * basis * coefficients;

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( singleAcceleration, expectedAcceleration, 2.0E-14 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( totalAcceleration, expectedAcceleration, 2.0E-14 );
    }
}

// Test custom state propagation, linearly decreasing with time
BOOST_AUTO_TEST_CASE( testMultiTypeRadiationPressurePropagation )
{
    spice_interface::loadStandardSpiceKernels( );

    std::vector< std::map< double, Eigen::VectorXd > > singleBodyNumericalResults;
    std::vector< std::map< double, Eigen::VectorXd > > singleBodyDependentVariableResults;

    for( unsigned int multiBodyTest = 0; multiBodyTest < 3; multiBodyTest++ )
    {
        for( unsigned int test = 0; test < 6; test++ )
        {
            std::vector< std::string > bodyNames = { "Earth", "Moon", "Sun" };

            // Specify initial time
            double initialEphemerisTime = 1.0E7;
            double finalEphemerisTime = initialEphemerisTime + 3.0 * 3600.0;

            // Get initial state vector as input to integration.
            // Set Keplerian elements for Capsule.
            Eigen::Vector6d initialStateInKeplerianElements1;
            initialStateInKeplerianElements1( semiMajorAxisIndex ) = spice_interface::getAverageRadius( "Earth" ) + 800.0E3;
            initialStateInKeplerianElements1( eccentricityIndex ) = 0.005;
            initialStateInKeplerianElements1( inclinationIndex ) = unit_conversions::convertDegreesToRadians( 85.3 );
            initialStateInKeplerianElements1( argumentOfPeriapsisIndex ) = unit_conversions::convertDegreesToRadians( 235.7 );
            initialStateInKeplerianElements1( longitudeOfAscendingNodeIndex ) = unit_conversions::convertDegreesToRadians( 23.4 );
            initialStateInKeplerianElements1( trueAnomalyIndex ) = unit_conversions::convertDegreesToRadians( 139.87 );

            Eigen::Vector6d initialStateInKeplerianElements2;
            initialStateInKeplerianElements2( semiMajorAxisIndex ) = spice_interface::getAverageRadius( "Earth" ) + 1200.0E3;
            initialStateInKeplerianElements2( eccentricityIndex ) = 0.001;
            initialStateInKeplerianElements2( inclinationIndex ) = unit_conversions::convertDegreesToRadians( 35.3 );
            initialStateInKeplerianElements2( argumentOfPeriapsisIndex ) = unit_conversions::convertDegreesToRadians( 235.7 );
            initialStateInKeplerianElements2( longitudeOfAscendingNodeIndex ) = unit_conversions::convertDegreesToRadians( 93.4 );
            initialStateInKeplerianElements2( trueAnomalyIndex ) = unit_conversions::convertDegreesToRadians( 239.87 );

            // Create bodies needed in simulation
            BodyListSettings bodySettings = getDefaultBodySettings( bodyNames, "Earth", "ECLIPJ2000" );
            std::vector< std::string > vehiclesToAdd = { "Vehicle" };
            if( multiBodyTest > 0 )
            {
                vehiclesToAdd.push_back( "Vehicle2" );
            }

            double bodyMass = 300.0;
            for( unsigned int i = 0; i < vehiclesToAdd.size( ); i++ )
            {
                bodySettings.addSettings( vehiclesToAdd.at( i ) );
                bodySettings.get( vehiclesToAdd.at( i ) )->rotationModelSettings =
                        simulation_setup::synchronousRotationModelSettings( "Earth", "ECLIPJ2000", vehiclesToAdd.at( i ) + "_Fixed" );
                bodySettings.get( vehiclesToAdd.at( i ) )->bodyExteriorPanelSettings_ =
                        bodyWingPanelledGeometry( 2.0, 1.0, 4.0, 20.0, 0.0, 0.0, 0.0, 0.0, false, false );
                if( vehiclesToAdd.at( i ) == "Vehicle" )
                {
                    bodySettings.get( vehiclesToAdd.at( i ) )->ephemerisSettings =
                            keplerEphemerisSettings( initialStateInKeplerianElements1,
                                                     initialEphemerisTime,
                                                     spice_interface::getBodyGravitationalParameter( "Earth" ),
                                                     "Earth",
                                                     "ECLIPJ2000" );
                }
                else
                {
                    bodySettings.get( vehiclesToAdd.at( i ) )->ephemerisSettings =
                            keplerEphemerisSettings( initialStateInKeplerianElements2,
                                                     initialEphemerisTime,
                                                     spice_interface::getBodyGravitationalParameter( "Earth" ),
                                                     "Earth",
                                                     "ECLIPJ2000" );
                }
                bodySettings.get( vehiclesToAdd.at( i ) )->rigidBodyPropertiesSettings = constantRigidBodyPropertiesSettings( bodyMass );
            }

            bool usePaneledEarth = true;
            if( test < 3 )
            {
                bodySettings.get( "Earth" )->radiationSourceModelSettings = extendedRadiationSourceModelSettings(
                        { albedoPanelRadiosityModelSettings( KnockeTypeSurfacePropertyDistributionModel::albedo_knocke, "Sun" ),
                          delayedThermalPanelRadiosityModelSettings( KnockeTypeSurfacePropertyDistributionModel::emissivity_knocke,
                                                                     "Sun" ) },
                        { 6, 12 },
                        { "Moon" } );
            }
            else
            {
                usePaneledEarth = false;
                bodySettings.get( "Earth" )->radiationSourceModelSettings =
                        isotropicPointRadiationSourceModelSettings( constantLuminosityModelSettings( 50000000000000000. ) );
            }

            bodySettings.at( "Moon" )->radiationSourceModelSettings = extendedRadiationSourceModelSettings(
                    { albedoPanelRadiosityModelSettings( SphericalHarmonicsSurfacePropertyDistributionModel::albedo_dlam1, "Sun" ),
                      angleBasedThermalPanelRadiosityModelSettings( 95, 385, 0.95, "Sun" ) },
                    { 6, 12 },
                    { "Earth" } );
            // Crate bodies
            std::map< std::string, std::vector< std::string > > sourceToTargetOccultingBodies;
            sourceToTargetOccultingBodies[ "Sun" ] = { "Earth" };
            sourceToTargetOccultingBodies[ "Moon" ] = { "Earth" };

            SystemOfBodies bodies = createSystemOfBodies( bodySettings );
            for( unsigned int i = 0; i < vehiclesToAdd.size( ); i++ )
            {
                addRadiationPressureTargetModel(
                        bodies,
                        vehiclesToAdd.at( i ),
                        paneledRadiationPressureTargetModelSettingsWithOccultationMap( sourceToTargetOccultingBodies ) );
                addRadiationPressureTargetModel(
                        bodies,
                        vehiclesToAdd.at( i ),
                        cannonballRadiationPressureTargetModelSettingsWithOccultationMap( 3.0, 1.5, sourceToTargetOccultingBodies ) );
            }

            // Set accelerations between bodies that are to be taken into account (mutual point mass gravity between all bodies).
            SelectedAccelerationMap accelerationMap;
            std::map< std::string, std::vector< std::shared_ptr< AccelerationSettings > > > accelerationsOfVehicle;
            bool usePaneledVehicleForEarth = true;
            bool usePaneledVehicleForSun = true;

            if( test % 3 == 0 )
            {
                accelerationsOfVehicle[ "Sun" ].push_back( radiationPressureAcceleration( paneled_target ) );
                accelerationsOfVehicle[ "Earth" ].push_back( radiationPressureAcceleration( paneled_target ) );
            }
            else if( test % 3 == 1 )
            {
                usePaneledVehicleForEarth = false;
                usePaneledVehicleForSun = false;
                accelerationsOfVehicle[ "Sun" ].push_back( radiationPressureAcceleration( cannonball_target ) );
                accelerationsOfVehicle[ "Earth" ].push_back( radiationPressureAcceleration( cannonball_target ) );
            }
            else if( test % 3 == 2 )
            {
                usePaneledVehicleForEarth = false;
                accelerationsOfVehicle[ "Sun" ].push_back( radiationPressureAcceleration( paneled_target ) );
                accelerationsOfVehicle[ "Earth" ].push_back( radiationPressureAcceleration( cannonball_target ) );
            }
            accelerationsOfVehicle[ "Earth" ].push_back( pointMassGravityAcceleration( ) );
            std::vector< std::string > centralBodies;
            for( unsigned int i = 0; i < vehiclesToAdd.size( ); i++ )
            {
                accelerationMap[ vehiclesToAdd.at( i ) ] = accelerationsOfVehicle;
                centralBodies.push_back( "Earth" );
            }
            // Define list of bodies to propagate
            std::vector< std::string > bodiesToIntegrate = vehiclesToAdd;
            if( multiBodyTest == 2 )
            {
                std::reverse( bodiesToIntegrate.begin( ), bodiesToIntegrate.end( ) );
            }

            // Create acceleration models and propagation settings.
            AccelerationMap accelerationModelMap = createAccelerationModelsMap( bodies, accelerationMap, bodiesToIntegrate, centralBodies );

            // Define numerical integrator settings.
            std::shared_ptr< IntegratorSettings<> > integratorSettings = std::make_shared< IntegratorSettings<> >( rungeKutta4, 60.0 );

            // Convert apollo state from Keplerian elements to Cartesian elements.
            Eigen::VectorXd systemInitialState = getInitialStatesOfBodies( bodiesToIntegrate, centralBodies, bodies, initialEphemerisTime );

            // Create dependent variables
            std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariablesList;
            dependentVariablesList.push_back( singleAccelerationDependentVariable( radiation_pressure, "Vehicle", "Sun" ) );
            dependentVariablesList.push_back( singleAccelerationDependentVariable( radiation_pressure, "Vehicle", "Earth" ) );

            dependentVariablesList.push_back( vehiclePanelInertialSurfaceNormals( "Vehicle" ) );
            dependentVariablesList.push_back( vehiclePanelBodyFixedSurfaceNormals( "Vehicle" ) );
            if( usePaneledVehicleForSun )
            {
                dependentVariablesList.push_back( perVehiclePanelRadiationPressureForce( "Vehicle", "Sun" ) );
            }
            dependentVariablesList.push_back( relativePositionDependentVariable( "Vehicle", "Sun" ) );
            dependentVariablesList.push_back( inertialToBodyFixedRotationMatrixVariable( "Vehicle" ) );
            if( usePaneledVehicleForEarth )
            {
                dependentVariablesList.push_back( perVehiclePanelRadiationPressureForce( "Vehicle", "Earth" ) );
            }
            if( usePaneledEarth )
            {
                dependentVariablesList.push_back( paneledRadiationSourcePerPanelIrradiance( "Vehicle", "Earth" ) );
                dependentVariablesList.push_back( paneledRadiationSourceGeometry( "Vehicle", "Earth" ) );
            }
            dependentVariablesList.push_back( relativePositionDependentVariable( "Vehicle", "Earth" ) );

            std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
                    std::make_shared< TranslationalStatePropagatorSettings< double > >(
                            centralBodies,
                            accelerationModelMap,
                            bodiesToIntegrate,
                            systemInitialState,
                            initialEphemerisTime,
                            integratorSettings,
                            std::make_shared< PropagationTimeTerminationSettings >( finalEphemerisTime ),
                            cowell,
                            dependentVariablesList );

            propagatorSettings->getPrintSettings( )->setPrintDependentVariableData( true );

            // Create simulation object and propagate dynamics.
            SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );

            std::map< double, Eigen::VectorXd > dependentVariableHistory = dynamicsSimulator.getDependentVariableHistory( );
            std::shared_ptr< SingleArcDependentVariablesInterface< double > > dependentVariablesInterface =
                    dynamicsSimulator.getSingleArcPropagationResults( )->getSingleArcDependentVariablesInterface( );
            std::pair< int, int > inertialPanelNormalIndices =
                    dependentVariablesInterface->getSingleDependentVariableIndices( vehiclePanelInertialSurfaceNormals( "Vehicle" ) );
            std::pair< int, int > bodyFixedPanelNormalIndices =
                    dependentVariablesInterface->getSingleDependentVariableIndices( vehiclePanelBodyFixedSurfaceNormals( "Vehicle" ) );
            std::pair< int, int > inertialToBodyFixedIndices = dependentVariablesInterface->getSingleDependentVariableIndices(
                    inertialToBodyFixedRotationMatrixVariable( "Vehicle" ) );
            std::pair< int, int > vehicleSunRelativePositionIndices =
                    dependentVariablesInterface->getSingleDependentVariableIndices( relativePositionDependentVariable( "Vehicle", "Sun" ) );

            for( auto it : dependentVariableHistory )
            {
                Eigen::VectorXd currentBodyFixedNormals =
                        it.second.segment( bodyFixedPanelNormalIndices.first, bodyFixedPanelNormalIndices.second );
                Eigen::VectorXd currentInertialNormals =
                        it.second.segment( inertialPanelNormalIndices.first, inertialPanelNormalIndices.second );

                BOOST_CHECK_EQUAL( currentBodyFixedNormals.rows( ), currentInertialNormals.rows( ) );
                BOOST_CHECK_EQUAL( currentBodyFixedNormals.rows( ), 8 * 3 );
                for( unsigned int i = 0; i < 6; i++ )
                {
                    Eigen::Vector3d currentNormal = currentBodyFixedNormals.segment( 3 * i, 3 );
                    Eigen::Vector3d expectedNormal;
                    switch( i )
                    {
                        case 0:
                            expectedNormal = Eigen::Vector3d::UnitX( );
                            break;
                        case 1:
                            expectedNormal = -Eigen::Vector3d::UnitX( );
                            break;
                        case 2:
                            expectedNormal = Eigen::Vector3d::UnitY( );
                            break;
                        case 3:
                            expectedNormal = -Eigen::Vector3d::UnitY( );
                            break;
                        case 4:
                            expectedNormal = Eigen::Vector3d::UnitZ( );
                            break;
                        case 5:
                            expectedNormal = -Eigen::Vector3d::UnitZ( );
                            break;
                    }
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL( std::fabs( expectedNormal( j ) - currentNormal( j ) ), 1.0E-15 );
                    }
                }

                Eigen::Matrix3d currentInertialToBodyFixedMatrix = getMatrixFromVectorRotationRepresentation(
                        it.second.segment( inertialToBodyFixedIndices.first, inertialToBodyFixedIndices.second ) );
                Eigen::VectorXd recomputedCurrentBodyFixedNormals = Eigen::VectorXd( currentInertialNormals.rows( ) );
                for( unsigned int i = 0; i < currentInertialNormals.rows( ) / 3; i++ )
                {
                    recomputedCurrentBodyFixedNormals.segment( 3 * i, 3 ) =
                            currentInertialToBodyFixedMatrix * currentInertialNormals.segment( 3 * i, 3 );
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL(
                                std::fabs( recomputedCurrentBodyFixedNormals( 3 * i + j ) - currentBodyFixedNormals( 3 * i + j ) ),
                                1.0E-14 );
                    }
                }

                Eigen::Vector3d directionFromSun =
                        it.second.segment( vehicleSunRelativePositionIndices.first, vehicleSunRelativePositionIndices.second )
                                .normalized( );
                for( unsigned int i = 6; i < 8; i++ )
                {
                    Eigen::Vector3d inertialSolarPanelNormal = currentInertialNormals.segment( 3 * i, 3 );
                    if( i == 6 )
                    {
                        inertialSolarPanelNormal *= -1.0;
                    }
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL( std::fabs( inertialSolarPanelNormal( j ) - directionFromSun( j ) ), 1.0E-14 );
                    }
                }

                if( usePaneledVehicleForSun )
                {
                    std::pair< int, int > perPanelSunForceIndices = dependentVariablesInterface->getSingleDependentVariableIndices(
                            perVehiclePanelRadiationPressureForce( "Vehicle", "Sun" ) );
                    Eigen::VectorXd perPanelSunForce = it.second.segment( perPanelSunForceIndices.first, perPanelSunForceIndices.second );
                    BOOST_CHECK_EQUAL( perPanelSunForce.rows( ), 8 * 3 );

                    Eigen::Vector3d totalSunForce = Eigen::Vector3d::Zero( );
                    for( unsigned int i = 0; i < 8; i++ )
                    {
                        Eigen::Vector3d currentPanelForce = perPanelSunForce.segment( 3 * i, 3 );
                        Eigen::Vector3d currentPanelForceNormalized = perPanelSunForce.segment( 3 * i, 3 ).normalized( );
                        Eigen::Vector3d inertialPanelForce = currentInertialToBodyFixedMatrix.transpose( ) * currentPanelForce;
                        Eigen::Vector3d inertialPanelForceNormalized =
                                currentInertialToBodyFixedMatrix.transpose( ) * currentPanelForceNormalized;

                        totalSunForce += inertialPanelForce;
                        if( currentPanelForce.norm( ) > 0.0 )
                        {
                            for( unsigned int j = 0; j < 3; j++ )
                            {
                                BOOST_CHECK_SMALL( std::fabs( inertialPanelForceNormalized( j ) - directionFromSun( j ) ), 1.0E-14 );
                            }
                        }
                    }
                    Eigen::Vector3d totalSunAcceleration = it.second.segment( 0, 3 );
                    Eigen::Vector3d recomputedSunAcceleration = totalSunForce / bodyMass;
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL( std::fabs( totalSunAcceleration( j ) - recomputedSunAcceleration( j ) ),
                                           ( 1.0E-14 * totalSunAcceleration.norm( ) ) );
                    }
                }

                if( usePaneledVehicleForEarth )
                {
                    std::pair< int, int > perPanelEarthForceIndices = dependentVariablesInterface->getSingleDependentVariableIndices(
                            perVehiclePanelRadiationPressureForce( "Vehicle", "Earth" ) );
                    Eigen::VectorXd perPanelEarthForce =
                            it.second.segment( perPanelEarthForceIndices.first, perPanelEarthForceIndices.second );
                    BOOST_CHECK_EQUAL( perPanelEarthForce.rows( ), 8 * 3 );

                    Eigen::Vector3d totalEarthForce = Eigen::Vector3d::Zero( );
                    for( unsigned int i = 0; i < 8; i++ )
                    {
                        Eigen::Vector3d currentPanelForce = perPanelEarthForce.segment( 3 * i, 3 );
                        Eigen::Vector3d inertialPanelForce = currentInertialToBodyFixedMatrix.transpose( ) * currentPanelForce;
                        //            Eigen::Vector3d inertialPanelForceNormalized = currentInertialToBodyFixedMatrix.transpose( ) *
                        //            currentPanelForceNormalized;

                        totalEarthForce += inertialPanelForce;
                    }

                    Eigen::Vector3d totalEarthAcceleration = it.second.segment( 3, 3 );
                    Eigen::Vector3d recomputedEarthAcceleration = totalEarthForce / bodyMass;
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL( std::fabs( totalEarthAcceleration( j ) - recomputedEarthAcceleration( j ) ),
                                           ( 1.0E-14 * totalEarthAcceleration.norm( ) ) );
                    }
                }
            }
            if( multiBodyTest == 0 )
            {
                singleBodyNumericalResults.push_back( dynamicsSimulator.getEquationsOfMotionNumericalSolution( ) );
                singleBodyDependentVariableResults.push_back( dynamicsSimulator.getDependentVariableHistory( ) );
            }
            else
            {
                auto dependentVariables = dynamicsSimulator.getDependentVariableHistory( );

                BOOST_CHECK_EQUAL( dependentVariables.size( ), singleBodyDependentVariableResults.at( test ).size( ) );
                for( auto it : singleBodyDependentVariableResults.at( test ) )
                {
                    BOOST_CHECK_EQUAL( dependentVariables.count( it.first ), 1 );
                    Eigen::VectorXd testVector1 = it.second;
                    Eigen::VectorXd testVector2 = dependentVariables.at( it.first );
                    BOOST_CHECK_EQUAL( testVector1.rows( ), testVector2.rows( ) );

                    //                    std::cout<<( testVector1 - testVector2 ).transpose( )<<std::endl;
                    for( unsigned int j = 0; j < testVector1.rows( ); j++ )
                    {
                        if( testVector1( j ) == 0.0 )
                        {
                            BOOST_CHECK_EQUAL( testVector2( j ), 0.0 );
                        }
                        else
                        {
                            BOOST_CHECK_CLOSE_FRACTION(
                                    testVector1( j ), testVector2( j ), std::numeric_limits< double >::epsilon( ) * 10.0 );
                        }
                    }
                }

                auto numericalResults = dynamicsSimulator.getEquationsOfMotionNumericalSolution( );

                BOOST_CHECK_EQUAL( numericalResults.size( ), singleBodyNumericalResults.at( test ).size( ) );
                for( auto it : singleBodyNumericalResults.at( test ) )
                {
                    Eigen::VectorXd testVector1 = it.second;
                    Eigen::VectorXd testVector2 = numericalResults.at( it.first );
                    //                    std::cout<<( testVector1  ).transpose( )<<std::endl;
                    //                    std::cout<<( testVector2  ).transpose( )<<std::endl<<std::endl;

                    if( multiBodyTest == 1 )
                    {
                        TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
                                testVector1, testVector2.segment( 0, 6 ), ( std::numeric_limits< double >::epsilon( ) * 10.0 ) );
                    }
                    else
                    {
                        TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
                                testVector1, testVector2.segment( 6, 6 ), ( std::numeric_limits< double >::epsilon( ) * 10.0 ) );
                    }
                }
            }
            //
            //    input_output::writeDataMapToTextFile(
            //        dynamicsSimulator.getDependentVariableHistory( ),
            //        "radiationPressureDependentVariables.dat",
            //        "/home/dominic/Downloads/",
            //        "",
            //        std::numeric_limits< double >::digits10,
            //        std::numeric_limits< double >::digits10,
            //        "," );
        }
    }
}

// Epoch, vehicle mass and radiation pressure coefficient of the Mars radiation pressure tests below
const double marsLemoineTestInitialTime = 1.0E7;
const double marsLemoineTestVehicleMass = 1000.0;
const double marsLemoineTestRadiationPressureCoefficient = 1.2;

//! Function to create the Sun, Mars (with the albedo and thermal emission models of Lemoine (1992), for solar longitude 69 deg, as
//! paneled radiation source) and a vehicle with a cannonball radiation pressure target
SystemOfBodies createMarsLemoineRadiationPressureBodies( const double vehicleArea )
{
    BodyListSettings bodySettings = getDefaultBodySettings( { "Sun", "Mars" }, "Mars", "J2000" );
    const double solarLongitude = unit_conversions::convertDegreesToRadians( 69.0 );
    bodySettings.at( "Mars" )->radiationSourceModelSettings = extendedRadiationSourceModelSettings(
            { albedoPanelRadiosityModelSettingsGeneric(
                      sphericalHarmonicsSurfacePropertyDistributionSettings(
                              SphericalHarmonicsSurfacePropertyDistributionModel::albedo_mars_lemoine1992, solarLongitude ),
                      "Sun" ),
              delayedThermalPanelRadiosityModelSettingsGeneric(
                      sphericalHarmonicsSurfacePropertyDistributionSettings(
                              SphericalHarmonicsSurfacePropertyDistributionModel::emissivity_mars_lemoine1992, solarLongitude ),
                      "Sun" ) },
            { 6, 12 } );

    bodySettings.addSettings( "Vehicle" );
    bodySettings.at( "Vehicle" )->rigidBodyPropertiesSettings = constantRigidBodyPropertiesSettings( marsLemoineTestVehicleMass );
    bodySettings.at( "Vehicle" )->radiationPressureTargetModelSettings =
            cannonballRadiationPressureTargetModelSettings( vehicleArea, marsLemoineTestRadiationPressureCoefficient );
    return createSystemOfBodies( bodySettings );
}

//! Function to create the settings for a 300 s propagation (10 s time step) of the vehicle in a circular orbit, starting 400 km above
//! the subsolar point (dayside: both albedo and thermal emission), with Mars point-mass gravity and (optionally) Mars radiation pressure
std::shared_ptr< TranslationalStatePropagatorSettings< double > > createMarsLemoineTestPropagatorSettings( const SystemOfBodies& bodies,
                                                                                                           const bool useRadiationPressure )
{
    SelectedAccelerationMap accelerationSettings;
    accelerationSettings[ "Vehicle" ][ "Mars" ].push_back( pointMassGravityAcceleration( ) );
    if( useRadiationPressure )
    {
        accelerationSettings[ "Vehicle" ][ "Mars" ].push_back( radiationPressureAcceleration( cannonball_target ) );
    }
    const AccelerationMap accelerationModels = createAccelerationModelsMap( bodies, accelerationSettings, { "Vehicle" }, { "Mars" } );

    const Eigen::Vector3d sunDirection =
            spice_interface::getBodyCartesianPositionAtEpoch( "Sun", "Mars", "J2000", "NONE", marsLemoineTestInitialTime ).normalized( );
    const double orbitRadius = bodies.at( "Mars" )->getShapeModel( )->getAverageRadius( ) + 400.0E3;
    Eigen::Vector6d initialState;
    initialState << orbitRadius * sunDirection,
            std::sqrt( bodies.at( "Mars" )->getGravitationalParameter( ) / orbitRadius ) *
            Eigen::Vector3d::UnitZ( ).cross( sunDirection ).normalized( );

    return std::make_shared< TranslationalStatePropagatorSettings< double > >(
            std::vector< std::string >{ "Mars" },
            accelerationModels,
            std::vector< std::string >{ "Vehicle" },
            initialState,
            marsLemoineTestInitialTime,
            rungeKutta4Settings< double >( 10.0 ),
            propagationTimeTerminationSettings( marsLemoineTestInitialTime + 300.0 ) );
}

//! Function to compute the state transition matrix of a propagation at a given time with central differences
Eigen::MatrixXd computeCentralDifferenceStateTransitionMatrix(
        const SystemOfBodies& bodies,
        const std::shared_ptr< TranslationalStatePropagatorSettings< double > >& propagatorSettings,
        const double positionPerturbation,
        const double velocityPerturbation,
        const double evaluationTime )
{
    const Eigen::VectorXd nominalInitialState = propagatorSettings->getInitialStates( );
    Eigen::MatrixXd stateTransition = Eigen::MatrixXd::Zero( 6, 6 );
    for( int i = 0; i < 6; i++ )
    {
        Eigen::VectorXd initialStatePerturbation = Eigen::VectorXd::Zero( 6 );
        initialStatePerturbation( i ) = ( i < 3 ) ? positionPerturbation : velocityPerturbation;

        propagatorSettings->resetInitialStates( nominalInitialState + initialStatePerturbation );
        SingleArcDynamicsSimulator<> upperturbedDynamics( bodies, propagatorSettings );
        propagatorSettings->resetInitialStates( nominalInitialState - initialStatePerturbation );
        SingleArcDynamicsSimulator<> downperturbedDynamics( bodies, propagatorSettings );

        stateTransition.col( i ) = ( upperturbedDynamics.getEquationsOfMotionNumericalSolution( ).at( evaluationTime ) -
                                     downperturbedDynamics.getEquationsOfMotionNumericalSolution( ).at( evaluationTime ) ) /
                ( 2.0 * initialStatePerturbation( i ) );
    }
    propagatorSettings->resetInitialStates( nominalInitialState );
    return stateTransition;
}

//! Function to compute the largest difference between two state transition matrices in each 3x3 block (position/velocity w.r.t. initial
//! position/velocity), relative to the largest entry of the same block of the reference state transition matrix minus identity
double getMaximumRelativeStateTransitionError( const Eigen::MatrixXd& stateTransition, const Eigen::MatrixXd& referenceStateTransition )
{
    const Eigen::MatrixXd stateTransitionError = stateTransition - referenceStateTransition;
    const Eigen::MatrixXd referenceMinusIdentity = referenceStateTransition - Eigen::MatrixXd::Identity( 6, 6 );
    double maximumRelativeError = 0.0;
    for( int row = 0; row < 6; row += 3 )
    {
        for( int column = 0; column < 6; column += 3 )
        {
            maximumRelativeError = std::max( maximumRelativeError,
                                             stateTransitionError.block( row, column, 3, 3 ).cwiseAbs( ).maxCoeff( ) /
                                                     referenceMinusIdentity.block( row, column, 3, 3 ).cwiseAbs( ).maxCoeff( ) );
        }
    }
    return maximumRelativeError;
}

//! Test state transition matrix along a 300 s arc in low Mars orbit, without and with the radiation pressure from the Mars albedo and
//! thermal emission models of Lemoine (1992), by comparison with central differences for a sweep of perturbation sizes. The vehicle area is exaggerated (1.0E6 m^2), so
//! that the radiation pressure contributes to the state transition matrix well above the error of the central differences.
BOOST_AUTO_TEST_CASE( testMarsLemoineRadiationPressureStateTransitionMatrix )
{
    spice_interface::loadStandardSpiceKernels( );

    // Scaling of the central-difference perturbations (1 m in position and 1 mm/s in velocity)
    const std::vector< double > perturbationScalings = { 1.0E-3, 1.0E-2, 1.0E-1, 1.0, 1.0E1, 1.0E2, 1.0E3 };

    std::vector< double > minimumRelativeErrors;
    for( unsigned int test = 0; test < 2; test++ )
    {
        SystemOfBodies bodies = createMarsLemoineRadiationPressureBodies( 1.0E6 );
        std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
                createMarsLemoineTestPropagatorSettings( bodies, test == 1 );

        // Propagate variational equations
        std::shared_ptr< estimatable_parameters::EstimatableParameterSet< double > > parametersToEstimate =
                createParametersToEstimate< double >(
                        getInitialStateParameterSettings< double >( propagatorSettings, bodies ), bodies, propagatorSettings );
        SingleArcVariationalEquationsSolver< double, double > variationalEquationsSolver(
                bodies, propagatorSettings, parametersToEstimate );
        const std::map< double, Eigen::MatrixXd > stateTransitionHistory =
                variationalEquationsSolver.getSingleArcVariationalPropagationResults( )->getStateTransitionSolution( );
        const double finalTime = stateTransitionHistory.rbegin( )->first;
        const Eigen::MatrixXd analyticalStateTransition = stateTransitionHistory.rbegin( )->second;

        // Compare with central differences for each perturbation size
        double minimumRelativeError = std::numeric_limits< double >::infinity( );
        for( const double perturbationScaling : perturbationScalings )
        {
            const double relativeError = getMaximumRelativeStateTransitionError(
                    computeCentralDifferenceStateTransitionMatrix(
                            bodies, propagatorSettings, perturbationScaling * 1.0, perturbationScaling * 1.0E-3, finalTime ),
                    analyticalStateTransition );
            std::cout << "Mars radiation pressure: " << test << ", perturbation scaling: " << perturbationScaling
                      << ", maximum relative error: " << relativeError << std::endl;
            minimumRelativeError = std::min( minimumRelativeError, relativeError );
        }
        minimumRelativeErrors.push_back( minimumRelativeError );
    }

    // Check that the state transition matrix is correct without radiation pressure (best agreement 1.1E-9), and not seriously degraded by
    // adding it (best agreement 1.1E-7, limited by round-off in the outer ring boundary of the dynamic paneling, while the radiation
    // pressure changes the state transition matrix by 3.4E-4)
    BOOST_CHECK_SMALL( minimumRelativeErrors.at( 0 ), 1.0E-8 );
    BOOST_CHECK_SMALL( minimumRelativeErrors.at( 1 ), 1.0E-6 );
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
