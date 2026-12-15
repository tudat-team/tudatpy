/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#define BOOST_TEST_MAIN

#include <limits>
#include <string>

#include <boost/test/included/unit_test.hpp>

#include "tudat/astro/basic_astro/unitConversions.h"
#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/basic_astro/orbitalElementConversions.h"
#include "tudat/astro/reference_frames/referenceFrameTransformations.h"
#include "tudat/simulation/propagation_setup/singleArcDynamicsSimulator.h"
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/math/integrators/createNumericalIntegrator.h"

namespace tudat
{
namespace unit_tests
{

using namespace tudat;
using namespace simulation_setup;
using namespace propagators;
using namespace numerical_integrators;
using namespace orbital_element_conversions;
using namespace basic_astrodynamics;
using namespace unit_conversions;

BOOST_AUTO_TEST_SUITE( test_marsden_acceleration )

//! Test if the Marsden acceleration is computed correctly during a propagation around the Sun.
BOOST_AUTO_TEST_CASE( testMarsdenAccelerationInPropagation )
{
    const double sunGravitationalParameter = 1.32712440018E20;

    // Marsden model settings (non-default g(r) parameters)
    const Eigen::Vector3d coefficients( 2.0E-7, -5.0E-8, 1.0E-8 );
    const double normalizationConstant = 0.12;
    const double scaleDistance = 2.5;
    const double exponentM = 2.0;
    const double exponentN = 5.0;
    const double exponentK = 4.5;

    // Test without and with time offset
    for( const double timeOffset : { 0.0, 30.0 * physical_constants::JULIAN_DAY } )
    {
        // Create Sun (at origin, point mass only) and small body
        BodyListSettings bodySettings = BodyListSettings( "SSB", "ECLIPJ2000" );
        bodySettings.addSettings( "Sun" );
        bodySettings.at( "Sun" )->ephemerisSettings =
                std::make_shared< ConstantEphemerisSettings >( Eigen::Vector6d::Zero( ), "SSB", "ECLIPJ2000" );
        bodySettings.at( "Sun" )->gravityFieldSettings = centralGravitySettings( sunGravitationalParameter );
        SystemOfBodies bodies = createSystemOfBodies( bodySettings );
        bodies.createEmptyBody( "Asteroid" );

        // Define accelerations: Sun point mass and Marsden acceleration
        SelectedAccelerationMap accelerationMap;
        accelerationMap[ "Asteroid" ][ "Sun" ].push_back( pointMassGravityAcceleration( ) );
        accelerationMap[ "Asteroid" ][ "Sun" ].push_back( marsdenAcceleration( coefficients( 0 ),
                                                                               coefficients( 1 ),
                                                                               coefficients( 2 ),
                                                                               normalizationConstant,
                                                                               scaleDistance,
                                                                               exponentM,
                                                                               exponentN,
                                                                               exponentK,
                                                                               timeOffset ) );
        std::vector< std::string > bodiesToPropagate = { "Asteroid" };
        std::vector< std::string > centralBodies = { "Sun" };
        AccelerationMap accelerationModelMap = createAccelerationModelsMap( bodies, accelerationMap, bodiesToPropagate, centralBodies );

        // Moderately elliptical, inclined orbit (perihelion 1.75 au, aphelion 3.25 au)
        Eigen::Vector6d initialKeplerianElements;
        initialKeplerianElements( semiMajorAxisIndex ) = 2.5 * physical_constants::ASTRONOMICAL_UNIT;
        initialKeplerianElements( eccentricityIndex ) = 0.3;
        initialKeplerianElements( inclinationIndex ) = convertDegreesToRadians( 12.0 );
        initialKeplerianElements( argumentOfPeriapsisIndex ) = convertDegreesToRadians( 75.0 );
        initialKeplerianElements( longitudeOfAscendingNodeIndex ) = convertDegreesToRadians( 140.0 );
        initialKeplerianElements( trueAnomalyIndex ) = convertDegreesToRadians( 30.0 );
        Eigen::VectorXd initialState = convertKeplerianToCartesianElements( initialKeplerianElements, sunGravitationalParameter );

        // Propagate for one orbital period, saving the total acceleration
        const double orbitalPeriod = 2.0 * mathematical_constants::PI *
                std::sqrt( std::pow( initialKeplerianElements( semiMajorAxisIndex ), 3 ) / sunGravitationalParameter );
        std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariables = { totalAccelerationDependentVariable(
                "Asteroid" ) };
        std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
                std::make_shared< TranslationalStatePropagatorSettings< double > >(
                        centralBodies,
                        accelerationModelMap,
                        bodiesToPropagate,
                        initialState,
                        0.0,
                        rungeKuttaFixedStepSettings< double >( physical_constants::JULIAN_DAY, rungeKutta4Classic ),
                        std::make_shared< PropagationTimeTerminationSettings >( orbitalPeriod ),
                        cowell,
                        dependentVariables );

        SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );
        std::map< double, Eigen::VectorXd > stateHistory = dynamicsSimulator.getEquationsOfMotionNumericalSolution( );
        std::map< double, Eigen::VectorXd > dependentVariableHistory = dynamicsSimulator.getDependentVariableHistory( );

        for( auto stateIterator : stateHistory )
        {
            const Eigen::Vector6d currentState = stateIterator.second;
            const Eigen::Vector3d position = currentState.segment( 0, 3 );
            const Eigen::Vector3d velocity = currentState.segment( 3, 3 );

            // Remove the (manually computed) Sun point-mass acceleration from the total acceleration
            const Eigen::Vector3d pointMassAcceleration = -sunGravitationalParameter * position / std::pow( position.norm( ), 3 );
            const Eigen::Vector3d marsdenAccelerationInInertialFrame =
                    dependentVariableHistory.at( stateIterator.first ).segment( 0, 3 ) - pointMassAcceleration;

            // Rotate remainder to the RSW frame in which A1, A2, A3 are defined
            const Eigen::Vector3d marsdenAccelerationInRswFrame =
                    reference_frames::getInertialToRswSatelliteCenteredFrameRotationMatrix( currentState ) *
                    marsdenAccelerationInInertialFrame;

            // Manually compute g(r), with r the distance at t - timeOffset from a linear motion law
            const double scaledDistance =
                    ( position - velocity * timeOffset ).norm( ) / physical_constants::ASTRONOMICAL_UNIT / scaleDistance;
            const double gFunction = normalizationConstant * std::pow( scaledDistance, -exponentM ) *
                    std::pow( 1.0 + std::pow( scaledDistance, exponentN ), -exponentK );
            const Eigen::Vector3d expectedAccelerationInRswFrame = coefficients * gFunction;

            // Check RSW acceleration against [A1, A2, A3] * g(r)
            BOOST_CHECK_SMALL( ( marsdenAccelerationInRswFrame - expectedAccelerationInRswFrame ).norm( ),
                               1.0E-6 * expectedAccelerationInRswFrame.norm( ) );
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
