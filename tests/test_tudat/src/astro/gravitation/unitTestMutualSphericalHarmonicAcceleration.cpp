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

#include <string>
#include <thread>

#include <boost/random/uniform_01.hpp>
#include <boost/test/included/unit_test.hpp>

#include "tudat/astro/basic_astro/orbitalElementConversions.h"
#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/basics/testMacros.h"

#include "tudat/astro/gravitation/thirdBodyPerturbation.h"
#include "tudat/astro/gravitation/mutualSphericalHarmonicGravityModel.h"
#include "tudat/interface/spice/spiceInterface.h"
#include "tudat/io/basicInputOutput.h"
#include "tudat/math/integrators/createNumericalIntegrator.h"
#include "tudat/simulation/propagation_setup/createAccelerationModels.h"
#include "tudat/simulation/propagation_setup/singleArcDynamicsSimulator.h"
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/environment_setup/createGravityField.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"

namespace tudat
{

namespace unit_tests
{

using namespace tudat::spice_interface;
using namespace tudat::simulation_setup;
using namespace tudat::gravitation;
using namespace tudat::basic_astrodynamics;
using namespace tudat::simulation_setup;

//! Generate (dummy_ spherical harmonic coefficients.
std::pair< Eigen::MatrixXd, Eigen::MatrixXd > generateCosineSineCoefficients( const int maximumDegree,
                                                                              const int maximumOrder,
                                                                              const int bodyIndex )
{
    Eigen::MatrixXd cosineCoefficients = Eigen::MatrixXd::Zero( maximumDegree + 1, maximumOrder + 1 );
    Eigen::MatrixXd sineCoefficients = Eigen::MatrixXd::Zero( maximumDegree + 1, maximumOrder + 1 );

    cosineCoefficients( 0, 0 ) = 1.0;

    basic_mathematics::GlobalRandomNumberGeneratorType randomNumberGenerator( static_cast< unsigned int >( bodyIndex ) );
    boost::uniform_01< basic_mathematics::GlobalRandomNumberGeneratorType > distribution( randomNumberGenerator );

    for( int i = 1; i < maximumDegree + 1; i++ )
    {
        for( int j = 0; ( j < maximumOrder + 1 ) && ( j <= i ); j++ )
        {
            cosineCoefficients( i, j ) = ( ( distribution( ) > 0.5 ) ? ( 1.0 ) : ( -1.0 ) ) * distribution( ) * 1.0E-2;
            if( j > 0 )
            {
                sineCoefficients( i, j ) = ( ( distribution( ) > 0.5 ) ? ( 1.0 ) : ( -1.0 ) ) * distribution( ) * 1.0E-2;
            }
        }
    }

    return std::make_pair( cosineCoefficients, sineCoefficients );
}

//! Generate gravity field object (with severely exagerated magnitude).
std::shared_ptr< tudat::simulation_setup::GravityFieldSettings > getDummyJovianSystemGravityField( const std::string& bodyName )
{
    std::shared_ptr< GravityFieldSettings > gravityFieldSettings;

    std::vector< double > randomNumberSettings;
    randomNumberSettings.push_back( 0.0 );
    randomNumberSettings.push_back( 1.0E-4 );

    std::pair< Eigen::MatrixXd, Eigen::MatrixXd > coefficients;

    if( bodyName == "Jupiter" )
    {
        coefficients = generateCosineSineCoefficients( 10, 10, 0 );

        gravityFieldSettings = std::make_shared< SphericalHarmonicsGravityFieldSettings >( getBodyGravitationalParameter( "Jupiter" ),
                                                                                           getAverageRadius( "Jupiter" ),
                                                                                           coefficients.first,
                                                                                           coefficients.second,
                                                                                           "IAU_Jupiter" );
    }
    else if( bodyName == "Io" )
    {
        coefficients = generateCosineSineCoefficients( 10, 10, 1 );

        gravityFieldSettings = std::make_shared< SphericalHarmonicsGravityFieldSettings >(
                5.959916033410404E012, 200.0 * getAverageRadius( "Io" ), coefficients.first, coefficients.second, "IAU_Io" );
    }
    else if( bodyName == "Europa" )
    {
        coefficients = generateCosineSineCoefficients( 10, 10, 2 );

        gravityFieldSettings = std::make_shared< SphericalHarmonicsGravityFieldSettings >(
                3.202738774922892E12, 200.0 * getAverageRadius( "Europa" ), coefficients.first, coefficients.second, "IAU_Europa" );
    }

    return gravityFieldSettings;
}

BOOST_AUTO_TEST_SUITE( test_mutual_spherical_harmonic_gravity )

//! Test mutual spherical harmonic acceleration against manually combined spherical harmonic accelerations.
//! Note that the size of the Galilean moons, as well as the magnitude of the spherical harmonic coefficients has
//! been exaggerated to perform a more robust test (i.e ensure that typical errors in implementation are well above
//! numerical errors).
BOOST_AUTO_TEST_CASE( testMutualSphericalHarmonicGravity )
{
    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Create list of bodies to create.
    std::vector< std::string > bodyNames;
    bodyNames.push_back( "Jupiter" );
    bodyNames.push_back( "Io" );
    bodyNames.push_back( "Europa" );
    bodyNames.push_back( "Sun" );

    // Specify initial time
    double initialTime = 1.0E7;
    double finalTime = 1.2E7;

    // Get body settings.
    BodyListSettings bodySettings = getDefaultBodySettings( bodyNames, initialTime, finalTime );
    bodySettings.at( "Jupiter" )->gravityFieldSettings = getDummyJovianSystemGravityField( "Jupiter" );
    bodySettings.at( "Io" )->gravityFieldSettings = getDummyJovianSystemGravityField( "Io" );
    bodySettings.at( "Europa" )->gravityFieldSettings = getDummyJovianSystemGravityField( "Europa" );

    bodySettings.at( "Jupiter" )->ephemerisSettings =
            std::make_shared< KeplerEphemerisSettings >( ( Eigen::Vector6d( ) << 778.57E9, 0.0489, 1.3 / 60.0, 0.0, 0.0, 0.0 ).finished( ),
                                                         0.0,
                                                         getBodyGravitationalParameter( "Sun" ),
                                                         "Sun",
                                                         "ECLIPJ2000" );
    bodySettings.at( "Io" )->ephemerisSettings =
            std::make_shared< KeplerEphemerisSettings >( ( Eigen::Vector6d( ) << 421.8E6, 0.004, 0.04 / 60.0, 0.0, 0.0, 0.0 ).finished( ),
                                                         0.0,
                                                         getBodyGravitationalParameter( "Jupiter" ),
                                                         "Sun",
                                                         "ECLIPJ2000" );
    bodySettings.at( "Europa" )->ephemerisSettings =
            std::make_shared< KeplerEphemerisSettings >( ( Eigen::Vector6d( ) << 671.1E6, 0.009, 0.47 / 60.0, 0.0, 0.0, 0.0 ).finished( ),
                                                         0.0,
                                                         getBodyGravitationalParameter( "Jupiter" ),
                                                         "Sun",
                                                         "ECLIPJ2000" );

    // Create bodies needed in simulation
    SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    // Set current state and rotation of bodies.
    double currentTime = 1.1E7;
    bodies.at( "Jupiter" )->setCurrentRotationToLocalFrameFromEphemeris( currentTime );
    bodies.at( "Jupiter" )->setStateFromEphemeris( currentTime );
    bodies.at( "Io" )->setCurrentRotationToLocalFrameFromEphemeris( currentTime );
    bodies.at( "Io" )->setStateFromEphemeris( currentTime );
    bodies.at( "Europa" )->setCurrentRotationToLocalFrameFromEphemeris( currentTime );
    bodies.at( "Europa" )->setStateFromEphemeris( currentTime );

    // Retrieve gravity fields.
    std::shared_ptr< SphericalHarmonicsGravityField > jupiterGravityField =
            std::dynamic_pointer_cast< SphericalHarmonicsGravityField >( ( bodies.at( "Jupiter" ) )->getGravityFieldModel( ) );
    std::shared_ptr< SphericalHarmonicsGravityField > ioGravityField =
            std::dynamic_pointer_cast< SphericalHarmonicsGravityField >( ( bodies.at( "Io" ) )->getGravityFieldModel( ) );
    std::shared_ptr< SphericalHarmonicsGravityField > europaGravityField =
            std::dynamic_pointer_cast< SphericalHarmonicsGravityField >( ( bodies.at( "Europa" ) )->getGravityFieldModel( ) );

    // Create central gravity acceleration (mu = Io + Jupiter)
    std::shared_ptr< AccelerationSettings > centralGravitySettings = std::make_shared< AccelerationSettings >( point_mass_gravity );
    std::shared_ptr< CentralGravitationalAccelerationModel3d > centralGravity =
            std::dynamic_pointer_cast< CentralGravitationalAccelerationModel3d >( createAccelerationModel( bodies.at( "Io" ),
                                                                                                           bodies.at( "Jupiter" ),
                                                                                                           centralGravitySettings,
                                                                                                           "Io",
                                                                                                           "Jupiter",
                                                                                                           bodies.at( "Jupiter" ),
                                                                                                           "Jupiter" ) );

    // Calculate central gravity acceleration.
    centralGravity->updateMembers( );
    Eigen::Vector3d centralGravityAcceleration = centralGravity->getAcceleration( );

    // Create spherical harmonic gravity of Jupiter on Io, Jupiter-fixed (mu = Io + Jupiter)
    std::shared_ptr< AccelerationSettings > sphericalHarmonicGravityOnIoFromJupiterSettings =
            std::make_shared< SphericalHarmonicAccelerationSettings >( 7, 7 );
    std::shared_ptr< SphericalHarmonicsGravitationalAccelerationModel > sphericalHarmonicGravityOnIoFromJupiter =
            std::dynamic_pointer_cast< SphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Io" ),
                                             bodies.at( "Jupiter" ),
                                             sphericalHarmonicGravityOnIoFromJupiterSettings,
                                             "Io",
                                             "Jupiter",
                                             bodies.at( "Jupiter" ),
                                             "Jupiter" ) );

    // Calculate spherical harmonic gravity of Jupiter on Io.
    sphericalHarmonicGravityOnIoFromJupiter->updateMembers( );
    Eigen::Vector3d sphericalHarmonicGravityOnIoFromJupiterAcceleration = sphericalHarmonicGravityOnIoFromJupiter->getAcceleration( );

    // Create spherical harmonic gravity of Io on Jupiter, Io-fixed (mu = Io + Jupiter)
    std::shared_ptr< AccelerationSettings > sphericalHarmonicGravityOnJupiterFromIoSettings =
            std::make_shared< SphericalHarmonicAccelerationSettings >( 2, 2 );
    std::shared_ptr< SphericalHarmonicsGravitationalAccelerationModel > sphericalHarmonicGravityOnJupiterFromIo =
            std::dynamic_pointer_cast< SphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Jupiter" ),
                                             bodies.at( "Io" ),
                                             sphericalHarmonicGravityOnJupiterFromIoSettings,
                                             "Jupiter",
                                             "Io",
                                             bodies.at( "Io" ),
                                             "Io" ) );

    // Calculate spherical harmonic gravity of Io on Jupiter.
    sphericalHarmonicGravityOnJupiterFromIo->updateMembers( );
    Eigen::Vector3d sphericalHarmonicGravityOnJupiterFromIoAcceleration = sphericalHarmonicGravityOnJupiterFromIo->getAcceleration( );

    // Create mutual spherical harmonic gravity between Io and Jupiter on Io, Jupiter fixed (mu = Io + Jupiter)
    std::shared_ptr< AccelerationSettings > mutualDirectJupiterIoShGravitySettings =
            std::make_shared< MutualSphericalHarmonicAccelerationSettings >( 7, 7, 2, 2 );
    std::shared_ptr< MutualSphericalHarmonicsGravitationalAccelerationModel > mutualDirectJupiterIoShGravity =
            std::dynamic_pointer_cast< MutualSphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Io" ),
                                             bodies.at( "Jupiter" ),
                                             mutualDirectJupiterIoShGravitySettings,
                                             "Io",
                                             "Jupiter",
                                             bodies.at( "Jupiter" ),
                                             "Jupiter" ) );

    // Calculate mutual spherical harmonic gravity between Io and Jupiter on Io.
    mutualDirectJupiterIoShGravity->updateMembers( );
    Eigen::Vector3d mutualDirectJupiterIoShGravityAcceleration = mutualDirectJupiterIoShGravity->getAcceleration( );

    // Calculate expected mutual spherical harmonic gravity from sub-accelerations.
    Eigen::Vector3d expectedAcceleration = -centralGravityAcceleration + sphericalHarmonicGravityOnIoFromJupiterAcceleration -
            sphericalHarmonicGravityOnJupiterFromIoAcceleration;

    // Test against directly calculated mutual spherical harmonic gravity.
    for( unsigned int i = 0; i < 3; i++ )
    {
        BOOST_CHECK_SMALL( std::fabs( expectedAcceleration( i ) - mutualDirectJupiterIoShGravityAcceleration( i ) ),
                           15.0 * std::numeric_limits< double >::epsilon( ) * expectedAcceleration.norm( ) );
    }

    // Create mutual spherical harmonic gravity between Io and Jupiter on Jupiter, Io fixed (mu = Io + Jupiter)
    std::shared_ptr< AccelerationSettings > mutualDirectJupiterIoShGravitySettings2 =
            std::make_shared< MutualSphericalHarmonicAccelerationSettings >( 2, 2, 7, 7 );
    std::shared_ptr< MutualSphericalHarmonicsGravitationalAccelerationModel > mutualDirectJupiterIoShGravity2 =
            std::dynamic_pointer_cast< MutualSphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Jupiter" ),
                                             bodies.at( "Io" ),
                                             mutualDirectJupiterIoShGravitySettings2,
                                             "Jupiter",
                                             "Io",
                                             bodies.at( "Io" ),
                                             "Io" ) );

    // Calculate mutual spherical harmonic gravity between Io and Jupiter on Jupiter.
    mutualDirectJupiterIoShGravity2->updateMembers( );
    Eigen::Vector3d mutualDirectJupiterIoShGravityAcceleration2 = mutualDirectJupiterIoShGravity2->getAcceleration( );

    expectedAcceleration = centralGravityAcceleration - sphericalHarmonicGravityOnIoFromJupiterAcceleration +
            sphericalHarmonicGravityOnJupiterFromIoAcceleration;

    // Test against directly calculated mutual spherical harmonic gravity.
    for( unsigned int i = 0; i < 3; i++ )
    {
        BOOST_CHECK_SMALL( std::fabs( expectedAcceleration( i ) - mutualDirectJupiterIoShGravityAcceleration2( i ) ),
                           15.0 * std::numeric_limits< double >::epsilon( ) * expectedAcceleration.norm( ) );
    }

    // Test against directly calculated mutual spherical harmonic gravity.
    for( unsigned int i = 0; i < 3; i++ )
    {
        BOOST_CHECK_SMALL( std::fabs( mutualDirectJupiterIoShGravityAcceleration( i ) + mutualDirectJupiterIoShGravityAcceleration2( i ) ),
                           15.0 * std::numeric_limits< double >::epsilon( ) * mutualDirectJupiterIoShGravityAcceleration.norm( ) );
    }

    // Create 3rd body mutual spherical harmonics between Io and Europa on Europa, Jupiter fixed (mu = Io)
    std::shared_ptr< AccelerationSettings > mutualThirdBodyIoOnEuropaShGravitySettings =
            std::make_shared< MutualSphericalHarmonicAccelerationSettings >( 2, 2, 4, 4, 7, 7 );
    std::shared_ptr< ThirdBodyMutualSphericalHarmonicsGravitationalAccelerationModel > mutualThirdBodyIoOnEuropaShGravity =
            std::dynamic_pointer_cast< ThirdBodyMutualSphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Europa" ),
                                             bodies.at( "Io" ),
                                             mutualThirdBodyIoOnEuropaShGravitySettings,
                                             "Europa",
                                             "Io",
                                             bodies.at( "Jupiter" ),
                                             "Jupiter" ) );

    // Calculate 3rd body mutual spherical harmonics between Io and Europa on Europa.
    mutualThirdBodyIoOnEuropaShGravity->updateMembers( );
    Eigen::Vector3d mutualThirdBodyIoOnEuropaShGravityAcceleration = mutualThirdBodyIoOnEuropaShGravity->getAcceleration( );

    // Create mutual spherical harmonics between Io and Europa on Europa, Io fixed (mu = Io + Europa)
    std::shared_ptr< MutualSphericalHarmonicsGravitationalAccelerationModel > mutualDirectIoOnEuropaShGravity =
            std::dynamic_pointer_cast< MutualSphericalHarmonicsGravitationalAccelerationModel >(
                    createAccelerationModel( bodies.at( "Europa" ),
                                             bodies.at( "Io" ),
                                             mutualThirdBodyIoOnEuropaShGravitySettings,
                                             "Europa",
                                             "Io",
                                             bodies.at( "Io" ),
                                             "Io" ) );
    mutualDirectIoOnEuropaShGravity->updateMembers( );
    Eigen::Vector3d mutualDirectIoOnEuropaShGravityAcceleration = mutualDirectIoOnEuropaShGravity->getAcceleration( );

    // Get sub accelerations from 3rd body acceleration.
    Eigen::Vector3d directAccelerationFromThirdBodyModel =
            mutualThirdBodyIoOnEuropaShGravity->getAccelerationModelForBodyUndergoingAcceleration( )->getAcceleration( );
    Eigen::Vector3d centralBodyAccelerationFromThirdBodyModel =
            mutualThirdBodyIoOnEuropaShGravity->getAccelerationModelForCentralBody( )->getAcceleration( );

    for( unsigned int i = 0; i < 3; i++ )
    {
        BOOST_CHECK_SMALL( ( directAccelerationFromThirdBodyModel( i ) -
                             ( ioGravityField->getGravitationalParameter( ) /
                               ( ioGravityField->getGravitationalParameter( ) + europaGravityField->getGravitationalParameter( ) ) *
                               mutualDirectIoOnEuropaShGravityAcceleration( i ) ) ),
                           ( 12.0 * std::numeric_limits< double >::epsilon( ) * directAccelerationFromThirdBodyModel.norm( ) ) );

        BOOST_CHECK_SMALL( centralBodyAccelerationFromThirdBodyModel( i ) -
                                   ( ioGravityField->getGravitationalParameter( ) /
                                     ( ioGravityField->getGravitationalParameter( ) + jupiterGravityField->getGravitationalParameter( ) ) *
                                     mutualDirectJupiterIoShGravityAcceleration2( i ) ),
                           ( 12.0 * std::numeric_limits< double >::epsilon( ) * centralBodyAccelerationFromThirdBodyModel.norm( ) ) );

        BOOST_CHECK_SMALL( mutualThirdBodyIoOnEuropaShGravityAcceleration( i ) -
                                   ( directAccelerationFromThirdBodyModel( i ) - centralBodyAccelerationFromThirdBodyModel( i ) ),
                           ( std::numeric_limits< double >::epsilon( ) * mutualThirdBodyIoOnEuropaShGravityAcceleration.norm( ) ) );
    }
}

//! Test third-body mutual spherical harmonic acceleration of the Moon on a spacecraft without gravity field and rotation model
//! (Earth as central body), during a propagation, against manually combined spherical harmonic accelerations. The spacecraft is
//! a point mass in this model, which includes the coupling of the Earth's field with the Moon's mass (indirect oblateness). The
//! degree 2 gravity fields of the Earth and Moon are exaggerated to perform a more robust test.
BOOST_AUTO_TEST_CASE( testMutualSphericalHarmonicGravityOnBodyWithoutGravityField )
{
    using namespace tudat::propagators;
    using namespace tudat::numerical_integrators;

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Create bodies, with exaggerated degree 2 gravity fields for the Earth and Moon
    BodyListSettings bodySettings = getDefaultBodySettings( { "Earth", "Moon" }, "Earth", "ECLIPJ2000" );
    std::vector< std::string > bodiesWithGravityField = { "Earth", "Moon" };
    for( unsigned int i = 0; i < bodiesWithGravityField.size( ); i++ )
    {
        std::string bodyName = bodiesWithGravityField.at( i );
        std::pair< Eigen::MatrixXd, Eigen::MatrixXd > coefficients = generateCosineSineCoefficients( 2, 2, i );
        bodySettings.at( bodyName )->gravityFieldSettings = std::make_shared< SphericalHarmonicsGravityFieldSettings >(
                getBodyGravitationalParameter( bodyName ),
                10.0 * getAverageRadius( bodyName ),
                coefficients.first,
                coefficients.second,
                bodySettings.at( bodyName )->rotationModelSettings->getTargetFrame( ) );
    }
    bodySettings.addSettings( "Spacecraft" );
    SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    // Create accelerations on spacecraft
    SelectedAccelerationMap accelerationSettings;
    accelerationSettings[ "Spacecraft" ][ "Earth" ].push_back( pointMassGravityAcceleration( ) );
    accelerationSettings[ "Spacecraft" ][ "Moon" ].push_back( mutualSphericalHarmonicAcceleration( 2, 2, 0, 0, 2, 2 ) );
    std::vector< std::string > bodiesToPropagate = { "Spacecraft" };
    std::vector< std::string > centralBodies = { "Earth" };
    AccelerationMap accelerationModels = createAccelerationModelsMap( bodies, accelerationSettings, bodiesToPropagate, centralBodies );

    // Propagate spacecraft for a few time steps, saving the mutual spherical harmonic acceleration
    double initialTime = 1.0E7;
    Eigen::Vector6d initialState = orbital_element_conversions::convertKeplerianToCartesianElements(
            ( Eigen::Vector6d( ) << 1.0E8, 0.1, 0.5, 1.0, 2.0, 3.0 ).finished( ), getBodyGravitationalParameter( "Earth" ) );
    std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariables = { singleAccelerationDependentVariable(
            mutual_spherical_harmonic_gravity, "Spacecraft", "Moon" ) };
    std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
            std::make_shared< TranslationalStatePropagatorSettings< double > >(
                    centralBodies,
                    accelerationModels,
                    bodiesToPropagate,
                    initialState,
                    initialTime,
                    std::make_shared< IntegratorSettings<> >( rungeKutta4, 600.0 ),
                    std::make_shared< PropagationTimeTerminationSettings >( initialTime + 10.0 * 600.0 ),
                    cowell,
                    dependentVariables );
    SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );
    std::map< double, Eigen::VectorXd > stateHistory = dynamicsSimulator.getEquationsOfMotionNumericalSolution( );
    std::map< double, Eigen::VectorXd > dependentVariableHistory = dynamicsSimulator.getDependentVariableHistory( );

    // Create spherical harmonic accelerations of the Moon on the spacecraft and Earth, and spherical harmonic and point mass
    // accelerations of the Earth on the Moon
    std::shared_ptr< AccelerationSettings > sphericalHarmonicSettings = std::make_shared< SphericalHarmonicAccelerationSettings >( 2, 2 );
    std::shared_ptr< AccelerationModel3d > sphericalHarmonicGravityOnSpacecraftFromMoon =
            createAccelerationModel( bodies.at( "Spacecraft" ), bodies.at( "Moon" ), sphericalHarmonicSettings, "Spacecraft", "Moon" );
    std::shared_ptr< AccelerationModel3d > sphericalHarmonicGravityOnEarthFromMoon =
            createAccelerationModel( bodies.at( "Earth" ), bodies.at( "Moon" ), sphericalHarmonicSettings, "Earth", "Moon" );
    std::shared_ptr< AccelerationModel3d > sphericalHarmonicGravityOnMoonFromEarth =
            createAccelerationModel( bodies.at( "Moon" ), bodies.at( "Earth" ), sphericalHarmonicSettings, "Moon", "Earth" );
    std::shared_ptr< AccelerationModel3d > pointMassGravityOnMoonFromEarth =
            createAccelerationModel( bodies.at( "Moon" ), bodies.at( "Earth" ), pointMassGravityAcceleration( ), "Moon", "Earth" );
    double massRatio = getBodyGravitationalParameter( "Moon" ) / getBodyGravitationalParameter( "Earth" );

    BOOST_CHECK_EQUAL( dependentVariableHistory.size( ), 11 );
    for( auto it : dependentVariableHistory )
    {
        // Set environment at current time
        double currentTime = it.first;
        bodies.at( "Earth" )->setStateFromEphemeris( currentTime );
        bodies.at( "Moon" )->setStateFromEphemeris( currentTime );
        bodies.at( "Earth" )->setCurrentRotationToLocalFrameFromEphemeris( currentTime );
        bodies.at( "Moon" )->setCurrentRotationToLocalFrameFromEphemeris( currentTime );
        bodies.at( "Spacecraft" )->setState( stateHistory.at( currentTime ) + bodies.at( "Earth" )->getState( ) );

        sphericalHarmonicGravityOnSpacecraftFromMoon->updateMembers( currentTime );
        sphericalHarmonicGravityOnEarthFromMoon->updateMembers( currentTime );
        sphericalHarmonicGravityOnMoonFromEarth->updateMembers( currentTime );
        pointMassGravityOnMoonFromEarth->updateMembers( currentTime );

        // Acceleration of the spacecraft due to the Moon's field, minus that of the Earth due to the Moon's field and due to the
        // coupling of the Earth's field with the Moon's mass
        Eigen::Vector3d expectedAcceleration = sphericalHarmonicGravityOnSpacecraftFromMoon->getAcceleration( ) -
                sphericalHarmonicGravityOnEarthFromMoon->getAcceleration( ) +
                massRatio *
                        ( sphericalHarmonicGravityOnMoonFromEarth->getAcceleration( ) -
                          pointMassGravityOnMoonFromEarth->getAcceleration( ) );
        for( unsigned int i = 0; i < 3; i++ )
        {
            BOOST_CHECK_SMALL( it.second( i ) - expectedAcceleration( i ), 1.0E-13 * expectedAcceleration.norm( ) );
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
