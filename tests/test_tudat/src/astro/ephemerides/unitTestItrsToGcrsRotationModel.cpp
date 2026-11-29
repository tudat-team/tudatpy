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

#include <boost/test/included/unit_test.hpp>

#include "tudat/basics/testMacros.h"

#include "tudat/astro/ephemerides/itrsToGcrsRotationModel.h"
#include "tudat/astro/earth_orientation/sofaEarthOrientationCookbookExamples.h"
#include "tudat/interface/sofa/earthOrientation.h"
#include "tudat/interface/spice/spiceInterface.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/environment_setup/createRotationModel.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"

namespace tudat
{
namespace unit_tests
{

using namespace ephemerides;
using namespace earth_orientation;
using namespace basic_astrodynamics;
using namespace simulation_setup;

BOOST_AUTO_TEST_SUITE( test_itrs_to_gcrs_rotation )

//! Test ITRS <-> GCRS rotation by compariong against Spice
BOOST_AUTO_TEST_CASE( test_ItrsToGcrsRotationAgainstSpice )
{
    spice_interface::loadSpiceKernelInTudat( paths::getSpiceKernelPath( ) + "/naif0012.tls" );
    spice_interface::loadSpiceKernelInTudat( paths::getSpiceKernelPath( ) + "/earth_latest_high_prec.bpc" );
    spice_interface::loadSpiceKernelInTudat( paths::getSpiceKernelPath( ) + "/earth_fixed.tf" );

    // Create rotation model
    std::shared_ptr< GcrsToItrsRotationModel > earthRotationModel =
            std::make_shared< GcrsToItrsRotationModel >( earth_orientation::createStandardEarthOrientationCalculator( ) );

    // Compare spice vs. Tudat for list of evaluation times
    std::vector< double > testTimes;
    testTimes.push_back( 1.0E8 );
    testTimes.push_back( 1.0E7 );
    testTimes.push_back( 0.0 );
    for( unsigned test = 0; test < testTimes.size( ); test++ )
    {
        Eigen::Matrix3d sofaRotation = earthRotationModel->getRotationToBaseFrame( testTimes.at( test ) ).toRotationMatrix( );
        Eigen::Matrix3d sofaRotationDerivative = earthRotationModel->getDerivativeOfRotationToBaseFrame( testTimes.at( test ) );
        Eigen::Matrix3d spiceRotation =
                spice_interface::computeRotationQuaternionBetweenFrames( "ITRF93", "J2000", testTimes.at( test ) ).toRotationMatrix( );
        Eigen::Matrix3d spiceRotationDerivative =
                spice_interface::computeRotationMatrixDerivativeBetweenFrames( "ITRF93", "J2000", testTimes.at( test ) );

        // Check whether Spice and Tudat give same result. Note that Spice model is not accurate up to IERS standards. Comparison
        // is done at 10 cm position difference on Earth surface (per component).
        double tolerance = 0.1 / 6378.0E3;

        for( unsigned int i = 0; i < 3; i++ )
        {
            for( unsigned int j = 0; j < 3; j++ )
            {
                BOOST_CHECK_SMALL( sofaRotation( i, j ) - spiceRotation( i, j ), tolerance );
                BOOST_CHECK_SMALL( sofaRotationDerivative( i, j ) - spiceRotationDerivative( i, j ), 1.0E-11 );
            }
        }
    }
}

//! Test ITRS <-> GCRS rotation by compariong against Sofa
BOOST_AUTO_TEST_CASE( test_ItrsToGcrsRotationAgainstSofaCookbook )
{
    // Get UTC time for evaluation
    int year = 2007;
    int month = 4;
    int day = 5;
    int hour = 12;
    int minutes = 0;
    double seconds = 0.0;
    double sofaCookbookTime = convertCalendarDateToJulianDaysSinceEpoch( year, month, day, hour, minutes, seconds, JULIAN_DAY_ON_J2000 ) *
            physical_constants::JULIAN_DAY;

    // Create Earth rotation model
    std::shared_ptr< GcrsToItrsRotationModel > earthRotationModelFromUtc =
            std::make_shared< GcrsToItrsRotationModel >( earth_orientation::createStandardEarthOrientationCalculator( ), utc_scale );

    // Test Tudat vs. Sofa implementations, with default Sofa EOP corrections (as defined in cookbook
    {
        Eigen::Matrix3d sofaCookbookResult = getSofaEarthOrientationExamples( 3 ).transpose( );
        Eigen::Matrix3d tudatResult = earthRotationModelFromUtc->getRotationToBaseFrame( sofaCookbookTime ).toRotationMatrix( );

        // Check sofa against Tudat result, small difference due to slightly different values of EOP corrections.
        for( unsigned int i = 0; i < 3; i++ )
        {
            for( unsigned int j = 0; j < 3; j++ )
            {
                BOOST_CHECK_SMALL( sofaCookbookResult( i, j ) - tudatResult( i, j ), 2.0E-9 );
            }
        }
    }

    // Test Tudat vs. Sofa implementations with identical EOP corrections.
    {
        // Set current time in UTC and TT
        double interpolationUtc = sofaCookbookTime;
        double interpolationTt = earthRotationModelFromUtc->getAnglesCalculator( )->getTerrestrialTimeScaleConverter( )->getCurrentTime(
                utc_scale, tt_scale, interpolationUtc );

        // Get EOP corrections
        double Xcorrection = earthRotationModelFromUtc->getAnglesCalculator( )
                                     ->getPrecessionNutationCalculator( )
                                     ->getDailyCorrectionInterpolator( )
                                     ->interpolate( interpolationUtc )
                                     .x( );
        double Ycorrection = earthRotationModelFromUtc->getAnglesCalculator( )
                                     ->getPrecessionNutationCalculator( )
                                     ->getDailyCorrectionInterpolator( )
                                     ->interpolate( interpolationUtc )
                                     .y( );
        double xPolarMotion = earthRotationModelFromUtc->getAnglesCalculator( )
                                      ->getPolarMotionCalculator( )
                                      ->getPositionOfCipInItrs( interpolationTt, interpolationUtc )
                                      .x( );
        double yPolarMotion = earthRotationModelFromUtc->getAnglesCalculator( )
                                      ->getPolarMotionCalculator( )
                                      ->getPositionOfCipInItrs( interpolationTt, interpolationUtc )
                                      .y( );
        double ut1Correction = earthRotationModelFromUtc->getAnglesCalculator( )->getTerrestrialTimeScaleConverter( )->getUt1Correction(
                utc_scale, Time( sofaCookbookTime ) );

        // Compute Sofa rotation matrix
        Eigen::Matrix3d sofaCookbookResult =
                getSofaEarthOrientationExamples( 3,
                                                 unit_conversions::convertRadiansToArcSeconds( Xcorrection ) * 1000.0,
                                                 unit_conversions::convertRadiansToArcSeconds( Ycorrection ) * 1000.0,
                                                 unit_conversions::convertRadiansToArcSeconds( xPolarMotion ),
                                                 unit_conversions::convertRadiansToArcSeconds( yPolarMotion ),
                                                 ut1Correction )
                        .transpose( );

        // Compute Tudat rotation matrix
        Eigen::Matrix3d tudatResult = earthRotationModelFromUtc->getRotationToBaseFrame( sofaCookbookTime ).toRotationMatrix( );

        // Check sofa against Tudat result, small difference due to rounding errors, in particular in Earth rotation angle
        for( unsigned int i = 0; i < 3; i++ )
        {
            for( unsigned int j = 0; j < 3; j++ )
            {
                if( i < 2 && j < 2 )
                {
                    BOOST_CHECK_SMALL( sofaCookbookResult( i, j ) - tudatResult( i, j ), 1.0E-11 );
                }
                else
                {
                    BOOST_CHECK_SMALL( sofaCookbookResult( i, j ) - tudatResult( i, j ), 1.0E-14 );
                }
            }
        }

        // Compute Tudat rotation matrix with high-precision time input
        long double sofaCookbookExtendedTime =
                convertCalendarDateToJulianDaysSinceEpoch< long double >( year, month, day, hour, minutes, seconds, JULIAN_DAY_ON_J2000 ) *
                physical_constants::JULIAN_DAY_LONG;
        Eigen::Matrix3d tudatResultPrecise =
                earthRotationModelFromUtc->getRotationToBaseFrameFromExtendedTime( Time( sofaCookbookExtendedTime ) ).toRotationMatrix( );

        // Check sofa against Tudat result
        for( unsigned int i = 0; i < 3; i++ )
        {
            for( unsigned int j = 0; j < 3; j++ )
            {
                BOOST_CHECK_SMALL( sofaCookbookResult( i, j ) - tudatResultPrecise( i, j ), 1.0E-15 );
            }
        }
    }
}

//! Test rotations between IERS intermediate frames.
BOOST_AUTO_TEST_CASE( test_RotationBetweenIntermediateFrames )
{
    double testTime = 1.0E8;
    std::shared_ptr< GcrsToItrsRotationModel > earthRotationModel =
            std::make_shared< GcrsToItrsRotationModel >( createStandardEarthOrientationCalculator( ) );

    std::pair< Eigen::Vector5d, double > rotationAnglesAndUt1 =
            earthRotationModel->getAnglesCalculator( )->getRotationAnglesFromItrsToGcrs< double >( testTime, tdb_scale );
    Eigen::Vector5d rotationAngles = rotationAnglesAndUt1.first;

    Eigen::Matrix3d expectedItrsToTirs =
            calculateRotationFromItrsToTirs( rotationAngles[ 3 ], rotationAngles[ 4 ], getApproximateTioLocator( testTime ) )
                    .toRotationMatrix( );
    Eigen::Matrix3d expectedTirsToCirs =
            calculateRotationFromTirsToCirs( sofa_interface::calculateEarthRotationAngleTemplated< double >( rotationAnglesAndUt1.second ) )
                    .toRotationMatrix( );
    Eigen::Matrix3d expectedCirsToIcrs =
            calculateRotationFromCirsToGcrs( rotationAngles[ 0 ], rotationAngles[ 1 ], rotationAngles[ 2 ] ).toRotationMatrix( );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            earthRotationModel
                    ->getRotationBetweenIntermediateFrames(
                            EarthOrientationIntermediateFrame::itrs, EarthOrientationIntermediateFrame::tirs, testTime )
                    .toRotationMatrix( ),
            expectedItrsToTirs,
            ( 4.0 * std::numeric_limits< double >::epsilon( ) ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            earthRotationModel
                    ->getRotationBetweenIntermediateFrames(
                            EarthOrientationIntermediateFrame::tirs, EarthOrientationIntermediateFrame::cirs, testTime )
                    .toRotationMatrix( ),
            expectedTirsToCirs,
            ( 10.0 * std::numeric_limits< double >::epsilon( ) ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            earthRotationModel
                    ->getRotationBetweenIntermediateFrames(
                            EarthOrientationIntermediateFrame::cirs, EarthOrientationIntermediateFrame::icrs, testTime )
                    .toRotationMatrix( ),
            expectedCirsToIcrs,
            ( 10.0 * std::numeric_limits< double >::epsilon( ) ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            earthRotationModel
                    ->getRotationBetweenIntermediateFrames(
                            EarthOrientationIntermediateFrame::itrs, EarthOrientationIntermediateFrame::icrs, testTime )
                    .toRotationMatrix( ),
            earthRotationModel->getRotationToBaseFrame( testTime ).toRotationMatrix( ),
            ( 10.0 * std::numeric_limits< double >::epsilon( ) ) );

    Eigen::Matrix3d expectedTirsToItrs = expectedItrsToTirs.transpose( );
    Eigen::Matrix3d tirsToItrs =
            earthRotationModel
                    ->getRotationBetweenIntermediateFrames(
                            EarthOrientationIntermediateFrame::tirs, EarthOrientationIntermediateFrame::itrs, testTime )
                    .toRotationMatrix( );
    for( unsigned int i = 0; i < 3; i++ )
    {
        for( unsigned int j = 0; j < 3; j++ )
        {
            BOOST_CHECK_SMALL( std::fabs( tirsToItrs( i, j ) - expectedTirsToItrs( i, j ) ), 1.0E-15 );
        }
    }
}

//! Test ITRS <-> GCRS rotation by comparing results from different base frames.
BOOST_AUTO_TEST_CASE( test_ItrsToGcrsRotationConsistency )
{
    // 1. Load SPICE kernels
    spice_interface::loadStandardSpiceKernels( );

    // 2. Define test time
    double testTime = 1.0E8;

    // 3. Scenario 1: J2000 as global frame
    Eigen::Vector3d marsPositionInItrsFromJ2000;
    {
        // Define bodies to be created
        std::vector< std::string > bodiesToCreate = { "Earth", "Mars" };

        // Define body settings
        BodyListSettings bodySettings = getDefaultBodySettings( bodiesToCreate, "SSB", "J2000" );

        // Create system of bodies
        SystemOfBodies bodies = createSystemOfBodies( bodySettings );

        // Set Earth rotation model with J2000 as base frame
        auto earthRotationModelJ2000 =
                std::make_shared< GcrsToItrsRotationModel >( createStandardEarthOrientationCalculator( ), tdb_scale, "J2000" );
        bodies.at( "Earth" )->setRotationalEphemeris( earthRotationModelJ2000 );

        // Calculate Mars position w.r.t. Earth in J2000
        Eigen::Vector3d marsPositionInJ2000 = bodies.at( "Mars" )->getStateInBaseFrameFromEphemeris( testTime ).segment< 3 >( 0 ) -
                bodies.at( "Earth" )->getStateInBaseFrameFromEphemeris( testTime ).segment< 3 >( 0 );

        // Get rotation from J2000 to ITRS
        Eigen::Quaterniond rotationJ2000ToItrs = earthRotationModelJ2000->getRotationToTargetFrame( testTime );

        // Transform Mars position to ITRS
        marsPositionInItrsFromJ2000 = rotationJ2000ToItrs.toRotationMatrix( ) * marsPositionInJ2000;
    }

    // 4. Scenario 2: ECLIPJ2000 as global frame
    Eigen::Vector3d marsPositionInItrsFromEclipj2000;
    {
        // Define bodies to be created
        std::vector< std::string > bodiesToCreate = { "Earth", "Mars" };

        // Define body settings
        BodyListSettings bodySettings = getDefaultBodySettings( bodiesToCreate, "SSB", "ECLIPJ2000" );

        // Create system of bodies
        SystemOfBodies bodies = createSystemOfBodies( bodySettings );

        // Set Earth rotation model with ECLIPJ2000 as base frame
        auto earthRotationModelEclipj2000 =
                std::make_shared< GcrsToItrsRotationModel >( createStandardEarthOrientationCalculator( ), tdb_scale, "ECLIPJ2000" );
        bodies.at( "Earth" )->setRotationalEphemeris( earthRotationModelEclipj2000 );

        // Calculate Mars position w.r.t. Earth in ECLIPJ2000
        Eigen::Vector3d marsPositionInEclipj2000 = bodies.at( "Mars" )->getStateInBaseFrameFromEphemeris( testTime ).segment< 3 >( 0 ) -
                bodies.at( "Earth" )->getStateInBaseFrameFromEphemeris( testTime ).segment< 3 >( 0 );

        // Get rotation from ECLIPJ2000 to ITRS
        Eigen::Quaterniond rotationEclipj2000ToItrs = earthRotationModelEclipj2000->getRotationToTargetFrame( testTime );

        // Transform Mars position to ITRS
        marsPositionInItrsFromEclipj2000 = rotationEclipj2000ToItrs.toRotationMatrix( ) * marsPositionInEclipj2000;
    }

    // 5. Comparison in ITRS
    // Check that the two positions in ITRS are consistent
    for( unsigned int i = 0; i < 3; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( marsPositionInItrsFromJ2000( i ), marsPositionInItrsFromEclipj2000( i ), 1.0E-15 );
    }
}

//! Test ITRS -> GCRS rotation derivative against a numerical derivative of the same model's rotation matrix.
BOOST_AUTO_TEST_CASE( test_ItrsToGcrsRotationDerivativeAgainstNumerical )
{
    // Without the precession-nutation, polar motion and UT1 rates, the differences would be up to ~4E-12 /s elementwise. The
    // tolerance is set by the numerical derivative, which differs by up to ~5E-15 /s when using 20/40 s instead of 5/10 s steps.
    double tolerance = 1.0E-14;
    for( TimeScales inputTimeScale : { tdb_scale, tt_scale } )
    {
        std::shared_ptr< GcrsToItrsRotationModel > earthRotationModel = std::make_shared< GcrsToItrsRotationModel >(
                earth_orientation::createStandardEarthOrientationCalculator( ), inputTimeScale );
        for( double initialTime : { 0.0, 1.0E7, 1.0E8, 4.0E8, 7.0E8 } )
        {
            for( int hour = 0; hour < 24; hour++ )
            {
                Time testTime = Time( initialTime ) + 3600.0 * hour;
                auto rotation = [ & ]( const Time time ) {
                    return earthRotationModel->getRotationToBaseFrameFromExtendedTime( time ).toRotationMatrix( );
                };
                // Fourth-order central difference
                Eigen::Matrix3d numericalDerivative = ( 4.0 * ( rotation( testTime + 5.0 ) - rotation( testTime - 5.0 ) ) / 10.0 -
                                                        ( rotation( testTime + 10.0 ) - rotation( testTime - 10.0 ) ) / 20.0 ) /
                        3.0;
                Eigen::Matrix3d analyticalDerivative = earthRotationModel->getDerivativeOfRotationToBaseFrameFromExtendedTime( testTime );
                Eigen::Matrix3d analyticalDerivativeFromDouble =
                        earthRotationModel->getDerivativeOfRotationToBaseFrame( static_cast< double >( testTime ) );
                for( unsigned int i = 0; i < 3; i++ )
                {
                    for( unsigned int j = 0; j < 3; j++ )
                    {
                        BOOST_CHECK_SMALL( analyticalDerivative( i, j ) - numericalDerivative( i, j ), tolerance );
                        BOOST_CHECK_SMALL( analyticalDerivativeFromDouble( i, j ) - analyticalDerivative( i, j ), tolerance );
                    }
                }
            }
        }
    }
}

//! Test ITRS -> GCRS rotation derivative with IAU 2000B for the precession-nutation rates only, against the default derivative.
BOOST_AUTO_TEST_CASE( test_ItrsToGcrsRotationDerivativeWithOverriddenPrecessionNutationTheory )
{
    std::shared_ptr< RotationalEphemeris > defaultRotationModel =
            createRotationModel( gcrsToItrsRotationModelSettings( iau_2006, "GCRS" ), "Earth" );
    std::shared_ptr< RotationalEphemeris > overriddenRotationModel = createRotationModel(
            gcrsToItrsRotationModelSettings( iau_2006, "GCRS", nullptr, nullptr, nullptr, iau_2000_b ), "Earth" );

    double maximumDerivativeDifference = 0.0, maximumVelocityDifference = 0.0;
    for( double initialTime : { 0.0, 1.0E7, 1.0E8, 4.0E8, 7.0E8 } )
    {
        for( int hour = 0; hour < 24; hour++ )
        {
            const double testTime = initialTime + 3600.0 * hour;

            // The rotation itself is not affected
            Eigen::Matrix3d rotationDifference = overriddenRotationModel->getRotationToBaseFrame( testTime ).toRotationMatrix( ) -
                    defaultRotationModel->getRotationToBaseFrame( testTime ).toRotationMatrix( );
            BOOST_CHECK_EQUAL( rotationDifference.cwiseAbs( ).maxCoeff( ), 0.0 );

            // Difference in derivative, and in velocity of a point at the equatorial radius (ground station)
            Eigen::Matrix3d derivativeDifference = overriddenRotationModel->getDerivativeOfRotationToBaseFrame( testTime ) -
                    defaultRotationModel->getDerivativeOfRotationToBaseFrame( testTime );
            maximumDerivativeDifference = std::max( maximumDerivativeDifference, derivativeDifference.cwiseAbs( ).maxCoeff( ) );
            for( const Eigen::Vector3d& bodyFixedPosition :
                 { Eigen::Vector3d( 6378.0E3, 0.0, 0.0 ), Eigen::Vector3d( 0.0, 6378.0E3, 0.0 ), Eigen::Vector3d( 0.0, 0.0, 6357.0E3 ) } )
            {
                maximumVelocityDifference = std::max( maximumVelocityDifference, ( derivativeDifference * bodyFixedPosition ).norm( ) );
            }
        }
    }
    std::cout << "Rotation derivative with IAU 2000B rates, maximum difference: " << maximumDerivativeDifference
              << " /s, station velocity: " << maximumVelocityDifference << " m/s" << std::endl;
    BOOST_CHECK( maximumDerivativeDifference > 0.0 );
    BOOST_CHECK_SMALL( maximumVelocityDifference, 1.0E-6 );
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
