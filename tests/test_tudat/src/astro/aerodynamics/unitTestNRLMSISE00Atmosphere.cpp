/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    References
 *      Introduction to Flight, Fifth edition, Appendix A, John D. Anderson Jr., McGraw Hill, 2005.
 *      US Standard Atmosphere 1976,
 *          http://ntrs.nasa.gov/archive/nasa/casi.ntrs.nasa.gov/19770009539_1977009539.pdf.
 *
 */

#define BOOST_TEST_MAIN

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"
#include <vector>
#include <utility>
#include "tudat/simulation/propagation_setup/singleArcDynamicsSimulator.h"

#include <boost/test/included/unit_test.hpp>

#include "tudat/astro/aerodynamics/nrlmsise00Atmosphere.h"
#include "tudat/astro/aerodynamics/tabulatedAtmosphere.h"
#include "tudat/io/basicInputOutput.h"

#include "tudat/astro/aerodynamics/nrlmsise00InputFunctions.h"

#include "tudat/math/basic/mathematicalConstants.h"

namespace tudat
{

namespace unit_tests
{

//! Test NRLMSISE00 atmosphere model.
BOOST_AUTO_TEST_SUITE( test_nrlmsise00_atmosphere )

using namespace tudat;
using tudat::aerodynamics::NRLMSISE00Atmosphere;
using tudat::aerodynamics::NRLMSISE00Input;
using tudat::mathematical_constants::PI;

// Global variable to be changed by tests and function.
NRLMSISE00Input data;

// Define input data generic (or almost completely) for all tests.
NRLMSISE00Input gen_data( 0, 172, 29000.0, 16.0, 150.0, 150.0, 4.0 );
std::vector< double > gen_input = { 400.0E3, -70.0 * PI / 180.0, 60.0 * PI / 180.0, 0.0 };
// 60.08918628640978
//! Test function to update the NRLMSISE00 iunput data as a function of time and geometry.
NRLMSISE00Input nrlmsiseTestFunction( double altitude,
                                      double longitude,
                                      double latitude,
                                      double time,
                                      bool computeLocalSolarTime,
                                      bool invariableLower )
{
    // Functionality encountered in the original wrapper class, these
    // have been moved out of the Tudat space and now into the
    // application space. This is given here as an example of how to
    // solve these problems and to keep the code for future generations :).
    // NOTE: both these functions are switched of for testing.
    if( computeLocalSolarTime )
    {
        data.localSolarTime = data.secondOfTheDay / 3600.0 + longitude / 15.0;
    }

    if( invariableLower && altitude < 80000.0 )
    {
        data.f107 = 150.0;
        data.f107a = 150.0;
        data.apDaily = 4.0;
        data.switches[ 9 ] = 1;
    }

    return data;
}

//! Check the seven native Ap fields and densities using independent, synthetic UTC histories.
BOOST_AUTO_TEST_CASE( testNRLMSISE00ApHistoryAndNativeOutput )
{
    using namespace input_output::solar_activity;
    const double firstJulianDay = basic_astrodynamics::convertCalendarDateToJulianDay( 2000, 1, 1, 0, 0, 0.0 );
    const double firstEpoch = basic_astrodynamics::convertJulianDayToSecondsSinceEpoch( firstJulianDay );

    // One increment per three-hour interval makes every history slot distinguishable.
    // Include enough days on either side of New Year for the 57-hour lookback.
    SolarActivityDataMap activityMap;
    for( int day = -4; day <= 3; ++day )
    {
        auto activity = std::make_shared< SolarActivityData >( day < 0 ? 1999 : 2000, day < 0 ? 12 : 1, day < 0 ? 32 + day : 1 + day );
        activity->fluxQualifier = 0;
        activity->solarRadioFlux107Observed = 150.0;
        activity->centered81DaySolarRadioFlux107Observed = 150.0;
        for( int interval = 0; interval < 8; ++interval )
        {
            activity->planetaryEquivalentAmplitudeVector( interval ) = 100.0 + 8 * day + interval;
        }
        activity->planetaryEquivalentAmplitudeAverage = 103.5 + 8 * day;
        activityMap[ firstJulianDay + day ] = activity;
    }
    const SolarActivityContainer activityContainer( activityMap );

    for( const double seconds : { -1.0, 0.0, 1.0, 10799.0, 10800.0, 10801.0, 43199.0, 43200.0, 43201.0, 86399.0, 86400.0, 86401.0 } )
    {
        const double epoch = firstEpoch + seconds;
        const int day = static_cast< int >( std::floor( seconds / 86400.0 ) );
        const double currentAp = 100.0 + std::floor( seconds / 10800.0 );
        const double dailyAp = 103.5 + 8 * day;
        // Means of the eight samples at lags 4..11 and 12..19, respectively.
        const std::vector< double > expectedAp = { dailyAp,         currentAp,       currentAp - 1.0, currentAp - 2.0,
                                                   currentAp - 3.0, currentAp - 7.5, currentAp - 15.5 };

        for( const bool storm : { false, true } )
        {
            BOOST_TEST_CONTEXT( "UTC seconds since 2000-01-01 midnight: " << seconds << ", storm: " << storm )
            {
                const auto inputData = aerodynamics::nrlmsiseInputFunction(
                        400.0E3, 0.0, 0.0, epoch, activityContainer, false, TUDAT_NAN, storm ? -1 : 1 );
                BOOST_REQUIRE_EQUAL( inputData.apVector.size( ), 7 );
                BOOST_CHECK_EQUAL( inputData.apDaily, dailyAp );
                BOOST_CHECK_EQUAL( inputData.switches.at( 9 ), storm ? -1 : 1 );
                for( int i = 0; i < 7; ++i )
                {
                    BOOST_CHECK_EQUAL( inputData.apVector.at( i ), storm || i == 0 ? expectedAp.at( i ) : 0.0 );
                }

                for( const bool anomalousOxygen : { false, true } )
                {
                    NRLMSISE00Atmosphere model( activityMap, true, storm, anomalousOxygen );
                    for( const double altitude : { 141.1515405279845E3, 400.0E3, 600.0E3 } )
                    {
                        const double longitude = -70.0 * PI / 180.0;
                        const double latitude = 30.0 * PI / 180.0;
                        // Construct the reference directly, without the Tudat input builder.
                        ap_array nativeAp{};
                        for( int i = 0; i < 7; ++i )
                        {
                            nativeAp.a[ i ] = expectedAp.at( i );
                        }
                        nrlmsise_input nativeInput{};
                        nativeInput.year = day < 0 ? 1999 : 2000;
                        nativeInput.doy = day < 0 ? 365 : day + 1;
                        nativeInput.sec = seconds - day * 86400.0;
                        nativeInput.alt = altitude / 1000.0;
                        nativeInput.g_lat = latitude * 180.0 / PI;
                        nativeInput.g_long = longitude * 180.0 / PI;
                        nativeInput.lst = nativeInput.sec / 3600.0 + nativeInput.g_long / 15.0;
                        nativeInput.f107 = 150.0;
                        nativeInput.f107A = 150.0;
                        nativeInput.ap = dailyAp;
                        nativeInput.ap_a = &nativeAp;
                        nrlmsise_flags nativeFlags{};
                        std::fill_n( nativeFlags.switches, 24, 1 );
                        nativeFlags.switches[ 0 ] = 0;
                        nativeFlags.switches[ 9 ] = storm ? -1 : 1;
                        nrlmsise_output nativeOutput{};
                        if( anomalousOxygen )
                        {
                            gtd7d( &nativeInput, &nativeFlags, &nativeOutput );
                        }
                        else
                        {
                            gtd7( &nativeInput, &nativeFlags, &nativeOutput );
                        }

                        const auto modelOutput = model.getFullOutput( altitude, longitude, latitude, epoch );
                        for( int i = 0; i < 9; ++i )
                        {
                            BOOST_CHECK( std::isfinite( modelOutput.first.at( i ) ) );
                            BOOST_CHECK_CLOSE_FRACTION( modelOutput.first.at( i ), nativeOutput.d[ i ], 1.0E-12 );
                        }
                        for( int i = 0; i < 2; ++i )
                        {
                            BOOST_CHECK_CLOSE_FRACTION( modelOutput.second.at( i ), nativeOutput.t[ i ], 1.0E-12 );
                        }
                        BOOST_CHECK_CLOSE_FRACTION(
                                model.getDensity( altitude, longitude, latitude, epoch ), nativeOutput.d[ 5 ] * 1000.0, 1.0E-12 );
                        const auto storedInput = model.getNRLMSISE00InputStruct( );
                        for( int i = 0; i < 7; ++i )
                        {
                            BOOST_CHECK_EQUAL( storedInput.ap_a->a[ i ], storm || i == 0 ? expectedAp.at( i ) : 0.0 );
                        }
                    }
                }
            }
        }
    }
}

//! Malformed custom inputs must fail safely, including repeated calls at the same epoch.
BOOST_AUTO_TEST_CASE( testNRLMSISE00ApArrayValidation )
{
    BOOST_CHECK_EQUAL( NRLMSISE00Input( ).apVector.size( ), 7 );
    const NRLMSISE00Input validInput( 2000, 1, 43200.0, 12.0, 130.1, 166.2, 30.0, { 30.0, 32.0, 18.0, 27.0, 39.0, 34.5, 19.25 } );
    NRLMSISE00Input customInput = validInput;
    NRLMSISE00Atmosphere model( [ &customInput ]( double, double, double, double ) { return customInput; } );
    const double expectedDensity = model.getDensity( 400.0E3, 0.0, 0.0, 0.0 );
    BOOST_REQUIRE( std::isfinite( expectedDensity ) );
    for( const int size : { 0, 6, 8 } )
    {
        BOOST_TEST_CONTEXT( "Ap array size: " << size )
        {
            customInput = validInput;
            customInput.apVector.resize( size );
            model.resetHashKey( );
            BOOST_CHECK_THROW( model.getDensity( 400.0E3, 0.0, 0.0, 0.0 ), std::invalid_argument );
            BOOST_CHECK_THROW( model.getDensity( 400.0E3, 0.0, 0.0, 0.0 ), std::invalid_argument );
            customInput = validInput;
            // A rejected input must not populate the cache or require a manual cache reset.
            BOOST_CHECK_CLOSE_FRACTION( model.getDensity( 400.0E3, 0.0, 0.0, 0.0 ), expectedDensity, 1.0E-14 );
            const auto storedInput = model.getNRLMSISE00InputStruct( );
            for( int i = 0; i < 7; ++i )
            {
                BOOST_CHECK_EQUAL( storedInput.ap_a->a[ i ], validInput.apVector.at( i ) );
            }
        }
    }
}

//! Perform NRLMSISE-00 test of get functions.
//  Check the consistency between full output and get parameter output functions.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTestFunctions )
{
    // Manual reset of switch
    gen_data.switches[ 9 ] = 1;

    // Define tolerance for equality
    double tolerance = 1.0E-15;

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    // First case is the default case

    // Get full output and extract density and temperature
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );
    double density1 = output.first[ 5 ] * 1000.0;
    double temperature1 = output.second[ 1 ];

    // Get density and temperature from functions
    double density2 = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );
    double temperature2 = model.getTemperature( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Check densities and temperatures.
    BOOST_CHECK_CLOSE_FRACTION( density1, density2, tolerance );
    BOOST_CHECK_CLOSE_FRACTION( temperature1, temperature2, tolerance );
}

//! Perform test of hashing function.
//  Hashing is important to speed up the model and prevent double
//  calculations, however it can be tricky too, so make sure to reset the hash when in doubt.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTestHashing )
{
    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;
    // Define variations from the standard case
    // First case is the default case

    double density1 = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Increase the daily F10.7 average (from 140.0)
    data.f107 = 180.0;
    double density2 = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // See that although the F10.7 has changed, no recalculation was
    // triggered. The densities remain the same!
    BOOST_CHECK_EQUAL( density1, density2 );

    // In order to trigger a recalculation we can
    // (A) reset the hash
    model.resetHashKey( );
    double density3 = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // And indeed observe a new density is calculated and is not equal
    // anymore to the old one.
    BOOST_CHECK_PREDICATE( std::not_equal_to< double >( ), (density1)( density3 ) );

    // Recalculate density1, to "reset" the internal state of the
    // model , for the next demo
    data.f107 = 150.0;
    model.resetHashKey( );
    double density1new = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );
    BOOST_CHECK_EQUAL( density1new, density1 );
    data.f107 = 180.0;

    // (B) change any of the four indepedent parameters, namely
    // altitude, latitude, longitude, and/or time. Since time is not
    // used in our current NRLMSISE00InputFunction of this test, we
    // can change time without changing anything.
    double density4 = model.getDensity( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] + 42.0 );

    // The densities are not equal (ergo recalculated). Furthermore
    // the density using method (B) is exactly equal to the density
    // obtained using solution (A), this shows that both are equal in
    // triggering recalculations.
    BOOST_CHECK_PREDICATE( std::not_equal_to< double >( ), (density1)( density4 ) );
    BOOST_CHECK_EQUAL( density3, density4 );
}

//! Perform NRLMSISE-00 test 1
//  Check values for 11 output parameters on against (hardcoded) values
//  obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest1 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 6.665176904952E+05, 1.138805559752E+08, 1.998210925573E+07, 4.022763585713E+05,
                                               3.557464994516E+03, 4.074713532757E-15, 3.475312399717E+04, 4.095913268293E+06,
                                               2.667273209336E+04, 1.250539943561E+03, 1.241416130019E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;
    // Define variations from the standard case
    // First case is the default case

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 2
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest2 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 3.407293223161E+06, 1.586333369569E+08, 1.391117365461E+07, 3.262559509596E+05,
                                               1.559618150501E+03, 5.001845729072E-15, 4.854208463340E+04, 4.380966712899E+06,
                                               6.956681955942E+03, 1.166754383757E+03, 1.161710451887E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;
    // Define variations from the standard case
    data.dayOfTheYear = 81;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 3
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest3 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 1.123767244038E+05, 6.934130086761E+04, 4.247105217477E+01, 1.322750141475E-01,
                                               2.618848418232E-05, 2.756772319269E-18, 2.016749854321E+04, 5.741255934147E+03,
                                               2.374394151990E+04, 1.239892111717E+03, 1.239890640133E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;
    // Define variations from the standard case
    data.secondOfTheDay = 75000.0;
    input[ 0 ] = 1000.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 4
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest4 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 5.411554379937E+07, 1.918893443939E+11, 6.115825598225E+12, 1.225201051740E+12,
                                               6.023211973085E+10, 3.584426304113E-10, 1.059879697741E+07, 2.615736693705E+05,
                                               2.819879355928E-42, 1.027318464900E+03, 2.068877764036E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 100.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 5
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest5 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 1.851122486193E+06, 1.476554837927E+08, 1.579356228264E+07, 2.633794977312E+05,
                                               1.588781398384E+03, 4.809630239407E-15, 5.816166780787E+04, 5.478984479069E+06,
                                               1.264445941761E+03, 1.212396152121E+03, 1.208135425212E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 2 ] = 0.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 6
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest6 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 8.673095233906E+05, 1.278861768014E+08, 1.822576627172E+07, 2.922214190618E+05,
                                               2.402962436424E+03, 4.355865642645E-15, 3.686389243751E+04, 3.897275503727E+06,
                                               2.667273209336E+04, 1.220146417915E+03, 1.212712083212E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 1 ] = 0.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 7
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest7 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 5.776251216023E+05, 6.979138693660E+07, 1.236813559822E+07, 2.492867715429E+05,
                                               1.405738674178E+03, 2.470651391663E-15, 5.291985567067E+04, 1.069814109367E+06,
                                               2.667273209336E+04, 1.116385376043E+03, 1.112998568217E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    data.localSolarTime = 4.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 8
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest8 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 3.740304105508E+05, 4.782720123611E+07, 5.240380033324E+06, 1.759874640391E+05,
                                               5.501648779570E+02, 1.571888739255E-15, 8.896775722935E+04, 1.979740836233E+06,
                                               9.121814875991E+03, 1.031247440715E+03, 1.024848492213E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    data.f107a = 70.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 9
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest9 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 6.748338766624E+05, 1.245315260444E+08, 2.369009541053E+07, 4.911583154750E+05,
                                               4.578781099054E+03, 4.564420245361E-15, 3.244594775161E+04, 5.370833087086E+06,
                                               2.667273209336E+04, 1.306052042027E+03, 1.293374040390E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    data.f107 = 180.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 10
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest10 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 5.528600841645E+05, 1.198041324041E+08, 3.495797764558E+07, 9.339618355028E+05,
                                               1.096254765493E+04, 4.974543110322E-15, 2.686427856260E+04, 4.889974232971E+06,
                                               2.805444837126E+04, 1.361868020785E+03, 1.347389183730E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    data.apDaily = 40.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 11
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest11 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 1.375487584186E+14, 0.000000000000E+00, 2.049687044291E+19, 5.498695433719E+18,
                                               2.451733158028E+17, 1.261065661119E-03, 0.000000000000E+00, 0.000000000000E+00,
                                               0.000000000000E+00, 1.027318464900E+03, 2.814647576632E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 0.0;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 12
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest12 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 4.427442587677E+13, 0.000000000000E+00, 6.597567157737E+18, 1.769929341406E+18,
                                               7.891679955727E+16, 4.059139375799E-04, 0.000000000000E+00, 0.000000000000E+00,
                                               0.000000000000E+00, 1.027318464900E+03, 2.274179808273E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 10.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 13
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest13 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 2.127828756207E+12, 0.000000000000E+00, 3.170790550354E+17, 8.506279809435E+16,
                                               3.792741116806E+15, 1.950822245176E-05, 0.000000000000E+00, 0.000000000000E+00,
                                               0.000000000000E+00, 1.027318464900E+03, 2.374389145877E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 30.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 14
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest14 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 1.412183545593E+11, 0.000000000000E+00, 2.104369643783E+16, 5.645392443377E+15,
                                               2.517141749411E+14, 1.294709015929E-06, 0.000000000000E+00, 0.000000000000E+00,
                                               0.000000000000E+00, 1.027318464900E+03, 2.795551129541E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 50.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 15
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest15 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 1.254884400273E+10, 0.000000000000E+00, 1.874532829219E+15, 4.923050980785E+14,
                                               2.239685413856E+13, 1.147667671512E-07, 0.000000000000E+00, 0.000000000000E+00,
                                               0.000000000000E+00, 1.027318464900E+03, 2.190732313642E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 70.0E3;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 16
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest16 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 5.196477402973E+05, 1.274494072960E+08, 4.850449869853E+07, 1.720837982575E+06,
                                               2.354486590544E+04, 5.881940448652E-15, 2.500078391081E+04, 6.279209825019E+06,
                                               2.667273209336E+04, 1.426411662282E+03, 1.408607795553E+03 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    data.apVector = std::vector< double >( 7, 100.0 );
    data.switches[ 9 ] = -1;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 17
// Check values for 11 output parameters on against (hardcoded) values
// obtained from the similar nrlmsise-test.c program.
BOOST_AUTO_TEST_CASE( testNRLMSISE00AtmosphereTest17 )
{
    // Define verification data for specific test and tolerance
    double tolerance = 1.0E-12;
    std::vector< double > verificationData = { 4.260859748794E+07, 1.241342015549E+11, 4.929561542488E+12, 1.048406749093E+12,
                                               4.993465083056E+10, 2.914303550309E-10, 8.831228592572E+06, 2.252515508626E+05,
                                               2.415245929649E-42, 1.027318464900E+03, 1.934071062577E+02 };

    // Create the model
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    // Create local copy of input and define variations
    data = gen_data;
    std::vector< double > input = gen_input;

    // Define variations from the standard case
    input[ 0 ] = 100.0E3;
    data.apVector = std::vector< double >( 7, 100.0 );
    data.switches[ 9 ] = -1;

    // We change parameters other than alt, lat, long, and/or time,
    // so it's best to reset the hash.
    model.resetHashKey( );

    // Get full output for current test case
    std::pair< std::vector< double >, std::vector< double > > output =
            model.getFullOutput( input[ 0 ], input[ 1 ], input[ 2 ], input[ 3 ] );

    // Loop through output and perform tests
    for( unsigned i = 0; i < 9; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i ], output.first[ i ], tolerance );
    }
    for( unsigned i = 0; i < 2; i++ )
    {
        BOOST_CHECK_CLOSE_FRACTION( verificationData[ i + 9 ], output.second[ i ], tolerance );
    }
}

//! Perform NRLMSISE-00 test 18
// Check computation of speed of sound
BOOST_AUTO_TEST_CASE( testSpeedOfSound )
{
    // Construct model with default properties
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    double altitude = 0.0;
    double longitude = 0.0;
    double latitude = 0.0;
    double time = 0.0;

    // Check speed of sound : (https://en.wikipedia.org/wiki/Speed_of_sound  (at 20 deg celcius) )
    // 340.9 at sealevel (anderson, fundamentals of aerodynamics)
    // NRLMSISE gives about 300 K here, above the 288 K of the reference, and a ratio of specific heats of 1.4015 (from the
    // 0.9 % argon), so its speed of sound is about 1.8 % higher
    BOOST_CHECK_CLOSE_FRACTION( model.getSpeedOfSound( altitude, longitude, latitude, time ), 343.21, 2E-2 );  // < 2%
    BOOST_CHECK_CLOSE_FRACTION( model.getSpeedOfSound( altitude, longitude, latitude, time ), 340.9, 2E-2 );   // < 2%

    // US Standard Atmosphere Model 1976
    std::string atmosphereTableFile = tudat::paths::getAtmosphereTablesPath( ) + "/USSA1976Until100kmPer100mUntil1000kmPer1000m.dat";
    tudat::aerodynamics::TabulatedAtmosphere US76model( atmosphereTableFile );

    // Test wist US76 table (NRLMSISE should provide approximately the same results)
    BOOST_CHECK_CLOSE_FRACTION(
            model.getSpeedOfSound( altitude, longitude, latitude, time ), US76model.getSpeedOfSound( altitude ), 2E-2 );  // < 2%

    altitude = 10.0E3;
    BOOST_CHECK_CLOSE_FRACTION(
            model.getSpeedOfSound( altitude, longitude, latitude, time ), US76model.getSpeedOfSound( altitude ), 3.5E-2 );  // < 3.5%

    altitude = 40.0E3;
    BOOST_CHECK_CLOSE_FRACTION(
            model.getSpeedOfSound( altitude, longitude, latitude, time ), US76model.getSpeedOfSound( altitude ), 6.5E-2 );  // < 6.5%

    altitude = 80.0E3;
    BOOST_CHECK_CLOSE_FRACTION(
            model.getSpeedOfSound( altitude, longitude, latitude, time ), US76model.getSpeedOfSound( altitude ), 5E-2 );  // < 5%

    // Verify calculation
    double speedOfSound = std::sqrt( model.getRatioOfSpecificHeats( altitude, longitude, latitude, time ) * 8.3144598 *
                                     model.getTemperature( altitude, longitude, latitude, time ) /
                                     model.getMeanMolarMass( altitude, longitude, latitude, time ) );
    BOOST_CHECK_CLOSE_FRACTION( speedOfSound, model.getSpeedOfSound( altitude, longitude, latitude, time ), 1E-15 );

    // Ratio of specific heats of diatomic air (with 0.9 % argon) at sea level, and of an atomic gas at 1000 km
    BOOST_CHECK_CLOSE_FRACTION( model.getRatioOfSpecificHeats( 0.0, longitude, latitude, time ), 1.4, 2E-3 );
    BOOST_CHECK_CLOSE_FRACTION( model.getRatioOfSpecificHeats( 1000.0E3, longitude, latitude, time ), 5.0 / 3.0, 1E-3 );
}

//! Perform NRLMSISE-00 test 19
// Check computation of molar mass
BOOST_AUTO_TEST_CASE( testMolarMass )
{
    // Construct model with default properties
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    double altitude = 0.0;
    double longitude = 0.0;
    double latitude = 0.0;
    double time = 0.0;

    // Check using textbook example: Dynamics of atmospheric re-entry, Regan , 1993
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanMolarMass( altitude, longitude, latitude, time ), 28.96643E-3, 3E-4 );  // < 0.03%

    altitude = 50.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanMolarMass( altitude, longitude, latitude, time ), 28.96643E-3, 3E-4 );  // < 0.03%

    altitude = 200.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanMolarMass( altitude, longitude, latitude, time ), 21.0E-3, 3E-2 );  // < 3%

    altitude = 300.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanMolarMass( altitude, longitude, latitude, time ), 18.0E-3, 3E-2 );  // < 3%
}

//! Perform NRLMSISE-00 test 20
// Check computation mean free path
BOOST_AUTO_TEST_CASE( testMeanFreePath )
{
    // Construct model with default properties
    NRLMSISE00Atmosphere model( std::bind( &nrlmsiseTestFunction,
                                           std::placeholders::_1,
                                           std::placeholders::_2,
                                           std::placeholders::_3,
                                           std::placeholders::_4,
                                           false,
                                           false ),
                                true,
                                false );

    double altitude = 20.0E3;
    double longitude = 0.5;
    double latitude = 0.2;
    double time = 1.0E5;

    // Verify calculation
    double meanFreePath = std::sqrt( 2.0 ) * PI *
            std::pow( model.getWeightedAverageCollisionDiameter( altitude, longitude, latitude, time ), 2.0 ) *
            model.getAverageNumberDensity( altitude, longitude, latitude, time );
    meanFreePath = std::pow( meanFreePath, ( -1.0 ) );

    BOOST_CHECK_CLOSE_FRACTION( model.getMeanFreePath( altitude, longitude, latitude, time ), meanFreePath, 1.0E-15 );

    const std::vector< double > numberDensities = model.getNumberDensities( altitude, longitude, latitude, time );
    const double expectedTotalNumberDensity = std::accumulate( numberDensities.begin( ), numberDensities.end( ), 0.0 );
    BOOST_CHECK_CLOSE_FRACTION( model.getTotalNumberDensity( altitude, longitude, latitude, time ), expectedTotalNumberDensity, 1.0E-15 );

    // Verify using data - Logarithmic plot: physics of the Earth's space environment, Gerd W. Prolls (page 29)
    // Test using approximate values obtained from figure
    altitude = 0.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanFreePath( altitude, longitude, latitude, time ), 1.0E-7, 10.0 );

    altitude = 60.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanFreePath( altitude, longitude, latitude, time ), 1.0E-3, 1.2 );

    altitude = 300.0E3;
    BOOST_CHECK_CLOSE_FRACTION( model.getMeanFreePath( altitude, longitude, latitude, time ), 1.0E4, 0.9 );
}
//
////! Perform NRLMSISE-00 test 21 - Test input function
//// Corresponds to NRLMSISE test 1 but space weather file is used to set solar activity data.
//// No adjustment values in space weather file are used.
// BOOST_AUTO_TEST_CASE( test_nrlmise_InputFunction_no_adjustment )
//{
//     //    NRLMSISE00Input gen_data(2030, 172, 29000.0, 16.0, 150.0, 150.0, 4.0);
//     // DD-MM-YY = 21-06-2030 , Hrs-Min-Sec = 8-3-20
//     double julianDate = tudat::basic_astrodynamics::convertCalendarDateToJulianDay< double >( 2030, 6, 21, 8, 3, 20.0 );
//     double time =
//             tudat::basic_astrodynamics::convertJulianDayToSecondsSinceEpoch( julianDate, tudat::basic_astrodynamics::JULIAN_DAY_ON_J2000
//             );
//
//     // std::vector< double > gen_input = { 400.0, -70.0, 60.0, 0.0 };
//     double altitude = 400.0E3;  // km
//     double longitude = -70.0 * PI / 180.0;
//     double latitude = 60.0 * PI / 180.0;
//
//     // find space weather file
//     std::string spaceWeatherFilePath = tudat::paths::getTudatTestDataPath( ) + "/swAtmosTestWithAdjust.txt";
//
//     tudat::input_output::solar_activity::SolarActivityDataMap solarActivityData =
//             tudat::input_output::solar_activity::readSolarActivityData( spaceWeatherFilePath );
//
//     // Create atmosphere model using NRLMISE00 input function
//     // Local solar time is set to 16.0 to correspond with testing data!
//     std::function< tudat::aerodynamics::NRLMSISE00Input( double, double, double, double ) > inputFunction =
//             std::bind( &tudat::aerodynamics::nrlmsiseInputFunction,
//                        std::placeholders::_1,
//                        std::placeholders::_2,
//                        std::placeholders::_3,
//                        std::placeholders::_4,
//                        solarActivityData,
//                        true,
//                        16.0 );
//
//     // Create Pointer to NRLMSISE model
//     tudat::aerodynamics::NRLMSISE00Atmosphere atmosphereModel( inputFunction );
//
//     // Verification data
//     std::vector< double > verificationData = { 6.665176904952E+05, 1.138805559752E+08, 1.998210925573E+07, 4.022763585713E+05,
//                                                3.557464994516E+03, 4.074713532757E-15, 3.475312399717E+04, 4.095913268293E+06,
//                                                2.667273209336E+04, 1.250539943561E+03, 1.241416130019E+03 };
//
//     double computedDensity = atmosphereModel.getDensity( altitude, longitude, latitude, time );
//
//     BOOST_CHECK_CLOSE_FRACTION( verificationData[ 5 ] * 1000, computedDensity, 1E-11 );
// }
//
////! Perform NRLMSISE-00 test 22 - Test input function
//// Corresponds to NRLMSISE test 1 but space weather file is used to set solar activity data.
//// Adjustment values (flux qualifier is 1) in space weather file are used.
// BOOST_AUTO_TEST_CASE( test_nrlmise_InputFunction_with_adjustment )
//{
//     //    NRLMSISE00Input gen_data(2030, 172, 29000.0, 16.0, 150.0, 150.0, 4.0);
//     // DD-MM-YY = 21-06-2030 , Hrs-Min-Sec = 8-3-20
//     double julianDate = tudat::basic_astrodynamics::convertCalendarDateToJulianDay< double >( 2030, 6, 21, 8, 3, 20.0 );
//     double time =
//             tudat::basic_astrodynamics::convertJulianDayToSecondsSinceEpoch( julianDate, tudat::basic_astrodynamics::JULIAN_DAY_ON_J2000
//             );
//
//     // std::vector< double > gen_input = { 400.0, -70.0, 60.0, 0.0 };
//     double altitude = 400.0E3;  // km
//     double longitude = -70.0 * PI / 180.0;
//     double latitude = 60.0 * PI / 180.0;
//
//     // find space weather file
//     std::string spaceWeatherFilePath = tudat::paths::getTudatTestDataPath( ) + "/swAtmosTestWithAdjust.txt";
//
//     tudat::input_output::solar_activity::SolarActivityDataMap solarActivityData =
//             tudat::input_output::solar_activity::readSolarActivityData( spaceWeatherFilePath );
//
//     // Create atmosphere model using NRLMISE00 input function
//     // Local solar time is set to 16.0 to correspond with testing data!
//     std::function< tudat::aerodynamics::NRLMSISE00Input( double, double, double, double ) > inputFunction =
//             std::bind( &tudat::aerodynamics::nrlmsiseInputFunction,
//                        std::placeholders::_1,
//                        std::placeholders::_2,
//                        std::placeholders::_3,
//                        std::placeholders::_4,
//                        solarActivityData,
//                        true,
//                        16.0 );
//
//     // Create Pointer to NRLMSISE model
//     tudat::aerodynamics::NRLMSISE00Atmosphere atmosphereModel( inputFunction );
//
//     // Verification data
//     std::vector< double > verificationData = { 6.665176904952E+05, 1.138805559752E+08, 1.998210925573E+07, 4.022763585713E+05,
//                                                3.557464994516E+03, 4.074713532757E-15, 3.475312399717E+04, 4.095913268293E+06,
//                                                2.667273209336E+04, 1.250539943561E+03, 1.241416130019E+03 };
//
//     double computedDensity = atmosphereModel.getDensity( altitude, longitude, latitude, time );
//
//     BOOST_CHECK_CLOSE_FRACTION( verificationData[ 5 ] * 1000, computedDensity, 1E-11 );
// }

BOOST_AUTO_TEST_CASE( testNRLMSISEInPropagation )
// int main( )
{
    using namespace aerodynamics;
    using namespace numerical_integrators;
    using namespace simulation_setup;
    using namespace propagators;
    using namespace basic_mathematics;
    using namespace basic_astrodynamics;
    using namespace orbital_element_conversions;
    using namespace spice_interface;

    // Load Spice kernels.
    loadStandardSpiceKernels( );

    // Set simulation start epoch.
    const double simulationStartEpoch = 0.0;
    const double simulationEndEpoch = 300.0;
    const double fixedStepSize = 1.0;

    // Set Keplerian elements for Capsule.
    Eigen::Vector6d apolloInitialStateInKeplerianElements;
    apolloInitialStateInKeplerianElements( semiMajorAxisIndex ) = spice_interface::getAverageRadius( "Earth" ) + 120.0E3;
    apolloInitialStateInKeplerianElements( eccentricityIndex ) = 0.005;
    apolloInitialStateInKeplerianElements( inclinationIndex ) = unit_conversions::convertDegreesToRadians( 85.3 );
    apolloInitialStateInKeplerianElements( argumentOfPeriapsisIndex ) = unit_conversions::convertDegreesToRadians( 235.7 );
    apolloInitialStateInKeplerianElements( longitudeOfAscendingNodeIndex ) = unit_conversions::convertDegreesToRadians( 23.4 );
    apolloInitialStateInKeplerianElements( trueAnomalyIndex ) = unit_conversions::convertDegreesToRadians( 139.87 );

    // Convert apollo state from Keplerian elements to Cartesian elements.
    const double earthGravitationalParameter = getBodyGravitationalParameter( "Earth" );
    const Eigen::Vector6d apolloInitialState =
            convertKeplerianToCartesianElements( apolloInitialStateInKeplerianElements, earthGravitationalParameter );

    // Define simulation body settings.
    BodyListSettings bodySettings = getDefaultBodySettings( { "Earth", "Moon" }, "Earth", "ECLIPJ2000" );
    bodySettings.at( "Earth" )->gravityFieldSettings = centralGravityFromSpiceSettings( );
    bodySettings.at( "Earth" )->atmosphereSettings =
            std::make_shared< simulation_setup::NRLMSISE00AtmosphereSettings >( paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt", 0 );
    bodySettings.at( "Earth" )->shapeModelSettings =
            std::make_shared< simulation_setup::OblateSphericalBodyShapeSettings >( 6378137.0, 1.0 / 298.257223563 );

    // Create Earth object
    simulation_setup::SystemOfBodies bodies = simulation_setup::createSystemOfBodies( bodySettings );

    // Create vehicle objects.
    bodies.createEmptyBody( "Apollo" );
    bodies.at( "Apollo" )->setConstantBodyMass( 2000.0 );

    // Create vehicle aerodynamic coefficients
    double referenceArea = 4.0;
    double aerodynamicCoefficient = 1.2;
    std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings =
            std::make_shared< ConstantAerodynamicCoefficientSettings >(
                    referenceArea, aerodynamicCoefficient * Eigen::Vector3d::UnitX( ), negative_aerodynamic_frame_coefficients );

    // Create and set aerodynamic coefficients object
    bodies.at( "Apollo" )
            ->setAerodynamicCoefficientInterface(
                    createAerodynamicCoefficientInterface( aerodynamicCoefficientSettings, "Apollo", bodies ) );

    // Define propagator settings variables.
    SelectedAccelerationMap accelerationMap;
    std::vector< std::string > bodiesToPropagate;
    std::vector< std::string > centralBodies;

    // Define acceleration model settings.
    std::map< std::string, std::vector< std::shared_ptr< AccelerationSettings > > > accelerationsOfApollo;
    accelerationsOfApollo[ "Earth" ].push_back( std::make_shared< AccelerationSettings >( point_mass_gravity ) );
    accelerationsOfApollo[ "Earth" ].push_back( std::make_shared< AccelerationSettings >( aerodynamic ) );
    accelerationsOfApollo[ "Moon" ].push_back( std::make_shared< AccelerationSettings >( point_mass_gravity ) );
    accelerationMap[ "Apollo" ] = accelerationsOfApollo;

    bodiesToPropagate.push_back( "Apollo" );
    centralBodies.push_back( "Earth" );

    // Set initial state
    Eigen::Vector6d systemInitialState = apolloInitialState;

    // Define list of dependent variables to save.
    std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariables;
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( altitude_dependent_variable, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( local_density_dependent_variable, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( body_fixed_relative_spherical_position, "Apollo", "Earth" ) );
    dependentVariables.push_back( std::make_shared< SingleDependentVariableSaveSettings >( nrlmsise_input_data, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( geodetic_latitude_dependent_variable, "Apollo", "Earth" ) );

    // Create acceleration models and propagation settings.
    basic_astrodynamics::AccelerationMap accelerationModelMap =
            createAccelerationModelsMap( bodies, accelerationMap, bodiesToPropagate, centralBodies );

    std::shared_ptr< IntegratorSettings<> > integratorSettings = std::make_shared< IntegratorSettings<> >( rungeKutta4, fixedStepSize );

    std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
            std::make_shared< TranslationalStatePropagatorSettings< double > >(
                    centralBodies,
                    accelerationModelMap,
                    bodiesToPropagate,
                    systemInitialState,
                    simulationStartEpoch,
                    integratorSettings,
                    std::make_shared< propagators::PropagationTimeTerminationSettings >( simulationEndEpoch ),
                    cowell,
                    dependentVariables );

    propagatorSettings->getPrintSettings( )->setPrintDependentVariableData( true );

    // Create simulation object and propagate dynamics.
    SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );

    std::map< double, Eigen::Matrix< double, Eigen::Dynamic, 1 > > dependentVariableOutput =
            dynamicsSimulator.getDependentVariableHistory( );

    BOOST_REQUIRE( dynamicsSimulator.integrationCompletedSuccessfully( ) );
    BOOST_REQUIRE( !dependentVariableOutput.empty( ) );
    BOOST_CHECK_EQUAL( dependentVariableOutput.rbegin( )->first, simulationEndEpoch );
    auto nrlmsiseInputFunction =
            std::dynamic_pointer_cast< NRLMSISE00Atmosphere >( bodies.at( "Earth" )->getAtmosphereModel( ) )->getNrlmsise00InputFunction( );

    for( auto it : dependentVariableOutput )
    {
        double altitude = it.second( 0 );
        double density = it.second( 1 );
        Eigen::Vector3d sphericalPosition = it.second.segment( 2, 3 );
        Eigen::VectorXd nrlmsiseInputVector = it.second.segment( 5, 17 );
        double geodeticLatitude = it.second( 22 );
        NRLMSISE00Input inputData = nrlmsiseInputFunction( altitude, sphericalPosition( 2 ), geodeticLatitude, it.first );
        BOOST_CHECK( it.second.allFinite( ) );
        BOOST_CHECK_GT( density, 0.0 );

        BOOST_CHECK_EQUAL( nrlmsiseInputVector( 0 ), inputData.year );
        BOOST_CHECK_EQUAL( nrlmsiseInputVector( 1 ), inputData.dayOfTheYear );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 2 ), inputData.secondOfTheDay, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 3 ) * 1000.0, altitude, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 4 ), geodeticLatitude * 180.0 / mathematical_constants::PI, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 5 ), sphericalPosition( 2 ) * 180.0 / mathematical_constants::PI, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 6 ), inputData.localSolarTime, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 7 ), inputData.f107, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 8 ), inputData.f107a, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 9 ), inputData.apDaily, 1.0E-14 );
        BOOST_REQUIRE_EQUAL( inputData.apVector.size( ), 7 );
        for( int i = 0; i < 7; i++ )
        {
            BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 10 + i ), inputData.apVector.at( i ), 1.0E-14 );
        }

        // Print input data with full precision for only the last iteration
        if( it.first == dependentVariableOutput.rbegin( )->first )
        {
            std::cout << std::fixed << std::setprecision( 16 ) << "Year: " << nrlmsiseInputVector( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Day of the year: " << nrlmsiseInputVector( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Second of the day: " << nrlmsiseInputVector( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Altitude: " << nrlmsiseInputVector( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Latitude: " << nrlmsiseInputVector( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Longitude: " << nrlmsiseInputVector( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Local solar time: " << nrlmsiseInputVector( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "F107: " << nrlmsiseInputVector( 7 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "F107a: " << nrlmsiseInputVector( 8 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap daily: " << nrlmsiseInputVector( 9 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 7 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 8 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 9 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 10 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 11 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 12 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 13 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 14 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 15 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 16 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 17 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 18 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 19 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 20 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 21 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 22 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 23 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Density: " << density << std::endl;
        }

        BOOST_CHECK_EQUAL( inputData.f107, 130.1 );
        BOOST_CHECK_EQUAL( inputData.f107a, 166.2 );
        BOOST_CHECK_EQUAL( inputData.apDaily, 30 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 0 ), 30 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 1 ), 0 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 2 ), 0 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 3 ), 0 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 4 ), 0 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 5 ), 0 );
        BOOST_CHECK_EQUAL( inputData.apVector.at( 6 ), 0 );
        //
        double manualDensity =
                std::dynamic_pointer_cast< NRLMSISE00Atmosphere >( bodies.at( "Earth" )->getAtmosphereModel( ) )
                        ->getDensity(
                                altitude, sphericalPosition( 2 ), geodeticLatitude, spice_interface::getApproximateUtcFromTdb( it.first ) );
        BOOST_CHECK_CLOSE_FRACTION( density, manualDensity, 1.0E-14 );

        //        std::copy( inputData_.switches.begin( ), inputData_.switches.end( ), flags_.switches );
        //
        //
        //        gtd7(&input_, &flags, &output );
        //
        //        // Retrieve density and temperature
        //        double reconstructeDensity_ = output_.d[ 5 ] * 1000.0;
    }
}

BOOST_AUTO_TEST_CASE( testNRLMSISEInPropagationStormLikeConditions )
// int main( )
{
    using namespace aerodynamics;
    using namespace numerical_integrators;
    using namespace simulation_setup;
    using namespace propagators;
    using namespace basic_mathematics;
    using namespace basic_astrodynamics;
    using namespace orbital_element_conversions;
    using namespace spice_interface;

    // Load Spice kernels.
    loadStandardSpiceKernels( );

    // Set simulation start epoch.
    const double simulationStartEpoch = 0.0;
    const double simulationEndEpoch = 300.0;
    const double fixedStepSize = 1.0;

    // Set Keplerian elements for Capsule.
    Eigen::Vector6d apolloInitialStateInKeplerianElements;
    apolloInitialStateInKeplerianElements( semiMajorAxisIndex ) = spice_interface::getAverageRadius( "Earth" ) + 120.0E3;
    apolloInitialStateInKeplerianElements( eccentricityIndex ) = 0.005;
    apolloInitialStateInKeplerianElements( inclinationIndex ) = unit_conversions::convertDegreesToRadians( 85.3 );
    apolloInitialStateInKeplerianElements( argumentOfPeriapsisIndex ) = unit_conversions::convertDegreesToRadians( 235.7 );
    apolloInitialStateInKeplerianElements( longitudeOfAscendingNodeIndex ) = unit_conversions::convertDegreesToRadians( 23.4 );
    apolloInitialStateInKeplerianElements( trueAnomalyIndex ) = unit_conversions::convertDegreesToRadians( 139.87 );

    // Convert apollo state from Keplerian elements to Cartesian elements.
    const double earthGravitationalParameter = getBodyGravitationalParameter( "Earth" );
    const Eigen::Vector6d apolloInitialState =
            convertKeplerianToCartesianElements( apolloInitialStateInKeplerianElements, earthGravitationalParameter );

    // Define simulation body settings.
    BodyListSettings bodySettings = getDefaultBodySettings( { "Earth", "Moon" }, "Earth", "ECLIPJ2000" );
    bodySettings.at( "Earth" )->gravityFieldSettings = centralGravityFromSpiceSettings( );
    bodySettings.at( "Earth" )->atmosphereSettings =
            std::make_shared< simulation_setup::NRLMSISE00AtmosphereSettings >( paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt", 1 );
    bodySettings.at( "Earth" )->shapeModelSettings =
            std::make_shared< simulation_setup::OblateSphericalBodyShapeSettings >( 6378137.0, 1.0 / 298.257223563 );

    // Create Earth object
    simulation_setup::SystemOfBodies bodies = simulation_setup::createSystemOfBodies( bodySettings );

    // Create vehicle objects.
    bodies.createEmptyBody( "Apollo" );
    bodies.at( "Apollo" )->setConstantBodyMass( 2000.0 );

    // Create vehicle aerodynamic coefficients
    double referenceArea = 4.0;
    double aerodynamicCoefficient = 1.2;
    std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings =
            std::make_shared< ConstantAerodynamicCoefficientSettings >(
                    referenceArea, aerodynamicCoefficient * Eigen::Vector3d::UnitX( ), negative_aerodynamic_frame_coefficients );

    // Create and set aerodynamic coefficients object
    bodies.at( "Apollo" )
            ->setAerodynamicCoefficientInterface(
                    createAerodynamicCoefficientInterface( aerodynamicCoefficientSettings, "Apollo", bodies ) );

    // Define propagator settings variables.
    SelectedAccelerationMap accelerationMap;
    std::vector< std::string > bodiesToPropagate;
    std::vector< std::string > centralBodies;

    // Define acceleration model settings.
    std::map< std::string, std::vector< std::shared_ptr< AccelerationSettings > > > accelerationsOfApollo;
    accelerationsOfApollo[ "Earth" ].push_back( std::make_shared< AccelerationSettings >( point_mass_gravity ) );
    accelerationsOfApollo[ "Earth" ].push_back( std::make_shared< AccelerationSettings >( aerodynamic ) );
    accelerationsOfApollo[ "Moon" ].push_back( std::make_shared< AccelerationSettings >( point_mass_gravity ) );
    accelerationMap[ "Apollo" ] = accelerationsOfApollo;

    bodiesToPropagate.push_back( "Apollo" );
    centralBodies.push_back( "Earth" );

    // Set initial state
    Eigen::Vector6d systemInitialState = apolloInitialState;

    // Define list of dependent variables to save.
    std::vector< std::shared_ptr< SingleDependentVariableSaveSettings > > dependentVariables;
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( altitude_dependent_variable, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( local_density_dependent_variable, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( body_fixed_relative_spherical_position, "Apollo", "Earth" ) );
    dependentVariables.push_back( std::make_shared< SingleDependentVariableSaveSettings >( nrlmsise_input_data, "Apollo", "Earth" ) );
    dependentVariables.push_back(
            std::make_shared< SingleDependentVariableSaveSettings >( geodetic_latitude_dependent_variable, "Apollo", "Earth" ) );

    // Create acceleration models and propagation settings.
    basic_astrodynamics::AccelerationMap accelerationModelMap =
            createAccelerationModelsMap( bodies, accelerationMap, bodiesToPropagate, centralBodies );

    std::shared_ptr< IntegratorSettings<> > integratorSettings = std::make_shared< IntegratorSettings<> >( rungeKutta4, fixedStepSize );

    std::shared_ptr< TranslationalStatePropagatorSettings< double > > propagatorSettings =
            std::make_shared< TranslationalStatePropagatorSettings< double > >(
                    centralBodies,
                    accelerationModelMap,
                    bodiesToPropagate,
                    systemInitialState,
                    simulationStartEpoch,
                    integratorSettings,
                    std::make_shared< propagators::PropagationTimeTerminationSettings >( simulationEndEpoch ),
                    cowell,
                    dependentVariables );

    // Create simulation object and propagate dynamics.
    SingleArcDynamicsSimulator<> dynamicsSimulator( bodies, propagatorSettings );

    std::map< double, Eigen::Matrix< double, Eigen::Dynamic, 1 > > dependentVariableOutput =
            dynamicsSimulator.getDependentVariableHistory( );

    BOOST_REQUIRE( dynamicsSimulator.integrationCompletedSuccessfully( ) );
    BOOST_REQUIRE( !dependentVariableOutput.empty( ) );
    BOOST_CHECK_EQUAL( dependentVariableOutput.rbegin( )->first, simulationEndEpoch );
    auto nrlmsiseInputFunction =
            std::dynamic_pointer_cast< NRLMSISE00Atmosphere >( bodies.at( "Earth" )->getAtmosphereModel( ) )->getNrlmsise00InputFunction( );

    for( auto it : dependentVariableOutput )
    {
        double altitude = it.second( 0 );
        double density = it.second( 1 );
        Eigen::Vector3d sphericalPosition = it.second.segment( 2, 3 );
        Eigen::VectorXd nrlmsiseInputVector = it.second.segment( 5, 17 );
        double geodeticLatitude = it.second( 22 );
        NRLMSISE00Input inputData = nrlmsiseInputFunction( altitude, sphericalPosition( 2 ), geodeticLatitude, it.first );
        BOOST_CHECK( it.second.allFinite( ) );
        BOOST_CHECK_GT( density, 0.0 );

        BOOST_CHECK_EQUAL( nrlmsiseInputVector( 0 ), inputData.year );
        BOOST_CHECK_EQUAL( nrlmsiseInputVector( 1 ), inputData.dayOfTheYear );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 2 ), inputData.secondOfTheDay, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 3 ) * 1000.0, altitude, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 4 ), geodeticLatitude * 180.0 / mathematical_constants::PI, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 5 ), sphericalPosition( 2 ) * 180.0 / mathematical_constants::PI, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 6 ), inputData.localSolarTime, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 7 ), inputData.f107, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 8 ), inputData.f107a, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 9 ), inputData.apDaily, 1.0E-14 );
        BOOST_REQUIRE_EQUAL( inputData.apVector.size( ), 7 );
        for( int i = 0; i < 7; i++ )
        {
            BOOST_CHECK_CLOSE_FRACTION( nrlmsiseInputVector( 10 + i ), inputData.apVector.at( i ), 1.0E-14 );
        }

        // Print input data with full precision
        if( it.first == dependentVariableOutput.rbegin( )->first )
        {
            std::cout << std::fixed << std::setprecision( 16 ) << "Year: " << nrlmsiseInputVector( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Day of the year: " << nrlmsiseInputVector( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Second of the day: " << nrlmsiseInputVector( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Altitude: " << nrlmsiseInputVector( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Latitude: " << nrlmsiseInputVector( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Longitude: " << nrlmsiseInputVector( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Local solar time: " << nrlmsiseInputVector( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "F107: " << nrlmsiseInputVector( 7 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "F107a: " << nrlmsiseInputVector( 8 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap daily: " << nrlmsiseInputVector( 9 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Ap vector: " << inputData.apVector.at( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 0 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 1 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 2 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 3 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 4 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 5 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 6 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 7 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 8 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 9 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 10 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 11 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 12 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 13 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 14 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 15 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 16 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 17 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 18 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 19 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 20 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 21 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 22 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Switches: " << inputData.switches.at( 23 ) << std::endl;
            std::cout << std::fixed << std::setprecision( 16 ) << "Density: " << density << std::endl;
        }

        BOOST_CHECK_EQUAL( inputData.f107, 130.1 );
        BOOST_CHECK_EQUAL( inputData.f107a, 166.2 );
        BOOST_CHECK_EQUAL( inputData.apDaily, 30 );
        const std::vector< double > expectedAp = { 30.0, 32.0, 18.0, 27.0, 39.0, 34.5, 19.25 };
        BOOST_CHECK_EQUAL_COLLECTIONS( inputData.apVector.begin( ), inputData.apVector.end( ), expectedAp.begin( ), expectedAp.end( ) );

        double manualDensity =
                std::dynamic_pointer_cast< NRLMSISE00Atmosphere >( bodies.at( "Earth" )->getAtmosphereModel( ) )
                        ->getDensity(
                                altitude, sphericalPosition( 2 ), geodeticLatitude, spice_interface::getApproximateUtcFromTdb( it.first ) );
        BOOST_CHECK_CLOSE_FRACTION( density, manualDensity, 1.0E-14 );
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
