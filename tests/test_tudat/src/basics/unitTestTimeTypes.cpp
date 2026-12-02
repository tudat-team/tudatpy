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

#include <cmath>
#include <limits>
#include <tuple>
#include <vector>

#include <boost/test/included/unit_test.hpp>

#include "tudat/basics/testMacros.h"
#include "tudat/basics/timeType.h"
#include "tudat/astro/basic_astro/dateTime.h"

#include "tudat/math/basic/mathematicalConstants.h"

namespace tudat
{
namespace unit_tests
{

BOOST_AUTO_TEST_SUITE( test_time_type )

using namespace mathematical_constants;
using namespace basic_astrodynamics;

//! Test if Time objects cast to the expected precision
BOOST_AUTO_TEST_CASE( testTimeBasicCasts )
{
    Time testTime( 2, LONG_PI );

    // Test if Time casts to double/long double at the expected precision
    {
        BOOST_CHECK_CLOSE_FRACTION( testTime.getSeconds< long double >( ),
                                    2.0L * TIME_NORMALIZATION_TERM + LONG_PI,
                                    std::numeric_limits< long double >::epsilon( ) );
        BOOST_CHECK_CLOSE_FRACTION(
                testTime.getSeconds< double >( ), 2.0 * TIME_NORMALIZATION_TERM + PI, std::numeric_limits< double >::epsilon( ) );

        BOOST_CHECK_CLOSE_FRACTION( static_cast< long double >( testTime ),
                                    2.0L * TIME_NORMALIZATION_TERM + LONG_PI,
                                    std::numeric_limits< long double >::epsilon( ) );
        BOOST_CHECK_CLOSE_FRACTION(
                static_cast< double >( testTime ), 2.0 * TIME_NORMALIZATION_TERM + PI, std::numeric_limits< double >::epsilon( ) );
    }

    // Test if Time pre-/post-multiplies Eigen vectors at expected level of precision
    {
        Eigen::Vector3d testVector = ( Eigen::Vector3d( ) << 4.5, 4.5, 4.5 ).finished( );
        Eigen::Matrix< long double, 3, 1 > testVectorLong = ( Eigen::Matrix< long double, 3, 1 >( ) << 4.5L, 4.5L, 4.5L ).finished( );

        Eigen::Vector3d multipliedTestVector = testTime * testVector;
        Eigen::Matrix< long double, 3, 1 > multipliedTestVectorLong = testTime * testVectorLong;

        for( unsigned int i = 0; i < 3; i++ )
        {
            BOOST_CHECK_CLOSE_FRACTION(
                    multipliedTestVector( i ), multipliedTestVectorLong( i ), std::numeric_limits< double >::epsilon( ) );
            BOOST_CHECK_CLOSE_FRACTION( 4.5L * ( 2.0L * TIME_NORMALIZATION_TERM + LONG_PI ),
                                        multipliedTestVectorLong( i ),
                                        std::numeric_limits< long double >::epsilon( ) );
        }

        multipliedTestVector = testVector * testTime;
        multipliedTestVectorLong = testVectorLong * testTime;

        for( unsigned int i = 0; i < 3; i++ )
        {
            BOOST_CHECK_CLOSE_FRACTION(
                    multipliedTestVector( i ), multipliedTestVectorLong( i ), std::numeric_limits< double >::epsilon( ) );
            BOOST_CHECK_CLOSE_FRACTION( 4.5L * ( 2.0L * TIME_NORMALIZATION_TERM + LONG_PI ),
                                        multipliedTestVectorLong( i ),
                                        std::numeric_limits< long double >::epsilon( ) );
        }
    }
}

//! Test if time saves/retrieves entries at the expected level of precision.
BOOST_AUTO_TEST_CASE( testTimeContentsPrecision )
{
    int numberOfDays = 759;
    long double numberOfSeconds = 2.0L * TIME_NORMALIZATION_TERM + LONG_PI;

    Time testTime( numberOfDays, numberOfSeconds );
    BOOST_CHECK_EQUAL( testTime.getFullPeriods( ), numberOfDays + 2 );
    BOOST_CHECK_CLOSE_FRACTION(
            testTime.getSecondsIntoFullPeriod( ), LONG_PI, TIME_NORMALIZATION_TERM * std::numeric_limits< long double >::epsilon( ) );

    numberOfSeconds = -2.0L * TIME_NORMALIZATION_TERM + LONG_PI;

    Time testTime2 = Time( numberOfDays, numberOfSeconds );
    BOOST_CHECK_EQUAL( testTime2.getFullPeriods( ), numberOfDays - 2 );
    BOOST_CHECK_CLOSE_FRACTION(
            testTime2.getSecondsIntoFullPeriod( ), LONG_PI, TIME_NORMALIZATION_TERM * std::numeric_limits< long double >::epsilon( ) );

    Time testTime3 = testTime2;
    BOOST_CHECK_EQUAL( testTime2.getSecondsIntoFullPeriod( ), testTime3.getSecondsIntoFullPeriod( ) );
    BOOST_CHECK_EQUAL( testTime2.getFullPeriods( ), testTime3.getFullPeriods( ) );

    numberOfSeconds = -2.0L * TIME_NORMALIZATION_TERM - LONG_PI;

    Time testTime4 = Time( numberOfDays, numberOfSeconds );
    BOOST_CHECK_EQUAL( testTime4.getFullPeriods( ), numberOfDays - 3 );
    BOOST_CHECK_CLOSE_FRACTION( testTime4.getSecondsIntoFullPeriod( ),
                                TIME_NORMALIZATION_TERM - LONG_PI,
                                TIME_NORMALIZATION_TERM * std::numeric_limits< long double >::epsilon( ) );
}

//! Test basic arithmetic operations of time object
BOOST_AUTO_TEST_CASE( testArithmeticOperations )
{
    {
        // Define Time test values
        int numberOfDays1 = 759;
        long double numberOfSeconds1 = 2566.8309405984728595902;
        int correctionPeriods1 = numberOfSeconds1 / TIME_NORMALIZATION_INTEGER_TERM;
        Time inputTime1( numberOfDays1, numberOfSeconds1 );
        long double inputLongDouble1 = static_cast< long double >( numberOfDays1 ) * TIME_NORMALIZATION_TERM + numberOfSeconds1;

        int numberOfDays2 = 29709787;
        long double numberOfSeconds2 = 1432.48492385475949349;
        int correctionPeriods2 = numberOfSeconds1 / TIME_NORMALIZATION_INTEGER_TERM;
        Time inputTime2( numberOfDays2, numberOfSeconds2 );
        long double inputLongDouble2 = static_cast< long double >( numberOfDays2 ) * TIME_NORMALIZATION_TERM + numberOfSeconds2;
        int correctionPeriods = ( numberOfSeconds1 + numberOfSeconds2 ) / TIME_NORMALIZATION_INTEGER_TERM;
        int correctionPeriodsDifference = ( numberOfSeconds1 - numberOfSeconds2 ) / TIME_NORMALIZATION_INTEGER_TERM + 1;

        Time outputTime;

        // Test Time additions
        {
            outputTime = inputTime1 + inputTime2;
            BOOST_CHECK_EQUAL( numberOfDays1 + numberOfDays2 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + numberOfSeconds2 - static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );
            outputTime = inputTime1;
            outputTime += inputTime2;
            BOOST_CHECK_EQUAL( numberOfDays1 + numberOfDays2 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + numberOfSeconds2 - static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );
        }

        // Test addition between doubles and Time
        {
            outputTime = inputTime1 + numberOfSeconds2;
            BOOST_CHECK_EQUAL( numberOfDays1 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + numberOfSeconds2 - static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputTime1;
            outputTime += numberOfSeconds2;
            BOOST_CHECK_EQUAL( numberOfDays1 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + numberOfSeconds2 - static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = numberOfSeconds2 + inputTime1;
            BOOST_CHECK_EQUAL( numberOfDays1 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + numberOfSeconds2 - static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            // Check whether addition between doubles and Time retains accuracy of Time
            outputTime = inputTime1 + inputLongDouble2;
            BOOST_CHECK_EQUAL( numberOfDays1 + numberOfDays2 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + ( inputLongDouble2 - static_cast< long double >( numberOfDays2 ) * TIME_NORMALIZATION_TERM ) -
                            static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputLongDouble2 + inputTime1;
            BOOST_CHECK_EQUAL( numberOfDays1 + numberOfDays2 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + ( inputLongDouble2 - static_cast< long double >( numberOfDays2 ) * TIME_NORMALIZATION_TERM ) -
                            static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputTime1;
            outputTime += inputLongDouble2;
            BOOST_CHECK_EQUAL( numberOfDays1 + numberOfDays2 + correctionPeriods, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds1 + ( inputLongDouble2 - static_cast< long double >( numberOfDays2 ) * TIME_NORMALIZATION_TERM ) -
                            static_cast< long double >( correctionPeriods ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );
        }

        // Test subtractions of Time objects
        {
            outputTime = inputTime2 - inputTime1;
            BOOST_CHECK_EQUAL( numberOfDays2 - numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( numberOfSeconds2 - numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );
            outputTime = inputTime2;
            outputTime -= inputTime1;
            BOOST_CHECK_EQUAL( numberOfDays2 - numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( numberOfSeconds2 - numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );
        }

        // Test subtraction between doubles and Time
        {
            outputTime = inputTime2 - numberOfSeconds1;
            BOOST_CHECK_EQUAL( numberOfDays2 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( numberOfSeconds2 - numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputTime2;
            outputTime -= numberOfSeconds1;
            BOOST_CHECK_EQUAL( numberOfDays2 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( numberOfSeconds2 - numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );

            outputTime = numberOfSeconds2 - inputTime1;
            BOOST_CHECK_EQUAL( -numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( numberOfSeconds2 - numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputTime2 - inputLongDouble1;
            BOOST_CHECK_EQUAL( numberOfDays2 - numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds2 - ( inputLongDouble1 - static_cast< long double >( numberOfDays1 ) * TIME_NORMALIZATION_TERM ) +
                            static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputTime2;
            outputTime -= inputLongDouble1;
            BOOST_CHECK_EQUAL( numberOfDays2 - numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    numberOfSeconds2 - ( inputLongDouble1 - static_cast< long double >( numberOfDays1 ) * TIME_NORMALIZATION_TERM ) +
                            static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                    outputTime.getSecondsIntoFullPeriod( ),
                    std::numeric_limits< long double >::epsilon( ) );

            outputTime = inputLongDouble2 - inputTime1;
            BOOST_CHECK_EQUAL( numberOfDays2 - numberOfDays1 - correctionPeriodsDifference, outputTime.getFullPeriods( ) );
            BOOST_CHECK_CLOSE_FRACTION( ( inputLongDouble2 - static_cast< long double >( numberOfDays2 ) * TIME_NORMALIZATION_TERM ) -
                                                numberOfSeconds1 +
                                                static_cast< long double >( correctionPeriodsDifference ) * TIME_NORMALIZATION_TERM,
                                        outputTime.getSecondsIntoFullPeriod( ),
                                        std::numeric_limits< long double >::epsilon( ) );
        }
    }

    // Test division of Time by double/long double values
    {
        // Define Time test values
        Time testTime( 2, LONG_PI );

        Time dividedTime = testTime / 2.0L;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 1 );
        BOOST_CHECK_CLOSE_FRACTION(
                dividedTime.getSecondsIntoFullPeriod( ), LONG_PI / 2.0L, 2.0 * std::numeric_limits< long double >::epsilon( ) );

        dividedTime = testTime / 2.0;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 1 );
        BOOST_CHECK_CLOSE_FRACTION(
                dividedTime.getSecondsIntoFullPeriod( ), LONG_PI / 2.0L, 2.0 * std::numeric_limits< double >::epsilon( ) );

        dividedTime = testTime / 3.0L;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 0 );
        BOOST_CHECK_CLOSE_FRACTION( dividedTime.getSecondsIntoFullPeriod( ),
                                    LONG_PI / 3.0L + TIME_NORMALIZATION_TERM * 2.0L / 3.0L,
                                    2.0 * std::numeric_limits< long double >::epsilon( ) );
        dividedTime = testTime / 3.0;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 0 );
        BOOST_CHECK_CLOSE_FRACTION( dividedTime.getSecondsIntoFullPeriod( ),
                                    LONG_PI / 3.0L + TIME_NORMALIZATION_TERM * 2.0L / 3.0L,
                                    2.0 * std::numeric_limits< double >::epsilon( ) );

        testTime = Time( 9, 8.0 * LONG_PI );
        dividedTime = testTime / 2.0L;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 4 );
        BOOST_CHECK_CLOSE_FRACTION( dividedTime.getSecondsIntoFullPeriod( ),
                                    LONG_PI * 4.0L + TIME_NORMALIZATION_TERM / 2.0L,
                                    2.0 * std::numeric_limits< long double >::epsilon( ) );
        dividedTime = testTime / 2.0;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 4 );
        BOOST_CHECK_CLOSE_FRACTION( dividedTime.getSecondsIntoFullPeriod( ),
                                    LONG_PI * 4.0L + TIME_NORMALIZATION_TERM / 2.0L,
                                    2.0 * std::numeric_limits< double >::epsilon( ) );

        dividedTime = testTime / 3.0L;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 3 );
        BOOST_CHECK_CLOSE_FRACTION(
                dividedTime.getSecondsIntoFullPeriod( ), LONG_PI * 8.0L / 3.0L, 2.0 * std::numeric_limits< long double >::epsilon( ) );
        dividedTime = testTime / 3.0;
        BOOST_CHECK_EQUAL( dividedTime.getFullPeriods( ), 3 );
        BOOST_CHECK_CLOSE_FRACTION(
                dividedTime.getSecondsIntoFullPeriod( ), LONG_PI * 8.0L / 3.0L, 2.0 * std::numeric_limits< double >::epsilon( ) );
    }

    // Test multiplication of Time by double/long double values
    {
        long double additionValue = TIME_NORMALIZATION_TERM / 3.0L;
        Time testTime( 5, additionValue + LONG_PI );
        Time multipliedTime = testTime * 2.0L;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 10 );
        BOOST_CHECK_CLOSE_FRACTION( multipliedTime.getSecondsIntoFullPeriod( ),
                                    additionValue * 2.0L + LONG_PI * 2.0L,
                                    2.0 * std::numeric_limits< long double >::epsilon( ) );

        multipliedTime = testTime * 3.0L;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 16 );
        BOOST_CHECK_CLOSE_FRACTION(
                multipliedTime.getSecondsIntoFullPeriod( ), LONG_PI * 3.0L, 200.0 * std::numeric_limits< long double >::epsilon( ) );

        multipliedTime = 2.0L * testTime;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 10 );
        BOOST_CHECK_CLOSE_FRACTION( multipliedTime.getSecondsIntoFullPeriod( ),
                                    additionValue * 2.0L + LONG_PI * 2.0L,
                                    2.0 * std::numeric_limits< long double >::epsilon( ) );

        multipliedTime = 3.0L * testTime;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 16 );
        BOOST_CHECK_CLOSE_FRACTION(
                multipliedTime.getSecondsIntoFullPeriod( ), LONG_PI * 3.0L, 200.0 * std::numeric_limits< long double >::epsilon( ) );

        multipliedTime = testTime * 2.0;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 10 );
        BOOST_CHECK_CLOSE_FRACTION( multipliedTime.getSecondsIntoFullPeriod( ),
                                    additionValue * 2.0L + LONG_PI * 2.0L,
                                    2.0 * std::numeric_limits< double >::epsilon( ) );

        multipliedTime = testTime * 3.0;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 16 );
        BOOST_CHECK_CLOSE_FRACTION(
                multipliedTime.getSecondsIntoFullPeriod( ), PI * 3.0, TIME_NORMALIZATION_TERM * std::numeric_limits< double >::epsilon( ) );

        multipliedTime = 2.0 * testTime;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 10 );
        BOOST_CHECK_CLOSE_FRACTION( multipliedTime.getSecondsIntoFullPeriod( ),
                                    additionValue * 2.0L + LONG_PI * 2.0L,
                                    2.0 * std::numeric_limits< double >::epsilon( ) );

        multipliedTime = 3.0 * testTime;
        BOOST_CHECK_EQUAL( multipliedTime.getFullPeriods( ), 16 );
        BOOST_CHECK_CLOSE_FRACTION(
                multipliedTime.getSecondsIntoFullPeriod( ), PI * 3.0, TIME_NORMALIZATION_TERM * std::numeric_limits< double >::epsilon( ) );
    }
}

//! Test if the comparison operators defined for the Time object function correctly
BOOST_AUTO_TEST_CASE( testComparisonOperators )
{
    for( unsigned int i = 0; i < 4; i++ )
    {
        // Define test time (same for each test)
        int numberOfDays = 759;
        long double numberOfSeconds = 2.0L * TIME_NORMALIZATION_TERM + LONG_PI;

        Time testTime( numberOfDays, numberOfSeconds );
        double testTimeDouble = testTime.getSeconds< double >( );
        long double testTimeLongDouble = testTime.getSeconds< long double >( );

        // Define test time (different values for each test)
        Time testTime2 = TUDAT_NAN;
        double testTimeDouble2 = TUDAT_NAN;
        long double testTimeLongDouble2 = TUDAT_NAN;

        // Check comparison if only seconds is larger
        if( i == 0 )
        {
            testTime2 = Time( numberOfDays, numberOfSeconds + 1.0L );
            testTimeDouble2 = testTime.getSeconds< double >( ) + 1.0;
            testTimeLongDouble2 = testTime.getSeconds< long double >( ) + 1.0L;
        }
        // Check comparison if only hours is larger
        else if( i == 1 )
        {
            testTime2 = Time( numberOfDays + 3, numberOfSeconds );
            testTimeDouble2 = testTime.getSeconds< double >( ) + 3.0 * TIME_NORMALIZATION_TERM;
            testTimeLongDouble2 = testTime.getSeconds< long double >( ) + 3.0L * TIME_NORMALIZATION_TERM;
        }
        // Check comparison if hours is larger and seconds is larger
        else if( i == 2 )
        {
            testTime2 = Time( numberOfDays + 3, numberOfSeconds + 1.0L );
            testTimeDouble2 = testTime.getSeconds< double >( ) + 3.0 * TIME_NORMALIZATION_TERM + 1.0;
            testTimeLongDouble2 = testTime.getSeconds< long double >( ) + 3.0L * TIME_NORMALIZATION_TERM + 1.0L;
        }
        // Check comparison if hours is larger and seconds is smaller
        else if( i == 3 )
        {
            testTime2 = Time( numberOfDays + 3, numberOfSeconds - 1.0L );
            testTimeDouble2 = testTime.getSeconds< double >( ) + 3.0 * TIME_NORMALIZATION_TERM - 1.0;
            testTimeLongDouble2 = testTime.getSeconds< long double >( ) + 3.0L * TIME_NORMALIZATION_TERM - 1.0L;
        }

        // Check equals comparison
        BOOST_CHECK( testTime == testTimeDouble );
        BOOST_CHECK( testTime == testTimeLongDouble );
        BOOST_CHECK( testTime == testTime );

        BOOST_CHECK( testTimeDouble == testTime );
        BOOST_CHECK( testTimeLongDouble == testTime );
        BOOST_CHECK( testTimeLongDouble == testTime );

        BOOST_CHECK( !( testTime2 == testTime ) );
        BOOST_CHECK( !( testTime2 == testTimeDouble ) );
        BOOST_CHECK( !( testTime2 == testTimeLongDouble ) );
        BOOST_CHECK( !( testTime2 == testTime ) );

        BOOST_CHECK( !( testTimeDouble == testTime2 ) );
        BOOST_CHECK( !( testTimeLongDouble == testTime2 ) );
        BOOST_CHECK( !( testTimeLongDouble == testTime2 ) );

        // Check not-equals comparison
        BOOST_CHECK( testTime2 != testTimeDouble );
        BOOST_CHECK( testTime2 != testTimeLongDouble );
        BOOST_CHECK( testTime2 != testTime );

        BOOST_CHECK( testTimeDouble != testTime2 );
        BOOST_CHECK( testTimeLongDouble != testTime2 );
        BOOST_CHECK( testTime != testTime2 );

        // Check strict greater than
        BOOST_CHECK( testTime2 > testTimeDouble );
        BOOST_CHECK( testTime2 > testTimeLongDouble );
        BOOST_CHECK( testTime2 > testTime );

        BOOST_CHECK( !( testTimeDouble > testTime2 ) );
        BOOST_CHECK( !( testTimeLongDouble > testTime2 ) );
        BOOST_CHECK( !( testTime > testTime2 ) );

        BOOST_CHECK( testTimeDouble2 > testTime );
        BOOST_CHECK( testTimeLongDouble2 > testTime );

        BOOST_CHECK( !( testTime > testTimeDouble2 ) );
        BOOST_CHECK( !( testTime > testTimeLongDouble2 ) );

        // Check strict less than
        BOOST_CHECK( testTime < testTimeDouble2 );
        BOOST_CHECK( testTime < testTimeLongDouble2 );
        BOOST_CHECK( testTime < testTime2 );

        BOOST_CHECK( !( testTimeDouble2 < testTime ) );
        BOOST_CHECK( !( testTimeLongDouble2 < testTime ) );
        BOOST_CHECK( !( testTime2 < testTime ) );

        BOOST_CHECK( testTimeDouble < testTime2 );
        BOOST_CHECK( testTimeLongDouble < testTime2 );

        BOOST_CHECK( !( testTime2 < testTimeDouble ) );
        BOOST_CHECK( !( testTime2 < testTimeLongDouble ) );

        // Check greater than or equal to
        BOOST_CHECK( testTime >= testTime );

        BOOST_CHECK( testTime2 >= testTimeDouble );
        BOOST_CHECK( testTime2 >= testTimeLongDouble );
        BOOST_CHECK( testTime2 >= testTime );

        BOOST_CHECK( !( testTimeDouble >= testTime2 ) );
        BOOST_CHECK( !( testTimeLongDouble >= testTime2 ) );
        BOOST_CHECK( !( testTime >= testTime2 ) );

        BOOST_CHECK( testTimeDouble2 >= testTime );
        BOOST_CHECK( testTimeLongDouble2 >= testTime );

        BOOST_CHECK( !( testTime >= testTimeDouble2 ) );
        BOOST_CHECK( !( testTime >= testTimeLongDouble2 ) );

        // Check less than or equal to
        BOOST_CHECK( testTime <= testTime );

        BOOST_CHECK( testTime <= testTimeDouble2 );
        BOOST_CHECK( testTime <= testTimeLongDouble2 );
        BOOST_CHECK( testTime <= testTime2 );

        BOOST_CHECK( !( testTimeDouble2 <= testTime ) );
        BOOST_CHECK( !( testTimeLongDouble2 <= testTime ) );
        BOOST_CHECK( !( testTime2 <= testTime ) );

        BOOST_CHECK( testTimeDouble <= testTime2 );
        BOOST_CHECK( testTimeLongDouble <= testTime2 );

        BOOST_CHECK( !( testTime2 <= testTimeDouble ) );
        BOOST_CHECK( !( testTime2 <= testTimeLongDouble ) );

        // Check if comparison picks up small differences
        long double currentFullSeconds = testTime2.getSecondsIntoFullPeriod( );
        BOOST_CHECK( testTime2 != testTime2 + currentFullSeconds * std::numeric_limits< double >::epsilon( ) );
        BOOST_CHECK( testTime2 < testTime2 + currentFullSeconds * std::numeric_limits< double >::epsilon( ) );

        BOOST_CHECK( testTime2 != testTime2 - currentFullSeconds * std::numeric_limits< double >::epsilon( ) );
        BOOST_CHECK( testTime2 > testTime2 - currentFullSeconds * std::numeric_limits< double >::epsilon( ) );

        long double testTimeLongDouble2Rounded = testTimeLongDouble2 * ( 1.0L + 2.0L * std::numeric_limits< long double >::epsilon( ) );
        BOOST_CHECK( testTime2 != testTimeLongDouble2Rounded );
        BOOST_CHECK( testTime2 < testTimeLongDouble2Rounded );
    }
}

//! Test the normalization of the seconds into the full period (Time::normalizeMembers, through the constructor)
BOOST_AUTO_TEST_CASE( testTimeNormalization )
{
    const long double period = TIME_NORMALIZATION_TERM;
    const long double belowPeriod = std::nextafter( period, 0.0L );
    const long double belowOneAndAHalfPeriods = std::nextafter( 1.5L * period, 0.0L );

    // Input seconds, expected shift of the full periods, and expected seconds into the full period. The expected values are
    // exact (also where long double is double): the seconds are unchanged, or shifted by full periods without rounding error
    const std::vector< std::tuple< long double, int, long double > > exactCases = {
        { 0.0L, 0, 0.0L },
        { 0.125L, 0, 0.125L },
        { belowPeriod, 0, belowPeriod },
        { period, 1, 0.0L },
        { 3600.125L, 1, 0.125L },
        { belowOneAndAHalfPeriods, 1, belowOneAndAHalfPeriods - period },
        { 5400.0L, 1, 1800.0L },
        { 7199.875L, 1, 3599.875L },
        { 7200.0L, 2, 0.0L },
        { 10800.125L, 3, 0.125L },
        { -0.125L, -1, 3599.875L },
        { -1800.0L, -1, 1800.0L },
        { -belowPeriod, -1, period - belowPeriod },
        { -period, -1, 0.0L },
        { -3600.125L, -2, 3599.875L },
        { -5400.0L, -2, 1800.0L },
        { -7200.0L, -2, 0.0L }
    };
    for( const std::tuple< long double, int, long double >& exactCase : exactCases )
    {
        for( const int fullPeriods : { -1500000, -1, 0, 130000 } )
        {
            const Time testTime( fullPeriods, std::get< 0 >( exactCase ) );
            BOOST_CHECK_EQUAL( testTime.getFullPeriods( ), fullPeriods + std::get< 1 >( exactCase ) );
            BOOST_CHECK_EQUAL( testTime.getSecondsIntoFullPeriod( ), std::get< 2 >( exactCase ) );
        }
    }

    // Input seconds for which the shifted seconds are rounded: the result must be identical (bitwise) to that of the modulo
    // computation, also for a shift by a single period (for which Time::normalizeMembers does not use this computation)
    for( const long double seconds :
         { -1.0E-20L, -0.1L, -1234.56789L, -3599.9L, -3600.1L, 3600.1L, 4000.3L, 5399.9L, 5400.1L, 123456.789L, -123456.789L } )
    {
        long double expectedSeconds = 0.0L;
        int expectedPeriodShift = 0;
        basic_mathematics::computeModuloAndRemainder< long double >( seconds, period, expectedSeconds, expectedPeriodShift );

        const Time testTime( 130000, seconds );
        BOOST_CHECK_EQUAL( testTime.getFullPeriods( ), 130000 + expectedPeriodShift );
        BOOST_CHECK_EQUAL( testTime.getSecondsIntoFullPeriod( ), expectedSeconds );
    }

    // Negative seconds below the resolution of the seconds into the full period: the time is rounded to the full period
    BOOST_CHECK_EQUAL( Time( 130000, -1.0E-20L ).getSeconds< long double >( ), 130000.0L * period );
}

//! Test Time::getSecondsSince against the exact difference, and against the cast of the difference of two Time objects
BOOST_AUTO_TEST_CASE( testTimeSecondsSince )
{
    const std::vector< int > fullPeriods = { -1500000, -1, 0, 130000 };

    // Seconds into the full period: the first four give exactly representable differences (also where long double is double),
    // for the others the difference of the seconds, or its shift by one period, is rounded (or vanishes, for 1.0E-20 s)
    const std::vector< long double > seconds = { 0.0L,     0.125L, 1800.0L,     3599.875L,
                                                 1.0E-20L, 0.1L,   1234.56789L, std::nextafter( TIME_NORMALIZATION_TERM, 0.0L ) };
    const unsigned int numberOfExactSeconds = 4;

    for( const int fullPeriods1 : fullPeriods )
    {
        for( const int fullPeriods2 : fullPeriods )
        {
            for( unsigned int i = 0; i < seconds.size( ); i++ )
            {
                for( unsigned int j = 0; j < seconds.size( ); j++ )
                {
                    const Time time1( fullPeriods1, seconds.at( i ) );
                    const Time time2( fullPeriods2, seconds.at( j ) );

                    // Identical (bitwise) to the cast of the difference of the Time objects
                    BOOST_CHECK_EQUAL( time1.getSecondsSince( time2 ), static_cast< long double >( time1 - time2 ) );

                    // Exact difference
                    if( i < numberOfExactSeconds && j < numberOfExactSeconds )
                    {
                        BOOST_CHECK_EQUAL( time1.getSecondsSince( time2 ),
                                           static_cast< long double >( fullPeriods1 - fullPeriods2 ) * TIME_NORMALIZATION_TERM +
                                                   ( seconds.at( i ) - seconds.at( j ) ) );
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
