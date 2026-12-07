/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 */

#include <boost/date_time/gregorian/gregorian.hpp>
#include <map>
#include <stdexcept>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/basic_astro/timeConversions.h"
#include "tudat/basics/timeType.h"

namespace tudat
{

namespace basic_astrodynamics
{

//! Function to determine whether a time scale is a general, relativistic time scale.
bool isTimeScaleRelativistic( const TimeScales originalTimeScale )
{
    bool isRelativistic = 0;
    switch( originalTimeScale )
    {
        case body_centered_coordinate_time_scale:
            isRelativistic = 1;
            break;
        case barycentric_coordinate_time_scale:
            isRelativistic = 1;
            break;
        case local_proper_time_scale:
            isRelativistic = 1;
            break;
        default:
            throw std::runtime_error( "Error when getting relativistic time scale, input was " +
                                      std::to_string( static_cast< int >( originalTimeScale ) ) );
    }
    return isRelativistic;
}

//! Function to get a TimeScales enum entry from its string representation.
TimeScales timeScaleFromString( const std::string& timeScaleString )
{
    static const std::map< std::string, TimeScales > timeScalesByName = {
        { "TAI", tai_scale }, { "TT", tt_scale }, { "TDB", tdb_scale }, { "UTC", utc_scale }, { "UT1", ut1_scale }
    };

    if( timeScalesByName.count( timeScaleString ) == 0 )
    {
        throw std::runtime_error( "Error, could not recognize time scale \"" + timeScaleString +
                                  "\", no corresponding TimeScales enum entry found. Recognized scales are TAI, TT, TDB, UTC and UT1." );
    }
    return timeScalesByName.at( timeScaleString );
}

//! Function to get the Julian day on J2000, in double precision.
template<>
double getJulianDayOnJ2000< double >( )
{
    return JULIAN_DAY_ON_J2000;
}

//! Function to get the Julian day on J2000, in long double precision.
template<>
long double getJulianDayOnJ2000< long double >( )
{
    return JULIAN_DAY_ON_J2000_LONG;
}

//! Function to get the Julian day on zero modified Julian day, in double precision.
template<>
double getJulianDayOnMjd0< double >( )
{
    return JULIAN_DAY_AT_0_MJD;
}

//! Function to get the Julian day on zero modified Julian day, in long double precision.
template<>
long double getJulianDayOnMjd0< long double >( )
{
    return JULIAN_DAY_AT_0_MJD_LONG;
}

//! Function to get the synchronization Julian day of TT, TCG, and TCB, in double precision.
template<>
double getTimeOfTaiSynchronizationJulianDay< double >( )
{
    return TAI_JULIAN_DAY_AT_TIME_SYNCHRONIZATION;
}

//! Function to get the synchronization Julian day of TT, TCG, and TCB, in long double precision.
template<>
long double getTimeOfTaiSynchronizationJulianDay< long double >( )
{
    return TAI_JULIAN_DAY_AT_TIME_SYNCHRONIZATION_LONG;
}

//! Function to get the difference between TDB and (TT, TCB and TCB) at TAI_JULIAN_DAY_AT_TIME_SYNCHRONIZATION,
//! in double precision.
template<>
double getTdbSecondsOffsetAtSynchronization< double >( )
{
    return TDB_SECONDS_OFFSET_AT_SYNCHRONIZATION;
}

//! Function to get the difference between TDB and (TT, TCB and TCB) at TAI_JULIAN_DAY_AT_TIME_SYNCHRONIZATION,
//! in long double precision.
template<>
long double getTdbSecondsOffsetAtSynchronization< long double >( )
{
    return TDB_SECONDS_OFFSET_AT_SYNCHRONIZATION_LONG;
}

//! Function to get the offset of TT from TAI (constant by definition), in double precision.
template<>
double getTTMinusTai< double >( )
{
    return TT_MINUS_TAI;
}

//! Function to get the offset of TT from TAI (constant by definition), in long double precision.
template<>
long double getTTMinusTai< long double >( )
{
    return TT_MINUS_TAI_LONG;
}

//! Function to get the offset of TT from TAI (constant by definition), in Time format.
template<>
Time getTTMinusTai< Time >( )
{
    return Time( TT_MINUS_TAI_LONG );
}

//! Function to determine whether the given year is a leap year (i.e. has 366 days)
bool isLeapYear( const int year )
{
    bool isLeapYear = 0;
    if( ( year % 4 == 0 ) && !( ( year % 100 == 0 ) && !( year % 400 == 0 ) ) )
    {
        isLeapYear = 1;
    }
    return isLeapYear;
}

//! Determine number of full days that have passed in current year
int convertDayMonthYearToDayOfYear( const int day, const int month, const int year )
{
    return convertDayMonthYearToDayOfYear( boost::gregorian::date( year, month, day ) );
}

//! Determine number of full days that have passed in current year
int convertDayMonthYearToDayOfYear( const boost::gregorian::date calendarDate )
{
    // Calculate and return result (taking into account that this function should return 0 for first day, not 1)
    return ( calendarDate.day_of_year( ) - 1 );
}

//! Determine number of seconds into current day of given time
double calculateSecondsInCurrentJulianDay( const double julianDay )
{
    // Calculate and return result, taking into accoun the fact that julian day 0.0 is at 12:00 and result starts counting at 00:00
    return ( julianDay + 0.5 - std::floor( julianDay + 0.5 ) ) * physical_constants::JULIAN_DAY;
}

//! Function to compute approximate difference between TDB and TT, given by the first-order term in Kaplan (2005), eq 2.6
double computeApproximateTdbMinusTT( const double secondsSinceJ2000 )
{
    double ttCenturiesSinceJ2000 = secondsSinceJ2000 / ( 100.0 * physical_constants::JULIAN_YEAR );
    const double tdbMinusTT = 0.001657 * std::sin( 628.3076 * ttCenturiesSinceJ2000 + 6.2401 );
    return tdbMinusTT;
}

//! Perform approximate conversion of TT to TDB
double approximateConvertTTtoTDB( const double ttSecondsSinceJ2000 )
{
    return ttSecondsSinceJ2000 + computeApproximateTdbMinusTT( ttSecondsSinceJ2000 );
}

//! Perform approximate conversion of TDB to TT
double approximateConvertTDBtoTT( const double tdbSecondsSinceJ2000 )
{
    return tdbSecondsSinceJ2000 - computeApproximateTdbMinusTT( tdbSecondsSinceJ2000 );
}

}  // namespace basic_astrodynamics
}  // namespace tudat
