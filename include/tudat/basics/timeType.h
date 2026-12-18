/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_TIMETYPE_H
#define TUDAT_TIMETYPE_H

#include <sstream>
#include <iomanip>

#include <cmath>
#include <algorithm>
#include <stdexcept>

#include <Eigen/Core>

#include "tudat/astro/basic_astro/timeConversions.h"
#include "tudat/math/basic/mathematicalConstants.h"
#include "tudat/math/basic/basicMathematicsFunctions.h"
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include "tudat/io/serialization/file_io_declarations.h"

namespace tudat
{

// Length [s] of the period counted by Time::fullPeriods_; the seconds into the current period are held in a long double.
// Where long double has only double precision (e.g. arm64 macOS, MSVC), its grid gets coarser at each power of two of the
// seconds (4.5e-13 s above 2048 s), so a 3600 s period loses precision in the second half of each hour; with 900 s the
// seconds would stay below 1024 s (grid <= 1.1e-13 s). Must divide 43200 s, so that midnight (half a day from the J2000 noon
// epoch) is a period boundary.
static constexpr int TIME_NORMALIZATION_INTEGER_TERM = 3600;
static_assert( 43200 % TIME_NORMALIZATION_INTEGER_TERM == 0, "TIME_NORMALIZATION_INTEGER_TERM must divide 43200 s" );

static constexpr long double TIME_NORMALIZATION_TERM =
        mathematical_constants::getFloatingInteger< long double >( TIME_NORMALIZATION_INTEGER_TERM );

static constexpr int TIME_NORMALIZATION_TERMS_PER_DAY = physical_constants::JULIAN_DAY_INT / TIME_NORMALIZATION_INTEGER_TERM;

static constexpr int TIME_NORMALIZATION_TERMS_PER_HALF_DAY = TIME_NORMALIZATION_TERMS_PER_DAY / 2;

static constexpr int J2000_JULIAN_DAY_IN_FULL_PERIODS = physical_constants::JULIAN_DAY_INT * TIME_NORMALIZATION_TERMS_PER_DAY;

//! Class for defining time with a resolution that is sub-fs for very long periods of time.
/*!
 *  Class for defining time with a resolution that is sub-fs for very long periods of time. Using double or long double
 *  precision as a representation of time, the issue of reduced quality will occur that over long time-period. For instance,
 *  over a period of 10^8 seconds (about 3 years), double and long double representations have resolution of about 10^-8 and
 *  10^-11 s respectively, which is insufficient for various applications. This type uses an int to represent the number of
 *  full periods (of TIME_NORMALIZATION_INTEGER_TERM = 3600 s) since an epoch, and long double to represent the number of
 *  seconds into the present period. This provides a resolution of < 1 femtosecond (where long double has extended
 *  precision), over a range of 2147483647 periods (about 245,000 years), which is more than sufficient for practical
 *  applications.
 */
class Time
{
public:
    constexpr Time( ): fullPeriods_( 0 ), secondsIntoFullPeriod_( 0.0L ), daysToAdd( 0 ) {}

    //! Constructor, sets current period and time into current period directly
    /*!
     * Constructor, sets current period and time into current period directly
     * \param fullPeriods Number of full periods (of TIME_NORMALIZATION_INTEGER_TERM) since epoch
     * \param secondsIntoFullPeriod Number of seconds into current period. Note that this value need not be in the range
     * between 0 and TIME_NORMALIZATION_TERM: the time representation is normalized upon construction to ensure that the internal
     * representation is in this range.
     */
    constexpr Time( const int fullPeriods, const long double secondsIntoFullPeriod ):
        fullPeriods_( fullPeriods ), secondsIntoFullPeriod_( secondsIntoFullPeriod ), daysToAdd( 0 )
    {
        normalizeMembers( );
    }

    //! Constructor, sets number of seconds since epoch (with long double representation as input)
    /*!
     * Constructor, sets number of seconds since epoch (with long double representation as input)
     * \param numberOfSeconds Number of seconds since epoch.
     */
    constexpr Time( const long double numberOfSeconds ): fullPeriods_( 0 ), secondsIntoFullPeriod_( numberOfSeconds ), daysToAdd( 0 )
    {
        constexpr long double maxSeconds = static_cast< long double >( std::numeric_limits< int >::max( ) ) * TIME_NORMALIZATION_TERM;
        constexpr long double minSeconds = static_cast< long double >( std::numeric_limits< int >::min( ) ) * TIME_NORMALIZATION_TERM;

        if( numberOfSeconds >= maxSeconds || numberOfSeconds <= minSeconds )
        {
            throw std::overflow_error( "Error when creating Time class, input in seconds is outside valid limits." );
        }

        normalizeMembers( );
    }

    //! Constructor, sets number of seconds since epoch (with double representation as input)
    /*!
     * Constructor, sets number of seconds since epoch (with double representation as input)
     * \param secondsIntoFullPeriod Number of seconds since epoch.
     */
    constexpr Time( const double secondsIntoFullPeriod ):
        fullPeriods_( 0 ), secondsIntoFullPeriod_( static_cast< long double >( secondsIntoFullPeriod ) ), daysToAdd( 0 )
    {
        normalizeMembers( );
    }

    //! Constructor, sets number of seconds since epoch (with int representation as input)
    /*!
     * Constructor, sets number of seconds since epoch (with int representation as input)
     * \param secondsIntoFullPeriod Number of seconds since epoch.
     */
    constexpr Time( const int secondsIntoFullPeriod ):
        fullPeriods_( 0 ), secondsIntoFullPeriod_( static_cast< long double >( secondsIntoFullPeriod ) ), daysToAdd( 0 )
    {
        normalizeMembers( );
    }

    //! Copy constructor
    /*!
     * Copy constructor
     * \param otherTime Time that is to be copied.
     */
    constexpr Time( const Time& otherTime ):
        fullPeriods_( otherTime.fullPeriods_ ), secondsIntoFullPeriod_( otherTime.secondsIntoFullPeriod_ ), daysToAdd( 0 )
    {
        normalizeMembers( );
    }

    std::size_t hash( ) const
    {
        std::size_t h1 = std::hash< int >{}( fullPeriods_ );

        // Quantize to microseconds to avoid floating point instability
        long long quantized_seconds = static_cast< long long >( secondsIntoFullPeriod_ * 1e12 );
        std::size_t h2 = std::hash< long long >{}( quantized_seconds );

        return h1 ^ ( h2 << 1 );  // Combine the two hashes
    }

    //! Definition of = operator for Time type
    /*!
     * Definition of = operator for Time type
     * \param timeToCopy Time that is to be copied by operator
     * \return Assigned Time object
     */
    Time& operator=( const Time& timeToCopy )
    {
        if( this == &timeToCopy )
        {
            return *this;
        }
        else
        {
            secondsIntoFullPeriod_ = timeToCopy.secondsIntoFullPeriod_;
            fullPeriods_ = timeToCopy.fullPeriods_;
            normalizeMembers( );
            return *this;
        }
    }

    //! Addition operator for two Time objects
    /*!
     * Addition operator for two Time objects
     * \param timeToAdd1 First time that is to be added.
     * \param timeToAdd2 Second time that is to be added.
     * \return Input arguments, added together
     */
    friend Time operator+( const Time& timeToAdd1, const Time& timeToAdd2 )
    {
        return Time( timeToAdd1.fullPeriods_ + timeToAdd2.fullPeriods_,
                     timeToAdd1.secondsIntoFullPeriod_ + timeToAdd2.secondsIntoFullPeriod_ );
    }

    //! Addition operator for double variable with Time object.
    /*!
     * Addition operator for two Time objects
     * \param timeToAdd1 First time that is to be added (as a double).
     * \param timeToAdd2 Second time that is to be added (as a Time object).
     * \return Input arguments, added together as Time object.
     */
    friend Time operator+( const double& timeToAdd1, const Time& timeToAdd2 )
    {
        return Time( timeToAdd1 ) + timeToAdd2;
    }

    //! Addition operator for long double variable with Time object.
    /*!
     * Addition operator for two Time objects
     * \param timeToAdd1 First time that is to be added (as a long double).
     * \param timeToAdd2 Second time that is to be added (as a Time object).
     * \return Input arguments, added together as Time object.
     */
    friend Time operator+( const long double& timeToAdd1, const Time& timeToAdd2 )
    {
        return Time( timeToAdd1 ) + timeToAdd2;
    }

    //! Addition operator for Time object with double variable
    /*!
     * Addition operator for two Time objects
     * \param timeToAdd1 First time that is to be added (as Time object).
     * \param timeToAdd2 Second time that is to be added (as a double).
     * \return Input arguments, added together as Time object.
     */
    friend Time operator+( const Time& timeToAdd2, const double& timeToAdd1 )
    {
        return timeToAdd1 + timeToAdd2;
    }

    //! Addition operator for Time object with long double variable
    /*!
     * Addition operator for two Time objects
     * \param timeToAdd1 First time that is to be added (as Time object).
     * \param timeToAdd2 Second time that is to be added (as a long double).
     * \return Input arguments, added together as Time object.
     */
    friend Time operator+( const Time& timeToAdd2, const long double& timeToAdd1 )
    {
        return timeToAdd1 + timeToAdd2;
    }

    //! Subtraction operator for two Time objects
    /*!
     * Addition operator for two Time objects
     * \param timeToSubtract1 Time from which second time is to be subtracted
     * \param timeToSubtract2 Time that is to be subtracted from first input
     * \return Input arguments, subtracted from one another
     */
    friend Time operator-( const Time& timeToSubtract1, const Time& timeToSubtract2 )
    {
        return Time( timeToSubtract1.fullPeriods_ - timeToSubtract2.fullPeriods_,
                     timeToSubtract1.secondsIntoFullPeriod_ - timeToSubtract2.secondsIntoFullPeriod_ );
    }

    //! Subtraction operator for double from Time object
    /*!
     * Addition operator for two Time objects
     * \param timeToSubtract1 Time from which second time is to be subtracted (as a Time object)
     * \param timeToSubtract2 Time that is to be subtracted from first input (as a double)
     * \return Input arguments, subtracted from one another
     */
    friend Time operator-( const Time& timeToSubtract1, const double timeToSubtract2 )
    {
        return timeToSubtract1 - Time( timeToSubtract2 );
    }

    //! Subtraction operator for double from Time object
    /*!
     * Addition operator for two Time objects
     * \param timeToSubtract1 Time from which second time is to be subtracted (as a Time object)
     * \param timeToSubtract2 Time that is to be subtracted from first input (as a long double)
     * \return Input arguments, subtracted from one another
     */
    friend Time operator-( const Time& timeToSubtract1, const long double timeToSubtract2 )
    {
        return timeToSubtract1 - Time( timeToSubtract2 );
    }

    //! Subtraction operator for Time object from double
    /*!
     * Addition operator for two Time objects
     * \param timeToSubtract1 Time from which second time is to be subtracted (as a double)
     * \param timeToSubtract2 Time that is to be subtracted from first input (as a Time object)
     * \return Input arguments, subtracted from one another
     */
    friend Time operator-( const double timeToSubtract1, const Time& timeToSubtract2 )
    {
        return Time( timeToSubtract1 ) - timeToSubtract2;
    }

    //! Subtraction operator for Time object from long double
    /*!
     * Addition operator for two Time objects
     * \param timeToSubtract1 Time from which second time is to be subtracted (as a long double)
     * \param timeToSubtract2 Time that is to be subtracted from first input (as a Time object)
     * \return Input arguments, subtracted from one another
     */
    friend Time operator-( const long double timeToSubtract1, const Time& timeToSubtract2 )
    {
        return Time( timeToSubtract1 ) - timeToSubtract2;
    }

    //! Multiplication operator of a long double with a Time object (i.e. to rescale time)
    /*!
     * Multiplication operator of a long double with a Time object (i.e. to rescale time)
     * \param timeToMultiply1 Value by which Time is to be multiplied
     * \param timeToMultiply2 Time that is to be multiplied by first input argument
     * \return Multiplied Time object.
     */
    friend Time operator*( const long double timeToMultiply1, const Time& timeToMultiply2 )
    {
        long double newPeriods = timeToMultiply1 * static_cast< long double >( timeToMultiply2.fullPeriods_ );
        long double roundedNewPeriods = static_cast< long double >( std::floor( newPeriods ) );

        int newfullPeriods = static_cast< int >( std::round( roundedNewPeriods ) );
        long double newSecondsIntoFullPeriod_ = timeToMultiply2.secondsIntoFullPeriod_ * timeToMultiply1;
        newSecondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods ) * TIME_NORMALIZATION_TERM;

        return Time( newfullPeriods, newSecondsIntoFullPeriod_ );
    }

    //! Multiplication operator of a long double with a Time object (i.e. to rescale time)
    /*!
     * Multiplication operator of a long double with a Time object (i.e. to rescale time)
     * \param timeToMultiply1 Time that is to be multiplied by second input argument
     * \param timeToMultiply2 Value by which Time is to be multiplied
     * \return Multiplied Time object.
     */
    friend Time operator*( const Time& timeToMultiply1, const long double timeToMultiply2 )
    {
        return timeToMultiply2 * timeToMultiply1;
    }

    //! Multiplication operator of a double with a Time object (i.e. to rescale time)
    /*!
     * Multiplication operator of a double with a Time object (i.e. to rescale time)
     * \param timeToMultiply1 Value by which Time is to be multiplied
     * \param timeToMultiply2 Time that is to be multiplied by first input argument
     * \return Multiplied Time object.
     */
    friend Time operator*( const double timeToMultiply1, const Time& timeToMultiply2 )
    {
        long double newPeriods = static_cast< long double >( timeToMultiply1 ) * static_cast< long double >( timeToMultiply2.fullPeriods_ );
        long double roundedNewPeriods = std::floor( newPeriods );

        int newfullPeriods = static_cast< int >( std::round( roundedNewPeriods ) );
        long double newSecondsIntoFullPeriod_ = timeToMultiply2.secondsIntoFullPeriod_ * static_cast< long double >( timeToMultiply1 );
        newSecondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods ) * TIME_NORMALIZATION_TERM;

        return Time( newfullPeriods, newSecondsIntoFullPeriod_ );
    }

    //! Multiplication operator of a double with a Time object (i.e. to rescale time)
    /*!
     * Multiplication operator of a double with a Time object (i.e. to rescale time)
     * \param timeToMultiply1 Time that is to be multiplied by second input argument
     * \param timeToMultiply2 Value by which Time is to be multiplied
     * \return Multiplied Time object.
     */
    friend Time operator*( const Time& timeToMultiply1, const double timeToMultiply2 )
    {
        return timeToMultiply2 * timeToMultiply1;
    }

    //! Division operator of a Time object with a double (i.e. to rescale time)
    /*!
     * Division operator of a Time object with a double (i.e. to rescale time)
     * \param original Time that is to be divided by second input argument
     * \param doubleToDivideBy Value by which first argument is to be divided.
     * \return Divided Time object.
     */
    friend const Time operator/( const Time& original, const double doubleToDivideBy )
    {
        long double newPeriods = static_cast< long double >( original.fullPeriods_ ) / static_cast< long double >( doubleToDivideBy );

        long double roundedNewPeriods = std::floor( newPeriods );

        int newfullPeriods = static_cast< int >( std::round( roundedNewPeriods ) );
        long double newSecondsIntoFullPeriod_ = original.secondsIntoFullPeriod_ / static_cast< long double >( doubleToDivideBy );
        newSecondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods ) * TIME_NORMALIZATION_TERM;

        return Time( newfullPeriods, newSecondsIntoFullPeriod_ );
    }

    //! Division operator of a Time object with a long double (i.e. to rescale time)
    /*!
     * Division operator of a Time object with a long double (i.e. to rescale time)
     * \param original Time that is to be divided by second input argument
     * \param doubleToDivideBy Value by which first argument is to be divided.
     * \return Divided Time object.
     */
    friend const Time operator/( const Time& original, const long double doubleToDivideBy )
    {
        long double newPeriods = static_cast< long double >( original.fullPeriods_ ) / doubleToDivideBy;

        long double roundedNewPeriods = std::floor( newPeriods );

        int newfullPeriods = static_cast< int >( std::round( roundedNewPeriods ) );
        long double newSecondsIntoFullPeriod_ = original.secondsIntoFullPeriod_ / doubleToDivideBy;
        newSecondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods ) * TIME_NORMALIZATION_TERM;

        return Time( newfullPeriods, newSecondsIntoFullPeriod_ );
    }

    //! Add and assign operator for adding a Time
    /*!
     *  Add and assign operator for adding a Time
     *  \param timeToAdd Time that is to be added
     */
    void operator+=( const Time& timeToAdd )
    {
        fullPeriods_ += timeToAdd.fullPeriods_;
        secondsIntoFullPeriod_ += timeToAdd.secondsIntoFullPeriod_;
        normalizeMembers( );
    }

    //! Add and assign operator for adding a double
    /*!
     *  Add and assign operator for adding a double
     *  \param timeToAdd Time that is to be added (in double representation)
     */
    void operator+=( const double timeToAdd )
    {
        Time timeTimeToAdd = Time( timeToAdd );
        *this += timeTimeToAdd;
    }

    //! Add and assign operator for adding a double
    /*!
     *  Add and assign operator for adding a double
     *  \param timeToAdd Time that is to be added (in long double representation)
     */
    void operator+=( const long double timeToAdd )
    {
        Time timeTimeToAdd = Time( timeToAdd );
        *this += timeTimeToAdd;
    }

    //! Subtract and assign operator for adding a Time
    /*!
     *  Subtract and assign operator for subtracting a Time
     *  \param timeToSubtract Time that is to be subtracted
     */
    void operator-=( const Time& timeToSubtract )
    {
        fullPeriods_ -= timeToSubtract.fullPeriods_;
        secondsIntoFullPeriod_ -= timeToSubtract.secondsIntoFullPeriod_;
        normalizeMembers( );
    }

    //! Subtract and assign operator for adding a double
    /*!
     *  Subtract and assign operator for subtracting a double
     *  \param timeToSubtract Time that is to be subtracted (in double representation)
     */
    void operator-=( const double timeToSubtract )
    {
        Time timeTimeToSubtract = Time( timeToSubtract );
        *this -= timeTimeToSubtract;
    }

    //! Subtract and assign operator for adding a long double
    /*!
     *  Subtract and assign operator for subtracting a long double
     *  \param timeToSubtract Time that is to be subtracted (in long double representation)
     */
    void operator-=( const long double timeToSubtract )
    {
        Time timeTimeToSubtract = Time( timeToSubtract );
        *this -= timeTimeToSubtract;
    }

    //! Multiply and assign operator for multiplying by double
    /*!
     *  Multiply and assign operator for multiplying by a double
     *  \param timeToMultiply Value by which time is to be multiplied (in double representation)
     */
    void operator*=( const double timeToMultiply )
    {
        *this *= static_cast< long double >( timeToMultiply );
    }

    //! Multiply and assign operator for multiplying by long double
    /*!
     *  Multiply and assign operator for multiplying by a long double
     *  \param timeToMultiply Value by which time is to be multiplied (in long double representation)
     */
    void operator*=( const long double timeToMultiply )
    {
        long double newPeriods = timeToMultiply * static_cast< long double >( fullPeriods_ );
        long double roundedNewPeriods = std::floor( newPeriods );

        fullPeriods_ = static_cast< int >( std::round( roundedNewPeriods ) );
        secondsIntoFullPeriod_ *= timeToMultiply;
        secondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods ) * TIME_NORMALIZATION_TERM;

        normalizeMembers( );
    }

    //! Divided and assign operator for dividing by double
    /*!
     *  Divided and assign operator for dividing by double
     *  \param timeToDivide Value by which time is to be divided (in double representation)
     */
    void operator/=( const double timeToDivide )
    {
        *this /= static_cast< long double >( timeToDivide );
    }

    //! Divided and assign operator for dividing by long double
    /*!
     *  Divided and assign operator for dividing by long double
     *  \param timeToDivide Value by which time is to be divided (in long  double representation)
     */
    void operator/=( const long double timeToDivide )
    {
        long double newPeriods = timeToDivide / static_cast< long double >( fullPeriods_ );
        long double roundedNewPeriods = std::floor( newPeriods );

        fullPeriods_ = static_cast< int >( std::round( roundedNewPeriods ) );
        secondsIntoFullPeriod_ *= timeToDivide;
        secondsIntoFullPeriod_ += ( newPeriods - roundedNewPeriods );

        normalizeMembers( );
    }

    //! Equality operator for two Time objects
    /*!
     * Equality operator for two Time objects
     * \param timeToCompare Time to compare against this
     * \return True if two times are fully equal; false if not.
     */
    bool operator==( const Time& timeToCompare ) const
    {
        return equals( timeToCompare );
    }

    //! Inequality operator for two Time objects
    /*!
     * Inequality operator for two Time objects
     * \param timeToCompare Time to compare against this
     * \return False if two times are fully equal; true if not.
     */
    bool operator!=( const Time& timeToCompare ) const
    {
        return !( *this == timeToCompare );
    }

    //! Equality comparison via equals method
    bool equals( const Time& rhs ) const
    {
        return getFullPeriods( ) == rhs.getFullPeriods( ) && getSecondsIntoFullPeriod( ) == rhs.getSecondsIntoFullPeriod( );
    }

    //! Equality operator for a Time object with an integer.
    /*!
     *  Equality operator for a Time object with an integer. Comparison is performed at double precision (i.e. integer is
     *  cast to double and compared).
     *  \param timeToCompare1 First time to compare
     *  \param timeToCompare2 Second time to compare (in integer precision)
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator==( const Time& timeToCompare1, const int timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) == static_cast< double >( timeToCompare2 ) );
    }

    //! Equality operator for a Time object with a double.
    /*!
     *  Equality operator for a Time object with a double. Comparison is performed at double precision (i.e. Time is
     *  cast to double and compared)
     *  \param timeToCompare1 First time to compare
     *  \param timeToCompare2 Second time to compare (in double precision)
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator==( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) == timeToCompare2 );
    }

    //! Equality operator for a Time object with a double
    /*!
     *  Equality operator for a Time object with a double. Comparison is performed at double precision (i.e. Time is
     *  cast to double and compared)
     *  \param timeToCompare1 First time to compare (in double precision)
     *  \param timeToCompare2 Second time to compare
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator==( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare2.getSeconds< double >( ) == timeToCompare1 );
    }

    //! Inequality operator for a Time object with a double
    /*!
     *  Inequality operator for a Time object with a double. Comparison is performed at double precision (i.e. Time is
     *  cast to double and compared)
     *  \param timeToCompare1 First time to compare
     *  \param timeToCompare2 Second time to compare (in double precision)
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator!=( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return !( timeToCompare1 == timeToCompare2 );
    }

    //! Inequality operator for a Time object with a double
    /*!
     *  Inequality operator for a Time object with a double. Comparison is performed at double precision (i.e. Time is
     *  cast to double and compared)
     *  \param timeToCompare1 First time to compare (in double precision)
     *  \param timeToCompare2 Second time to compare
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator!=( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return !( timeToCompare1 == timeToCompare2 );
    }

    //! Equality operator for a Time object with a long double
    /*!
     *  Equality operator for a Time object with a long double. Comparison is performed at lgon double precision (i.e. Time
     *  is cast to long double and compared)
     *  \param timeToCompare1 First time to compare
     *  \param timeToCompare2 Second time to compare (in long double precision)
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator==( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< long double >( ) == timeToCompare2 );
    }

    //! Equality operator for a Time object with a long double
    /*!
     *  Equality operator for a Time object with a long double. Comparison is performed at lgon double precision (i.e. Time
     *  is cast to long double and compared)
     *  \param timeToCompare1 First time to compare (in long double precision)
     *  \param timeToCompare2 Second time to compare
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator==( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare2.getSeconds< long double >( ) == timeToCompare1 );
    }

    //! Inequality operator for a Time object with a long double
    /*!
     *  Inequality operator for a Time object with a long double. Comparison is performed at lgon double precision (i.e. Time
     *  is cast to long double and compared)
     *  \param timeToCompare1 First time to compare
     *  \param timeToCompare2 Second time to compare (in long double precision)
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator!=( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return !( timeToCompare1 == timeToCompare2 );
    }

    //! Inequality operator for a Time object with a long double
    /*!
     *  Inequality operator for a Time object with a long double. Comparison is performed at lgon double precision (i.e. Time
     *  is cast to long double and compared)
     *  \param timeToCompare1 First time to compare (in long double precision)
     *  \param timeToCompare2 Second time to compare
     *  \return True if two times are fully equal; false if not.
     */
    friend bool operator!=( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return !( timeToCompare1 == timeToCompare2 );
    }

    //! Greater-than operator for two Time objects
    /*!
     * Greater-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than timeToCompare2, false otherwise.
     */
    friend bool operator>( const Time& timeToCompare1, const Time& timeToCompare2 )
    {
        if( timeToCompare1.getFullPeriods( ) > timeToCompare2.getFullPeriods( ) )
        {
            return true;
        }
        else if( ( timeToCompare1.getFullPeriods( ) == timeToCompare2.getFullPeriods( ) ) &&
                 ( timeToCompare1.getSecondsIntoFullPeriod( ) > timeToCompare2.getSecondsIntoFullPeriod( ) ) )
        {
            return true;
        }
        else
        {
            return false;
        }
    }

    //! Greater-than-or-equal-to operator for two Time objects
    /*!
     * Greater-than-or-equal-to-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator>=( const Time& timeToCompare1, const Time& timeToCompare2 )
    {
        if( timeToCompare1.getFullPeriods( ) > timeToCompare2.getFullPeriods( ) )
        {
            return true;
        }
        else if( ( timeToCompare1.getFullPeriods( ) == timeToCompare2.getFullPeriods( ) ) &&
                 ( timeToCompare1.getSecondsIntoFullPeriod( ) >= timeToCompare2.getSecondsIntoFullPeriod( ) ) )
        {
            return true;
        }
        else
        {
            return false;
        }
    }

    //! Smaller-than operator for two Time objects
    /*!
     * Smaller-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than timeToCompare2, false otherwise.
     */
    friend bool operator<( const Time& timeToCompare1, const Time& timeToCompare2 )
    {
        if( timeToCompare1.getFullPeriods( ) < timeToCompare2.getFullPeriods( ) )
        {
            return true;
        }
        else if( ( timeToCompare1.getFullPeriods( ) == timeToCompare2.getFullPeriods( ) ) &&
                 ( timeToCompare1.getSecondsIntoFullPeriod( ) < timeToCompare2.getSecondsIntoFullPeriod( ) ) )
        {
            return true;
        }
        else
        {
            return false;
        }
    }

    //! Smaller-than-or-equal-to operator for two Time objects
    /*!
     * Smaller-than-or-equal-to-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator<=( const Time& timeToCompare1, const Time& timeToCompare2 )
    {
        if( timeToCompare1.getFullPeriods( ) < timeToCompare2.getFullPeriods( ) )
        {
            return true;
        }
        else if( ( timeToCompare1.getFullPeriods( ) == timeToCompare2.getFullPeriods( ) ) &&
                 ( timeToCompare1.getSecondsIntoFullPeriod( ) <= timeToCompare2.getSecondsIntoFullPeriod( ) ) )
        {
            return true;
        }
        else
        {
            return false;
        }
    }

    //! Smaller-than operator for Time object with double
    /*!
     * Smaller-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is smaller than timeToCompare2, false otherwise.
     */
    friend bool operator<( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) < timeToCompare2 );
    }

    //! Smaller-than operator for Time object with long double
    /*!
     * Smaller-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is smaller than timeToCompare2, false otherwise.
     */
    friend bool operator<( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< long double >( ) < timeToCompare2 );
    }

    //! Smaller-than-or-equal operator for Time object with double
    /*!
     * Smaller-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is smaller than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator<=( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) <= timeToCompare2 );
    }

    //! Smaller-than-or-equal operator for Time object with long double
    /*!
     * Smaller-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is smaller than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator<=( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< long double >( ) <= timeToCompare2 );
    }

    //! Greater-than operator for Time object with double
    /*!
     * Greater-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is larger than timeToCompare2, false otherwise.
     */
    friend bool operator>( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) > timeToCompare2 );
    }

    //! Greater-than operator for Time object with long double
    /*!
     * Greater-than operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is larger than timeToCompare2, false otherwise.
     */
    friend bool operator>( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< long double >( ) > timeToCompare2 );
    }

    //! Greater-than-or-equal operator for Time object with double
    /*!
     * Greater-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is larger than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator>=( const Time& timeToCompare1, const double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< double >( ) >= timeToCompare2 );
    }

    //! Greater-than-or-equal operator for Time object with long double
    /*!
     * Greater-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare
     * \param timeToCompare2 Second time to compare (as double)
     * \return True if timeToCompare1 is larger than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator>=( const Time& timeToCompare1, const long double timeToCompare2 )
    {
        return ( timeToCompare1.getSeconds< long double >( ) >= timeToCompare2 );
    }

    //! Smaller-than operator for Time object with double
    /*!
     * Smaller-than operator for two Time objects
     * \param timeToCompare1 First time to compare (as double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than timeToCompare2, false otherwise.
     */
    friend bool operator<( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 < timeToCompare2.getSeconds< double >( ) );
    }

    //! Smaller-than operator for Time object with long double
    /*!
     * Smaller-than operator for two Time objects
     * \param timeToCompare1 First time to compare (as long double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than timeToCompare2, false otherwise.
     */
    friend bool operator<( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 < timeToCompare2.getSeconds< long double >( ) );
    }

    //! Smaller-than-or-equal operator for Time object with double
    /*!
     * Smaller-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare (as double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator<=( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 <= timeToCompare2.getSeconds< double >( ) );
    }

    //! Smaller-than-or-equal operator for Time object with long double
    /*!
     * Smaller-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare (as long double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is smaller than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator<=( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 <= timeToCompare2.getSeconds< long double >( ) );
    }

    //! Greater-than operator for Time object with double
    /*!
     * Greater-than operator for two Time objects
     * \param timeToCompare1 First time to compare (as double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than timeToCompare2, false otherwise.
     */
    friend bool operator>( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 > timeToCompare2.getSeconds< double >( ) );
    }

    //! Greater-than operator for Time object with long double
    /*!
     * Greater-than operator for two Time objects
     * \param timeToCompare1 First time to compare (as long double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than timeToCompare2, false otherwise.
     */
    friend bool operator>( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 > timeToCompare2.getSeconds< long double >( ) );
    }

    //! Greater-than-or-equal operator for Time object with double
    /*!
     * Greater-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare (as double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator>=( const double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 >= timeToCompare2.getSeconds< double >( ) );
    }

    //! Greater-than-or-equal operator for Time object with long double
    /*!
     * Greater-than-or-equal operator for two Time objects
     * \param timeToCompare1 First time to compare (as long double)
     * \param timeToCompare2 Second time to compare
     * \return True if timeToCompare1 is larger than or equal to timeToCompare2, false otherwise.
     */
    friend bool operator>=( const long double timeToCompare1, const Time& timeToCompare2 )
    {
        return ( timeToCompare1 >= timeToCompare2.getSeconds< long double >( ) );
    }

    //!Output operator for Time object
    friend std::ostream& operator<<( std::ostream& stream, const Time& timeToPrint )
    {
        stream << "(" << timeToPrint.getFullPeriods( ) << ", " << timeToPrint.getSecondsIntoFullPeriod( ) << ") ";
        return stream;
    }

    //! Function to get the total seconds since epoch, in templated precision
    /*!
     *  Function to get the total seconds since epoch, in templated precision
     *  \return Total seconds since epoch.
     */
    template< typename ScalarType >
    ScalarType getSeconds( ) const
    {
        return static_cast< ScalarType >( static_cast< long double >( fullPeriods_ ) * TIME_NORMALIZATION_TERM + secondsIntoFullPeriod_ );
    }

    //! Function to get the total seconds since epoch, in int precision (cast of Time to int)
    /*!
     *  Function to get the total seconds since epoch, in int precision (cast of Time to int)
     *  \return Total seconds int epoch.
     */
    operator int( ) const
    {
        return getSeconds< int >( );
    }

    //! Function to get the total seconds since epoch, in int precision (cast of Time to double)
    /*!
     *  Function to get the total seconds since epoch, in int precision (cast of Time to double)
     *  \return Total seconds int epoch.
     */
    operator double( ) const
    {
        return getSeconds< double >( );
    }

    //! Function to get the total seconds since epoch, in int precision (cast of Time to long sdouble)
    /*!
     *  Function to get the total seconds since epoch, in int precision (cast of Time to long double)
     *  \return Total seconds int epoch.
     */
    operator long double( ) const
    {
        return getSeconds< long double >( );
    }

    //! Function to get the number of full periods since epoch
    /*!
     * \brief Function to get the number of full periods since epoch
     * \return Number of full periods since epoch
     */
    int getFullPeriods( ) const
    {
        return fullPeriods_;
    }

    //! Function to get the difference w.r.t. another Time object in seconds
    /*!
     *  Function to get the difference w.r.t. another Time object in seconds, giving the same result as
     *  static_cast< long double >( *this - otherTime ) without creating the intermediate (normalized) Time object. Since both
     *  objects are normalized, the difference of their seconds into the full period is in the range
     *  (-TIME_NORMALIZATION_TERM, TIME_NORMALIZATION_TERM), so that normalizeMembers shifts it by at most one period.
     *  \param otherTime Time that is subtracted from this Time
     *  \return Difference between this Time and otherTime, in seconds.
     */
    long double getSecondsSince( const Time& otherTime ) const
    {
        int fullPeriodDifference = fullPeriods_ - otherTime.fullPeriods_;
        long double secondsDifference = secondsIntoFullPeriod_ - otherTime.secondsIntoFullPeriod_;
        if( secondsDifference < 0.0L )
        {
            secondsDifference += TIME_NORMALIZATION_TERM;
            fullPeriodDifference -= 1;
        }
        return static_cast< long double >( fullPeriodDifference ) * TIME_NORMALIZATION_TERM + secondsDifference;
    }

    //! Function to get the number of seconds into current period
    /*!
     * \brief Function to get the number of seconds into current period
     * \return
     */
    long double getSecondsIntoFullPeriod( ) const
    {
        return secondsIntoFullPeriod_;
    }

    int fullDaysSinceEpoch( ) const
    {
        if( fullPeriods_ >= 0 || ( ( fullPeriods_ % TIME_NORMALIZATION_TERMS_PER_DAY ) == 0 ) )
        {
            return fullPeriods_ / TIME_NORMALIZATION_TERMS_PER_DAY;
        }
        else
        {
            return fullPeriods_ / TIME_NORMALIZATION_TERMS_PER_DAY - 1;
        }
    }

    int fullPeriodsIntoCurrentDay( ) const
    {
        return fullPeriods_ - fullDaysSinceEpoch( ) * TIME_NORMALIZATION_TERMS_PER_DAY;
    }

    long double secondsSinceNoon( ) const
    {
        return static_cast< long double >( fullPeriodsIntoCurrentDay( ) * TIME_NORMALIZATION_TERM ) + secondsIntoFullPeriod_;
    }

    int fullPeriodsSinceMidnight( ) const
    {
        int fullPeriodsIntoCurrentDay = this->fullPeriodsIntoCurrentDay( );
        if( fullPeriodsIntoCurrentDay < TIME_NORMALIZATION_TERMS_PER_HALF_DAY )
        {
            return fullPeriodsIntoCurrentDay + TIME_NORMALIZATION_TERMS_PER_HALF_DAY;
        }
        else
        {
            return fullPeriodsIntoCurrentDay - TIME_NORMALIZATION_TERMS_PER_HALF_DAY;
        }
    }

    long double secondsSinceMidnight( ) const
    {
        return static_cast< long double >( fullPeriodsSinceMidnight( ) * TIME_NORMALIZATION_TERM ) + secondsIntoFullPeriod_;
    }

protected:
    //! Function to renormalize the members of the Time object, so that secondsIntoFullPeriod_ is in [0, TIME_NORMALIZATION_TERM)
    constexpr void normalizeMembers( )
    {
        if( secondsIntoFullPeriod_ < 0.0L || secondsIntoFullPeriod_ >= TIME_NORMALIZATION_TERM )
        {
            basic_mathematics::computeModuloAndRemainder< long double >(
                    secondsIntoFullPeriod_, TIME_NORMALIZATION_TERM, secondsIntoFullPeriod_, daysToAdd );
            fullPeriods_ += daysToAdd;
        }
    }

    //! Number of full periods since epoch
    int fullPeriods_;

    //! Number of seconds into current period
    long double secondsIntoFullPeriod_;

    //! Pre-declared variable used in often-called normalizeMembers function
    int daysToAdd;

public:
    TUDAT_DECLARE_BINARY_IO( Time )

private:
    friend class cereal::access;

    // The class version is the normalization period (CEREAL_CLASS_VERSION below), so that a Time object is never loaded with
    // a period different from the one it was saved with
    template< class Archive >
    void save( Archive& ar, const std::uint32_t version ) const
    {
        static_cast< void >( version );
        ar( CEREAL_NVP( fullPeriods_ ) );
        ar( CEREAL_NVP( secondsIntoFullPeriod_ ) );
    }

    template< class Archive >
    void load( Archive& ar, const std::uint32_t version )
    {
        if( version != static_cast< std::uint32_t >( TIME_NORMALIZATION_INTEGER_TERM ) )
        {
            throw std::runtime_error( "Error when loading Time object; it was saved with a time normalization period of " +
                                      std::to_string( version ) + " s, but this build uses " +
                                      std::to_string( TIME_NORMALIZATION_INTEGER_TERM ) + " s" );
        }
        ar( CEREAL_NVP( fullPeriods_ ) );
        ar( CEREAL_NVP( secondsIntoFullPeriod_ ) );
    }
};  // class Time

}  // namespace tudat

CEREAL_CLASS_VERSION( tudat::Time, tudat::TIME_NORMALIZATION_INTEGER_TERM )

namespace tudat
{

//! The Time at JD0
constexpr static Time TIME_AT_JD0 = Time( -basic_astrodynamics::JULIAN_DAY_ON_J2000_INT * tudat::TIME_NORMALIZATION_TERMS_PER_DAY, 0.0L );

//! The Time at MJD0
constexpr static Time TIME_AT_MJD0 = Time( -51545 * tudat::TIME_NORMALIZATION_TERMS_PER_DAY,
                                           static_cast< long double >( TIME_NORMALIZATION_TERMS_PER_HALF_DAY ) * TIME_NORMALIZATION_TERM );

//! Function to get the Julian day from the current Time
template< typename ScalarType >
ScalarType julianDayFromTime( const Time& time )
{
    return ( time - TIME_AT_JD0 ).fullDaysSinceEpoch( ) + time.secondsSinceNoon( ) / physical_constants::getJulianDay< ScalarType >( );
}

//! Function to get the modified Julian day from the current Time
template< typename ScalarType >
ScalarType modifiedJulianDayFromTime( const Time& time )
{
    Time scaledTime = time - TIME_AT_MJD0;
    return scaledTime.fullDaysSinceEpoch( ) + scaledTime.secondsSinceNoon( ) / physical_constants::getJulianDay< ScalarType >( );
}

//! Function to get Time from the current Julian day
template< typename ScalarType >
Time timeFromJulianDay( const ScalarType julianDay )
{
    return Time(
            0.0,
            ( julianDay - basic_astrodynamics::getJulianDayOnJ2000< ScalarType >( ) ) * physical_constants::getJulianDay< ScalarType >( ) );
}

//! Function to get Time from the current modified Julian day
template< typename ScalarType >
Time timeFromModifiedJulianDay( const ScalarType julianDay )
{
    return Time( 0.0,
                 ( julianDay - basic_astrodynamics::getModifiedJulianDayOnJ2000< ScalarType >( ) ) *
                         physical_constants::getJulianDay< ScalarType >( ) );
}

}  // namespace tudat

#endif  // TUDAT_TIMETYPE_H
