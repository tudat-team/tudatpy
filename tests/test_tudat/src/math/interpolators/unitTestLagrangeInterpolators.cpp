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

#define BOOST_TEST_MAIN

#include <algorithm>
#include <cmath>
#include <limits>

#include <boost/test/included/unit_test.hpp>

#include "tudat/math/basic/mathematicalConstants.h"
#include "tudat/basics/timeType.h"
#include "tudat/basics/tudatExceptions.h"
#include "tudat/basics/tudatTypeTraits.h"

#include "tudat/math/interpolators/lagrangeInterpolator.h"

namespace tudat
{
namespace unit_tests
{

//! Function to evaluate polynomial
/*!
 *  Function to evaluate polynomial with coefficients and independent variable as input.
 *  \param coefficients Polynomial coefficients with the coefficient as map value and order as key.
 *  \param evaluationPoint Independent variable at which polynomial is to be evaluated.
 *  \return Polynomial value.
 */
double evaluatePolynomial( const std::map< int, double >& coefficients, const double evaluationPoint )
{
    double polynomialValue = 0.0;
    for( std::map< int, double >::const_iterator it = coefficients.begin( ); it != coefficients.end( ); it++ )
    {
        polynomialValue += it->second * std::pow( evaluationPoint, it->first );
    }
    return polynomialValue;
}

//! Function to evaluate polynomial derivative
/*!
 *  Function to evaluate derivative of polynomial with coefficients and independent variable as input.
 *  \param coefficients Polynomial coefficients with the coefficient as map value and order as key (including order 0).
 *  \param evaluationPoint Independent variable at which polynomial derivative is to be evaluated.
 *  \return Polynomial derivative.
 */
double evaluatePolynomialDerivative( const std::map< int, double >& coefficients, const double evaluationPoint )
{
    double polynomialDerivative = 0.0;
    for( std::map< int, double >::const_iterator it = std::next( coefficients.begin( ) ); it != coefficients.end( ); it++ )
    {
        polynomialDerivative += it->first * it->second * std::pow( evaluationPoint, it->first - 1 );
    }
    return polynomialDerivative;
}

//! Function to retrieve polynomial coefficients
/*!
 *  Function to retrieve quasi-random polynomial coefficients, up to a given maximum order.
 *  \param polynomialOrder Order of polynomial.
 *  \return Polynomial coefficients with the coefficient as map value and order as key.
 */
std::map< int, double > getPolynomialCoefficients( const int polynomialOrder )
{
    std::map< int, double > allCoefficients;
    allCoefficients[ 0 ] = 8.05425;
    allCoefficients[ 1 ] = 2.540;
    allCoefficients[ 2 ] = -0.454;
    allCoefficients[ 3 ] = 1.1224;
    allCoefficients[ 4 ] = 0.03545;
    allCoefficients[ 5 ] = -0.004;
    allCoefficients[ 6 ] = 0.0784;
    allCoefficients[ 7 ] = -0.000334;
    allCoefficients[ 8 ] = -0.00004743;
    allCoefficients[ 9 ] = 0.000007284;
    allCoefficients[ 10 ] = 0.00000134;
    allCoefficients[ 11 ] = -0.000000324;

    // Copy subset of allCoefficients map into currentCoefficients.
    std::map< int, double > currentCoefficients( allCoefficients.begin( ), std::next( allCoefficients.begin( ), polynomialOrder + 1 ) );
    return currentCoefficients;
}

//! Create quasi-random vector of non-uniform independent variables
/*!
 *  Create quasi-random vector of non-uniform independent variables
 *  \return Non-uniform, but continuously increasing, set of independent variables.
 */
std::vector< double > getIndependentVariableVector( )
{
    std::vector< double > independentVariableVector;
    independentVariableVector.push_back( 0.0 );
    independentVariableVector.push_back( 0.1 );
    independentVariableVector.push_back( 0.2 );
    independentVariableVector.push_back( 0.3 );
    independentVariableVector.push_back( 0.45 );
    independentVariableVector.push_back( 0.7 );
    independentVariableVector.push_back( 1.0 );
    independentVariableVector.push_back( 1.4 );
    independentVariableVector.push_back( 2.0 );
    independentVariableVector.push_back( 2.1 );
    independentVariableVector.push_back( 2.5 );
    independentVariableVector.push_back( 4.1 );
    independentVariableVector.push_back( 5.7 );
    independentVariableVector.push_back( 6.3 );
    independentVariableVector.push_back( 8.9 );
    independentVariableVector.push_back( 10.2 );
    independentVariableVector.push_back( 11.8 );
    independentVariableVector.push_back( 12.4 );
    independentVariableVector.push_back( 15.5 );
    independentVariableVector.push_back( 16.4 );
    independentVariableVector.push_back( 22.0 );
    independentVariableVector.push_back( 25.0 );
    independentVariableVector.push_back( 30.89 );
    independentVariableVector.push_back( 35.21 );
    independentVariableVector.push_back( 40.38 );
    independentVariableVector.push_back( 43.23 );
    independentVariableVector.push_back( 52.3 );
    independentVariableVector.push_back( 72.0 );
    independentVariableVector.push_back( 89.0 );
    independentVariableVector.push_back( 104.0 );
    return independentVariableVector;
}

//! Power of two closest to the ratio of the Time period to 3600 s, by which all offsets (in seconds) of nodes and evaluation
//! epochs in the tests with getNodeOffsets are scaled, so that they are positioned w.r.t. the period boundaries as designed for a
//! period of 3600 s (exactly, for 3600 s times a power of two). The scaling by a power of two keeps all of them exact
const double offsetScaling = std::exp2( std::round( std::log2( static_cast< double >( TIME_NORMALIZATION_TERM ) / 3600.0 ) ) );

//! Offsets (in seconds) w.r.t. the first node of a moderately non-uniform set of nodes (steps of about 1/8 to 1/4 of a Time
//! period), spanning almost three Time periods. All offsets are multiples of 1/8 s times offsetScaling, such that the nodes and
//! the differences between them are free of rounding errors for double and Time independent variables (also where long double
//! is double)
std::vector< double > getNodeOffsets( )
{
    std::vector< double > offsets = { 0.0,      600.0,    1200.5, 1650.5, 2400.0, 3000.25, 3900.25, 4500.0,
                                      5100.125, 5850.125, 6600.0, 7200.0, 7950.5, 8550.5,  9300.0,  9900.25 };
    for( double& offset : offsets )
    {
        offset *= offsetScaling;
    }
    return offsets;
}

//! First node of the sets of Time nodes at getNodeOffsets( ): at J2000; just before the end of a period in 2014; half-way into a
//! period 171 years before J2000; and 1.5 periods before J2000 (nodes on both sides of J2000). The nodes span about three periods
std::vector< Time > getTimeBaseEpochs( )
{
    return { Time( 0, 0.0L ),
             Time( 468000000 / TIME_NORMALIZATION_INTEGER_TERM, TIME_NORMALIZATION_TERM - 0.125L * offsetScaling ),
             Time( static_cast< int >( -5400000000LL / TIME_NORMALIZATION_INTEGER_TERM ), TIME_NORMALIZATION_TERM / 2.0L ),
             Time( -2, TIME_NORMALIZATION_TERM / 2.0L - 0.125L * offsetScaling ) };
}

//! Test interpolated values and derivatives for data from a polynomial of order (number of stages - 1), which the
//! interpolating polynomials reproduce barring rounding errors, with nodes at baseEpoch + getNodeOffsets( ), for each
//! boundary handling option (except those that only add a warning)
template< typename IndependentVariableType >
void testPolynomialInterpolation( const IndependentVariableType baseEpoch )
{
    using namespace interpolators;

    const std::vector< double > offsets = getNodeOffsets( );
    const int numberOfNodes = static_cast< int >( offsets.size( ) );

    // Scaling from offset to polynomial argument (power of two, so that the argument is exact). For arguments of 0 to 4.9, the
    // polynomials are monotonic, with values of 8 to 1200, so that values and derivatives are well conditioned
    const double offsetScale = 2048.0 * offsetScaling;

    for( int stages = 4; stages <= 8; stages += 2 )
    {
        const int offsetEntries = stages / 2 - 1;
        const std::map< int, double > coefficients = getPolynomialCoefficients( stages - 1 );

        std::vector< IndependentVariableType > nodes;
        std::vector< double > values;
        for( const double offset : offsets )
        {
            nodes.push_back( baseEpoch + offset );
            values.push_back( evaluatePolynomial( coefficients, offset / offsetScale ) );
        }

        // Cubic splines through the first and last nodes, as used by the Lagrange interpolator near the edges of the domain
        const int splineSize = std::max( offsetEntries, 3 ) + 1;
        std::map< IndependentVariableType, double > lowerSplineMap, upperSplineMap;
        for( int i = 0; i < splineSize; i++ )
        {
            lowerSplineMap[ nodes.at( i ) ] = values.at( i );
            upperSplineMap[ nodes.at( numberOfNodes - 1 - i ) ] = values.at( numberOfNodes - 1 - i );
        }
        CubicSplineInterpolator< IndependentVariableType, double > lowerSpline( lowerSplineMap );
        CubicSplineInterpolator< IndependentVariableType, double > upperSpline( upperSplineMap );

        for( const LagrangeInterpolatorBoundaryHandling boundaryHandling : { lagrange_cubic_spline_boundary_interpolation,
                                                                             lagrange_boundary_nan_interpolation,
                                                                             lagrange_no_boundary_interpolation,
                                                                             lagrange_shifted_interval_boundary_interpolation } )
        {
            LagrangeInterpolator< IndependentVariableType, double > interpolator(
                    nodes, values, stages, huntingAlgorithm, boundaryHandling );
            const bool isShiftedInterval = ( boundaryHandling == lagrange_shifted_interval_boundary_interpolation );

            // Nodes and intervals (denoted by their lower node) at which an interpolating polynomial is used
            const int firstIndex = isShiftedInterval ? 0 : offsetEntries;
            const int lastIndex = isShiftedInterval ? numberOfNodes - 2 : numberOfNodes - offsetEntries - 2;
            for( int i = firstIndex; i <= lastIndex; i++ )
            {
                const bool isCentred = ( i >= offsetEntries && i <= numberOfNodes - offsetEntries - 2 );
                const double valueTolerance = isCentred ? 1.0E-13 : 1.0E-12;
                const double derivativeTolerance = isCentred ? 1.0E-12 : 1.0E-10;

                // At a node, the tabulated value is returned exactly, and the derivative is computed from the node formula
                BOOST_CHECK_EQUAL( interpolator.interpolate( nodes.at( i ) ), values.at( i ) );
                BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolateDerivative( nodes.at( i ) ),
                                            evaluatePolynomialDerivative( coefficients, offsets.at( i ) / offsetScale ) / offsetScale,
                                            derivativeTolerance );

                // Between two nodes
                for( const double fraction : { 0.125, 0.5, 0.875 } )
                {
                    const double offset = offsets.at( i ) + fraction * ( offsets.at( i + 1 ) - offsets.at( i ) );
                    BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolate( baseEpoch + offset ),
                                                evaluatePolynomial( coefficients, offset / offsetScale ),
                                                valueTolerance );
                    BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolateDerivative( baseEpoch + offset ),
                                                evaluatePolynomialDerivative( coefficients, offset / offsetScale ) / offsetScale,
                                                derivativeTolerance );
                }
            }

            // Middle of the first and last interval, where no centred polynomial is available
            for( const double offset : { 300.0 * offsetScaling, 9600.125 * offsetScaling } )
            {
                const IndependentVariableType epoch = baseEpoch + offset;
                switch( boundaryHandling )
                {
                    case lagrange_cubic_spline_boundary_interpolation: {
                        CubicSplineInterpolator< IndependentVariableType, double >& spline =
                                ( offset < 5000.0 * offsetScaling ) ? lowerSpline : upperSpline;
                        BOOST_CHECK_EQUAL( interpolator.interpolate( epoch ), spline.interpolate( epoch ) );
                        BOOST_CHECK_EQUAL( interpolator.interpolateDerivative( epoch ), spline.interpolateDerivative( epoch ) );
                        break;
                    }
                    case lagrange_boundary_nan_interpolation:
                        BOOST_CHECK( std::isnan( interpolator.interpolate( epoch ) ) );
                        BOOST_CHECK( std::isnan( interpolator.interpolateDerivative( epoch ) ) );
                        break;
                    case lagrange_no_boundary_interpolation:
                        BOOST_CHECK_THROW( interpolator.interpolate( epoch ),
                                           tudat::exceptions::LagrangeInterpolationOutOfBoundsError< IndependentVariableType > );
                        BOOST_CHECK_THROW( interpolator.interpolateDerivative( epoch ),
                                           tudat::exceptions::LagrangeInterpolationOutOfBoundsError< IndependentVariableType > );
                        break;
                    default:
                        break;
                }
            }

            // Node at the upper end of the range in which an interpolating polynomial is used (the last node for the shifted
            // interval option)
            BOOST_CHECK_EQUAL( interpolator.interpolate( nodes.at( lastIndex + 1 ) ), values.at( lastIndex + 1 ) );
            BOOST_CHECK_CLOSE_FRACTION(
                    interpolator.interpolateDerivative( nodes.at( lastIndex + 1 ) ),
                    evaluatePolynomialDerivative( coefficients, offsets.at( lastIndex + 1 ) / offsetScale ) / offsetScale,
                    1.0E-10 );

            // Extrapolation with the polynomial through the first/last nodes
            if( isShiftedInterval )
            {
                for( const double offset : { -75.0 * offsetScaling, 9975.25 * offsetScaling } )
                {
                    BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolate( baseEpoch + offset ),
                                                evaluatePolynomial( coefficients, offset / offsetScale ),
                                                1.0E-12 );
                    BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolateDerivative( baseEpoch + offset ),
                                                evaluatePolynomialDerivative( coefficients, offset / offsetScale ) / offsetScale,
                                                1.0E-10 );
                }
            }
        }
    }
}

//! Test the tolerance with which a target is taken to coincide with a node: 10 times machine precision, relative to the
//! absolute value of the independent variable. The data are linear, and zero at the node under consideration: when coinciding,
//! the tabulated value (exactly zero) is returned, and otherwise the interpolated (non-zero) value
template< typename IndependentVariableType >
void testNodeCoincidenceTolerance( const IndependentVariableType baseEpoch )
{
    typedef typename scalar_type< IndependentVariableType >::value_type ScalarType;

    const int testNode = 5;
    const double timeStep = 60.0;
    std::vector< IndependentVariableType > nodes;
    std::vector< double > values;
    for( int i = 0; i < 12; i++ )
    {
        nodes.push_back( baseEpoch + static_cast< double >( i ) * timeStep );
        values.push_back( static_cast< double >( i - testNode ) );
    }
    interpolators::LagrangeInterpolator< IndependentVariableType, double > interpolator(
            nodes, values, 8, interpolators::huntingAlgorithm, interpolators::lagrange_no_boundary_interpolation );

    // Machine precision times absolute value of the node: a target coincides up to 10 times this value; the check that
    // precedes the computation of this tolerance excludes targets beyond 100 times this value
    const ScalarType toleranceUnit =
            std::numeric_limits< ScalarType >::epsilon( ) * std::abs( static_cast< ScalarType >( nodes.at( testNode ) ) );
    for( const double multiplier : { -300.0, -30.0, -8.0, -0.5, 0.5, 8.0, 30.0, 300.0 } )
    {
        const IndependentVariableType epoch = nodes.at( testNode ) + static_cast< ScalarType >( multiplier ) * toleranceUnit;
        BOOST_CHECK( epoch != nodes.at( testNode ) );
        if( std::fabs( multiplier ) < 10.0 )
        {
            BOOST_CHECK_EQUAL( interpolator.interpolate( epoch ), 0.0 );
        }
        else
        {
            const double expectedValue = static_cast< double >( static_cast< ScalarType >( epoch - nodes.at( testNode ) ) /
                                                                static_cast< ScalarType >( timeStep ) );
            BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolate( epoch ), expectedValue, 1.0E-12 );
        }
    }
}

BOOST_AUTO_TEST_SUITE( test_lagrange_interpolation )

// Test whetehr Lagrange interpolator can properly reproduce polynomial interpolation
// Since Lagrange interpolation uses a unique (n-1)th order polynomial to fit n data points,
// using an (n-1)th order polynomial as depedent variables should yield an exact reporduction
// of the original polynomial (barring numerical losses).
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_polynomials )
{
    std::map< double, double > dataMap;
    std::map< int, double > coefficients;
    std::vector< double > independentVariableVector = getIndependentVariableVector( );

    // Test interpolator for 4;6;8;10 data points per interpolant
    // (i.e. 3rd, 5th, 7th and 9th order polynomial)
    for( unsigned int stages = 4; stages < 11; stages += 2 )
    {
        dataMap.clear( );

        // Get polynomial coefficients for current number of points
        coefficients = getPolynomialCoefficients( stages - 1 );

        // Generate dependent variables
        for( unsigned int i = 0; i < independentVariableVector.size( ); i++ )
        {
            dataMap[ independentVariableVector.at( i ) ] = evaluatePolynomial( coefficients, independentVariableVector.at( i ) );
        }

        // Create interpolator
        interpolators::LagrangeInterpolator< double, double > interpolator = interpolators::LagrangeInterpolator< double, double >(
                dataMap, stages, interpolators::huntingAlgorithm, interpolators::lagrange_no_boundary_interpolation );

        // Iterate over all data points inside allowed (i.e. non-boundary) range
        int offsetEntries = stages / 2 - 1;
        for( unsigned int i = offsetEntries; i < independentVariableVector.size( ) - ( offsetEntries + 2 ); i++ )
        {
            // Test current interval at 10 equispaced points
            double currentStepSize = ( independentVariableVector.at( i + 1 ) - independentVariableVector.at( i ) ) / 10.0;
            for( unsigned j = 0; j < 10; j++ )
            {
                double currentDataPoint = independentVariableVector.at( i ) + static_cast< double >( j ) * currentStepSize;

                // Check interpolated value against theoretical polynomial
                if( j < 9 )
                {
                    BOOST_CHECK_CLOSE_FRACTION(
                            interpolator.interpolate( currentDataPoint ), evaluatePolynomial( coefficients, currentDataPoint ), 5.0E-15 );
                }
                else
                {
                    BOOST_CHECK_CLOSE_FRACTION(
                            interpolator.interpolate( currentDataPoint ), evaluatePolynomial( coefficients, currentDataPoint ), 2.0E-14 );
                }
            }
        }
    }
}

// Test that the shifted-interval boundary handling reproduces polynomials of the interpolation order over the full range
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_shifted_interval_boundary )
{
    std::vector< double > independentVariableVector = getIndependentVariableVector( );
    for( unsigned int stages = 4; stages < 11; stages += 2 )
    {
        std::map< int, double > coefficients = getPolynomialCoefficients( stages - 1 );
        std::map< double, double > dataMap;
        for( const double independentVariable : independentVariableVector )
        {
            dataMap[ independentVariable ] = evaluatePolynomial( coefficients, independentVariable );
        }
        interpolators::LagrangeInterpolator< double, double > interpolator(
                dataMap, stages, interpolators::huntingAlgorithm, interpolators::lagrange_shifted_interval_boundary_interpolation );

        // Check the first and last intervals, which are outside the range of the centred polynomials
        for( unsigned int i : { 0u, static_cast< unsigned int >( independentVariableVector.size( ) ) - 2 } )
        {
            for( unsigned j = 1; j < 10; j++ )
            {
                double currentDataPoint = independentVariableVector.at( i ) +
                        static_cast< double >( j ) / 10.0 * ( independentVariableVector.at( i + 1 ) - independentVariableVector.at( i ) );
                BOOST_CHECK_CLOSE_FRACTION(
                        interpolator.interpolate( currentDataPoint ), evaluatePolynomial( coefficients, currentDataPoint ), 1.0E-12 );
            }
        }
    }
}

// Test derivative of Lagrange interpolant for 5th order polynomial data with 6 stages, against the analytical derivative inside
// the domain, at a node and in the extrapolation region (shifted interval boundary handling), and against central finite
// differences in the cubic spline boundary region
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_derivative )
{
    const int stages = 6;
    std::map< int, double > coefficients = getPolynomialCoefficients( stages - 1 );
    std::map< double, double > dataMap;
    for( const double independentVariable : getIndependentVariableVector( ) )
    {
        dataMap[ independentVariable ] = evaluatePolynomial( coefficients, independentVariable );
    }

    interpolators::LagrangeInterpolator< double, double > interpolator(
            dataMap, stages, interpolators::huntingAlgorithm, interpolators::lagrange_shifted_interval_boundary_interpolation );
    for( const double evaluationPoint : { 3.0, 2.5, -0.05 } )
    {
        BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolateDerivative( evaluationPoint ),
                                    evaluatePolynomialDerivative( coefficients, evaluationPoint ),
                                    1.0E-11 );
    }

    // Cubic spline boundary interpolation at the lower and upper edge
    interpolators::LagrangeInterpolator< double, double > splineBoundaryInterpolator( dataMap, stages );
    const double finiteDifferenceStep = 1.0E-5;
    for( const double evaluationPoint : { 0.05, 100.0 } )
    {
        BOOST_CHECK_CLOSE_FRACTION( splineBoundaryInterpolator.interpolateDerivative( evaluationPoint ),
                                    ( splineBoundaryInterpolator.interpolate( evaluationPoint + finiteDifferenceStep ) -
                                      splineBoundaryInterpolator.interpolate( evaluationPoint - finiteDifferenceStep ) ) /
                                            ( 2.0 * finiteDifferenceStep ),
                                    1.0E-6 );
    }

    // Time independent variable and vector dependent variable, as for tabulated ephemerides
    std::map< Time, Eigen::VectorXd > vectorDataMap;
    for( const auto& dataPoint : dataMap )
    {
        vectorDataMap[ Time( dataPoint.first ) ] = Eigen::Vector2d( dataPoint.second, -2.0 * dataPoint.second );
    }
    interpolators::LagrangeInterpolator< Time, Eigen::VectorXd > vectorInterpolator(
            vectorDataMap, stages, interpolators::huntingAlgorithm, interpolators::lagrange_shifted_interval_boundary_interpolation );
    // Time( -0.05 ) is stored as -1 full period plus TIME_NORMALIZATION_TERM - 0.05 s which, where long double is double (MSVC,
    // Apple arm64), gives errors of up to half the resolution of a double at that value (2.3E-13 s for a period of 3600 s) in each
    // difference to a node, and a relative error of about 4E-11 (for 3600 s) in the extrapolated derivative
    for( const double evaluationPoint : { 3.0, 2.5, -0.05 } )
    {
        Eigen::VectorXd derivative = vectorInterpolator.interpolateDerivative( Time( evaluationPoint ) );
        BOOST_CHECK_CLOSE_FRACTION( derivative( 0 ), evaluatePolynomialDerivative( coefficients, evaluationPoint ), 1.0E-10 );
        BOOST_CHECK_CLOSE_FRACTION( derivative( 1 ), -2.0 * evaluatePolynomialDerivative( coefficients, evaluationPoint ), 1.0E-10 );
    }
}

// Test derivative close to a node (outside the node tolerance), for data with an offset that is large w.r.t. its variation
// (as for a position in meters). Without computing the barycentric sums relative to the value at the nearest node, the error is
// of the order of machine precision times offset divided by distance to node (here 1E-4 relative).
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_derivative_near_node )
{
    const int stages = 6;
    std::map< int, double > coefficients = getPolynomialCoefficients( stages - 1 );
    std::map< double, double > dataMap;
    for( const double independentVariable : getIndependentVariableVector( ) )
    {
        dataMap[ independentVariable ] = evaluatePolynomial( coefficients, independentVariable ) + 1.0E8;
    }

    interpolators::LagrangeInterpolator< double, double > interpolator( dataMap, stages );
    for( const double evaluationPoint : { 2.5 - 1.0E-6, 2.5 + 1.0E-6 } )
    {
        BOOST_CHECK_CLOSE_FRACTION( interpolator.interpolateDerivative( evaluationPoint ),
                                    evaluatePolynomialDerivative( coefficients, evaluationPoint ),
                                    1.0E-6 );
    }
}

// Test to check whether the various boundary handling methopds are properly implemented
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_boundary )
{
    std::vector< double > dataVector;
    std::map< int, double > coefficients;
    std::vector< double > independentVariableVector = getIndependentVariableVector( );

    unsigned int independentVariableVectorSize = independentVariableVector.size( );

    for( int testCase = 0; testCase < 4; testCase++ )
    {
        // Test interpolator for 4;6;8;10 data points per interpolant
        // (i.e. 3rd, 5th, 7th and 9th order polynomial)
        for( unsigned int stages = 4; stages < 11; stages += 2 )
        {
            dataVector.clear( );

            // Get polynomial coefficients for current number of points
            coefficients = getPolynomialCoefficients( stages - 1 );

            // Generate dependent variables
            for( unsigned int i = 0; i < independentVariableVectorSize; i++ )
            {
                dataVector.push_back( evaluatePolynomial( coefficients, independentVariableVector.at( i ) ) );
            }

            // Create interpolator with cubic spline interpolation at boundaries
            interpolators::LagrangeInterpolator< double, double > lagrangeInterpolator =
                    interpolators::LagrangeInterpolator< double, double >(
                            independentVariableVector,
                            dataVector,
                            stages,
                            interpolators::huntingAlgorithm,
                            static_cast< interpolators::LagrangeInterpolatorBoundaryHandling >( testCase ) );

            // Create spline interpolator from edge points at lower bound.
            int dataPointsForSpline = ( stages / 2 > 4 ) ? ( stages / 2 ) : 4;
            std::map< double, double > boundaryMap;
            for( int i = 0; i < dataPointsForSpline; i++ )
            {
                boundaryMap[ independentVariableVector.at( i ) ] = dataVector.at( i );
            }
            interpolators::CubicSplineInterpolator< double, double > lowerBoundInterpolator =
                    interpolators::CubicSplineInterpolator< double, double >( boundaryMap );

            // Test whether the Lagrange interpolators correctly evaluate the cubic spline
            // polynomials at the lower edges.
            for( unsigned int i = 0; i < stages / 2 - 1; i++ )
            {
                double currentStepSize = ( independentVariableVector.at( i + 1 ) - independentVariableVector.at( i ) ) / 10.0;
                for( unsigned int j = 0; j < 10; j++ )
                {
                    double currentTestIndependentVariable =
                            independentVariableVector.at( i ) + static_cast< double >( j ) * currentStepSize;
                    double interpolatedValue = lagrangeInterpolator.interpolate( currentTestIndependentVariable );
                    if( testCase < 2 )
                    {
                        BOOST_CHECK_EQUAL( interpolatedValue, lowerBoundInterpolator.interpolate( currentTestIndependentVariable ) );
                    }
                    else
                    {
                        BOOST_CHECK_EQUAL( !( interpolatedValue == interpolatedValue ), true );
                    }
                }
            }

            // Create spline interpolator from edge points at upper bound.
            boundaryMap.clear( );
            for( unsigned int i = independentVariableVectorSize - dataPointsForSpline; i < independentVariableVectorSize; i++ )
            {
                boundaryMap[ independentVariableVector.at( i ) ] = dataVector.at( i );
            }
            interpolators::CubicSplineInterpolator< double, double > upperBoundInterpolator =
                    interpolators::CubicSplineInterpolator< double, double >( boundaryMap );

            // Test whether the Lagrange interpolators correctly evaluate the cubic spline
            // polynomials at the uper edges.
            for( unsigned int i = 0; i < stages / 2 - 1; i++ )
            {
                double currentStepSize = ( independentVariableVector.at( independentVariableVectorSize - i - 1 ) -
                                           independentVariableVector.at( independentVariableVectorSize - i - 2 ) ) /
                        10.0;
                for( unsigned int j = 0; j < 10; j++ )
                {
                    double currentTestIndependentVariable = independentVariableVector.at( independentVariableVectorSize - i - 1 ) -
                            static_cast< double >( j ) * currentStepSize;
                    double interpolatedValue = lagrangeInterpolator.interpolate( currentTestIndependentVariable );

                    if( testCase < 2 )
                    {
                        BOOST_CHECK_EQUAL( interpolatedValue, upperBoundInterpolator.interpolate( currentTestIndependentVariable ) );
                    }
                    else
                    {
                        BOOST_CHECK_EQUAL( !( interpolatedValue == interpolatedValue ), true );
                    }
                }
            }
        }
    }

    // Test whether an error is thrown if lagrange_no_boundary_interpolation is
    // selected an interpolation at the boundaries is requested.
    {
        // Test interpolators with various number of stages
        for( unsigned int stages = 4; stages < 11; stages += 2 )
        {
            dataVector.clear( );

            // Get polynomial coefficients for current number of points
            coefficients = getPolynomialCoefficients( stages - 1 );

            // Generate dependent variables
            for( unsigned int i = 0; i < independentVariableVectorSize; i++ )
            {
                dataVector.push_back( evaluatePolynomial( coefficients, independentVariableVector.at( i ) ) );
            }

            // Create interpolator lagrange_no_boundary_interpolation
            interpolators::LagrangeInterpolator< double, double > lagrangeInterpolator =
                    interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                           dataVector,
                                                                           stages,
                                                                           interpolators::huntingAlgorithm,
                                                                           interpolators::lagrange_no_boundary_interpolation );

            // Test for each whether the interpolator correctly throws an exception if
            // interpolation at the lower boundary is requested.
            for( unsigned int i = 0; i < stages / 2 - 1; i++ )
            {
                double currentStepSize = ( independentVariableVector.at( i + 1 ) - independentVariableVector.at( i ) ) / 3.0;

                for( unsigned int j = 0; j < 3; j++ )
                {
                    double currentTestIndependentVariable =
                            independentVariableVector.at( i ) + static_cast< double >( j ) * currentStepSize;
                    // Test that the expected exception is thrown for value below minimum value
                    BOOST_CHECK_THROW( lagrangeInterpolator.interpolate( currentTestIndependentVariable ),
                                       tudat::exceptions::LagrangeInterpolationOutOfBoundsError< double > );
                    try
                    {
                        lagrangeInterpolator.interpolate( currentTestIndependentVariable );
                    }
                    catch( tudat::exceptions::LagrangeInterpolationOutOfBoundsError< double > const& e )
                    {
                        int lowerReliableIndex = stages / 2 - 1;
                        int upperReliableIndex = independentVariableVectorSize - lowerReliableIndex - 1;
                        // Check that the exception instance has the expected values
                        BOOST_CHECK_CLOSE_FRACTION( e.requestedValue, currentTestIndependentVariable, 1.0E-15 );
                        BOOST_CHECK_CLOSE_FRACTION( e.lowerBound, independentVariableVector.at( lowerReliableIndex ), 1.0E-15 );
                        BOOST_CHECK_CLOSE_FRACTION( e.upperBound, independentVariableVector.at( upperReliableIndex ), 1.0E-15 );
                    }
                }
            }

            // Test for each whether the interpolator correctly throws an exception if
            // interpolation at the upper boundary is requested.
            for( unsigned int i = 0; i < stages / 2 - 1; i++ )
            {
                double currentStepSize = ( independentVariableVector.at( independentVariableVectorSize - i - 1 ) -
                                           independentVariableVector.at( independentVariableVectorSize - i - 2 ) ) /
                        3.0;
                for( unsigned int j = 0; j < 3; j++ )
                {
                    double currentTestIndependentVariable = independentVariableVector.at( independentVariableVectorSize - i - 1 ) -
                            static_cast< double >( j ) * currentStepSize;
                    BOOST_CHECK_THROW( lagrangeInterpolator.interpolate( currentTestIndependentVariable ),
                                       tudat::exceptions::LagrangeInterpolationOutOfBoundsError< double > );
                    try
                    {
                        lagrangeInterpolator.interpolate( currentTestIndependentVariable );
                    }
                    catch( tudat::exceptions::LagrangeInterpolationOutOfBoundsError< double > const& e )
                    {
                        int lowerReliableIndex = stages / 2 - 1;
                        int upperReliableIndex = independentVariableVectorSize - lowerReliableIndex - 1;
                        // Check that the exception instance has the expected values
                        BOOST_CHECK_CLOSE_FRACTION( e.requestedValue, currentTestIndependentVariable, 1.0E-15 );
                        BOOST_CHECK_CLOSE_FRACTION( e.lowerBound, independentVariableVector.at( lowerReliableIndex ), 1.0E-15 );
                        BOOST_CHECK_CLOSE_FRACTION( e.upperBound, independentVariableVector.at( upperReliableIndex ), 1.0E-15 );
                    }
                }
            }
        }
    }
}

// Test to check whether the various error handling methods are correctly implemented
BOOST_AUTO_TEST_CASE( test_lagrange_error_checks )
{
    std::map< double, double > dataMap;
    std::vector< double > dataVector;
    std::map< int, double > coefficients;
    std::vector< double > independentVariableVector = getIndependentVariableVector( );

    bool runtimeErrorOccurred;

    {
        // Create interpolator with empty data map
        runtimeErrorOccurred = false;
        try
        {
            interpolators::LagrangeInterpolator< double, double > interpolator = interpolators::LagrangeInterpolator< double, double >(
                    dataMap, 8, interpolators::huntingAlgorithm, interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;

        // Create interpolator with empty independent variable vector
        runtimeErrorOccurred = false;
        try
        {
            dataVector.push_back( 1.0 );
            interpolators::LagrangeInterpolator< double, double > interpolator =
                    interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                           dataVector,
                                                                           8,
                                                                           interpolators::huntingAlgorithm,
                                                                           interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;
        dataVector.clear( );

        // Create interpolator with empty dependent variable vector
        bool runtimeErrorOccurred = false;
        try
        {
            independentVariableVector.push_back( 1.0 );
            interpolators::LagrangeInterpolator< double, double > interpolator =
                    interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                           dataVector,
                                                                           8,
                                                                           interpolators::huntingAlgorithm,
                                                                           interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;
        independentVariableVector = getIndependentVariableVector( );
    }

    // Create interpolator with NaN first entry (cannot make zero value)
    {
        // Create interpolator with NaN first entry from map constructor
        runtimeErrorOccurred = false;
        try
        {
            coefficients = getPolynomialCoefficients( 7 );
            dataMap[ independentVariableVector.at( 0 ) ] = TUDAT_NAN;
            for( unsigned int i = 1; i < independentVariableVector.size( ); i++ )
            {
                dataMap[ independentVariableVector.at( i ) ] = evaluatePolynomial( coefficients, independentVariableVector.at( i ) );
            }
            interpolators::LagrangeInterpolator< double, double > interpolator = interpolators::LagrangeInterpolator< double, double >(
                    dataMap, 8, interpolators::huntingAlgorithm, interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;
        coefficients.clear( );
        dataMap.clear( );

        // Create interpolator with NaN first entry from vectors constructor
        runtimeErrorOccurred = false;
        try
        {
            coefficients = getPolynomialCoefficients( 7 );
            dataMap[ independentVariableVector.at( 0 ) ] = TUDAT_NAN;
            for( unsigned int i = 1; i < independentVariableVector.size( ); i++ )
            {
                dataVector.push_back( evaluatePolynomial( coefficients, independentVariableVector.at( i ) ) );
            }
            interpolators::LagrangeInterpolator< double, double > interpolator =
                    interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                           dataVector,
                                                                           8,
                                                                           interpolators::huntingAlgorithm,
                                                                           interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;
        coefficients.clear( );
        dataVector.clear( );
    }

    // Test error throwing when making Lagrange Interpolator with odd number of stages
    {
        // Test for a range of odd number of stages
        for( unsigned int numberOfStages = 1; numberOfStages < 12; numberOfStages += 2 )
        {
            // Create interpolator with odd number of stages for map constructor
            runtimeErrorOccurred = false;
            try
            {
                coefficients = getPolynomialCoefficients( numberOfStages - 1 );
                for( unsigned int i = 0; i < independentVariableVector.size( ); i++ )
                {
                    dataMap[ independentVariableVector.at( i ) ] = evaluatePolynomial( coefficients, independentVariableVector.at( i ) );
                }
                interpolators::LagrangeInterpolator< double, double > interpolator = interpolators::LagrangeInterpolator< double, double >(
                        dataMap, numberOfStages, interpolators::huntingAlgorithm, interpolators::lagrange_no_boundary_interpolation );
            }
            catch( std::runtime_error const& )
            {
                runtimeErrorOccurred = true;
            }
            BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
            runtimeErrorOccurred = false;
            coefficients.clear( );
            dataMap.clear( );

            // Create interpolator with odd number of stages for vectors constructor
            runtimeErrorOccurred = false;
            try
            {
                coefficients = getPolynomialCoefficients( numberOfStages - 1 );
                for( unsigned int i = 0; i < independentVariableVector.size( ); i++ )
                {
                    dataVector.push_back( evaluatePolynomial( coefficients, independentVariableVector.at( i ) ) );
                }
                interpolators::LagrangeInterpolator< double, double > interpolator =
                        interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                               dataVector,
                                                                               numberOfStages,
                                                                               interpolators::huntingAlgorithm,
                                                                               interpolators::lagrange_no_boundary_interpolation );
            }
            catch( std::runtime_error const& )
            {
                runtimeErrorOccurred = true;
            }
            BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
            runtimeErrorOccurred = false;
            coefficients.clear( );
            dataVector.clear( );
        }
    }

    // Test error throwing when making Lagrange Interpolator from vectors constructor with
    // differently sized (in)dependent variable vectors
    {
        int numberOfStages = 8;
        runtimeErrorOccurred = false;
        try
        {
            coefficients = getPolynomialCoefficients( numberOfStages - 1 );
            for( unsigned int i = 0; i < independentVariableVector.size( ) - 1; i++ )
            {
                dataVector.push_back( evaluatePolynomial( coefficients, independentVariableVector.at( i ) ) );
            }
            interpolators::LagrangeInterpolator< double, double > interpolator =
                    interpolators::LagrangeInterpolator< double, double >( independentVariableVector,
                                                                           dataVector,
                                                                           numberOfStages,
                                                                           interpolators::huntingAlgorithm,
                                                                           interpolators::lagrange_no_boundary_interpolation );
        }
        catch( std::runtime_error const& )
        {
            runtimeErrorOccurred = true;
        }
        BOOST_CHECK_EQUAL( runtimeErrorOccurred, 1 );
        runtimeErrorOccurred = false;
        coefficients.clear( );
        dataVector.clear( );
    }
}

// Test interpolation near a tabulated Time when the normalized difference vanishes.
//
// Time stores the number of full periods and the seconds into the current period separately.
// Two Time values can therefore compare unequal because their seconds members differ by one
// ULP, while subtracting and normalizing them produces a difference that casts to zero. Since
// the barycentric formula contains terms proportional to 1 / ( x - x_j ), the interpolator
// must recognize this case as a coinciding stencil point and return its tabulated value.
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_sub_ulp_time_offset )
{
    // Number of points per interpolant, and offset from the domain edges within which the
    // centered interpolant is used.
    const int numberOfStages = 8;
    const int offsetEntries = numberOfStages / 2 - 1;

    // Number of full periods since J2000 of the first tabulated epoch (in 2014).
    const int baseFullPeriods = 468000000 / TIME_NORMALIZATION_INTEGER_TERM;

    // This remainder is deliberately small compared with a full period, so a one-ULP offset
    // from it is rounded away when the difference of two epochs is normalized. This holds for
    // both 64-bit and 80-bit long double representations.
    const long double secondsIntoFullPeriod = 0.125L;

    // Create tabulated epochs, uniformly spaced by one full period.
    const int numberOfNodes = 12;
    std::vector< Time > independentVariableVector;
    for( int i = 0; i < numberOfNodes; i++ )
    {
        independentVariableVector.push_back( Time( baseFullPeriods + i, secondsIntoFullPeriod ) );
    }

    // Create dependent variables from a polynomial of order numberOfStages - 1, evaluated in
    // full periods since the first tabulated epoch, so that the interpolant reproduces it exactly.
    const std::map< int, double > coefficients = getPolynomialCoefficients( numberOfStages - 1 );
    std::vector< double > dependentVariableVector;
    for( int i = 0; i < numberOfNodes; i++ )
    {
        dependentVariableVector.push_back( evaluatePolynomial( coefficients, static_cast< double >( i ) ) );
    }

    interpolators::LagrangeInterpolator< Time, double > interpolator( independentVariableVector,
                                                                      dependentVariableVector,
                                                                      numberOfStages,
                                                                      interpolators::huntingAlgorithm,
                                                                      interpolators::lagrange_no_boundary_interpolation );

    // Iterate over epochs for which a centered stencil is used both immediately below and
    // immediately above the tabulated value.
    for( int i = offsetEntries + 1; i < numberOfNodes - offsetEntries - 1; i++ )
    {
        const Time tabulatedEpoch = independentVariableVector.at( i );
        const double tabulatedValue = dependentVariableVector.at( i );

        // The epoch immediately below produces a zero normalized difference. The epoch
        // immediately above provides the corresponding finite-difference control case.
        const Time epochJustBelow( baseFullPeriods + i, std::nextafter( secondsIntoFullPeriod, 0.0L ) );
        const Time epochJustAbove( baseFullPeriods + i, std::nextafter( secondsIntoFullPeriod, 1.0L ) );

        // Verify that both epochs are distinct from the tabulated epoch and that normalization
        // maps the lower difference to zero in the interpolator's scalar precision.
        BOOST_CHECK( epochJustBelow != tabulatedEpoch );
        BOOST_CHECK( epochJustAbove != tabulatedEpoch );
        BOOST_CHECK_EQUAL( static_cast< long double >( epochJustBelow - tabulatedEpoch ), 0.0L );

        const double valueJustBelow = interpolator.interpolate( epochJustBelow );
        const double valueJustAbove = interpolator.interpolate( epochJustAbove );

        BOOST_CHECK( std::isfinite( valueJustBelow ) );
        BOOST_CHECK( std::isfinite( valueJustAbove ) );

        BOOST_CHECK_CLOSE_FRACTION( valueJustBelow, tabulatedValue, 1.0E-14 );
        BOOST_CHECK_CLOSE_FRACTION( valueJustAbove, tabulatedValue, 1.0E-14 );
    }
}

// Test exact reproduction of a constant function by barycentric Lagrange interpolation.
//
// The Lagrange basis functions form a partition of unity, so a constant function is reproduced
// exactly in real arithmetic. In barycentric form, the numerator is the constant-scaled version
// of the denominator. Using a power-of-two constant makes that scaling exact in floating-point
// arithmetic, allowing bitwise equality to test the partition-of-unity property directly.
//
// The double independent-variable type selects 64-bit scalar accumulation on every platform.
// This ensures that the test exercises the precision used when long double provides no extra
// precision over double.
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_partition_of_unity )
{
    // Constant dependent variable: 2^37 metres, of the order of a heliocentric distance.
    const double constantValue = 137438953472.0;

    // Tabulated epochs, uniformly spaced by 60 s, at a realistic epoch (seconds since J2000).
    const double firstEpoch = 4.7E8;
    const double timeStep = 60.0;
    const int numberOfNodes = 12;

    std::vector< double > independentVariableVector;
    std::vector< double > dependentVariableVector;
    for( int i = 0; i < numberOfNodes; i++ )
    {
        independentVariableVector.push_back( firstEpoch + static_cast< double >( i ) * timeStep );
        dependentVariableVector.push_back( constantValue );
    }

    // Test interpolator for 4;6;8;10 data points per interpolant.
    for( int numberOfStages = 4; numberOfStages < 11; numberOfStages += 2 )
    {
        const int offsetEntries = numberOfStages / 2 - 1;

        interpolators::LagrangeInterpolator< double, double > interpolator( independentVariableVector,
                                                                            dependentVariableVector,
                                                                            numberOfStages,
                                                                            interpolators::huntingAlgorithm,
                                                                            interpolators::lagrange_no_boundary_interpolation );

        // Iterate over all intervals in which the centered interpolant is used, and sample each
        // of them densely away from the tabulated epochs themselves.
        for( int i = offsetEntries; i < numberOfNodes - offsetEntries - 1; i++ )
        {
            for( int j = 1; j < 50; j++ )
            {
                const double currentEpoch = independentVariableVector.at( i ) + timeStep * static_cast< double >( j ) / 50.0;

                // Bitwise equality: the interpolated value of a constant function may not depend
                // on where in the interval it is evaluated.
                BOOST_CHECK_EQUAL( interpolator.interpolate( currentEpoch ), constantValue );
            }
        }
    }
}

// Test values and derivatives for polynomial data, for double and Time independent variables and all boundary handling options
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_values_and_derivatives )
{
    // Double independent variable, at a realistic epoch (seconds since J2000)
    testPolynomialInterpolation< double >( 4.7E8 );

    // Time independent variable, for each of the first nodes of getTimeBaseEpochs( )
    for( const Time& baseEpoch : getTimeBaseEpochs( ) )
    {
        testPolynomialInterpolation< Time >( baseEpoch );
    }
}

// Test tolerance for a target to coincide with a node, for double and Time independent variables
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_node_coincidence_tolerance )
{
    testNodeCoincidenceTolerance< double >( 4.7E8 );
    testNodeCoincidenceTolerance< Time >( Time( 468000000 / TIME_NORMALIZATION_INTEGER_TERM, 1000.125L ) );
}

// Test that interpolation with Time nodes is identical (bitwise) to interpolation with the seconds since the first node as
// independent variable (and the same scalar type), for which all differences are free of rounding errors. An error in the
// handling of the full periods and seconds of Time objects (differences across period boundaries, negative times, large
// numbers of full periods) changes the result
BOOST_AUTO_TEST_CASE( test_lagrange_interpolation_time_period_boundaries )
{
    using namespace interpolators;

    const std::vector< double > offsets = getNodeOffsets( );
    const std::map< int, double > coefficients = getPolynomialCoefficients( 7 );
    std::vector< double > values;
    for( const double offset : offsets )
    {
        values.push_back( evaluatePolynomial( coefficients, offset / ( 2048.0 * offsetScaling ) ) );
    }

    for( const Time& baseEpoch : getTimeBaseEpochs( ) )
    {
        std::vector< Time > nodes;
        for( const double offset : offsets )
        {
            nodes.push_back( baseEpoch + offset );
        }

        for( int stages = 4; stages <= 8; stages += 2 )
        {
            LagrangeInterpolator< Time, double > timeInterpolator(
                    nodes, values, stages, huntingAlgorithm, lagrange_shifted_interval_boundary_interpolation );
            LagrangeInterpolator< double, double, long double > offsetInterpolator(
                    offsets, values, stages, huntingAlgorithm, lagrange_shifted_interval_boundary_interpolation );

            // At each node (fraction 0) and inside each interval
            for( unsigned int i = 0; i < offsets.size( ) - 1; i++ )
            {
                for( const double fraction : { 0.0, 0.125, 0.5, 0.875 } )
                {
                    const double offset = offsets.at( i ) + fraction * ( offsets.at( i + 1 ) - offsets.at( i ) );
                    BOOST_CHECK_EQUAL( timeInterpolator.interpolate( baseEpoch + offset ), offsetInterpolator.interpolate( offset ) );
                    BOOST_CHECK_EQUAL( timeInterpolator.interpolateDerivative( baseEpoch + offset ),
                                       offsetInterpolator.interpolateDerivative( offset ) );
                }
            }

            // Last node, and outside the domain
            for( const double offset : { -75.0 * offsetScaling, offsets.back( ), offsets.back( ) + 75.0 * offsetScaling } )
            {
                BOOST_CHECK_EQUAL( timeInterpolator.interpolate( baseEpoch + offset ), offsetInterpolator.interpolate( offset ) );
                BOOST_CHECK_EQUAL( timeInterpolator.interpolateDerivative( baseEpoch + offset ),
                                   offsetInterpolator.interpolateDerivative( offset ) );
            }
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
