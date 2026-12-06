/*    Copyright (c) 2010-2025, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include <algorithm>
#include <cmath>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/observation_models/linkEndMotionQuadrature.h"
#include "tudat/math/basic/mathematicalConstants.h"
#include "tudat/math/quadrature/gaussianQuadrature.h"

namespace tudat
{

namespace observation_models
{

LinkEndMotionQuadrature::LinkEndMotionQuadrature(
        const std::vector< std::function< Eigen::Vector6d( const Time& ) > >& bodyStateFunctions,
        const std::vector< std::function< Eigen::Vector3d( const Time& ) > >& referencePointPositionFunctions,
        const double maximumSubIntervalLength,
        const unsigned int numberOfNodes ):
    bodyStateFunctions_( bodyStateFunctions ), referencePointPositionFunctions_( referencePointPositionFunctions ),
    maximumSubIntervalLength_( maximumSubIntervalLength ),
    nodes_( numerical_quadrature::getGaussQuadratureNodesAndWeights< double >( )->getNodes( numberOfNodes ) ),
    weights_( numerical_quadrature::getGaussQuadratureNodesAndWeights< double >( )->getWeights( numberOfNodes ) )
{}

double LinkEndMotionQuadrature::computeLightTimeChange( const double receptionIntervalLength,
                                                        const std::vector< double >& legLightTimeChanges,
                                                        const std::vector< double >& legCorrectionChanges,
                                                        const std::vector< Time >& startLinkEndTimes,
                                                        const std::vector< Eigen::Vector6d >& startLinkEndStates ) const
{
    // Length of the count at each link end
    const std::vector< double > intervalLengths = computeLinkEndIntervalLengths( receptionIntervalLength, legLightTimeChanges );

    // Displacement over the count at each link-end time of the start signal
    std::vector< Eigen::Vector3d > displacements( startLinkEndTimes.size( ) );
    for( unsigned int i = 0; i < startLinkEndTimes.size( ); i++ )
    {
        // Retransmission without delay: same epoch as the reception, so same displacement
        if( i % 2 == 0 && i > 0 && startLinkEndTimes.at( i ) == startLinkEndTimes.at( i - 1 ) )
        {
            displacements.at( i ) = displacements.at( i - 1 );
            continue;
        }

        // Link-end time i belongs to link end ( i + 1 ) / 2 (times are ordered per leg: transmitter, receiver)
        const unsigned int linkEndIndex = ( i + 1 ) / 2;
        displacements.at( i ) = computeDisplacement( linkEndIndex, startLinkEndTimes.at( i ), intervalLengths.at( linkEndIndex ) );
    }

    // Sum over the legs of the change of the range and of the light-time corrections
    double lightTimeChange = 0.0;
    for( unsigned int leg = 0; leg < legCorrectionChanges.size( ); leg++ )
    {
        // Leg vector (transmitter to receiver) of the start signal, and its change over the count
        const Eigen::Vector3d legVector = ( startLinkEndStates.at( 2 * leg + 1 ) - startLinkEndStates.at( 2 * leg ) ).segment( 0, 3 );
        const Eigen::Vector3d legVectorChange = displacements.at( 2 * leg + 1 ) - displacements.at( 2 * leg );

        lightTimeChange += computeRangeChange( legVector, legVectorChange ) / physical_constants::getSpeedOfLight< double >( ) +
                legCorrectionChanges.at( leg );
    }
    return lightTimeChange;
}

std::vector< double > LinkEndMotionQuadrature::computeLinkEndIntervalLengths( const double receptionIntervalLength,
                                                                              const std::vector< double >& legLightTimeChanges ) const
{
    // Interval at the transmitter of a leg: interval at its receiver minus the change of the light time of the leg
    std::vector< double > intervalLengths( legLightTimeChanges.size( ) + 1 );
    intervalLengths.back( ) = receptionIntervalLength;
    for( int leg = static_cast< int >( legLightTimeChanges.size( ) ) - 1; leg >= 0; leg-- )
    {
        intervalLengths.at( leg ) = intervalLengths.at( leg + 1 ) - legLightTimeChanges.at( leg );
    }
    return intervalLengths;
}

Eigen::Vector3d LinkEndMotionQuadrature::computeDisplacement( const unsigned int linkEndIndex,
                                                              const Time& startTime,
                                                              const double intervalLength ) const
{
    // Displacement of the body
    Eigen::Vector3d displacement = integrateBodyVelocity( linkEndIndex, startTime, intervalLength );

    // Change of the position w.r.t. the body (small, so differenced directly)
    if( referencePointPositionFunctions_.at( linkEndIndex ) != nullptr )
    {
        const Time endTime = startTime + static_cast< long double >( intervalLength );
        displacement += referencePointPositionFunctions_.at( linkEndIndex )( endTime ) -
                referencePointPositionFunctions_.at( linkEndIndex )( startTime );
    }
    return displacement;
}

Eigen::Vector3d LinkEndMotionQuadrature::integrateBodyVelocity( const unsigned int linkEndIndex,
                                                                const Time& startTime,
                                                                const double intervalLength ) const
{
    // Equal sub-intervals of at most the maximum sub-interval length
    const int numberOfSubIntervals =
            std::max( 1, static_cast< int >( std::ceil( std::fabs( intervalLength ) / maximumSubIntervalLength_ ) ) );
    const double subIntervalLength = intervalLength / static_cast< double >( numberOfSubIntervals );

    // Gauss-Legendre quadrature on each sub-interval: node x in [-1, 1] maps to sub-interval time ( x + 1 ) / 2 * subIntervalLength, weight
    // w to w / 2 * subIntervalLength
    Eigen::Vector3d displacement = Eigen::Vector3d::Zero( );
    for( int i = 0; i < numberOfSubIntervals; i++ )
    {
        for( int j = 0; j < nodes_.size( ); j++ )
        {
            const Time nodeTime = startTime + static_cast< long double >( ( i + 0.5 + 0.5 * nodes_[ j ] ) * subIntervalLength );
            displacement += 0.5 * weights_[ j ] * subIntervalLength * bodyStateFunctions_.at( linkEndIndex )( nodeTime ).segment( 3, 3 );
        }
    }
    return displacement;
}

double LinkEndMotionQuadrature::computeRangeChange( const Eigen::Vector3d& legVector, const Eigen::Vector3d& legVectorChange )
{
    // |r + Delta r| - |r| = ( |r + Delta r|^2 - |r|^2 ) / ( |r + Delta r| + |r| ), with the numerator expanded so that no two large
    // numbers are subtracted
    return ( 2.0 * legVector.dot( legVectorChange ) + legVectorChange.squaredNorm( ) ) /
            ( ( legVector + legVectorChange ).norm( ) + legVector.norm( ) );
}

}  // namespace observation_models

}  // namespace tudat
