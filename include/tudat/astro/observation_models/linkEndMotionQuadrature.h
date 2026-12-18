/*    Copyright (c) 2010-2025, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_LINKENDMOTIONQUADRATURE_H
#define TUDAT_LINKENDMOTIONQUADRATURE_H

#include <functional>
#include <memory>
#include <vector>

#include <Eigen/Core>

#include "tudat/basics/basicTypedefs.h"
#include "tudat/basics/timeType.h"

namespace tudat
{

namespace observation_models
{

/*! Change of the light time of a multi-leg link between the signals received at the start and at the end of a Doppler count,
 * computed from the motion of the link ends instead of by differencing the two light times, whose rounding dominates the
 * numerical error at short count times.
 *
 * Per leg j: Delta tau_j = Delta rho_j / c + Delta C_j, with the exact
 * Delta rho_j = ( 2 r_j . Delta r_j + |Delta r_j|^2 ) / ( |r_j + Delta r_j| + |r_j| ), r_j the leg vector of the start signal,
 * and Delta r_j the difference of the displacements of its two link ends over the count. The displacement of a link end is the
 * velocity of its body integrated with a composite Gauss-Legendre quadrature, plus the change of its position w.r.t. that body.
 *
 * Link ends are indexed from the transmitter (0) to the receiver (number of legs); link-end times and states are ordered per leg
 * (transmitter, receiver), as in the light-time solution: (t_0, t_1, t_1', t_2, ...), with t_1' - t_1 the retransmission delay.
 */
class LinkEndMotionQuadrature
{
public:
    /*! Constructor
     * \param bodyStateFunctions Per link end, state of its body in the global frame
     * \param referencePointPositionFunctions Per link end, position of the link end w.r.t. its body, in the orientation of the
     * global frame (nullptr for the body center)
     * \param maximumSubIntervalLength Maximum length of a quadrature sub-interval (s)
     * \param numberOfNodes Number of Gauss-Legendre nodes per sub-interval
     */
    LinkEndMotionQuadrature( const std::vector< std::function< Eigen::Vector6d( const Time& ) > >& bodyStateFunctions,
                             const std::vector< std::function< Eigen::Vector3d( const Time& ) > >& referencePointPositionFunctions,
                             const double maximumSubIntervalLength,
                             const unsigned int numberOfNodes );

    /*! Change of the light time (with corrections) over the count
     * \param receptionIntervalLength Length of the count at the receiver (TDB, s)
     * \param legLightTimeChanges Per leg, difference of the light times (with corrections) at the end and start of the count (s);
     * used only for the length of the interval at each link end
     * \param legCorrectionChanges Per leg, difference of the light-time corrections at the end and start of the count (s)
     * \param startLinkEndTimes Link-end times of the signal received at the start of the count
     * \param startLinkEndStates Link-end states of the signal received at the start of the count
     * \return Change of the light time (s)
     */
    double computeLightTimeChange( const double receptionIntervalLength,
                                   const std::vector< double >& legLightTimeChanges,
                                   const std::vector< double >& legCorrectionChanges,
                                   const std::vector< Time >& startLinkEndTimes,
                                   const std::vector< Eigen::Vector6d >& startLinkEndStates ) const;

private:
    // Length of the interval of the count at each link end (s), from the receiver back to the transmitter
    std::vector< double > computeLinkEndIntervalLengths( const double receptionIntervalLength,
                                                         const std::vector< double >& legLightTimeChanges ) const;

    // Displacement of a link end from startTime to startTime + intervalLength (m)
    Eigen::Vector3d computeDisplacement( const unsigned int linkEndIndex, const Time& startTime, const double intervalLength ) const;

    // Velocity of the body of a link end, integrated from startTime to startTime + intervalLength (m)
    Eigen::Vector3d integrateBodyVelocity( const unsigned int linkEndIndex, const Time& startTime, const double intervalLength ) const;

    // Change of the length of a leg (m), from its leg vector and the change of that vector, without cancellation
    static double computeRangeChange( const Eigen::Vector3d& legVector, const Eigen::Vector3d& legVectorChange );

    // Per link end, state of its body in the global frame
    std::vector< std::function< Eigen::Vector6d( const Time& ) > > bodyStateFunctions_;

    // Per link end, position of the link end w.r.t. its body (nullptr for the body center)
    std::vector< std::function< Eigen::Vector3d( const Time& ) > > referencePointPositionFunctions_;

    // Maximum length of a quadrature sub-interval (s)
    double maximumSubIntervalLength_;

    // Gauss-Legendre nodes and weights on [-1, 1]
    Eigen::ArrayXd nodes_;
    Eigen::ArrayXd weights_;
};

}  // namespace observation_models

}  // namespace tudat

#endif  // TUDAT_LINKENDMOTIONQUADRATURE_H
