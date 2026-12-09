/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/basic_astro/marsdenAcceleration.h"

namespace tudat
{
namespace basic_astrodynamics
{

void MarsdenAcceleration::updateMembers( const double currentTime )
{
    // This checks that the time is different from the "last time" (so we are not recomputing at the same epoch)
    if( !( this->currentTime_ == currentTime ) )
    {
        // Distance (even when tau is different from 0) at which the rotation matrix gets evaluated
        currentRelativeState_ =
                relativeStateToSunFunction_( );  // Function defined in createAccelerationModels.cpp (state of the body = body
                                                 // undergoing the acceleration- state of the sun = body exerting the acceleration)

        // Heliocentric position shifted when the tau parameter is != 0.
        // It evaluates the heliocentric position at t - tau, from a linear motion law: r(t - tau) = r(t) - v(t) * tau
        // (works for positive and negative tau; reduces to r(t) for tau = 0)
        // IT IS AN APPROXIMATION!!
        currentDelayedPosition_ = currentRelativeState_.segment( 0, 3 ) - currentRelativeState_.segment( 3, 3 ) * timeOffset_;

        // Heliocentric distance in AU, at t - tau. Distance used in the computation of g(r)
        currentHeliocentricDistanceAu_ = currentDelayedPosition_.norm( ) / physical_constants::ASTRONOMICAL_UNIT;

        // Scaling function g(r)
        const double rRatio = currentHeliocentricDistanceAu_ / scaleDistance_;
        // Calculation of the g(r) function
        currentGFunction_ =
                normalizationConstant_ * std::pow( rRatio, -exponentM_ ) * std::pow( 1.0 + std::pow( rRatio, exponentN_ ), -exponentK_ );

        // Rotation RSW -> inertial, from the heliocentric state
        currentRotationRswToInertial_ = reference_frames::getRswSatelliteCenteredToInertialFrameRotationMatrix( currentRelativeState_ );

        currentAccelerationInRswFrame_ = coefficients_ * currentGFunction_;
        currentAcceleration_ = currentRotationRswToInertial_ * currentAccelerationInRswFrame_;

        this->currentTime_ = currentTime;
    }
}

}  // namespace basic_astrodynamics

}  // namespace tudat
