/*    Copyright (c) 2010-2023, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    References:
 *          Marsden, B. G., Sekanina, Z., Yeomans, D. K. (1973), Comets and nongravitational forces. V,
 *          The Astronomical Journal, 78, 211.
 */

// header guard
#ifndef TUDAT_MARSDENACCELERATION_H
#define TUDAT_MARSDENACCELERATION_H

#include <memory>
#include <cmath>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <vector>
#include <functional>
#include <iostream>

#include "tudat/astro/basic_astro/accelerationModel.h"
#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/reference_frames/referenceFrameTransformations.h"

namespace tudat
{
namespace basic_astrodynamics
{

// Marsden-type non-gravitational acceleration (for cometary outgassing / some Yarkovsky cases).
/*
 *  The acceleration is defined in the RSW frame (radial, transverse, normal) of the body w.r.t. the Sun:
 *
 *  a_RSW = [A1, A2, A3] * g(r)
 *  g(r)  = normalizationConstant * (r/scaleDistance)^(-exponentM) * ( 1 + (r/scaleDistance)^exponentN )^(-exponentK)
 *
 *  with r the heliocentric distance in AU, evaluated at t - timeOffset (in this function approximated with a linear motion law).
 *  The result is rotated to the integration (inertial) frame, using the RSW frame at time t.
 *  The model's parameters can be set by the user - default to standard Marsden Acceleration model's parameters
 */
class MarsdenAcceleration : public basic_astrodynamics::AccelerationModel< Eigen::Vector3d >
{
public:
    // Constructor.
    /*
     *  \param coefficients Radial, transverse and normal acceleration coefficients A1, A2, A3 [m/s^2].
     *  \param relativeStateToSunFunction Function returning the Cartesian state (6D) of the body undergoing
     *         acceleration w.r.t. the Sun, in the integration frame [m, m/s].
     *  \param normalizationConstant Normalization constant of g(r).
     *  \param scaleDistance Scale distance of g(r) [AU].
     *  \param exponentM Exponent m of g(r).
     *  \param exponentN Exponent n of g(r).
     *  \param exponentK Exponent k of g(r).
     *  \param timeOffset Time offset [s] between perihelion and peak activity (default 0). The heliocentric distance in
     *         g(r) is evaluated at t - timeOffset (positive or negative), using a linear motion law:
     *         r(t - timeOffset) = r(t) - v(t) * timeOffset. The RSW rotation matrix is always taken at time t.
     */
    MarsdenAcceleration( const Eigen::Vector3d& coefficients,
                         const std::function< Eigen::Matrix< double, 6, 1 >( ) > relativeStateToSunFunction,
                         const double normalizationConstant = 0.1112620426,
                         const double scaleDistance = 2.808,
                         const double exponentM = 2.15,
                         const double exponentN = 5.093,
                         const double exponentK = 4.6142,
                         const double timeOffset = 0.0 ):
        coefficients_( coefficients ), normalizationConstant_( normalizationConstant ), scaleDistance_( scaleDistance ),
        exponentM_( exponentM ), exponentN_( exponentN ), exponentK_( exponentK ),
        relativeStateToSunFunction_( relativeStateToSunFunction ), timeOffset_( timeOffset )
    {}

    //! Destructor
    ~MarsdenAcceleration( ) {}

    // Function to update constituent elements of the Marsden acceleration to current time
    /*
     * Function to update constituent elements of the Marsden acceleration to current time
     * \param currentTime Time to which the Marsden acceleration elements are to be updated.
     */
    void updateMembers( const double currentTime = TUDAT_NAN )  // This checks that the time is different from the "last time" (so we are
                                                                // not recomputing at the same epoch)
    {
        if( !( this->currentTime_ == currentTime ) )
        {
            // Distance (even when timeOffset is different from 0) at which the rotation matrix gets evaluated
            currentRelativeState_ =
                    relativeStateToSunFunction_( );  // Function defined in createAccelerationModels.cpp (state of the body = body
                                                     // undergoing the acceleration- state of the sun = body exerting the acceleration)

            // Heliocentric position shifted when the timeOffset parameter is != 0.
            // It evaluates the heliocentric position at t - timeOffset, from a linear motion law: r(t - timeOffset) = r(t) - v(t) *
            // timeOffset (works for positive and negative timeOffset; reduces to r(t) for timeOffset = 0) IT IS AN APPROXIMATION!! It would
            // be better to be able to access the past or future state (how??)
            currentDelayedPosition_ = currentRelativeState_.segment( 0, 3 ) - currentRelativeState_.segment( 3, 3 ) * timeOffset_;

            // Heliocentric distance in AU, at t - timeOffset. Distance used in the computation of g(r)
            currentHeliocentricDistanceAu_ = currentDelayedPosition_.norm( ) / physical_constants::ASTRONOMICAL_UNIT;

            // Scaling function g(r)
            const double rRatio = currentHeliocentricDistanceAu_ / scaleDistance_;
            // Calculation of the g(r) function
            currentGFunction_ = normalizationConstant_ * std::pow( rRatio, -exponentM_ ) *
                    std::pow( 1.0 + std::pow( rRatio, exponentN_ ), -exponentK_ );

            // Rotation RSW -> inertial, from the heliocentric state
            currentRotationRswToInertial_ = reference_frames::getRswSatelliteCenteredToInertialFrameRotationMatrix( currentRelativeState_ );

            currentAccelerationInRswFrame_ = coefficients_ * currentGFunction_;
            currentAcceleration_ = currentRotationRswToInertial_ * currentAccelerationInRswFrame_;
        }
    }

    // Getters
    // the "const" indicates that these methods only read the object, they do not modify it
    double getCurrentHeliocentricDistanceAu( ) const
    {
        return currentHeliocentricDistanceAu_;
    }

    double getCurrentGFunction( ) const
    {
        return currentGFunction_;
    }

    Eigen::Vector3d getCurrentAccelerationInRswFrame( ) const
    {
        return currentAccelerationInRswFrame_;
    }

    Eigen::Matrix3d getCurrentRotationRswToInertial( ) const
    {
        return currentRotationRswToInertial_;
    }

    Eigen::Matrix< double, 6, 1 > getCurrentRelativeState( ) const
    {
        return currentRelativeState_;
    }

    // Coefficients A1, A2, A3 [m/s^2]
    Eigen::Vector3d getCoefficients( ) const
    {
        return coefficients_;
    }

    double getNormalizationConstant( ) const
    {
        return normalizationConstant_;
    }

    double getScaleDistance( ) const
    {
        return scaleDistance_;
    }

    double getExponentM( ) const
    {
        return exponentM_;
    }

    double getExponentN( ) const
    {
        return exponentN_;
    }

    double getExponentK( ) const
    {
        return exponentK_;
    }

    double getTimeOffset( ) const
    {
        return timeOffset_;
    }

    // Setters (for the estimatable parameters)
    // Reset coefficients A1, A2, A3 [m/s^2].
    void resetCoefficients( const Eigen::Vector3d& coefficients )
    {
        coefficients_ = coefficients;
    }

    // Reset the time offset [s].
    void resetTimeOffset( const double timeOffset )
    {
        timeOffset_ = timeOffset;
    }

private:
    //! Acceleration coefficients in RSW frame (radial, transverse, normal) [m/s^2]
    Eigen::Vector3d coefficients_;

    //! Parameters of g(r)
    double normalizationConstant_;
    double scaleDistance_;
    double exponentM_;
    double exponentN_;
    double exponentK_;

    //! Function returning the state of the body w.r.t. the Sun
    std::function< Eigen::Matrix< double, 6, 1 >( ) > relativeStateToSunFunction_;

    //! Current heliocentric state
    Eigen::Matrix< double, 6, 1 > currentRelativeState_;

    //! Time offset between perihelion and peak activity [s]
    double timeOffset_;

    //! Current heliocentric position at t - timeOffset (linear motion law) [m]
    Eigen::Vector3d currentDelayedPosition_;

    //! Current heliocentric distance at t - timeOffset [AU]
    double currentHeliocentricDistanceAu_;

    //! Current value of g(r)
    double currentGFunction_;

    //! Current rotation from RSW frame to inertial frame
    Eigen::Matrix3d currentRotationRswToInertial_;

    //! Current acceleration in RSW frame
    Eigen::Vector3d currentAccelerationInRswFrame_;
};

}  // namespace basic_astrodynamics

}  // namespace tudat

#endif  // TUDAT_MARSDENACCELERATION_H