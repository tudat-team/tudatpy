/*    Copyright (c) 2010-2023, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/orbit_determination/acceleration_partials/marsdenAccelerationPartial.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/marsdenAccelerationParameters.h"

namespace tudat
{

namespace acceleration_partials
{

namespace
{

//! Skew-symmetric (cross-product) matrix: skew( a ) * b = a x b.
Eigen::Matrix3d skew( const Eigen::Vector3d& a )
{
    Eigen::Matrix3d s;
    s << 0.0, -a( 2 ), a( 1 ), a( 2 ), 0.0, -a( 0 ), -a( 1 ), a( 0 ), 0.0;
    return s;
}

//! Gradient of g(r) w.r.t. the delayed position d = r - v * timeOffset  [1/m].
Eigen::Vector3d computeGFunctionGradientWrtDelayedPosition( const Eigen::Vector6d& relativeState,
                                                            const double normalizationConstant,
                                                            const double scaleDistance,
                                                            const double exponentM,
                                                            const double exponentN,
                                                            const double exponentK,
                                                            const double timeOffset )
{
    const Eigen::Vector3d delayedPosition = relativeState.segment( 0, 3 ) - relativeState.segment( 3, 3 ) * timeOffset;
    const double delayedDistance = delayedPosition.norm( );

    // Scaled distance x = |d| / ( AU * scaleDistance ) and g( x ) = normalizationConstant * x^-exponentM * ( 1 + x^exponentN )^-exponentK
    const double x = delayedDistance / physical_constants::ASTRONOMICAL_UNIT / scaleDistance;
    const double g = normalizationConstant * std::pow( x, -exponentM ) * std::pow( 1.0 + std::pow( x, exponentN ), -exponentK );

    // dg/dx = g * ( -exponentM / x - exponentK * exponentN * x^( exponentN - 1 ) / ( 1 + x^exponentN ) )
    const double dgdx =
            g * ( -exponentM / x - exponentK * exponentN * std::pow( x, exponentN - 1.0 ) / ( 1.0 + std::pow( x, exponentN ) ) );

    // dx/dd = d / ( |d| * AU * scaleDistance )
    return dgdx * delayedPosition / ( delayedDistance * physical_constants::ASTRONOMICAL_UNIT * scaleDistance );
}

//! Unit vectors of the RSW frame and their derivatives w.r.t. position and velocity (dR/dv = 0).
struct RswDerivatives {
    Eigen::Vector3d R, S, W;
    Eigen::Matrix3d dRdr, dSdr, dWdr, dSdv, dWdv;
};

RswDerivatives computeRswDerivatives( const Eigen::Vector6d& relativeState )
{
    RswDerivatives d;
    const Eigen::Vector3d r = relativeState.segment( 0, 3 );
    const Eigen::Vector3d v = relativeState.segment( 3, 3 );
    const Eigen::Matrix3d identity = Eigen::Matrix3d::Identity( );

    const double rNorm = r.norm( );
    const Eigen::Vector3d h = r.cross( v );
    const double hNorm = h.norm( );

    d.R = r / rNorm;
    d.W = h / hNorm;
    d.S = d.W.cross( d.R );

    // R = r / |r|
    d.dRdr = ( identity - d.R * d.R.transpose( ) ) / rNorm;

    // W = h / |h|, h = r x v  ->  dh/dr = -skew( v ), dh/dv = skew( r )
    const Eigen::Matrix3d dWdh = ( identity - d.W * d.W.transpose( ) ) / hNorm;
    d.dWdr = dWdh * ( -skew( v ) );
    d.dWdv = dWdh * skew( r );

    // S = W x R  ->  dS = skew( W ) dR - skew( R ) dW
    d.dSdr = skew( d.W ) * d.dRdr - skew( d.R ) * d.dWdr;
    d.dSdv = -skew( d.R ) * d.dWdv;

    return d;
}

}  // namespace

Eigen::Matrix3d calculatePartialOfMarsdenAccelerationWrtPositionOfAcceleratedBody( const Eigen::Vector6d& relativeState,
                                                                                   const Eigen::Vector3d& coefficients,
                                                                                   const double normalizationConstant,
                                                                                   const double scaleDistance,
                                                                                   const double exponentM,
                                                                                   const double exponentN,
                                                                                   const double exponentK,
                                                                                   const double timeOffset )
{
    const RswDerivatives rsw = computeRswDerivatives( relativeState );

    const double delayedDistanceAu =
            ( relativeState.segment( 0, 3 ) - relativeState.segment( 3, 3 ) * timeOffset ).norm( ) / physical_constants::ASTRONOMICAL_UNIT;
    const double rRatio = delayedDistanceAu / scaleDistance;
    const double g = normalizationConstant * std::pow( rRatio, -exponentM ) * std::pow( 1.0 + std::pow( rRatio, exponentN ), -exponentK );

    const Eigen::Vector3d dgdPosition = computeGFunctionGradientWrtDelayedPosition(
            relativeState, normalizationConstant, scaleDistance, exponentM, exponentN, exponentK, timeOffset );
    const Eigen::Vector3d directionInInertialFrame = coefficients( 0 ) * rsw.R + coefficients( 1 ) * rsw.S + coefficients( 2 ) * rsw.W;

    // a = ( A1 R + A2 S + A3 W ) g  ->  da/dr = g ( A1 dR + A2 dS + A3 dW ) + ( A1 R + A2 S + A3 W ) dg/dr^T
    return g * ( coefficients( 0 ) * rsw.dRdr + coefficients( 1 ) * rsw.dSdr + coefficients( 2 ) * rsw.dWdr ) +
            directionInInertialFrame * dgdPosition.transpose( );
}

Eigen::Matrix3d calculatePartialOfMarsdenAccelerationWrtVelocityOfAcceleratedBody( const Eigen::Vector6d& relativeState,
                                                                                   const Eigen::Vector3d& coefficients,
                                                                                   const double normalizationConstant,
                                                                                   const double scaleDistance,
                                                                                   const double exponentM,
                                                                                   const double exponentN,
                                                                                   const double exponentK,
                                                                                   const double timeOffset )
{
    const RswDerivatives rsw = computeRswDerivatives( relativeState );

    const double delayedDistanceAu =
            ( relativeState.segment( 0, 3 ) - relativeState.segment( 3, 3 ) * timeOffset ).norm( ) / physical_constants::ASTRONOMICAL_UNIT;
    const double rRatio = delayedDistanceAu / scaleDistance;
    const double g = normalizationConstant * std::pow( rRatio, -exponentM ) * std::pow( 1.0 + std::pow( rRatio, exponentN ), -exponentK );

    const Eigen::Vector3d dgdDelayedPosition = computeGFunctionGradientWrtDelayedPosition(
            relativeState, normalizationConstant, scaleDistance, exponentM, exponentN, exponentK, timeOffset );
    const Eigen::Vector3d directionInInertialFrame = coefficients( 0 ) * rsw.R + coefficients( 1 ) * rsw.S + coefficients( 2 ) * rsw.W;

    // R does not depend on v; d = r - v timeOffset  ->  dg/dv = -timeOffset * dg/dd
    return g * ( coefficients( 1 ) * rsw.dSdv + coefficients( 2 ) * rsw.dWdv ) +
            directionInInertialFrame * ( -timeOffset * dgdDelayedPosition ).transpose( );
}

//! Function for setting up and retrieving a function returning a partial w.r.t. a double parameter.
std::pair< std::function< void( Eigen::MatrixXd& ) >, int > MarsdenAccelerationPartial::getParameterPartialFunctionDerivedAcceleration(
        std::shared_ptr< estimatable_parameters::EstimatableParameter< double > > parameter )
{
    if( parameter->getParameterName( ).first == estimatable_parameters::marsden_time_offset &&
        parameter->getParameterName( ).second.first == this->getAcceleratedBody( ) )
    {
        return std::make_pair( std::bind( &MarsdenAccelerationPartial::wrtTimeOffset, this, std::placeholders::_1 ), 1 );
    }
    return std::make_pair( std::function< void( Eigen::MatrixXd& ) >( ), 0 );
}

//! Function for setting up and retrieving a function returning a partial w.r.t. a vector parameter.
std::pair< std::function< void( Eigen::MatrixXd& ) >, int > MarsdenAccelerationPartial::getParameterPartialFunctionDerivedAcceleration(
        std::shared_ptr< estimatable_parameters::EstimatableParameter< Eigen::VectorXd > > parameter )
{
    if( parameter->getParameterName( ).first == estimatable_parameters::marsden_acceleration_coefficients &&
        parameter->getParameterName( ).second.first == this->getAcceleratedBody( ) )
    {
        std::shared_ptr< estimatable_parameters::MarsdenAccelerationCoefficients > coefficientsParameter =
                std::dynamic_pointer_cast< estimatable_parameters::MarsdenAccelerationCoefficients >( parameter );
        if( coefficientsParameter == nullptr )
        {
            throw std::runtime_error( "Error when getting Marsden acceleration coefficients partial; parameter type is inconsistent." );
        }
        return std::make_pair( std::bind( &MarsdenAccelerationPartial::wrtCoefficients,
                                          this,
                                          std::placeholders::_1,
                                          coefficientsParameter->getCoefficientIndices( ) ),
                               coefficientsParameter->getParameterSize( ) );
    }
    return std::make_pair( std::function< void( Eigen::MatrixXd& ) >( ), 0 );
}

//! Function to calculate the partial w.r.t. the coefficients A1, A2, A3.
void MarsdenAccelerationPartial::wrtCoefficients( Eigen::MatrixXd& partial, const std::vector< int >& coefficientIndices )
{
    partial.resize( 3, coefficientIndices.size( ) );
    for( unsigned int i = 0; i < coefficientIndices.size( ); i++ )
    {
        partial.col( i ) = marsdenAcceleration_->getCurrentRotationRswToInertial( ).col( coefficientIndices.at( i ) ) *
                marsdenAcceleration_->getCurrentGFunction( );
    }
}

//! Function to calculate the partial w.r.t. the time offset.
void MarsdenAccelerationPartial::wrtTimeOffset( Eigen::MatrixXd& timeOffsetPartial )
{
    const Eigen::Vector6d relativeState = marsdenAcceleration_->getCurrentRelativeState( );

    // d = r - v timeOffset  ->  dd/dtimeOffset = -v  ->  dg/dtimeOffset = -v . dg/dd
    const Eigen::Vector3d dgdDelayedPosition =
            computeGFunctionGradientWrtDelayedPosition( relativeState,
                                                        marsdenAcceleration_->getNormalizationConstant( ),
                                                        marsdenAcceleration_->getScaleDistance( ),
                                                        marsdenAcceleration_->getExponentM( ),
                                                        marsdenAcceleration_->getExponentN( ),
                                                        marsdenAcceleration_->getExponentK( ),
                                                        marsdenAcceleration_->getTimeOffset( ) );
    const double dgdTimeOffset = -relativeState.segment( 3, 3 ).dot( dgdDelayedPosition );

    // The RSW rotation is taken at time t, so only g(r) depends on the time offset.
    timeOffsetPartial = marsdenAcceleration_->getCurrentRotationRswToInertial( ) * marsdenAcceleration_->getCoefficients( ) * dgdTimeOffset;
}

}  // namespace acceleration_partials

}  // namespace tudat
