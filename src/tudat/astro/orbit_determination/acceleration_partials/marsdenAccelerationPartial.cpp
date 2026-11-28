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
#include "tudat/math/basic/linearAlgebra.h"

namespace tudat
{

namespace acceleration_partials
{

//! Gradient of g(r) w.r.t. the delayed position d = r - v * tau  [1/m].
Eigen::Vector3d computeMarsdenGFunctionGradientWrtDelayedPosition( const Eigen::Vector3d& delayedPosition,
                                                                   const double gFunction,
                                                                   const double scaleDistance,
                                                                   const double exponentM,
                                                                   const double exponentN,
                                                                   const double exponentK )
{
    const double delayedDistance = delayedPosition.norm( );

    // Scaled distance x = |d| / ( AU * r0 ) and g( x ) = alpha * x^-m * ( 1 + x^n )^-k
    const double scaledDistance = delayedDistance / physical_constants::ASTRONOMICAL_UNIT / scaleDistance;

    // dg/dx = g * ( -m / x - k * n * x^( n - 1 ) / ( 1 + x^n ) )
    const double gFunctionDerivativeWrtScaledDistance = gFunction *
            ( -exponentM / scaledDistance -
              exponentK * exponentN * std::pow( scaledDistance, exponentN - 1.0 ) / ( 1.0 + std::pow( scaledDistance, exponentN ) ) );

    // dx/dd = d / ( |d| * AU * r0 )
    return gFunctionDerivativeWrtScaledDistance * delayedPosition /
            ( delayedDistance * physical_constants::ASTRONOMICAL_UNIT * scaleDistance );
}

void computeMarsdenRswDerivatives( const Eigen::Vector6d& relativeState, MarsdenRswDerivatives& rswDerivatives )
{
    const auto position = relativeState.segment< 3 >( 0 );
    const auto velocity = relativeState.segment< 3 >( 3 );
    const Eigen::Matrix3d identity = Eigen::Matrix3d::Identity( );

    const double positionNorm = position.norm( );
    const Eigen::Vector3d angularMomentum = position.cross( velocity );
    const double angularMomentumNorm = angularMomentum.norm( );

    rswDerivatives.radialDirection = position / positionNorm;
    rswDerivatives.normalDirection = angularMomentum / angularMomentumNorm;
    rswDerivatives.transverseDirection = rswDerivatives.normalDirection.cross( rswDerivatives.radialDirection );

    // R = r / |r|
    rswDerivatives.radialDirectionWrtPosition =
            ( identity - rswDerivatives.radialDirection * rswDerivatives.radialDirection.transpose( ) ) / positionNorm;

    // W = h / |h|, h = r x v  ->  dh/dr = -skew( v ), dh/dv = skew( r )
    const Eigen::Matrix3d normalDirectionWrtAngularMomentum =
            ( identity - rswDerivatives.normalDirection * rswDerivatives.normalDirection.transpose( ) ) / angularMomentumNorm;
    rswDerivatives.normalDirectionWrtPosition = normalDirectionWrtAngularMomentum * ( -linear_algebra::getCrossProductMatrix( velocity ) );
    rswDerivatives.normalDirectionWrtVelocity = normalDirectionWrtAngularMomentum * linear_algebra::getCrossProductMatrix( position );

    // S = W x R  ->  dS = skew( W ) dR - skew( R ) dW
    rswDerivatives.transverseDirectionWrtPosition =
            linear_algebra::getCrossProductMatrix( rswDerivatives.normalDirection ) * rswDerivatives.radialDirectionWrtPosition -
            linear_algebra::getCrossProductMatrix( rswDerivatives.radialDirection ) * rswDerivatives.normalDirectionWrtPosition;
    rswDerivatives.transverseDirectionWrtVelocity =
            -linear_algebra::getCrossProductMatrix( rswDerivatives.radialDirection ) * rswDerivatives.normalDirectionWrtVelocity;
}

Eigen::Matrix3d calculatePartialOfMarsdenAccelerationWrtPositionOfAcceleratedBody( const MarsdenRswDerivatives& rswDerivatives,
                                                                                   const Eigen::Vector3d& coefficients,
                                                                                   const Eigen::Vector3d& accelerationDirection,
                                                                                   const double gFunction,
                                                                                   const Eigen::Vector3d& gFunctionGradient )
{
    // a = ( A1 R + A2 S + A3 W ) g  ->  da/dr = g ( A1 dR + A2 dS + A3 dW ) + ( A1 R + A2 S + A3 W ) dg/dr^T
    return gFunction *
            ( coefficients( 0 ) * rswDerivatives.radialDirectionWrtPosition +
              coefficients( 1 ) * rswDerivatives.transverseDirectionWrtPosition +
              coefficients( 2 ) * rswDerivatives.normalDirectionWrtPosition ) +
            accelerationDirection * gFunctionGradient.transpose( );
}

Eigen::Matrix3d calculatePartialOfMarsdenAccelerationWrtVelocityOfAcceleratedBody( const MarsdenRswDerivatives& rswDerivatives,
                                                                                   const Eigen::Vector3d& coefficients,
                                                                                   const Eigen::Vector3d& accelerationDirection,
                                                                                   const double gFunction,
                                                                                   const Eigen::Vector3d& gFunctionGradient,
                                                                                   const double timeOffset )
{
    // R does not depend on v; d = r - v tau  ->  dg/dv = -tau * dg/dd
    return gFunction *
            ( coefficients( 1 ) * rswDerivatives.transverseDirectionWrtVelocity +
              coefficients( 2 ) * rswDerivatives.normalDirectionWrtVelocity ) +
            accelerationDirection * ( -timeOffset * gFunctionGradient ).transpose( );
}

void MarsdenAccelerationPartial::update( const double currentTime )
{
    marsdenAcceleration_->updateMembers( currentTime );

    if( !( currentTime_ == currentTime ) )
    {
        const Eigen::Vector3d coefficients = marsdenAcceleration_->getCoefficients( );
        computeMarsdenRswDerivatives( marsdenAcceleration_->getCurrentRelativeState( ), currentRswDerivatives_ );
        currentGFunctionGradient_ = computeMarsdenGFunctionGradientWrtDelayedPosition( marsdenAcceleration_->getCurrentDelayedPosition( ),
                                                                                       marsdenAcceleration_->getCurrentGFunction( ),
                                                                                       marsdenAcceleration_->getScaleDistance( ),
                                                                                       marsdenAcceleration_->getExponentM( ),
                                                                                       marsdenAcceleration_->getExponentN( ),
                                                                                       marsdenAcceleration_->getExponentK( ) );
        currentAccelerationDirection_ = coefficients( 0 ) * currentRswDerivatives_.radialDirection +
                coefficients( 1 ) * currentRswDerivatives_.transverseDirection + coefficients( 2 ) * currentRswDerivatives_.normalDirection;

        currentPartialWrtPosition_ =
                calculatePartialOfMarsdenAccelerationWrtPositionOfAcceleratedBody( currentRswDerivatives_,
                                                                                   coefficients,
                                                                                   currentAccelerationDirection_,
                                                                                   marsdenAcceleration_->getCurrentGFunction( ),
                                                                                   currentGFunctionGradient_ );

        currentPartialWrtVelocity_ =
                calculatePartialOfMarsdenAccelerationWrtVelocityOfAcceleratedBody( currentRswDerivatives_,
                                                                                   coefficients,
                                                                                   currentAccelerationDirection_,
                                                                                   marsdenAcceleration_->getCurrentGFunction( ),
                                                                                   currentGFunctionGradient_,
                                                                                   marsdenAcceleration_->getTimeOffset( ) );

        currentTime_ = currentTime;
    }
}

//! Function for setting up and retrieving a function returning a partial w.r.t. a double parameter.
std::pair< std::function< void( Eigen::MatrixXd& ) >, int > MarsdenAccelerationPartial::getParameterPartialFunctionDerivedAcceleration(
        std::shared_ptr< estimatable_parameters::EstimatableParameter< double > > parameter )
{
    if( parameter->getParameterName( ).first == estimatable_parameters::marsden_time_offset &&
        parameter->getParameterName( ).second.first == this->getAcceleratedBody( ) &&
        parameter->getParameterName( ).second.second == this->getAcceleratingBody( ) )
    {
        return std::make_pair( std::bind( &MarsdenAccelerationPartial::wrtTimeOffset, this, std::placeholders::_1 ), 1 );
    }
    return std::make_pair( std::function< void( Eigen::MatrixXd& ) >( ), 0 );
}

std::pair< std::function< void( Eigen::MatrixXd& ) >, int > MarsdenAccelerationPartial::getParameterPartialFunctionDerivedAcceleration(
        std::shared_ptr< estimatable_parameters::EstimatableParameter< Eigen::VectorXd > > parameter )
{
    if( parameter->getParameterName( ).first == estimatable_parameters::marsden_acceleration_coefficients &&
        parameter->getParameterName( ).second.first == this->getAcceleratedBody( ) &&
        parameter->getParameterName( ).second.second == this->getAcceleratingBody( ) )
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

void MarsdenAccelerationPartial::wrtCoefficients( Eigen::MatrixXd& partial, const std::vector< int >& coefficientIndices )
{
    partial.resize( 3, coefficientIndices.size( ) );
    for( unsigned int i = 0; i < coefficientIndices.size( ); i++ )
    {
        partial.col( i ) = marsdenAcceleration_->getCurrentRotationRswToInertial( ).col( coefficientIndices.at( i ) ) *
                marsdenAcceleration_->getCurrentGFunction( );
    }
}

//! Function to calculate the partial w.r.t. the time offset tau.
void MarsdenAccelerationPartial::wrtTimeOffset( Eigen::MatrixXd& timeOffsetPartial )
{
    // d = r - v tau  ->  dd/dtau = -v  ->  dg/dtau = -v . dg/dd
    const double gFunctionDerivativeWrtTimeOffset =
            -marsdenAcceleration_->getCurrentRelativeState( ).segment< 3 >( 3 ).dot( currentGFunctionGradient_ );

    // The RSW rotation is taken at time t, so only g(r) depends on tau.
    timeOffsetPartial = currentAccelerationDirection_ * gFunctionDerivativeWrtTimeOffset;
}

}  // namespace acceleration_partials

}  // namespace tudat
