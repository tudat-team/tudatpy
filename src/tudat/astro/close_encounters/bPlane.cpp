/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include <cmath>
#include <stdexcept>
#include <string>

#include <Eigen/Geometry>

#include "tudat/astro/close_encounters/bPlane.h"

namespace tudat
{
namespace close_encounters
{

namespace
{

//! Minimum norm of the cross product of the (unit) reference direction and the incoming asymptote.
const double MINIMUM_REFERENCE_DIRECTION_ANGLE_SINE = 1.0E-8;

//! Matrix of the cross product: crossProductMatrix( a ) * b = a x b.
Eigen::Matrix3d crossProductMatrix( const Eigen::Vector3d& vector )
{
    Eigen::Matrix3d matrix;
    matrix << 0.0, -vector.z( ), vector.y( ), vector.z( ), 0.0, -vector.x( ), -vector.y( ), vector.x( ), 0.0;
    return matrix;
}

//! Quantities of the osculating hyperbola from which the asymptotes and the B-plane are computed.
struct OsculatingHyperbola {
    Eigen::Vector3d angularMomentum;
    Eigen::Vector3d eccentricityVector;
    double asymptoticVelocity;
};

OsculatingHyperbola computeOsculatingHyperbola( const Eigen::Vector6d& relativeState, const double centralBodyGravitationalParameter )
{
    if( !( centralBodyGravitationalParameter > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing B-plane: gravitational parameter must be positive, but is " +
                                  std::to_string( centralBodyGravitationalParameter ) );
    }

    const Eigen::Vector3d position = relativeState.segment< 3 >( 0 );
    const Eigen::Vector3d velocity = relativeState.segment< 3 >( 3 );
    const double distance = position.norm( );

    OsculatingHyperbola hyperbola;
    hyperbola.angularMomentum = position.cross( velocity );
    hyperbola.eccentricityVector = velocity.cross( hyperbola.angularMomentum ) / centralBodyGravitationalParameter - position / distance;

    // Twice the specific orbital energy, equal to v_inf^2 for a hyperbola
    const double squaredAsymptoticVelocity = velocity.squaredNorm( ) - 2.0 * centralBodyGravitationalParameter / distance;
    if( !( squaredAsymptoticVelocity > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing B-plane: relative orbit is not hyperbolic (eccentricity " +
                                  std::to_string( hyperbola.eccentricityVector.norm( ) ) + ", specific orbital energy " +
                                  std::to_string( squaredAsymptoticVelocity / 2.0 ) + " m^2/s^2)" );
    }
    hyperbola.asymptoticVelocity = std::sqrt( squaredAsymptoticVelocity );

    return hyperbola;
}

//! Compute the direction of the incoming or outgoing asymptote of an osculating hyperbola.
/*!
 *  The incoming asymptote is S = P / e + sqrt( 1 - 1 / e^2 ) Q, with P = e_vec / e and Q = h_hat x P. Since
 *  sqrt( e^2 - 1 ) = h v_inf / mu, this is S = ( mu e_vec + v_inf h x e_vec ) / ( mu e^2 ). The outgoing asymptote
 *  follows by reversing the sign of the eccentricity vector term.
 */
Eigen::Vector3d computeAsymptoteDirection( const OsculatingHyperbola& hyperbola,
                                           const double centralBodyGravitationalParameter,
                                           const bool isIncoming )
{
    const double eccentricityVectorSign = isIncoming ? 1.0 : -1.0;
    const Eigen::Vector3d asymptoteDirection = eccentricityVectorSign * centralBodyGravitationalParameter * hyperbola.eccentricityVector +
            hyperbola.asymptoticVelocity * hyperbola.angularMomentum.cross( hyperbola.eccentricityVector );

    // Normalised explicitly (instead of dividing by mu e^2) to remove rounding errors
    return asymptoteDirection.normalized( );
}

}  // namespace

Eigen::Matrix3d BPlaneData::getRotationMatrixToBPlaneFrame( ) const
{
    Eigen::Matrix3d rotationToBPlaneFrame;
    rotationToBPlaneFrame.row( 0 ) = tUnitVector.transpose( );
    rotationToBPlaneFrame.row( 1 ) = rUnitVector.transpose( );
    rotationToBPlaneFrame.row( 2 ) = sUnitVector.transpose( );
    return rotationToBPlaneFrame;
}

Eigen::Vector3d computeIncomingAsymptoteDirection( const Eigen::Vector6d& relativeState, const double centralBodyGravitationalParameter )
{
    return computeAsymptoteDirection(
            computeOsculatingHyperbola( relativeState, centralBodyGravitationalParameter ), centralBodyGravitationalParameter, true );
}

Eigen::Vector3d computeOutgoingAsymptoteDirection( const Eigen::Vector6d& relativeState, const double centralBodyGravitationalParameter )
{
    return computeAsymptoteDirection(
            computeOsculatingHyperbola( relativeState, centralBodyGravitationalParameter ), centralBodyGravitationalParameter, false );
}

BPlaneData makeBPlane( const Eigen::Vector6d& relativeState,
                       const double centralBodyGravitationalParameter,
                       const Eigen::Vector3d& referenceDirection )
{
    const OsculatingHyperbola hyperbola = computeOsculatingHyperbola( relativeState, centralBodyGravitationalParameter );

    BPlaneData bPlane;
    bPlane.asymptoticVelocity = hyperbola.asymptoticVelocity;
    bPlane.sUnitVector = computeAsymptoteDirection( hyperbola, centralBodyGravitationalParameter, true );

    // B-plane axes, from the reference direction
    const double referenceDirectionNorm = referenceDirection.norm( );
    if( !( referenceDirectionNorm > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing B-plane: reference direction has zero norm" );
    }
    const Eigen::Vector3d referenceCrossS = ( referenceDirection / referenceDirectionNorm ).cross( bPlane.sUnitVector );
    if( referenceCrossS.norm( ) < MINIMUM_REFERENCE_DIRECTION_ANGLE_SINE )
    {
        throw std::runtime_error(
                "Error when computing B-plane: reference direction is (almost) parallel to the incoming asymptote, "
                "B-plane axes are undefined" );
    }
    bPlane.tUnitVector = referenceCrossS.normalized( );
    bPlane.rUnitVector = bPlane.sUnitVector.cross( bPlane.tUnitVector );

    // The angular momentum along the incoming asymptote is h = v_inf B x S, so that B = S x h / v_inf
    bPlane.bVector = bPlane.sUnitVector.cross( hyperbola.angularMomentum ) / hyperbola.asymptoticVelocity;
    bPlane.impactParameter = bPlane.bVector.norm( );
    bPlane.bT = bPlane.bVector.dot( bPlane.tUnitVector );
    bPlane.bR = bPlane.bVector.dot( bPlane.rUnitVector );

    return bPlane;
}

Eigen::Matrix< double, 2, 6 > computeBPlaneCoordinatesPartials( const Eigen::Vector6d& relativeState,
                                                                const double centralBodyGravitationalParameter,
                                                                const Eigen::Vector3d& referenceDirection,
                                                                const bool useNominalBPlaneAxes )
{
    // Nominal B-plane, computed exactly as in makeBPlane (including its input checks)
    const BPlaneData bPlane = makeBPlane( relativeState, centralBodyGravitationalParameter, referenceDirection );
    const OsculatingHyperbola hyperbola = computeOsculatingHyperbola( relativeState, centralBodyGravitationalParameter );
    const double mu = centralBodyGravitationalParameter;

    const Eigen::Vector3d position = relativeState.segment< 3 >( 0 );
    const Eigen::Vector3d velocity = relativeState.segment< 3 >( 3 );
    const double distance = position.norm( );
    const Eigen::Vector3d& angularMomentum = hyperbola.angularMomentum;
    const Eigen::Vector3d& eccentricityVector = hyperbola.eccentricityVector;
    const double asymptoticVelocity = hyperbola.asymptoticVelocity;

    // All partials below are with respect to (position, velocity): 1x6 for scalars, 3x6 for vectors

    // Asymptotic velocity, from v_inf^2 = v^2 - 2 mu / r (Eq. 17)
    Eigen::Matrix< double, 1, 6 > asymptoticVelocityPartial;
    asymptoticVelocityPartial << mu * position.transpose( ) / ( distance * distance * distance * asymptoticVelocity ),
            velocity.transpose( ) / asymptoticVelocity;

    // Angular momentum h = r x v: dh = dr x v + r x dv (Eq. 21)
    Eigen::Matrix< double, 3, 6 > angularMomentumPartial;
    angularMomentumPartial << -crossProductMatrix( velocity ), crossProductMatrix( position );

    // Eccentricity vector e = v x h / mu - r / |r|: de = ( dv x h + v x dh ) / mu - dr / |r| + r ( r . dr ) / |r|^3 (Eq. 18)
    Eigen::Matrix< double, 3, 6 > eccentricityVectorPartial = crossProductMatrix( velocity ) * angularMomentumPartial / mu;
    eccentricityVectorPartial.block< 3, 3 >( 0, 0 ) +=
            -Eigen::Matrix3d::Identity( ) / distance + position * position.transpose( ) / ( distance * distance * distance );
    eccentricityVectorPartial.block< 3, 3 >( 0, 3 ) += -crossProductMatrix( angularMomentum ) / mu;

    Eigen::Matrix< double, 1, 6 > bTPartial;
    Eigen::Matrix< double, 1, 6 > bRPartial;
    if( useNominalBPlaneAxes )
    {
        // Fixed (T, R, S) frame (Eq. 22): bR = T.h / v_inf and bT = -R.h / v_inf with constant T and R
        bRPartial =
                ( bPlane.tUnitVector.transpose( ) * angularMomentumPartial - bPlane.bR * asymptoticVelocityPartial ) / asymptoticVelocity;
        bTPartial =
                -( bPlane.rUnitVector.transpose( ) * angularMomentumPartial + bPlane.bT * asymptoticVelocityPartial ) / asymptoticVelocity;
    }
    else
    {
        // Incoming asymptote S = N / |N|, with N = mu e + v_inf h x e as in computeAsymptoteDirection. This is the same
        // vector as S of Eq. (2) of Farnocchia et al. (2019), so that dS = ( I - S S^T ) dN / |N| is equivalent to
        // Eqs. (23)-(24), without the perifocal vectors P and Q.
        const Eigen::Vector3d asymptoteVector = mu * eccentricityVector + asymptoticVelocity * angularMomentum.cross( eccentricityVector );
        const Eigen::Matrix< double, 3, 6 > asymptoteVectorPartial = mu * eccentricityVectorPartial +
                angularMomentum.cross( eccentricityVector ) * asymptoticVelocityPartial +
                asymptoticVelocity *
                        ( -crossProductMatrix( eccentricityVector ) * angularMomentumPartial +
                          crossProductMatrix( angularMomentum ) * eccentricityVectorPartial );
        const Eigen::Vector3d& sUnitVector = bPlane.sUnitVector;
        const Eigen::Matrix< double, 3, 6 > sUnitVectorPartial = ( Eigen::Matrix3d::Identity( ) - sUnitVector * sUnitVector.transpose( ) ) *
                asymptoteVectorPartial / asymptoteVector.norm( );

        // T = V x S / |V x S| and R = S x T, with V independent of the state (Eq. 25)
        const Eigen::Vector3d unitReferenceDirection = referenceDirection.normalized( );
        const Eigen::Vector3d& tUnitVector = bPlane.tUnitVector;
        const Eigen::Matrix< double, 3, 6 > tUnitVectorPartial = ( Eigen::Matrix3d::Identity( ) - tUnitVector * tUnitVector.transpose( ) ) *
                crossProductMatrix( unitReferenceDirection ) * sUnitVectorPartial / unitReferenceDirection.cross( sUnitVector ).norm( );
        const Eigen::Matrix< double, 3, 6 > rUnitVectorPartial =
                -crossProductMatrix( tUnitVector ) * sUnitVectorPartial + crossProductMatrix( sUnitVector ) * tUnitVectorPartial;

        // Varying (T, R, S) frame (Eq. 26)
        bRPartial = ( bPlane.tUnitVector.transpose( ) * angularMomentumPartial + angularMomentum.transpose( ) * tUnitVectorPartial -
                      bPlane.bR * asymptoticVelocityPartial ) /
                asymptoticVelocity;
        bTPartial = -( bPlane.rUnitVector.transpose( ) * angularMomentumPartial + angularMomentum.transpose( ) * rUnitVectorPartial +
                       bPlane.bT * asymptoticVelocityPartial ) /
                asymptoticVelocity;
    }

    Eigen::Matrix< double, 2, 6 > bPlaneCoordinatesPartials;
    bPlaneCoordinatesPartials << bTPartial, bRPartial;
    return bPlaneCoordinatesPartials;
}

Eigen::Matrix< double, 1, 6 > computeCloseApproachEpochPartials( const Eigen::Vector6d& relativeState,
                                                                 const Eigen::Vector3d& relativeAcceleration )
{
    const Eigen::Vector3d position = relativeState.segment< 3 >( 0 );
    const Eigen::Vector3d velocity = relativeState.segment< 3 >( 3 );

    // Second derivative of r^2 / 2 with respect to time: positive at a minimum of the distance
    const double distanceSecondDerivative = velocity.squaredNorm( ) + position.dot( relativeAcceleration );
    if( !( distanceSecondDerivative > 0.0 ) )
    {
        throw std::runtime_error(
                "Error when computing close approach epoch partials: |v|^2 + r . a = " + std::to_string( distanceSecondDerivative ) +
                " m^2/s^2 is not positive, so that the relative state is not at a minimum of the distance" );
    }

    // dt_CA = -( v . dr + r . dv ) / D (Eq. 29 of Farnocchia et al., 2019)
    Eigen::Matrix< double, 1, 6 > closeApproachEpochPartials;
    closeApproachEpochPartials << -velocity.transpose( ) / distanceSecondDerivative, -position.transpose( ) / distanceSecondDerivative;
    return closeApproachEpochPartials;
}

Eigen::Matrix6d computeCloseApproachStateVariationMatrix( const Eigen::Vector6d& relativeState,
                                                          const Eigen::Vector3d& relativeAcceleration )
{
    // Time derivative of the relative state at the close approach
    Eigen::Vector6d relativeStateDerivative;
    relativeStateDerivative << relativeState.segment< 3 >( 3 ), relativeAcceleration;

    // M = I + x_dot g (Eq. 28 of Farnocchia et al., 2019)
    return Eigen::Matrix6d::Identity( ) +
            relativeStateDerivative * computeCloseApproachEpochPartials( relativeState, relativeAcceleration );
}

Eigen::Matrix< double, 2, 3 > computeBPlaneCoordinatesReferenceDirectionPartials( const Eigen::Vector6d& relativeState,
                                                                                  const double centralBodyGravitationalParameter,
                                                                                  const Eigen::Vector3d& referenceDirection )
{
    // Nominal B-plane, computed exactly as in makeBPlane (including its input checks)
    const BPlaneData bPlane = makeBPlane( relativeState, centralBodyGravitationalParameter, referenceDirection );
    const Eigen::Vector3d angularMomentum = relativeState.segment< 3 >( 0 ).cross( relativeState.segment< 3 >( 3 ) );
    const Eigen::Vector3d& tUnitVector = bPlane.tUnitVector;
    const Eigen::Matrix3d sCrossProductMatrix = crossProductMatrix( bPlane.sUnitVector );

    // T = u / |u| with u = V x S, and du = dV x S = -[S]x dV at a fixed state (Eq. 39 of Farnocchia et al., 2019, with
    // dS = 0). The partials are with respect to V as given (not normalised).
    const Eigen::Matrix3d tUnitVectorPartial = -( Eigen::Matrix3d::Identity( ) - tUnitVector * tUnitVector.transpose( ) ) *
            sCrossProductMatrix / referenceDirection.cross( bPlane.sUnitVector ).norm( );

    // R = S x T, so that dR = S x dT (Eq. 40 with dS = 0)
    const Eigen::Matrix3d rUnitVectorPartial = sCrossProductMatrix * tUnitVectorPartial;

    // bT = -R.h / v_inf and bR = T.h / v_inf, with h and v_inf fixed (Eq. 41)
    Eigen::Matrix< double, 2, 3 > bPlaneCoordinatesPartials;
    bPlaneCoordinatesPartials.row( 0 ) = -angularMomentum.transpose( ) * rUnitVectorPartial / bPlane.asymptoticVelocity;
    bPlaneCoordinatesPartials.row( 1 ) = angularMomentum.transpose( ) * tUnitVectorPartial / bPlane.asymptoticVelocity;
    return bPlaneCoordinatesPartials;
}

Eigen::Matrix< double, 2, 6 > computeCloseApproachBPlaneCoordinatesPartials( const Eigen::Vector6d& relativeState,
                                                                             const Eigen::Vector3d& relativeAcceleration,
                                                                             const double centralBodyGravitationalParameter,
                                                                             const Eigen::Vector3d& referenceDirection,
                                                                             const Eigen::Vector3d& referenceDirectionRate,
                                                                             const bool useNominalBPlaneAxes )
{
    // J M: change of the state between the two close approaches (Eq. 30 of Farnocchia et al., 2019)
    Eigen::Matrix< double, 2, 6 > closeApproachPartials =
            computeBPlaneCoordinatesPartials( relativeState, centralBodyGravitationalParameter, referenceDirection, useNominalBPlaneAxes ) *
            computeCloseApproachStateVariationMatrix( relativeState, relativeAcceleration );

    // G V_dot g: change of the reference direction between the two close approaches (Eq. 42, with dV = V_dot dt_CA). It
    // is absent when the axes are fixed to those of the nominal state.
    if( !useNominalBPlaneAxes && referenceDirectionRate.squaredNorm( ) > 0.0 )
    {
        closeApproachPartials += ( computeBPlaneCoordinatesReferenceDirectionPartials(
                                           relativeState, centralBodyGravitationalParameter, referenceDirection ) *
                                   referenceDirectionRate ) *
                computeCloseApproachEpochPartials( relativeState, relativeAcceleration );
    }
    return closeApproachPartials;
}

double computeCaptureRadius( const double bodyRadius, const double centralBodyGravitationalParameter, const double asymptoticVelocity )
{
    if( !( bodyRadius > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing capture radius: body radius must be positive, but is " +
                                  std::to_string( bodyRadius ) );
    }
    if( !( centralBodyGravitationalParameter > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing capture radius: gravitational parameter must be positive, but is " +
                                  std::to_string( centralBodyGravitationalParameter ) );
    }
    if( !( asymptoticVelocity > 0.0 ) )
    {
        throw std::runtime_error( "Error when computing capture radius: asymptotic velocity must be positive, but is " +
                                  std::to_string( asymptoticVelocity ) );
    }
    return bodyRadius *
            std::sqrt( 1.0 + 2.0 * centralBodyGravitationalParameter / ( bodyRadius * asymptoticVelocity * asymptoticVelocity ) );
}

}  // namespace close_encounters

}  // namespace tudat
