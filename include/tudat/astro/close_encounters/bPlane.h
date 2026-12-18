/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    References
 *      Kizner, W. A method of describing miss distances for lunar and interplanetary trajectories.
 *          Planetary and Space Science, 7, 125-131, 1961.
 *      Farnocchia, D. Planetary encounter analysis on the B-plane: a comprehensive formulation.
 *          Celestial Mechanics and Dynamical Astronomy, 131, 36, 2019.
 *
 *    Notes
 *      All functions describe the encounter with the osculating two-body hyperbola that matches the
 *      given relative state. The input state and all output vectors are expressed in the same
 *      (inertial) frame orientation.
 */

#ifndef TUDAT_B_PLANE_H
#define TUDAT_B_PLANE_H

#include <Eigen/Core>

#include "tudat/basics/basicTypedefs.h"

namespace tudat
{
namespace close_encounters
{

//! Data of the B-plane (target plane) of a hyperbolic encounter: coordinates and reference frame.
/*!
 *  The B-plane passes through the centre of the encountered body and is perpendicular to the incoming
 *  asymptote S. Its axes are T = (V x S) / |V x S| and R = S x T, with V a reference direction, so that
 *  (T, R, S) is a right-handed orthonormal triad. The B vector points from the centre of the encountered
 *  body to the point where the incoming asymptote crosses the B-plane.
 */
struct BPlaneData {
    //! Asymptotic velocity v_inf (magnitude of the velocity at infinity, or hyperbolic excess velocity) [m/s].
    double asymptoticVelocity;

    //! Impact parameter |B| [m].
    double impactParameter;

    //! B vector [m].
    Eigen::Vector3d bVector;

    //! Direction of the incoming asymptote (direction of the incoming velocity at infinity).
    Eigen::Vector3d sUnitVector;

    //! First axis of the B-plane, perpendicular to the reference direction and to S.
    Eigen::Vector3d tUnitVector;

    //! Second axis of the B-plane, R = S x T.
    Eigen::Vector3d rUnitVector;

    //! Component of the B vector along T [m].
    double bT;

    //! Component of the B vector along R [m].
    double bR;

    //! Rotation matrix from the frame of the input state to the B-plane frame.
    /*!
     *  The rows of the matrix are (T, R, S), so that a vector x in the frame of the input state has
     *  components (x.T, x.R, x.S) in the B-plane frame. This can be used to project the B vector of a
     *  different trajectory on the axes of this B-plane.
     *  \return Rotation matrix from the frame of the input state to the B-plane frame.
     */
    Eigen::Matrix3d getRotationMatrixToBPlaneFrame( ) const;
};

//! Compute the direction of the incoming asymptote of a hyperbolic relative state.
/*!
 *  \param relativeState Cartesian state of the small body relative to the encountered body [m, m/s].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \return Unit vector along the incoming velocity at infinity.
 */
Eigen::Vector3d computeIncomingAsymptoteDirection( const Eigen::Vector6d& relativeState, const double centralBodyGravitationalParameter );

//! Compute the direction of the outgoing asymptote of a hyperbolic relative state.
/*!
 *  \param relativeState Cartesian state of the small body relative to the encountered body [m, m/s].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \return Unit vector along the outgoing velocity at infinity.
 */
Eigen::Vector3d computeOutgoingAsymptoteDirection( const Eigen::Vector6d& relativeState, const double centralBodyGravitationalParameter );

//! Compute the B-plane data of a hyperbolic relative state.
/*!
 *  The default reference direction is the -z axis of the frame of the input state. When the input state is
 *  given with ICRF (J2000 equatorial) axes, T then lies in the equatorial plane, as in the B-plane definition
 *  of Kizner (also used by GMAT in the Earth MJ2000 equatorial frame).
 *  \param relativeState Cartesian state of the small body relative to the encountered body [m, m/s].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \param referenceDirection Reference direction V that defines the B-plane axes (any norm). It must not be
 *  parallel to the incoming asymptote.
 *  \return B-plane data (coordinates and reference frame) of the encounter.
 */
BPlaneData makeBPlane( const Eigen::Vector6d& relativeState,
                       const double centralBodyGravitationalParameter,
                       const Eigen::Vector3d& referenceDirection = -Eigen::Vector3d::UnitZ( ) );

//! Compute the partial derivatives of the B-plane coordinates (bT, bR) with respect to the relative state.
/*!
 *  Partial derivatives of Farnocchia et al. (2019), Sect. 4, of the coordinates bT = B.T and bR = B.R of
 *  makeBPlane with respect to the relative state, at a fixed epoch. Two options are available:
 *  - useNominalBPlaneAxes = false (default): the (T, R, S) frame varies with the relative state (Eq. 26), so that
 *    the partials are those of the coordinates returned by makeBPlane for the varied state, each in
 *    its own B-plane frame.
 *  - useNominalBPlaneAxes = true: the (T, R, S) frame is kept fixed to the one of the given state (Eq. 22), so that
 *    the partials are those of the B vector of the varied state projected on the axes of the given B-plane.
 *  The reference direction is assumed independent of the relative state (e.g. a fixed axis of the frame, or a
 *  direction that only depends on the state of the encountered body). The partials do not include the change of the close
 *  approach epoch with the state (Eqs. 28-30 of Farnocchia et al., 2019).
 *  \param relativeState Cartesian state of the small body relative to the encountered body [m, m/s].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \param referenceDirection Reference direction V that defines the B-plane axes (any norm), as in
 *  makeBPlane.
 *  \param useNominalBPlaneAxes Whether the partials are computed on the fixed axes of the B-plane of the given state
 *  (Eq. 22), instead of on the axes of the varied state (Eq. 26).
 *  \return Partial derivatives of (bT, bR) (rows) with respect to the relative position and velocity (columns)
 *  [-, s].
 */
Eigen::Matrix< double, 2, 6 > computeBPlaneCoordinatesPartials( const Eigen::Vector6d& relativeState,
                                                                const double centralBodyGravitationalParameter,
                                                                const Eigen::Vector3d& referenceDirection = -Eigen::Vector3d::UnitZ( ),
                                                                const bool useNominalBPlaneAxes = false );

//! Compute the partial derivatives of the close approach epoch with respect to the relative state.
/*!
 *  At the close approach, the distance is minimum, so that r . v = 0. A variation (dr, dv) of the relative state at
 *  the close approach epoch moves the close approach of the varied trajectory to the epoch t_CA + dt_CA, with
 *  (Eq. 29 of Farnocchia et al., 2019)
 *      dt_CA = -( v . dr + r . dv ) / D,   D = |v|^2 + r . a,
 *  obtained by requiring r . v = 0 on the varied trajectory at its own close approach, to first order.
 *  \param relativeState Cartesian state of the small body relative to the encountered body at the close approach
 *  epoch [m, m/s].
 *  \param relativeAcceleration Acceleration of the small body relative to the encountered body at the close approach
 *  epoch, including all accelerations of the dynamical model (not only the point mass gravity of the encountered
 *  body) [m/s^2].
 *  \return Partial derivatives of the close approach epoch with respect to the relative position and velocity
 *  [s/m, s^2/m].
 */
Eigen::Matrix< double, 1, 6 > computeCloseApproachEpochPartials( const Eigen::Vector6d& relativeState,
                                                                 const Eigen::Vector3d& relativeAcceleration );

//! Compute the matrix M that maps a variation of the relative state to the variation of the close approach state.
/*!
 *  A variation dx of the relative state x at the close approach epoch t_CA corresponds, for the varied trajectory,
 *  to a variation of the state at its own close approach (at t_CA + dt_CA) of (Eq. 28 of Farnocchia et al., 2019)
 *      dx_CA = dx + x_dot dt_CA = M dx,   M = I + [v; a] g,
 *  with x_dot = [v; a] the time derivative of the relative state and g the partials of the close approach epoch
 *  (computeCloseApproachEpochPartials). M is the identity plus a rank-one matrix, and M x_dot = 0: a variation along
 *  the trajectory does not change the close approach state. The partials of the B-plane coordinates of the varied
 *  trajectory at its own close approach are J M, with J the partials at a fixed epoch (Eq. 30), e.g. from
 *  computeBPlaneCoordinatesPartials.
 *  \param relativeState Cartesian state of the small body relative to the encountered body at the close approach
 *  epoch [m, m/s].
 *  \param relativeAcceleration Acceleration of the small body relative to the encountered body at the close approach
 *  epoch, including all accelerations of the dynamical model [m/s^2]. With only the point mass gravity of the
 *  encountered body, J M = J for the B-plane coordinates, which are constant along a two-body hyperbola.
 *  \return Matrix M = d(r_CA, v_CA) / d(r, v) [-].
 */
Eigen::Matrix6d computeCloseApproachStateVariationMatrix( const Eigen::Vector6d& relativeState,
                                                          const Eigen::Vector3d& relativeAcceleration );

//! Compute the partial derivatives of the B-plane coordinates (bT, bR) with respect to the reference direction.
/*!
 *  Partial derivatives G = d(bT, bR) / dV of the coordinates of makeBPlane with respect to the reference direction V,
 *  at a fixed relative state (so that S, h and v_inf are fixed). Following Eqs. 39-41 of Farnocchia et al. (2019)
 *  with dS = 0: with u = V x S, du = dV x S = -[S]x dV, so that
 *      dT/dV = -( I - T T^T ) [S]x / |V x S|,   dR/dV = [S]x dT/dV,
 *      d bT = -h . dR / v_inf,   d bR = h . dT / v_inf.
 *  The partials are with respect to the reference direction as given, of any norm. Since a change of V along itself
 *  does not change the B-plane axes, G V = 0. A change of V only rotates the axes about S, so that
 *  G dV = dphi ( bR, -bT ), with dphi = -T . dV_hat / |V_hat x S| the rotation angle.
 *  \param relativeState Cartesian state of the small body relative to the encountered body [m, m/s].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \param referenceDirection Reference direction V that defines the B-plane axes (any norm), as in makeBPlane.
 *  \return Partial derivatives of (bT, bR) (rows) with respect to the reference direction (columns) [m per unit of V].
 */
Eigen::Matrix< double, 2, 3 > computeBPlaneCoordinatesReferenceDirectionPartials( const Eigen::Vector6d& relativeState,
                                                                                  const double centralBodyGravitationalParameter,
                                                                                  const Eigen::Vector3d& referenceDirection );

//! Compute the partial derivatives of the B-plane coordinates of the varied trajectory at its own close approach.
/*!
 *  A variation dx of the relative state x at the close approach epoch t_CA moves the close approach of the varied
 *  trajectory to t_CA + dt_CA, with dt_CA = g dx (computeCloseApproachEpochPartials). Its B-plane coordinates there
 *  differ from the nominal ones by D dx, with
 *      D = J M + G V_dot g,
 *  where J are the partials at a fixed epoch (computeBPlaneCoordinatesPartials), M = I + [v; a] g
 *  (computeCloseApproachStateVariationMatrix), G the partials with respect to the reference direction
 *  (computeBPlaneCoordinatesReferenceDirectionPartials) and V_dot the time derivative of the reference direction.
 *  The second term accounts for the change of the reference direction during dt_CA (Eq. 42 of Farnocchia et al., 2019,
 *  with dV = V_dot dt_CA). For a fixed reference direction (V_dot = 0, the default) D = J M (Eq. 30). With
 *  useNominalBPlaneAxes, the B-plane axes are those of the nominal state (Eq. 22) and do not change, so that D = J M
 *  for any V_dot. The covariance of the B-plane coordinates follows as D P D^T, with P the covariance of the relative
 *  state at the close approach epoch.
 *  \param relativeState Cartesian state of the small body relative to the encountered body at the close approach
 *  epoch [m, m/s].
 *  \param relativeAcceleration Acceleration of the small body relative to the encountered body at the close approach
 *  epoch, including all accelerations of the dynamical model [m/s^2].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \param referenceDirection Reference direction V that defines the B-plane axes (any norm), as in makeBPlane.
 *  \param referenceDirectionRate Time derivative of the reference direction, as given (not normalised), at the close
 *  approach epoch [unit of V per s].
 *  \param useNominalBPlaneAxes Whether the partials are computed on the fixed axes of the B-plane of the given state
 *  (Eq. 22), instead of on the axes of the varied state (Eq. 26).
 *  \return Partial derivatives of (bT, bR) (rows) of the varied trajectory at its own close approach with respect to
 *  the relative position and velocity at the nominal close approach epoch (columns) [-, s].
 */
Eigen::Matrix< double, 2, 6 > computeCloseApproachBPlaneCoordinatesPartials(
        const Eigen::Vector6d& relativeState,
        const Eigen::Vector3d& relativeAcceleration,
        const double centralBodyGravitationalParameter,
        const Eigen::Vector3d& referenceDirection = -Eigen::Vector3d::UnitZ( ),
        const Eigen::Vector3d& referenceDirectionRate = Eigen::Vector3d::Zero( ),
        const bool useNominalBPlaneAxes = false );

//! Compute the radius of the capture cross section of a body on the B-plane.
/*!
 *  Due to gravitational focusing, any trajectory with impact parameter smaller than this radius impacts the body.
 *  \param bodyRadius Radius of the encountered body [m].
 *  \param centralBodyGravitationalParameter Gravitational parameter of the encountered body [m^3/s^2].
 *  \param asymptoticVelocity Asymptotic velocity v_inf of the encounter [m/s].
 *  \return Radius of the capture cross section [m].
 */
double computeCaptureRadius( const double bodyRadius, const double centralBodyGravitationalParameter, const double asymptoticVelocity );

}  // namespace close_encounters

}  // namespace tudat

#endif  // TUDAT_B_PLANE_H
