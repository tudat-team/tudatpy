/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#if TUDATPY_ENABLE_DETAILED_PYBIND11_ERRORS
#define PYBIND11_DETAILED_ERROR_MESSAGES
#endif
#include "expose_close_encounters.h"

#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <tudat/astro/close_encounters/bPlane.h>

namespace py = pybind11;
namespace tce = tudat::close_encounters;

namespace tudatpy
{
namespace astro
{
namespace close_encounters
{

void expose_close_encounters( py::module& m )
{
    py::class_< tce::BPlaneData >( m, "BPlaneData", R"doc(

 Data of the B-plane (target plane) of a hyperbolic encounter: coordinates and reference frame. Follows :cite:t:`Farnocchia2019`.

 The B-plane passes through the centre of the encountered body and is perpendicular to the incoming
 asymptote :math:`\hat{S}`. Its axes are :math:`\hat{T} = (\hat{V} \times \hat{S}) / |\hat{V} \times \hat{S}|`
 and :math:`\hat{R} = \hat{S} \times \hat{T}`, with :math:`\hat{V}` a reference direction, so that
 :math:`(\hat{T}, \hat{R}, \hat{S})` is a right-handed orthonormal triad. The B vector points from the centre of
 the encountered body to the point where the incoming asymptote crosses the B-plane.

 All vectors are expressed in the frame of the relative state from which the B-plane was computed. Objects of
 this class are created with :func:`make_b_plane`.

     )doc" )
            .def_readonly( "asymptotic_velocity", &tce::BPlaneData::asymptoticVelocity, R"doc(

 **read-only**

 Asymptotic velocity :math:`v_\infty` (magnitude of the velocity at infinity, or hyperbolic excess velocity) [m/s].

 :type: float
     )doc" )
            .def_readonly( "impact_parameter", &tce::BPlaneData::impactParameter, R"doc(

 **read-only**

 Impact parameter :math:`B = |\vec{B}|` [m].

 :type: float
     )doc" )
            .def_readonly( "b_vector", &tce::BPlaneData::bVector, R"doc(

 **read-only**

 B vector [m].

 :type: numpy.ndarray
     )doc" )
            .def_readonly( "s_unit_vector", &tce::BPlaneData::sUnitVector, R"doc(

 **read-only**

 Direction :math:`\hat{S}` of the incoming asymptote (direction of the incoming velocity at infinity).

 :type: numpy.ndarray
     )doc" )
            .def_readonly( "t_unit_vector", &tce::BPlaneData::tUnitVector, R"doc(

 **read-only**

 First axis :math:`\hat{T}` of the B-plane, perpendicular to the reference direction and to :math:`\hat{S}`.

 :type: numpy.ndarray
     )doc" )
            .def_readonly( "r_unit_vector", &tce::BPlaneData::rUnitVector, R"doc(

 **read-only**

 Second axis :math:`\hat{R} = \hat{S} \times \hat{T}` of the B-plane.

 :type: numpy.ndarray
     )doc" )
            .def_readonly( "b_t", &tce::BPlaneData::bT, R"doc(

 **read-only**

 Component :math:`B_T = \vec{B} \cdot \hat{T}` of the B vector [m].

 :type: float
     )doc" )
            .def_readonly( "b_r", &tce::BPlaneData::bR, R"doc(

 **read-only**

 Component :math:`B_R = \vec{B} \cdot \hat{R}` of the B vector [m].

 :type: float
     )doc" )
            .def_property_readonly( "rotation_matrix_to_b_plane_frame", &tce::BPlaneData::getRotationMatrixToBPlaneFrame, R"doc(

 **read-only**

 Rotation matrix from the frame of the relative state to the B-plane frame.

 The rows of the matrix are :math:`(\hat{T}, \hat{R}, \hat{S})`, so that a vector :math:`\vec{x}` has components
 :math:`(\vec{x} \cdot \hat{T}, \vec{x} \cdot \hat{R}, \vec{x} \cdot \hat{S})` in the B-plane frame. This can be
 used to project the B vector of a different trajectory on the axes of this B-plane.

 :type: numpy.ndarray
     )doc" );

    m.def( "make_b_plane",
           &tce::makeBPlane,
           py::arg( "relative_state" ),
           py::arg( "gravitational_parameter" ),
           py::arg( "reference_direction" ) = Eigen::Vector3d( -Eigen::Vector3d::UnitZ( ) ),
           R"doc(

 Compute the B-plane data of a hyperbolic relative state.

 The B-plane describes the encounter with the osculating two-body hyperbola that matches the relative state. The
 default reference direction is the :math:`-z` axis of the frame of the relative state. When the relative state is
 given with ICRF (J2000 equatorial) axes, :math:`\hat{T}` then lies in the equatorial plane, as in the B-plane
 definition of :cite:t:`Kizner1961`.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body [m, m/s].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].
 reference_direction : numpy.ndarray, default = [0, 0, -1]
     Reference direction :math:`\vec{V}` that defines the B-plane axes, in the frame of the relative state (any
     norm). It must not be parallel to the incoming asymptote.

 Returns
 -------
 BPlaneData
     B-plane data (coordinates and reference frame) of the encounter, as described in :cite:t:`Farnocchia2019`.

 Raises
 ------
 RuntimeError
     If the relative orbit is not hyperbolic, or if the reference direction is zero or (almost) parallel to the
     incoming asymptote.

     )doc" );

    m.def( "compute_b_plane_coordinates_partials",
           &tce::computeBPlaneCoordinatesPartials,
           py::arg( "relative_state" ),
           py::arg( "gravitational_parameter" ),
           py::arg( "reference_direction" ) = Eigen::Vector3d( -Eigen::Vector3d::UnitZ( ) ),
           py::arg( "use_nominal_b_plane_axes" ) = false,
           R"doc(

 Compute the partial derivatives of the B-plane coordinates :math:`(B_T, B_R)` with respect to the relative state.

 Partial derivatives of :cite:t:`Farnocchia2019` (Sect. 4) of the coordinates :math:`B_T = \vec{B} \cdot \hat{T}` and
 :math:`B_R = \vec{B} \cdot \hat{R}` of :func:`make_b_plane`, with respect to the relative position
 and velocity at a fixed epoch. By default, the :math:`(\hat{T}, \hat{R}, \hat{S})` frame varies with the relative
 state (Eq. 26 of :cite:t:`Farnocchia2019`): these are the partials of the coordinates of the varied state, each in its
 own B-plane frame. With ``use_nominal_b_plane_axes``, the frame is kept fixed to the one of the given state (Eq. 22):
 these are the partials of the B vector of the varied state projected on the axes of the given B-plane. The reference
 direction is assumed independent of the relative state.

 The partials do not include the change of the close approach epoch with the state (Eqs. 28-30 of
 :cite:t:`Farnocchia2019`). Multiplied by the covariance of the relative state, they give the covariance of
 :math:`(B_T, B_R)`: :math:`P_B = J P J^T`.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body [m, m/s].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].
 reference_direction : numpy.ndarray, default = [0, 0, -1]
     Reference direction :math:`\vec{V}` that defines the B-plane axes, as in :func:`make_b_plane`.
 use_nominal_b_plane_axes : bool, default = False
     Whether the partials are computed on the fixed axes of the B-plane of the given state (Eq. 22), instead of on
     the axes of the varied state (Eq. 26).

 Returns
 -------
 numpy.ndarray
     2x6 matrix of partial derivatives of :math:`(B_T, B_R)` (rows) with respect to the relative position and
     velocity (columns) [-, s].

 Raises
 ------
 RuntimeError
     If the relative orbit is not hyperbolic, or if the reference direction is zero or (almost) parallel to the
     incoming asymptote.

     )doc" );

    m.def( "compute_close_approach_epoch_partials",
           &tce::computeCloseApproachEpochPartials,
           py::arg( "relative_state" ),
           py::arg( "relative_acceleration" ),
           R"doc(

 Compute the partial derivatives of the close approach epoch with respect to the relative state.

 A variation :math:`(\delta\vec{r}, \delta\vec{v})` of the relative state at the close approach epoch moves the close
 approach of the varied trajectory by (Eq. 29 of :cite:t:`Farnocchia2019`)

 .. math::
     \delta t_{CA} = -\frac{\vec{v} \cdot \delta\vec{r} + \vec{r} \cdot \delta\vec{v}}{|\vec{v}|^2 + \vec{r} \cdot \vec{a}},

 obtained by requiring :math:`\vec{r} \cdot \vec{v} = 0` on the varied trajectory at its own close approach, to first
 order.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body at the close approach epoch [m, m/s].
 relative_acceleration : numpy.ndarray
     Acceleration of the small body relative to the encountered body at the close approach epoch, including all
     accelerations of the dynamical model (not only the point mass gravity of the encountered body) [m/s^2].

 Returns
 -------
 numpy.ndarray
     1x6 matrix of partial derivatives of the close approach epoch with respect to the relative position and
     velocity [s/m, s^2/m].

 Raises
 ------
 RuntimeError
     If :math:`|\vec{v}|^2 + \vec{r} \cdot \vec{a}` is not positive, i.e. the relative state is not at a minimum of
     the distance.

     )doc" );

    m.def( "compute_close_approach_state_variation_matrix",
           &tce::computeCloseApproachStateVariationMatrix,
           py::arg( "relative_state" ),
           py::arg( "relative_acceleration" ),
           R"doc(

 Compute the matrix :math:`M` that maps a variation of the relative state to the variation of the close approach state.

 A variation :math:`\delta\vec{x}` of the relative state :math:`\vec{x}` at the close approach epoch corresponds, for
 the varied trajectory, to a variation of the state at its own close approach of (Eq. 28 of :cite:t:`Farnocchia2019`)

 .. math::
     \delta\vec{x}_{CA} = \delta\vec{x} + \dot{\vec{x}} \, \delta t_{CA} = M \delta\vec{x}, \qquad
     M = I + \begin{bmatrix} \vec{v} \\ \vec{a} \end{bmatrix} \vec{g},

 with :math:`\vec{g}` the partials of the close approach epoch (:func:`compute_close_approach_epoch_partials`).
 :math:`M` is the identity plus a rank-one matrix, and :math:`M \dot{\vec{x}} = 0`: a variation along the trajectory does
 not change the close approach state. The partials of the B-plane coordinates of the varied trajectory at its own
 close approach are :math:`J M` (Eq. 30), with :math:`J` the partials at a fixed epoch from
 :func:`compute_b_plane_coordinates_partials`.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body at the close approach epoch [m, m/s].
 relative_acceleration : numpy.ndarray
     Acceleration of the small body relative to the encountered body at the close approach epoch, including all
     accelerations of the dynamical model [m/s^2]. With only the point mass gravity of the encountered body,
     :math:`J M = J` for the B-plane coordinates, which are constant along a two-body hyperbola.

 Returns
 -------
 numpy.ndarray
     6x6 matrix :math:`M = \partial(\vec{r}_{CA}, \vec{v}_{CA}) / \partial(\vec{r}, \vec{v})` [-].

 Raises
 ------
 RuntimeError
     If :math:`|\vec{v}|^2 + \vec{r} \cdot \vec{a}` is not positive, i.e. the relative state is not at a minimum of
     the distance.

     )doc" );

    m.def( "compute_b_plane_coordinates_reference_direction_partials",
           &tce::computeBPlaneCoordinatesReferenceDirectionPartials,
           py::arg( "relative_state" ),
           py::arg( "gravitational_parameter" ),
           py::arg( "reference_direction" ),
           R"doc(

 Compute the partial derivatives of the B-plane coordinates :math:`(B_T, B_R)` with respect to the reference direction.

 Partial derivatives :math:`G = \partial(B_T, B_R) / \partial\vec{V}` of the coordinates of :func:`make_b_plane` with
 respect to the reference direction :math:`\vec{V}`, at a fixed relative state, following Eqs. 39-41 of
 :cite:t:`Farnocchia2019` with :math:`\partial\hat{S} = 0`:

 .. math::
     \frac{\partial\hat{T}}{\partial\vec{V}} = -\frac{(I - \hat{T}\hat{T}^T)\,[\hat{S}]_\times}{|\vec{V}\times\hat{S}|}, \qquad
     \frac{\partial\hat{R}}{\partial\vec{V}} = [\hat{S}]_\times \frac{\partial\hat{T}}{\partial\vec{V}}, \qquad
     G = \frac{1}{v_\infty}\begin{bmatrix} -\vec{h}^T\,\partial\hat{R}/\partial\vec{V} \\ \vec{h}^T\,\partial\hat{T}/\partial\vec{V} \end{bmatrix}.

 The partials are with respect to the reference direction as given, of any norm. A change of :math:`\vec{V}` along
 itself does not change the B-plane axes, so that :math:`G\vec{V} = 0`. A change of :math:`\vec{V}` only rotates the
 axes about :math:`\hat{S}`.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body [m, m/s].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].
 reference_direction : numpy.ndarray
     Reference direction :math:`\vec{V}` that defines the B-plane axes (any norm), as in :func:`make_b_plane`.

 Returns
 -------
 numpy.ndarray
     2x3 matrix of partial derivatives of :math:`(B_T, B_R)` (rows) with respect to the reference direction (columns).

 Raises
 ------
 RuntimeError
     If the relative orbit is not hyperbolic, or if the reference direction is zero or (almost) parallel to the
     incoming asymptote.

     )doc" );

    m.def( "compute_close_approach_b_plane_coordinates_partials",
           &tce::computeCloseApproachBPlaneCoordinatesPartials,
           py::arg( "relative_state" ),
           py::arg( "relative_acceleration" ),
           py::arg( "gravitational_parameter" ),
           py::arg( "reference_direction" ) = Eigen::Vector3d( -Eigen::Vector3d::UnitZ( ) ),
           py::arg( "reference_direction_rate" ) = Eigen::Vector3d( Eigen::Vector3d::Zero( ) ),
           py::arg( "use_nominal_b_plane_axes" ) = false,
           R"doc(

 Compute the partial derivatives of the B-plane coordinates of the varied trajectory at its own close approach.

 A variation :math:`\delta\vec{x}` of the relative state at the close approach epoch moves the close approach of the
 varied trajectory by :math:`\delta t_{CA} = \vec{g}\,\delta\vec{x}` (:func:`compute_close_approach_epoch_partials`).
 Its B-plane coordinates there differ from the nominal ones by :math:`\mathcal{D}\,\delta\vec{x}`, with

 .. math::
     \mathcal{D} = J M + G \dot{\vec{V}} \vec{g},

 where :math:`J` are the partials at a fixed epoch (:func:`compute_b_plane_coordinates_partials`), :math:`M` the
 matrix of :func:`compute_close_approach_state_variation_matrix`, :math:`G` the partials with respect to the reference
 direction (:func:`compute_b_plane_coordinates_reference_direction_partials`) and :math:`\dot{\vec{V}}` the time
 derivative of the reference direction. The second term accounts for the change of the reference direction during
 :math:`\delta t_{CA}` (Eq. 42 of :cite:t:`Farnocchia2019`). For a fixed reference direction (the default),
 :math:`\mathcal{D} = J M` (Eq. 30). The covariance of the B-plane coordinates follows as
 :math:`\mathcal{D} P \mathcal{D}^T`, with :math:`P` the covariance of the relative state at the close approach epoch.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body at the close approach epoch [m, m/s].
 relative_acceleration : numpy.ndarray
     Acceleration of the small body relative to the encountered body at the close approach epoch, including all
     accelerations of the dynamical model [m/s^2].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].
 reference_direction : numpy.ndarray, default = [0, 0, -1]
     Reference direction :math:`\vec{V}` that defines the B-plane axes (any norm), as in :func:`make_b_plane`.
 reference_direction_rate : numpy.ndarray, default = [0, 0, 0]
     Time derivative of the reference direction as given (not normalised), at the close approach epoch.
 use_nominal_b_plane_axes : bool, default = False
     Whether the partials are computed on the fixed axes of the B-plane of the given state (Eq. 22), instead of on
     the axes of the varied state (Eq. 26). With fixed axes, the reference direction rate has no effect.

 Returns
 -------
 numpy.ndarray
     2x6 matrix :math:`\mathcal{D}` of partial derivatives of :math:`(B_T, B_R)` of the varied trajectory at its own
     close approach (rows) with respect to the relative position and velocity at the nominal close approach epoch
     (columns) [-, s].

 Raises
 ------
 RuntimeError
     If the relative orbit is not hyperbolic, if the reference direction is zero or (almost) parallel to the incoming
     asymptote, or if :math:`|\vec{v}|^2 + \vec{r} \cdot \vec{a}` is not positive.

     )doc" );

    m.def( "compute_incoming_asymptote_direction",
           &tce::computeIncomingAsymptoteDirection,
           py::arg( "relative_state" ),
           py::arg( "gravitational_parameter" ),
           R"doc(

 Compute the direction of the incoming asymptote of a hyperbolic relative state.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body [m, m/s].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].

 Returns
 -------
 numpy.ndarray
     Unit vector along the incoming velocity at infinity.

     )doc" );

    m.def( "compute_outgoing_asymptote_direction",
           &tce::computeOutgoingAsymptoteDirection,
           py::arg( "relative_state" ),
           py::arg( "gravitational_parameter" ),
           R"doc(

 Compute the direction of the outgoing asymptote of a hyperbolic relative state.

 Parameters
 ----------
 relative_state : numpy.ndarray
     Cartesian state of the small body relative to the encountered body [m, m/s].
 gravitational_parameter : float
     Gravitational parameter of the encountered body [m^3/s^2].

 Returns
 -------
 numpy.ndarray
     Unit vector along the outgoing velocity at infinity.

     )doc" );

    m.def( "compute_capture_radius",
           &tce::computeCaptureRadius,
           py::arg( "body_radius" ),
           py::arg( "gravitational_parameter" ),
           py::arg( "asymptotic_velocity" ),
           R"doc(

 Compute the radius of the capture cross section of a body on the B-plane.

 Due to gravitational focusing, any trajectory with impact parameter smaller than
 :math:`b = R \sqrt{1 + 2\mu / (R v_\infty^2)}` impacts the body.

 Parameters
 ----------
 body_radius : float
     Radius :math:`R` of the encountered body [m].
 gravitational_parameter : float
     Gravitational parameter :math:`\mu` of the encountered body [m^3/s^2].
 asymptotic_velocity : float
     Asymptotic velocity :math:`v_\infty` of the encounter [m/s].

 Returns
 -------
 float
     Radius of the capture cross section [m].

 Raises
 ------
 RuntimeError
     If the body radius, gravitational parameter or asymptotic velocity is not positive.

     )doc" );
}

}  // namespace close_encounters
}  // namespace astro
}  // namespace tudatpy
