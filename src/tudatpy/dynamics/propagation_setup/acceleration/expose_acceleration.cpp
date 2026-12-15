/*    Copyright (c) 2010-2021, Delft University of Technology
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
#include "expose_acceleration.h"
// #include "kernel/expose_numerical_simulation/deprecation_support.h"

#include <pybind11/chrono.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "tudat/simulation/propagation_setup/accelerationSettings.h"

#include "tudat/io/serialization/pybind_helpers.h"
#include "tudat/io/serialization/registrations_acceleration.h"

namespace py = pybind11;
namespace tba = tudat::basic_astrodynamics;
namespace tss = tudat::simulation_setup;

namespace tudat
{
namespace simulation_setup
{

//! @get_docstring(customAccelerationSettings)
inline std::shared_ptr< AccelerationSettings > customAccelerationSettings(
        const std::function< Eigen::Vector3d( const double ) > accelerationFunction )
{
    return std::make_shared< CustomAccelerationSettings >( accelerationFunction );
}

}  // namespace simulation_setup

}  // namespace tudat

namespace tudatpy
{
namespace dynamics
{
namespace propagation_setup
{
namespace acceleration
{

void expose_acceleration_setup( py::module& m )
{
    /*
     * This contains the addition of IntegratorSettings and
     * AvailableIntegrators and AvailableAccelerations which
     * should be relocated in the tudat source.
     */

    py::enum_< tba::AvailableAcceleration >( m, "AvailableAcceleration", R"doc(

         Enumeration of available acceleration types.

         Enumeration of acceleration types supported by tudat. This enum is not used directly by the user to
         create accelerations, but is used in other parts of the library where a type of acceleration is to be
         identified (for instance in :func:`~tudatpy.dynamics.propagation_setup.dependent_variable.single_acceleration`
         to save an acceleration as dependent variable`



      )doc" )
            .value( "undefined_acceleration_type",
                    tba::AvailableAcceleration::undefined_acceleration,
                    R"doc(
      )doc" )
            .value( "point_mass_gravity_type",
                    tba::AvailableAcceleration::point_mass_gravity,
                    R"doc(
      )doc" )
            .value( "aerodynamic_type", tba::AvailableAcceleration::aerodynamic, R"doc(
      )doc" )
            .value( "spherical_harmonic_gravity_type",
                    tba::AvailableAcceleration::spherical_harmonic_gravity,
                    R"doc(
      )doc" )
            .value( "mutual_spherical_harmonic_gravity_type",
                    tba::AvailableAcceleration::mutual_spherical_harmonic_gravity,
                    R"doc(
      )doc" )
            .value( "full_two_body_spherical_harmonic_gravity_type",
                    tba::AvailableAcceleration::full_two_body_spherical_harmonic_gravity,
                    R"doc(
      )doc" )
            .value( "polyhedron_gravity_type",
                    tba::AvailableAcceleration::polyhedron_gravity,
                    R"doc(
      )doc" )
            .value( "ring_gravity_type", tba::AvailableAcceleration::ring_gravity, R"doc(
      )doc" )
            .value( "ellipsoidal_harmonic_gravity_type",
                    tba::AvailableAcceleration::ellipsoidal_harmonic_gravity,
                    R"doc(

Acceleration from a gravity field described by ellipsoidal harmonics, valid outside the smallest
ellipsoid enclosing the body rather than outside the smallest enclosing sphere.

     )doc" )
            .value( "thrust_acceleration_type",
                    tba::AvailableAcceleration::thrust_acceleration,
                    R"doc(
      )doc" )
            .value( "relativistic_correction_acceleration_type",
                    tba::AvailableAcceleration::relativistic_correction_acceleration,
                    R"doc(
      )doc" )
            .value( "empirical_acceleration_type",
                    tba::AvailableAcceleration::empirical_acceleration,
                    R"doc(
      )doc" )
            .value( "rtg_acceleration_type",
                    tba::AvailableAcceleration::rtg_acceleration,
                    R"doc(
      )doc" )
            .value( "direct_tidal_dissipation_in_central_body_"
                    "acceleration_type",
                    tba::AvailableAcceleration::direct_tidal_dissipation_in_central_body_acceleration,
                    R"doc(
      )doc" )
            .value( "direct_tidal_dissipation_in_orbiting_body_"
                    "acceleration_type",
                    tba::AvailableAcceleration::direct_tidal_dissipation_in_orbiting_body_acceleration,
                    R"doc(
      )doc" )
            .value( "quasi_impulsive_shots_acceleration_type",
                    tba::AvailableAcceleration::momentum_wheel_desaturation_acceleration,
                    R"doc(
      )doc" )
            .value( "custom_acceleration_type",
                    tba::AvailableAcceleration::custom_acceleration,
                    R"doc(
      )doc" )
            .value( "radiation_pressure_type",
                    tba::AvailableAcceleration::radiation_pressure,
                    R"doc(
      )doc" )
            .value( "three_coefficient_radiation_pressure_type",
                    tba::AvailableAcceleration::three_coefficient_radiation_pressure,
                    R"doc(Three-coefficient solar-radiation-pressure acceleration.)doc" )
            .value( "einstein_infeld_hoffmann_acceleration_type",
                    tba::AvailableAcceleration::einstein_infeld_hoffmann_acceleration,
                    R"doc(
      )doc" )
            .value( "yarkovsky_acceleration_type",
                    tba::AvailableAcceleration::yarkovsky_acceleration,
                    R"doc(
      )doc" )
            .value( "gravitational_parameter_rate_acceleration_type",
                    tba::AvailableAcceleration::gravitational_parameter_rate_acceleration,
                    R"doc(Point-mass acceleration due to a linear variation of the gravitational parameter of the exerting body.)doc" )
            .value( "marsden_acceleration_type",
                    tba::AvailableAcceleration::marsden_acceleration,
                    R"doc(Marsden non-gravitational acceleration.)doc" )
            .value( "relativistic_acceleration_from_metric_type",
                    tba::AvailableAcceleration::relativistic_acceleration_from_metric,
                    R"doc(
      )doc" )
            .value( "third_body_full_two_body_spherical_harmonic_gravity_type",
                    tba::AvailableAcceleration::third_body_full_two_body_spherical_harmonic_gravity,
                    R"doc(
      )doc" )
            .export_values( );

    //////////////////////////////////////////////////////////////////////////////
    // accelerationSettings.h
    //////////////////////////////////////////////////////////////////////////////

    py::class_< tss::AccelerationSettings, std::shared_ptr< tss::AccelerationSettings > >( m,
                                                                                           "AccelerationSettings",
                                                                                           R"doc(

         Functional base class to define settings for accelerations.

         Class for providing settings for acceleration model. This class is a functional (base) class for
         settings of acceleration models that require no information in addition to their type.
         Classes defining settings for acceleration models requiring additional information must be derived from this class.
         Bodies exerting and undergoing acceleration are set externally from this class.
         This class can be used for the easy setup of acceleration models
         (see createAccelerationModels.h), but users may also chose to do so manually.
         (Derived) Class members are all public, for ease of access and modification.

      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC( tss::AccelerationSettings ) TUDATPY_DEF_EQ_NE( tss::AccelerationSettings )
            TUDATPY_DEF_FILE_IO_POLYMORPHIC( tss::AccelerationSettings );
    //            .def(py::init<const
    //            tudat::basic_astrodynamics::AvailableAcceleration>(),
    //                 py::arg("acceleration_type"));

    py::class_< tss::RadiationPressureAccelerationSettings,
                std::shared_ptr< tss::RadiationPressureAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "RadiationPressureAccelerationSettings",
                                             R"doc(

       `AccelerationSettings`-derived class to define settings for the radiation pressure acceleration.

    )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::RadiationPressureAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::RadiationPressureAccelerationSettings );

    py::class_< tss::SphericalHarmonicAccelerationSettings,
                std::shared_ptr< tss::SphericalHarmonicAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "SphericalHarmonicAccelerationSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for the spherical harmonic acceleration.

         Class for providing settings for spherical harmonics acceleration model,
         including the maximum degree and order up to which the field is to be expanded. Note that
         the minimum degree and order are currently always set to zero.
      )doc" )
            .def_property_readonly(
                    "number_of_threads",
                    []( const tss::SphericalHarmonicAccelerationSettings& settings ) { return settings.numberOfThreads_; },
                    R"doc(Number of parallel threads used to evaluate this acceleration.
)doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::SphericalHarmonicAccelerationSettings )
                    TUDATPY_DEF_EQ_NE( tss::SphericalHarmonicAccelerationSettings );

    //            .def(py::init<const int, const int>(),
    //            py::arg("maximum_degree"),
    //                 py::arg("maximum_order"));

    py::class_< tss::ThreeCoefficientRadiationPressureAccelerationSettings,
                std::shared_ptr< tss::ThreeCoefficientRadiationPressureAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "ThreeCoefficientRadiationPressureAccelerationSettings",
                                             R"doc(

Settings for the three-coefficient solar-radiation-pressure model.

The three entries are the constant effective areas :math:`(A_1,A_2,A_3)` in square metres, resolved in the
source/reference-body UVW frame of :cite:t:`mcmahon2015`.

)doc" )
            .def_readwrite( "coefficients",
                            &tss::ThreeCoefficientRadiationPressureAccelerationSettings::coefficients_,
                            R"doc(

         Three coefficients controlling the three-coefficient radiation pressure acceleration model.

         :type: numpy.ndarray[numpy.float64[3, 1]]

      )doc" )
            .def_readwrite( "reference_body",
                            &tss::ThreeCoefficientRadiationPressureAccelerationSettings::referenceBody_,
                            R"doc(

         Name of the reference body used by the three-coefficient radiation pressure model.

         :type: str

      )doc" );

    py::class_< tss::MutualSphericalHarmonicAccelerationSettings,
                std::shared_ptr< tss::MutualSphericalHarmonicAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "MutualSphericalHarmonicAccelerationSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for the mutual spherical harmonic acceleration.

         Class for providing settings for the mutual spherical harmonics acceleration model,
         including the maximum degree and order up to which the fields of the bodies are to be expanded. Note that
         the minimum degree and order are currently always set to zero.





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::MutualSphericalHarmonicAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::MutualSphericalHarmonicAccelerationSettings );

    py::class_< tss::FullTwoBodySphericalHarmonicAccelerationSettings,
                std::shared_ptr< tss::FullTwoBodySphericalHarmonicAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "FullTwoBodySphericalHarmonicAccelerationSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for full two-body spherical harmonic accelerations.

         Class for providing settings for the full two-body spherical harmonic acceleration model, in which
         couplings between the gravity-field coefficients of the body undergoing the acceleration and the body
         exerting the acceleration are retained. This extends the mutual spherical harmonic acceleration by including
         figure-figure terms as described by :cite:t:`dirkx2019`.





      )doc" );

    py::class_< tss::EmpiricalAccelerationSettings, std::shared_ptr< tss::EmpiricalAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "EmpiricalAccelerationSettings",
            R"doc(

         `AccelerationSettings`-derived class to define settings for the empirical acceleration.

         Class to provide settings for empirical accelerations. These are expressed in the
         RSW frame, for which the magnitude is determined empirically (typically during an orbit determination process).
         The acceleration components are defined according to Montenbruck and Gill (2000), with a total of 9 components:
         a constant, sine and cosine term (with true anomaly as argument) for each of the three independent directions of
         the RSW frame.





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::EmpiricalAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::EmpiricalAccelerationSettings );

    py::class_< tss::RTGAccelerationSettings, std::shared_ptr< tss::RTGAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "RTGAccelerationSettings",
            R"doc(

         `AccelerationSettings`-derived class to define settings for acceleration from anisotropic RTG radiation.

         Class to provide settings for acceleration from anisotropic RTG radiation. The acceleration is introduced via a
         force vector in the body-fixed frame. The force vector is user-defined for a reference epoch. The force magnitude decays according
         to the user-defined decay scale factor, but its direction remains fixed in the body-fixed frame.

      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::RTGAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::RTGAccelerationSettings );

    py::class_< tss::YarkovskyAccelerationSettings, std::shared_ptr< tss::YarkovskyAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "YarkovskyAccelerationSettings",
            R"doc(

       `AccelerationSettings`-derived class to define settings for the Yarkovsky acceleration.

    )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::YarkovskyAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::YarkovskyAccelerationSettings );

    py::class_< tss::GravitationalParameterRateAccelerationSettings,
                std::shared_ptr< tss::GravitationalParameterRateAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "GravitationalParameterRateAccelerationSettings",
                                             R"doc(

       `AccelerationSettings`-derived class to define settings for the point-mass acceleration due to a linear variation of the
       gravitational parameter of the exerting body. The variation is introduced in this acceleration only: the gravitational
       parameter of the gravity field of the exerting body, used by all other models, remains constant.

    )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::GravitationalParameterRateAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::GravitationalParameterRateAccelerationSettings );

    py::class_< tss::RelativisticAccelerationCorrectionSettings,
                std::shared_ptr< tss::RelativisticAccelerationCorrectionSettings >,
                tss::AccelerationSettings >( m,
                                             "RelativisticAccelerationCorrectionSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for the relativistic acceleration correction.

         Class to provide settings for typical relativistic corrections to the dynamics of an orbiter: the
         Schwarzschild, Lense-Thirring and de Sitter terms (see 'General relativity and Space Geodesy' by L. Combrinck,
         2012).

      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::RelativisticAccelerationCorrectionSettings )
            TUDATPY_DEF_EQ_NE( tss::RelativisticAccelerationCorrectionSettings );

    py::class_< tss::MarsdenAccelerationSettings, std::shared_ptr< tss::MarsdenAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "MarsdenAccelerationSettings",
            R"doc(

       `AccelerationSettings`-derived class to define settings for the Marsden acceleration.

    )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::MarsdenAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::MarsdenAccelerationSettings );

    py::class_< tss::CustomAccelerationSettings, std::shared_ptr< tss::CustomAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "CustomAccelerationSettings",
            R"doc(

         `AccelerationSettings`-derived class to define settings for custom acceleration.

         Class to provide settings for custom accelerations. This is done by means of a function and, if necessary,
         an associated scaling function.





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::CustomAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::CustomAccelerationSettings );

    py::class_< tss::DirectTidalDissipationAccelerationSettings,
                std::shared_ptr< tss::DirectTidalDissipationAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "DirectTidalDissipationAccelerationSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for direct tidal dissipation acceleration.

         Class to provide settings for direct tidal dissipation accelerations. Creates settings for tidal accelerations.
         The direct of tidal effects in a satellite system is applied directly as an acceleration
         (as opposed to a modification of spherical harmonic coefficients).





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::DirectTidalDissipationAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::DirectTidalDissipationAccelerationSettings );

    py::class_< tss::MomentumWheelDesaturationAccelerationSettings,
                std::shared_ptr< tss::MomentumWheelDesaturationAccelerationSettings >,
                tss::AccelerationSettings >( m,
                                             "MomentumWheelDesaturationAccelerationSettings",
                                             R"doc(

         `AccelerationSettings`-derived class to define settings for momentum wheel desaturation acceleration.

         Class to provide settings for momentum wheel desaturation acceleration. Settings for the direction and magnitude
         of the thrust are included.





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::MomentumWheelDesaturationAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::MomentumWheelDesaturationAccelerationSettings );

    py::class_< tss::ThrustAccelerationSettings, std::shared_ptr< tss::ThrustAccelerationSettings >, tss::AccelerationSettings >(
            m,
            "ThrustAccelerationSettings",
            R"doc(

         `AccelerationSettings`-derived class to define settings for thrust acceleration, listing the engine models that are to be used

         Class to provide settings for thrust acceleration, listing the engine models that are to be used





      )doc" ) TUDATPY_DEF_PICKLE_POLYMORPHIC_DERIVED( tss::AccelerationSettings, tss::ThrustAccelerationSettings )
            TUDATPY_DEF_EQ_NE( tss::ThrustAccelerationSettings );

    // Unified interface functions for acceleration settings
    //  m.def("acceleration", &tss::acceleration,
    //  py::arg("acceleration_type"));
    m.def( "point_mass_gravity",
           &tss::pointMassGravityAcceleration,
           R"doc(

 Creates settings for the point-mass gravity acceleration.

 Creates settings for the point-mass gravity acceleration. The direct acceleration (acceleration w.r.t. an inertial frame) is computed from:

 .. math::
    \mathbf{a}=\frac{\mu}{{r}^{2}}\hat{\mathbf{r}}

 with :math:`\mathbf{r}` the position vector measured from the center of mass of the body exerting the acceleration, and :math:`\mu` this body's gravitational parameter.

 Depending on the body undergoing the acceleration :math:`A`, the body exerting the acceleration :math:`B`, and the central body of propagation :math:`C`, choosing this option may create a direct point-mass attraction (:math:`\mu=\mu_{B}`), a central point-mass attraction (:math:`\mu=\mu_{B}+\mu_{A}`) or a third-body point-mass attraction (see `dedicated user guide page <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/third_body_acceleration.html>`_ for more details).

 The body exerting the acceleration needs to have a gravity field model (:ref:`gravity_field` module) defined to use this acceleration.

 Returns
 -------
 AccelerationSettings
     Acceleration settings object.





 Examples
 --------
 In this example, we define the point mass gravity acceleration exerted by the Earth on the vehicle:

 .. code-block:: python

    # Create acceleration dict
    accelerations_acting_on_vehicle = dict()
    # Add point-mass gravity acceleration exerted by Earth
    accelerations_acting_on_vehicle["Earth"] = [propagation_setup.acceleration.point_mass_gravity()]


     )doc" );

    m.def( "einstein_infeld_hofmann",
           &tss::einsteinInfledHoffmannGravityAcceleration,
           R"doc(

Creates settings for the Einstein-Infeld-Hoffman acceleration.

Creates settings for the Einstein-Infeld-Hoffman (EIH) acceleration, which is the first-order post-Newtonian (expanded to order :math:`1/c^{2}`) expansion
of the gravitational interaction between point masses in barycentric coordinates, in the framework of general relativity. The equations are parameterized
by the Parametrized Post-Newtonian (PPN) parameters :math:`\beta` and :math:`\gamma`.

The formulation for the EIH acceleration exerted on body :math:`a` is (see e.g. :cite:t:`will2018`):

.. math::
   \ddot{\mathbf{r}}_a = & -G \sum_{\substack{b=1 \\ b \neq a}}^N m_b \frac{\mathbf{r}_{ab}}{r_{ab}^3} \Bigg[ 1 - \frac{1}{c^2} \left( (1 + 2\gamma) \sum_{\substack{c=1}}^N \frac{G m_c}{r_{bc}} + (1 + 2\beta) \sum_{\substack{c=1}}^N \frac{G m_c}{r_{ac}} \right) \\
    & + \frac{1}{2c^2} \left( v_a^2 + v_b^2 - 4\gamma \, \mathbf{v}_a \cdot \mathbf{v}_b - \frac{3}{2} (\mathbf{n}_{ab} \cdot \mathbf{v}_b)^2 \right) \Bigg] \\
    & + \frac{G}{c^2} \sum_{\substack{b=1 \\ b \neq a}}^N m_b \left[ \frac{\mathbf{r}_{ab}}{r_{ab}^3} (\mathbf{r}_{ab} \cdot (\mathbf{a}_a - \mathbf{a}_b)) + \frac{7}{2} \frac{\mathbf{a}_b}{r_{ab}} \right]

where:

* :math:`\mathbf{r}_a`: position of body :math:`a`
* :math:`\mathbf{v}_a = \dot{\mathbf{x}}_a`: velocity of body :math:`a`
* :math:`\mathbf{a}_a = \ddot{\mathbf{x}}_a`: acceleration of body :math:`a`
* :math:`\mathbf{r}_{ab} = \mathbf{r}_a - \mathbf{r}_b`, :math:`r_{ab} = |\mathbf{r}_{ab}|`
* :math:`\mathbf{n}_{ab} = \mathbf{r}_{ab} / r_{ab}`: unit vector from :math:`b` to :math:`a`
* :math:`G`: Newtonian gravitational constant
* :math:`c`: speed of light

Note that this acceleration *includes* the mutual point mass attraction.

Technically, these equations are implicit, since  the terms :math:`\mathbf{a}_{a}`
and :math:`\mathbf{a}_{b}` occur on the left- and right-hand sides of the equations (when evaluating the above for a set of bodies).
We simplify this by using the partial acceleration (above formulation *without* the acceleration-dependence on the RHS) to fill in the accelerations
on the right-hand side. The error induced by this approximation is of order :math:`1/c^{4}`

At present, the implementation of the EIH equation computes the full accelerations for *all* bodies that are involved in an EIH acceleration.
In other words, if 10 bodies have an EIH acceleration as body undergoing an acceleration, but 100 bodies are used (including the 10
bodies undergoing acceleration) to exert the EIH acceleration, the implementation will compute the acceleration for *all 100 bodies*
(and only 10 of these accelerations will be used in the propagation). Therefore, be aware that the implementation is designed for
a set of mutually interacting bodies (e.g. propagating all bodies that are exerting an EIH acceleration).
Other user cases are supported, but less computationally efficient.

The EIH acceleration formulation is slightly different from other accelerations. If :math:`N` bodies have EIH accelerations exerted on them
(by a common set of exerting bodies, which may include (a subset of) the :math:`N` propagated bodies themselves, these accelerations are
evaluated concurrently. This does not imply any different interaction on the side of the
user, but impacts the implementation of the underlying acceleration model.

Returns
-------
AccelerationSettings

    Acceleration settings object.

     )doc" );

    m.def( "aerodynamic",
           &tss::aerodynamicAcceleration,
           R"doc(

 Creates settings for the aerodynamic acceleration.

 Creates settings for the aerodynamic acceleration. The acceleration is computed from:

 .. math::
    \mathbf{a}=-\frac{1}{m}\mathbf{R}^{(I/\text{Aero})}\left(\frac{1}{2}\rho v_{\text{air}}^{2}S_{ref}\begin{pmatrix} C_{D} \\ C_{S} \\ C_{L}\end{pmatrix}\right)

 with :math:`\mathbf{R}^{(I/\text{Aero})}` the rotation matrix from the aerodynamic frame of the body undergoing acceleration to the inertial frame, see ::cite:p:`mooij1994` or :class:`~tudatpy.dynamics.environment_setup.aerodynamic_coefficients.AerodynamicsReferenceFrames`,
 :math:`\rho` the local freestream atmospheric density, :math:`v_{\text{air}}` the airspeed,  :math:`C_{D,S,L}` the drag, side and lift coefficients (which may depend on any number of properties of the body/environment) with reference area :math:`S_{ref}`,
 and :math:`m` the mass of the body undergoing acceleration
 The body exerting the acceleration needs to have an atmosphere (:ref:`atmosphere` module), shape (:ref:`shape` module) and rotation model (:ref:`rotation_model` module) defined. The body undergoing the acceleration needs to have aerodynamic coefficients (:ref:`aerodynamic_coefficients` module) defined.

 Returns
 -------
 AccelerationSettings
     Acceleration settings object.





 Examples
 --------
 In this example, we define the aerodynamic acceleration exerted by the Earth on the vehicle:

 .. code-block:: python

    # Create acceleration dict
    accelerations_acting_on_vehicle = dict()
    # Add aerodynamic acceleration exerted by Earth
    accelerations_acting_on_vehicle["Earth"] = [propagation_setup.acceleration.aerodynamic()]


     )doc" );

    m.def( "radiation_pressure",
           &tss::radiationPressureAcceleration,
           py::arg( "target_type" ) = tss::undefined_target,
           R"doc(

Creates settings for the radiation pressure acceleration.

Creates settings for the radiation pressure acceleration. This function takes the source model of the body exerting the acceleration, and the target model of the
body undergoing the acceleration, and links these models to set up the specific acceleration model, regardless of how the source and target models are defined.

Settings for how to define the source and target model are provided in the :ref:`radiation_pressure` module. The source model is used to compute the
irradiance :math:`\Phi` at the location of the target. Typical source models are the :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.isotropic_radiation_source` (typically used for the Sun), which
computes a single irradiance value :math:`Phi` and the
:func:`~tudatpy.dynamics.environment_setup.radiation_pressure.panelled_extended_radiation_source` (typically used for planetary radiation pressure),
which computes a separate irradiance value from each of the panels on the source body.
Typical target models are the
:func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target` model and the :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.panelled_radiation_target`
target models.

For more extensive details on how this is done, check out the
`radiation pressure acceleration page <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/radiation_pressure_acceleration.html>`_.

Parameters
----------
target_type : RadiationPressureTargetModelType
     The type of target model that is to be used. Typically this entry can be left undefined (at its default). It is only relevant if the body undergoing
     acceleration has multiple target models defined (and the user has to choose one to use for this specific source).

Returns
-------
AccelerationSettings
    Acceleration settings object.






     )doc" );

    m.def( "three_coefficient_radiation_pressure",
           &tss::threeCoefficientRadiationPressureAcceleration,
           py::arg( "coefficients" ),
           py::arg( "reference_body" ) = "",
           R"doc(

Creates settings for the three-coefficient solar-radiation-pressure acceleration.

The acceleration is

.. math::
   \mathbf{a}=\frac{\Phi}{c m}\left(A_1\hat{\mathbf U}+A_2\hat{\mathbf V}+A_3\hat{\mathbf W}\right),

where :math:`\Phi` is the received irradiance and the UVW basis is tied to the source-centred orbit of the selected
reference body. If no reference body is selected, the propagation central body is used. For the published Earth/Sun
model, use Earth as the reference body and Sun as the body exerting the acceleration. All involved body states must
use a common inertial frame orientation. Specifically, :math:`\hat{\mathbf U}` points from the reference body towards
the source, :math:`\hat{\mathbf W}` is obtained using the fixed :math:`23.4^\circ` obliquity in the model, and
:math:`\hat{\mathbf V}=\hat{\mathbf W}\times\hat{\mathbf U}`. See :cite:t:`mcmahon2015` for the model derivation and
frame convention.

An isotropic point radiation source and a cannonball radiation target must be configured in the environment. The
cannonball target supplies the occultation configuration; its area and radiation-pressure coefficient are not used
by this acceleration. Selecting the accelerated body as the reference body and using
:math:`(-C_R A,0,0)` gives the cannonball model exactly.

Parameters
----------
coefficients : numpy.ndarray
    Three-vector :math:`(A_1,A_2,A_3)` of constant effective areas in square metres.
reference_body : str, default=""
    Body defining the source-centred UVW frame. An empty string selects the propagation central body.

Returns
-------
ThreeCoefficientRadiationPressureAccelerationSettings
    Settings for the three-coefficient radiation-pressure acceleration.

)doc" );

    m.def(
            "spherical_harmonic_gravity",
            []( const int maximumDegree, const int maximumOrder, const bool removePointMass, const int numberOfThreads ) {
                return tss::sphericalHarmonicAcceleration( maximumDegree, maximumOrder, removePointMass, numberOfThreads );
            },
            py::arg( "maximum_degree" ),
            py::arg( "maximum_order" ),
            py::arg( "remove_point_mass" ) = false,
            py::kw_only( ),
            py::arg( "number_of_threads" ) = 1,
            R"doc(

 Creates settings for the spherical harmonic gravity acceleration.

 Creates settings for the spherical harmonic gravity acceleration, accounting for a finite (given as input) number
 of degrees and orders. The direct acceleration (acceleration w.r.t. an inertial origin) is computed from:

 .. math::
    \mathbf{a}=\mathbf{R}^{(I/B)}\nabla^{(B)}U(\mathbf{r})

 with :math:`\mathbf{r}` the position vector measured from the center of mass of the body exerting the acceleration, :math:`\mathbf{R}^{(I/B)}` the rotation matrix from body-fixed to inertial frame, and :math:`\nabla^{(B)}` the gradient operator in a body-fixed frame, and :math:`U` the spherical harmonic gravitational potential (see :class:`~tudatpy.dynamics.environment_setup.gravity_field.spherical_harmonic`), expanded up to the provided ``maximum_degree`` and ``maximum_order``.

 Depending on the body undergoing the acceleration :math:`A`, the body exerting the acceleration :math:`B`, and the central body of propagation :math:`C`, choosing this option may create a direct spherical harmonic attraction (:math:`\mu=\mu_{B}`), a central spherical harmonic attraction (:math:`\mu=\mu_{B}+\mu_{A}`) or a third-body spherical harmonic attraction (see `dedicated user guide page  <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/third_body_acceleration.html>`_ for more details).

 The body exerting the acceleration needs to have a spherical harmonic gravity field model with coefficients up to at least the ``maximum_degree`` and ``maximum_order`` provided (see :class:`~tudatpy.dynamics.environment_setup.gravity_field.spherical_harmonic`) and a rotation model (:ref:`rotation_model` module) defined.

 Note that, if the body exerting the acceleration has any :ref:`gravity_field_variation` defines, the influence of these variations on the acceleration is automatically accounted for.


 Parameters
 ----------
 maximum_degree : int
     Maximum degree of the spherical harmonic expansion.
 maximum_order : int
     Maximum order of the spherical harmonic expansion.
 remove_point_mass : bool, default=False
     Whether the central (degree zero) term is excluded, e.g. when the point mass of the body is part of another
     acceleration model (such as the Einstein-Infeld-Hoffmann acceleration).
 number_of_threads : int, default=1
     Number of parallel threads used to evaluate this acceleration. More than one requires a build configured with
     ``TUDAT_BUILD_WITH_OPENMP=ON`` (see :func:`tudatpy.is_openmp_available`).

     The runtime gains of using this feature are limited by the overhead of the parallelization itself. We recommend
     not parallelizing for maximum degree < 20 and to use at most :math:`\approx l_{\max}/12` parallel threads for
     higher maximum degrees.

 Raises
 ------
 ValueError
     If ``number_of_threads`` is not positive.
 RuntimeError
     If multiple threads are requested without the optional OpenMP backend.
 Returns
 -------
 SphericalHarmonicAccelerationSettings
     Spherical harmonic acceleration settings object.





 Notes
 -----
 Parallel evaluation (if ``number_of_threads`` > 1) fills the Legendre cache by
 order after computing its diagonal sequentially, then computes the first
 derivatives by degree. Each degree's potential-gradient terms are summed in
 order, and the degree sums are added sequentially before transforming the
 result. When evaluated inside an active OpenMP parallel region, the acceleration
 is computed on a single thread.

 Examples
 --------
 In this example, we define the spherical harmonic gravity acceleration (where the gravity field is expanded
 up to degree 12 and order 6) exerted by the Earth on the vehicle:

 .. code-block:: python

    # Define the maximum degree and order
    maximum_degree = 12
    maximum_order = 6
    # Create acceleration dict
    accelerations_acting_on_vehicle = dict()
    # Add aerodynamic acceleration exerted by Earth
    accelerations_acting_on_vehicle["Earth"] = [propagation_setup.acceleration.spherical_harmonic_gravity(
         maximum_degree,
         maximum_order)]


     )doc" );

    m.def( "mutual_spherical_harmonic_gravity",
           &tss::mutualSphericalHarmonicAcceleration,
           py::arg( "maximum_degree_body_exerting" ),
           py::arg( "maximum_order_body_exerting" ),
           py::arg( "maximum_degree_body_undergoing" ),
           py::arg( "maximum_order_body_undergoing" ),
           py::arg( "maximum_degree_central_body" ) = 0,
           py::arg( "maximum_order_central_body" ) = 0,
           py::arg( "remove_point_mass_body_exerting" ) = false,
           R"doc(

 Creates settings for the mutual spherical harmonic gravity acceleration.

 Creates settings for the mutual spherical harmonic gravity acceleration. This model computes the total spherical harmonic acceleration exerted by a body :math:`B` on a body :math:`A`, where the influence of the gravity field coefficients of body :math:`A` itself has been included. The model includes couplings between the mass of each body, and the gravity field coefficients of the other body. It does not include the 'figure-figure' interactions (coupling between the two-bodies' gravity field coefficients). It corresponds to the model presented by :cite:p:`lainey2004,dirkx2016`
 The model combines the spherical harmonic accelerations of the two bodies (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.spherical_harmonic_gravity`) on each other. The direct acceleration (acceleration w.r.t. an inertial origin) is computed from:

 .. math::

    \mathbf{a}={-\frac{\mu_{B}}{{r}^{2}}\hat{\mathbf{r}}}+{\mathbf{R}^{(I/B)}\nabla^{(B)}U_{\hat{B}}(\mathbf{r})}-{\frac{\mu_{B}}{\mu_{_{A}}}\mathbf{R}^{(I/A)}\nabla^{(A)}U_{\hat{A}}(-\mathbf{r})}

 where :math:`U_{\hat{B}}` and :math:`U_{\hat{A}}` denote the spherical harmonic gravity fields a degree :math:`>=1` of bodies :math:`B` and :math:`A`, respectively.
 Both the body exerting the acceleration and the body undergoing it need to
 have spherical harmonic gravity field and rotation models defined. The exception is a body undergoing the
 acceleration without spherical harmonic gravity field (e.g. a spacecraft), which is treated as a point mass
 (:math:`U_{\hat{A}}=0`), and for which ``maximum_degree_body_undergoing`` and ``maximum_order_body_undergoing``
 must be 0. This permits a third-body mutual spherical harmonic acceleration on a spacecraft, which includes the
 coupling between the mass of the third body and the spherical harmonic gravity field of the central body (indirect
 oblateness, using ``maximum_degree_central_body`` and ``maximum_order_central_body``).

 Depending on the body undergoing the acceleration :math:`A`, the body exerting the acceleration :math:`B`, and the central body of propagation :math:`C`, choosing this option may create a direct spherical harmonic attraction (as above), a central spherical harmonic attraction (:math:`\mu_{B}\rightarrow\mu_{B}+\mu_{A}`, in the above equation and in :math:`U_{\hat{B}}`) or a third-body spherical harmonic attraction (see `dedicated user guide page  <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/third_body_acceleration.html>`_ for more details).

 For the case where a third-body mutual spherical harmonic acceleration,
 additional parameters have to be provided that denote the expansion degree/order of the central body (``maximum_degree_central_body`` and ``maximum_order_central_body``)


 Parameters
 ----------
 maximum_degree_body_exerting : int
     Maximum degree of the spherical harmonic expansion for the body exerting the acceleration.
 maximum_order_body_exerting : int
     Maximum order of the spherical harmonic expansion for the body exerting the acceleration.
 maximum_degree_body_undergoing : int
     Maximum degree of the spherical harmonic expansion for the body undergoing the acceleration.
 maximum_order_body_undergoing : int
     Maximum order of the spherical harmonic expansion for the body undergoing the acceleration.
 maximum_degree_central_body : int, default=0
     Maximum degree of the spherical harmonic expansion for the central body, if needed.
 maximum_order_central_body : int, default=0
     Maximum order of the spherical harmonic expansion for the central body, if needed.
 remove_point_mass_body_exerting : bool, default=False
     Whether the central (degree zero) term of the field of the body exerting the acceleration is excluded, e.g. when its
     point mass is part of another acceleration model (such as the Einstein-Infeld-Hoffmann acceleration).
 Returns
 -------
 MutualSphericalHarmonicAccelerationSettings
     Spherical harmonic acceleration settings object.





 Examples
 --------
 In this example, we define the spherical harmonic gravity accelerations exerted on Io by Jupiter and vice-versa.

 .. code-block:: python

    # Define the maximum degree and order for both bodies
    maximum_degree_of_io = 12
    maximum_order_of_io = 12
    maximum_degree_of_jupiter = 4
    maximum_order_of_jupiter = 4
    # Create acceleration dict
    acceleration_settings_on_io = dict()
    # Add mutual spherical harmonic acceleration exerted by Jupiter
    acceleration_settings_on_io["Jupiter"] = [propagation_setup.acceleration.mutual_spherical_harmonic_gravity(
         maximum_degree_of_jupiter,
         maximum_order_of_jupiter,
         maximum_degree_of_io,
         maximum_order_of_io)]

 For the case where the mutual spherical harmonic acceleration is a third-body acceleration,
 additional parameters have to be provided to denote the expansion of the spherical harmonics of the central body.
 In the following example, we consider the mutual spherical harmonic gravity acceleration exerted on Io by
 Ganymede when propagating w.r.t. Jupiter:

 .. code-block:: python

    # Define the maximum degree and order for both bodies
    maximum_degree_of_jupiter = 4
    maximum_order_of_jupiter = 4
    maximum_degree_of_ganymede = 4
    maximum_order_of_ganymede = 4
    maximum_degree_of_io = 12
    maximum_order_of_io = 12
    # Create acceleration dict
    acceleration_settings_on_io = dict()
    # Add the acceleration to the dict
    acceleration_settings_on_io["Ganymede"] = [propagation_setup.acceleration.mutual_spherical_harmonic_gravity(
        maximum_degree_of_ganymede,
        maximum_order_of_ganymede,
        maximum_degree_of_io,
        maximum_order_of_io,
        maximum_degree_of_jupiter,
        maximum_order_of_jupiter)]


     )doc" );

    m.def( "full_two_body_spherical_harmonic_gravity",
           &tss::fullTwoBodySphericalHarmonicAcceleration,
           py::arg( "maximum_degree_body_undergoing" ),
           py::arg( "maximum_order_body_undergoing" ),
           py::arg( "maximum_degree_body_exerting" ),
           py::arg( "maximum_order_body_exerting" ),
           py::arg( "maximum_degree_central_body" ) = 0,
           py::arg( "maximum_order_central_body" ) = 0,
           R"doc(

 Creates settings for the full two-body spherical harmonic gravity acceleration.

 Creates settings for the full two-body spherical harmonic gravity acceleration between two extended bodies.
 In contrast to :func:`~tudatpy.dynamics.propagation_setup.acceleration.mutual_spherical_harmonic_gravity`,
 this model includes the figure-figure terms that couple spherical harmonic coefficients of both bodies.
 The formulation follows the full two-body interaction model of :cite:t:`dirkx2019`.

 Let body 1 denote the body undergoing acceleration, body 2 the body exerting acceleration, and
 :math:`F_1` and :math:`F_2` their body-fixed frames. With
 :math:`\mathbf{r}^{F_1}` the position of body 1 relative to body 2 expressed in :math:`F_1`,
 :math:`r=\|\mathbf{r}^{F_1}\|`, :math:`\varphi` the latitude, :math:`\vartheta` the longitude,
 :math:`R_i` the reference radius of body :math:`i`, and :math:`M_i` its mass, the mutual potential is
 written as an effective one-body expansion:

 .. math::

    V_{1-2} =
    \frac{G M_1 M_2}{r}
    \sum_{l_1=0}^{\infty}\sum_{m_1=-l_1}^{l_1}
    \sum_{l_2=0}^{\infty}\sum_{m_2=-l_2}^{l_2}
    \left(\frac{R_1}{r}\right)^{l_1}
    \left(\frac{R_2}{r}\right)^{l_2}
    P_{l m}(\sin\varphi)
    \left(
    \bar{C}_{l_1,l_2;m_1,m_2}\cos m\vartheta+
    \bar{S}_{l_1,l_2;m_1,m_2}\sin m\vartheta
    \right)

 where :math:`l=l_1+l_2`, :math:`m=m_1+m_2`, :math:`P_{lm}` is the associated Legendre polynomial,
 and :math:`\bar{C}_{l_1,l_2;m_1,m_2}` and :math:`\bar{S}_{l_1,l_2;m_1,m_2}` are effective coefficients
 built from the spherical harmonic coefficients of both bodies. For normalized coefficients, these effective
 coefficients are, following :cite:t:`dirkx2019`:

 .. math::

    \bar{C}_{l_1,l_2;m_1,m_2} =
    \sigma_{m_1}\sigma_{m_2}\bar{\gamma}^{l_1,m_1}_{l_2,m_2}
    \frac{(1+\delta_{0m_1})(1+\delta_{0m_2})}{4}
    \left(
    \bar{C}^{1}_{l_1,|m_1|}\bar{C}^{2}_{l_2,|m_2|}
    -s_{m_1}s_{m_2}\bar{S}^{1}_{l_1,|m_1|}\bar{S}^{2}_{l_2,|m_2|}
    \right)

 .. math::

    \bar{S}_{l_1,l_2;m_1,m_2} =
    s_{m_1+m_2}\sigma_{m_1}\sigma_{m_2}\bar{\gamma}^{l_1,m_1}_{l_2,m_2}
    \frac{(1+\delta_{0m_1})(1+\delta_{0m_2})}{4}
    \left(
    s_{m_2}\bar{C}^{1}_{l_1,|m_1|}\bar{S}^{2}_{l_2,|m_2|}
    +s_{m_1}\bar{S}^{1}_{l_1,|m_1|}\bar{C}^{2}_{l_2,|m_2|}
    \right)

 Here :math:`\delta_{0m}` is the Kronecker delta, :math:`\bar{\gamma}^{l_1,m_1}_{l_2,m_2}` is the
 cross-body normalization factor, and :math:`\sigma_m` and :math:`s_m` are the signed-order convention
 factors used by :cite:t:`dirkx2019` to map negative-order complex harmonics to real cosine/sine
 coefficients. The coefficients of body 2 in the above equations are first transformed from :math:`F_2`
 to :math:`F_1`.

 The acceleration of body 1 is evaluated from the gradient of the selected potential terms:

 .. math::

    \dot{\mathbf{v}}_1 =
    G M_2\mathbf{R}^{I/F_1}
    \left(
    \sum_{l_1=0}^{\infty}\sum_{m_1=-l_1}^{l_1}
    \sum_{l_2=0}^{\infty}\sum_{m_2=-l_2}^{l_2}
    \frac{\partial}{\partial \mathbf{r}^{F_1}}
    V^{l_1,m_1}_{l_2,m_2}
    \left(\mathbf{r}^{F_1},\mathbf{R}^{F_1/F_2}\right)
    \right)

 where :math:`\mathbf{R}^{I/F_1}` rotates vectors from :math:`F_1` to the propagation frame and
 :math:`\mathbf{R}^{F_1/F_2}` is the relative rotation from :math:`F_2` to :math:`F_1`. See
 :cite:t:`dirkx2019` for the full derivation and exact sign/normalization conventions.

 Algorithmically, the model:

 * computes the current relative position and expresses it in :math:`F_1`;
 * rotates body-2 spherical harmonic coefficients into :math:`F_1`;
 * combines body-1 and transformed body-2 coefficients into effective coefficients;
 * precomputes the required powers of :math:`R_1/r` and :math:`R_2/r`;
 * sums the selected effective potential-gradient terms and rotates the result back to the propagation frame.

 Both bodies must have spherical harmonic gravity fields and rotation models defined. Depending on the central
 body used in the propagation setup, this model may be used as a direct, central, or third-body acceleration.
 For the third-body case, the optional central-body degree and order define which coefficient combinations are
 retained for the central-body correction.


 Parameters
 ----------
 maximum_degree_body_undergoing : int
     Maximum spherical harmonic degree of the body undergoing the acceleration.
 maximum_order_body_undergoing : int
     Maximum spherical harmonic order of the body undergoing the acceleration.
 maximum_degree_body_exerting : int
     Maximum spherical harmonic degree of the body exerting the acceleration.
 maximum_order_body_exerting : int
     Maximum spherical harmonic order of the body exerting the acceleration.
 maximum_degree_central_body : int, default=0
     Maximum spherical harmonic degree of the central body contribution, if applicable.
 maximum_order_central_body : int, default=0
     Maximum spherical harmonic order of the central body contribution, if applicable.
 Returns
 -------
 FullTwoBodySphericalHarmonicAccelerationSettings
     Full two-body spherical harmonic acceleration settings object.





     )doc" );

    m.def(
            "full_two_body_spherical_harmonic_gravity_from_coefficient_combinations",
            []( const std::vector< std::tuple< unsigned int, unsigned int, unsigned int, unsigned int > >& coefficientCombinationsToUse ) {
                return std::make_shared< tss::FullTwoBodySphericalHarmonicAccelerationSettings >( coefficientCombinationsToUse );
            },
            py::arg( "coefficient_combinations" ),
            R"doc(

 Creates settings for the full two-body spherical harmonic gravity acceleration from explicit coefficient combinations.

 Creates settings for the full two-body spherical harmonic gravity acceleration using an explicit list of coefficient
 combinations. Each entry in ``coefficient_combinations`` is a tuple
 ``(degree_body_undergoing, order_body_undergoing, degree_body_exerting, order_body_exerting)``.
 Only the requested coefficient-pair interactions are included in the model.
 This is the explicit-combination counterpart of
 :func:`~tudatpy.dynamics.propagation_setup.acceleration.full_two_body_spherical_harmonic_gravity`;
 see that function for the governing equations and algorithmic outline.


 Parameters
 ----------
 coefficient_combinations : list[tuple[int, int, int, int]]
     Coefficient combinations retained in the full two-body interaction.
 Returns
 -------
 FullTwoBodySphericalHarmonicAccelerationSettings
     Full two-body spherical harmonic acceleration settings object.





     )doc" );

    m.def( "polyhedron_gravity",
           &tss::polyhedronAcceleration,
           R"doc(

Creates settings for the polyhedron gravity acceleration.

Creates settings for the polyhedron gravity acceleration, which follows from defining a body to have polyhedral gravity. The model is described in
e.g. :cite:t:`wernerscheeres1996`, and the acceleration implementation is from Eq. (16) of that reference.

Summarizing, it is computed from using combinations of geometric quantities associated with the polyhedron's edges and faces.

The quantity :math:`\mathbf{E}_e` is the edge contribution tensor for edge :math:`e`, defined as

.. math::

   \mathbf{E}_e = \hat{\mathbf{n}}_A \hat{\mathbf{n}}_{Ae} + \hat{\mathbf{n}}_B \hat{\mathbf{n}}_{Be},

where :math:`\hat{\mathbf{n}}_A` and :math:`\hat{\mathbf{n}}_B` are the outward unit normal vectors of the two faces that share edge :math:`e`,
and :math:`\hat{\mathbf{n}}_{Ae}` and :math:`\hat{\mathbf{n}}_{Be}` are the outward-pointing unit vectors perpendicular to edge :math:`e`
and lying within the planes of faces :math:`A` and :math:`B`, respectively.
The outer product notation :math:`\hat{\mathbf{a}} \hat{\mathbf{b}}` denotes a rank-2 tensor (or matrix)

The face contribution rank-2 tensor :math:`\mathbf{F}_f` for face :math:`f` is given by

.. math::

   \mathbf{F}_f = \hat{\mathbf{n}}_f \hat{\mathbf{n}}_f,

where :math:`\hat{\mathbf{n}}_f` is the outward unit normal to the face :math:`f`.

.. math::

   L_e = \ln \left( \frac{r_i + r_j + e}{r_i + r_j - l_e} \right),

where :math:`r_i` and :math:`r_j` are the distances from the body undergoing acceleration to the two vertices (:math:`i` and :math:`j`) at the ends of edge :math:`e`,
and :math:`l_e` is the length of the edge.

The scalar :math:`\omega_f` is the signed solid angle subtended by face :math:`f` as seen from the body undergoing acceleration.
Its value encodes both the visibility of the face and whether the field point lies in front of or behind the face.

The acceleration (in the gravity-field fixed frame) then becomes:

.. math::

   \mathbf{a}^{(B)} = -G \rho\left( \sum_{e \in \text{edges}} \mathbf{E}_e \cdot \mathbf{r}_e L_e  - \sum_{f \in \text{faces}} \mathbf{F}_f \cdot \mathbf{r}_f \omega_f \right)

where two summation are over all edges and faces of the polygon, respectively; :math:`\mathbf{r}_e` is the vector from the middle of the edge :math:`e` to the
body undergoing acceleration, and :math:`\mathbf{r}_f` is the vector from the face centroid :math:`f` to the body undergoing acceleration

This acceleration is then rotated to the inertial orientation using the body-fixed to inertial rotation associated with the gravity field
(equal to the rotation model of the body that is endowed with a gravity model)

Returns
-------
 AccelerationSettings
     Acceleration settings object.






     )doc" );

    m.def( "ellipsoidal_harmonics_gravity",
           &tss::ellipsoidalHarmonicsAcceleration,
           R"doc(

 Function for creating settings for an acceleration from a gravity field described by ellipsoidal harmonics.

 The body exerting the acceleration must carry an ellipsoidal harmonics gravity field, created with
 :func:`~tudatpy.dynamics.environment_setup.gravity_field.ellipsoidal_harmonics_from_files`, and a rotation
 model whose target frame matches the frame that field is given in.

 Returns
 -------
 AccelerationSettings
     Acceleration settings object.

     )doc" );

    m.def( "ring_gravity",
           &tss::ringAcceleration,
           R"doc(

Creates settings for the ring gravity acceleration.

Creates settings for the ring gravity acceleration, an infinitely thin circular mass with constant linear mass distribution (e.g. along its circumference). This acceleration model requires a body have a ring gravity field model (create using the :func:`~tudatpy.dynamics.environment_setup.gravity_field.ring_model` gravity field setting)
The ring acceleration is computed according to the model presented by :cite:t:`fukushima2010`. For a ring mass :math:`m` and ring radius :math:`a`, it is computed by
first calculating the quantities:

.. math::

     r &\equiv \sqrt{x^2 + y^2}, \\
     p &\equiv \sqrt{(r + a)^2 + z^2},\\
     q &\equiv \sqrt{(r - a)^2 + z^2},\\
     \lambda &= \frac{G}{2\pi a}\\
     A_r &= \frac{8 \lambda a}{p^3} \left[ \left( \frac{r^2 + z^2 - a^2}{q^2} \right) B(m) + \left( \frac{2a(r + a)}{p^2} \right) S(m) \right]\\
     A_z &= \frac{4\lambda aE(m)}{pq^{2}}

with :math:`G` the gravitational constant, and :math:`\mathbf{r}=[x,y,z]` the position of the body undergoing the acceleration in the ring-fixed frame (which has its origin at the center of the ring). The acceleration is then computed in the ring-fixed frame from:

.. math::

     \mathbf{a}^{(B)}=\begin{pmatrix}-A_{r}x\\-A_{r}y\\-A_{z}z\end{pmatrix}

This acceleration is then rotated to the inertial orientation using the body-fixed to inertial rotation associated with the ring gravity field (equal to the rotation model of the body that is endowed with a ring gravity model)

in the above :math:`B(m), S(m), E(M)` are elliptical integrals, see :cite:t:`fukushima2010` for details.

Returns
-------
AccelerationSettings

    Acceleration settings object.






     )doc" );

    m.def( "relativistic_correction",
           &tss::relativisticAccelerationCorrection,
           py::arg( "use_schwarzschild" ) = false,
           py::arg( "use_lense_thirring" ) = false,
           py::arg( "use_de_sitter" ) = false,
           py::arg( "de_sitter_central_body" ) = "",
           py::arg( "lense_thirring_angular_momentum" ) = Eigen::Vector3d::Zero( ),
           R"doc(

Creates settings for the relativistic acceleration correction.

Creates settings for typical relativistic acceleration corrections: the Schwarzschild, Lense-Thirring and de
Sitter terms, where each of the three terms can be toggled on or of.
It implements the model of 2010 Conventions (chapter 10, section 3).

For the Schwarzschild correction, we have:

.. math::

   \mathbf{a}=\frac{\mu_{B}}{c^{2}r^{3}}\left(\left(2(\beta+\gamma)\frac{\mu_{B}}{r}-\gamma(\mathbf{v}\cdot\mathbf{v}) \right)\mathbf{r} +2(1+\gamma)(\mathbf{r}\cdot\mathbf{v})\mathbf{v}\right)

For the Lense-Thirring correction, we have:

.. math::

   \mathbf{a}=(1+\gamma)\frac{\mu_{B}}{c^{2}r^{3}}\left(\frac{3}{r^{2}}\left(\mathbf{r}\times\mathbf{v} \right)(\mathbf{r}\cdot\mathbf{h}_{B})+(\mathbf{v}\times\mathbf{h}_{B})\right)

For the de Sitter correction, we have:

.. math::

   \mathbf{a}=(1 + 2\gamma) \left(\mathbf{R}_{S} \times \left( \frac{-\mu_{S} \mathbf{R}_{S}}{c^2 R_{S}^3} \right) \right) \times \mathbf{v}

where :math:`\gamma` and :math:`beta` are the Parametrized Post-Newtonian (PPN) parameters, :math:`\mathbf{v}` and :math:`\mathbf{r}` are velocity and position
of the body undergoing the acceleration w.r.t. the body exerting the acceleration, :math:`\mu_{B}` is the gravitational parameter of the body undergoing the
acceleration, :math:`h`_{B}` is the angular momentum vector per unit mass of the body exerting the acceleration (in the global frame orientation), and :math:`\mu_{S}` and
:math:`\mathbf{R}_{S}` are the gravitational parameter of the 'de Sitter central body' and the position of the body exerting the acceleration w.r.t. the 'de Sitter central body'.
For normal applications, the 'de Sitter central body' should be set as the Sun, if the body exerting the acceleration is a natural solar system body (except the Sun itself)

Parameters
----------
use_schwarzschild : bool, default=False
    Boolean defining whether or not to use the Schwarzschild contribution to the acceleration correction
use_lense_thirring : bool, default=False
    Boolean defining whether or not to use the Lense-Thirring contribution to the acceleration correction
use_de_sitter : bool, default=False
    Boolean defining whether or not to use the de Sitter contribution to the acceleration correction
de_sitter_central_body : str, default=""
    Body used as 'third body' in the calculation of the de Sitter acceleration. For the case of (for instance) an Earth-orbiting satellite, this would be the Sun (and only the Sun)
lense_thirring_angular_momentum : numpy.ndarray, default=numpy.array([0, 0, 0])
    Angular momentum vector per unit mass (in global frame) that is to be used for the calculation of the Lense-Thirring acceleration

Returns
-------
RelativisticAccelerationCorrectionSettings
    Relativistic acceleration correction settings object.

Examples
--------
In this example, we define the relativistic correction acceleration for a Mars orbiter:

.. code-block:: python

    # Select terms to be used
    use_schwarzschild = True
    use_lense_thirring = True
    use_de_sitter = True
    # Define central body for De-Sitter term
    de_sitter_central_body = "Sun"
    # Define angular momentum for the Lense-Thirring term
    lense_thirring_angular_momentum = ... # numpy.ndarray 3D vector
    # Create acceleration dict
    acceleration_settings_on_vehicle = dict()
    # Add the acceleration to the dict
    acceleration_settings_on_vehicle["Mars"] = [propagation_setup.acceleration.relativistic_correction(
       use_schwarzschild,
       use_lense_thirring,
       use_de_sitter,
       de_sitter_central_body,
       lense_thirring_angular_momentum)]

     )doc" );

    m.def( "relativistic_from_metric",
           &tss::relativisticAccelerationFromMetric,
           R"doc(

Creates settings for direct relativistic acceleration from a configured space-time metric.

The acceleration is evaluated from the geodesic equation in coordinate time:

.. math::

    a^i = \frac{d^2 x^i}{dt^2}
    = \frac{v^i}{c}\,\Gamma^{0}_{\alpha\beta}\,\dot{x}^{\alpha}\dot{x}^{\beta}
      - \Gamma^{i}_{\alpha\beta}\,\dot{x}^{\alpha}\dot{x}^{\beta},

with

.. math::

    \dot{x}^{0}=c,\qquad \dot{x}^{i}=v^{i},

and Christoffel symbols

.. math::

    \Gamma^{\mu}_{\alpha\beta}
    =\frac{1}{2}g^{\mu\nu}\left(
      \partial_{\alpha}g_{\nu\beta}
      +\partial_{\beta}g_{\nu\alpha}
      -\partial_{\nu}g_{\alpha\beta}\right).

Here, :math:`x^i` are Cartesian coordinates, :math:`v^i` are Cartesian velocity components,
:math:`t` is coordinate time, :math:`c` is the speed of light, and :math:`g_{\mu\nu}` is the metric tensor.

The metric is read from ``bodies.space_time_properties.base_metric`` and this acceleration must be
assigned with an empty string as body exerting acceleration.

Returns
-------
AccelerationSettings
    Settings object for direct relativistic acceleration from metric.

     )doc" );

    m.def( "empirical",
           &tss::empiricalAcceleration,
           py::arg( "constant_acceleration" ) = Eigen::Vector3d::Zero( ),
           py::arg( "sine_acceleration" ) = Eigen::Vector3d::Zero( ),
           py::arg( "cosine_acceleration" ) = Eigen::Vector3d::Zero( ),
           R"doc(

 Creates settings for empirical acceleration.

 Creates settings for empirical accelerations. These are expressed in the
 RSW frame, for which the magnitude is determined empirically (typically during an orbit determination process).
 The acceleration components are defined according to Montenbruck and Gill (2000), with a total of 9 components:
 a constant, sine and cosine term (with true anomaly as argument) for each of the three independent directions of
 the RSW frame. The empirical acceleration is calculated as:

 .. math::

     \mathbf{a}=R^{I/RSW}\left(\mathbf{a}_{\text{const.}}+\mathbf{a}_{\sin}\sin\theta+\mathbf{a}_{\cos}\cos\theta \right)

 Here, :math:`R^{I/RSW}` is the rotation matrix from the RSW frame (of the body undergoing the acceleration w.r.t. the
 body exerting the acceleration), :math:`theta` is the true anomaly, and the three constituent acceleration vectors are
 the inputs provided in the above code block. The body 'exerting' the acceleration is considered to be the
 central body, w.r.t. which the true anomaly is calculated.


 Parameters
 ----------
 constant_acceleration : numpy.ndarray, default=numpy.array([0, 0, 0])
     Constant term, defined in the RSW frame.
 sine_acceleration : numpy.ndarray, default=numpy.array([0, 0, 0])
     Sine term (function of the true anomaly), defined in the RSW frame..
 cosine_acceleration : numpy.ndarray, default=numpy.array([0, 0, 0])
     Cosine term (function of the true anomaly), defined in the RSW frame..
 Returns
 -------
 EmpiricalAccelerationSettings
     Empirical acceleration settings object.





 Examples
 --------
 In this example, we define the empirical acceleration acting on the vehicle. The body that 'exerts' the acceleration
 is here used to determine the body w.r.t. which the true anomaly has o be calculated when determining the sine/cosine
 contributions. This central body must be endowed with a gravity field (so that it possesses a gravitational parameter
 for the Cartesian to Keplerian conversion)

 .. code-block:: python

    # Define the nine terms (constant, sine and cosine)
    constant_acceleration = ... # 3D numpy.ndarray vector
    sine_acceleration = ... # 3D numpy.ndarray vector
    cosine_acceleration = ... # 3D numpy.ndarray vector
    # Create acceleration dict
    acceleration_settings_on_vehicle = dict()
    # Add the acceleration to the dict
    acceleration_settings_on_vehicle["Sun"] = [propagation_setup.acceleration.empirical(
        constant_acceleration,
        sine_acceleration,
        cosine_acceleration)]


     )doc" );

    m.def( "rtg",
           &tss::rtgAcceleration,
           py::arg( "reference_thrust_vector" ),
           py::arg( "decay_scale_factor" ),
           py::arg( "reference_epoch" ),
           R"doc(

 Creates settings for acceleration from anisotropic RTG radiation.

 Creates settings for acceleration from anisotropic RTG radiation. The acceleration is introduced via a
 force vector in the body-fixed frame. The force vector is user-defined for a reference epoch. The force magnitude decays according
 to the user-defined decay scale factor, but its direction remains fixed in the body-fixed frame.

 The force enacted by the RTG emission is calculated as:

 .. math::

     \mathbf{F}=R^{I/BF}\left(\mathbf{F}_{\text{0}} \cdot e^{\left(-\beta \left(t-t_{\text{0}}\right) \right)} \right)

 Here, :math:`R^{I/BF}` is the rotation matrix from the body-fixed frame (of the body undergoing the acceleration),
 :math:`\mathbf{F}_{\text{0}}` is the body-fixed force vector at the reference epoch :math:`t_{\text{0}}` and
 :math:`\beta` is the decay scale factor (:math:`= \ln(2)/t_{1/2}`).


 Parameters
 ----------
 reference_thrust_vector : numpy.ndarray
     Force vector at the reference epoch, defined in the body-fixed frame.
 decay_scale_factor : float
     Scale factor of the exponential decay model.
 reference_epoch : float
     Reference epoch for exponential decay model.
 Returns
 -------
 RTGAccelerationSettings
     RTG acceleration settings object.

     )doc" );

    m.def( "gravitational_parameter_rate",
           &tss::gravitationalParameterRateAcceleration,
           py::arg( "relative_gravitational_parameter_rate" ),
           py::arg( "reference_epoch" ) = 0.0,
           R"doc(

 Creates settings for the acceleration due to a linear variation of the gravitational parameter of the exerting body.

 Creates settings for the point-mass acceleration due to the change since a reference epoch :math:`t_{0}` of the gravitational
 parameter :math:`\mu` of the exerting body (e.g. the solar mass loss), with a constant relative rate
 :math:`\rho=\dot{\mu}/\mu` :cite:p:`Genova2018`:

 .. math::

    \mathbf{a}=-\mu\rho\left(t-t_{0}\right)\frac{\mathbf{r}}{r^{3}}

 where :math:`\mathbf{r}` is the position of the accelerated body w.r.t. the exerting body, and :math:`\mu` is the gravitational
 parameter of the gravity field of the exerting body, which is its value at :math:`t_{0}`. The acceleration is to be used next to
 a point-mass (or Einstein-Infeld-Hoffmann) acceleration. Only the direct acceleration is implemented: the central body of the
 propagation must be the exerting body or an inertial origin.

 .. note::

    The time variation of :math:`\mu` is introduced in this acceleration **only**. The gravitational parameter of the gravity field
    of the exerting body remains constant at its value at :math:`t_{0}`, and that constant value is used by all other models, such
    as other accelerations (including the point-mass or Einstein-Infeld-Hoffmann acceleration next to this one), light-time
    corrections and the mass of the body.

 Parameters
 ----------
 relative_gravitational_parameter_rate : float
     Relative rate :math:`\rho=\dot{\mu}/\mu` of the gravitational parameter of the exerting body [1/s].
 reference_epoch : float, default = 0.0
     Epoch :math:`t_{0}` at which the gravitational parameter is that of the gravity field of the exerting body [s].
 Returns
 -------
 GravitationalParameterRateAccelerationSettings
     Acceleration settings object.

     )doc" );

    m.def( "marsden",
           &tss::marsdenAcceleration,
           py::arg( "a1" ),
           py::arg( "a2" ),
           py::arg( "a3" ),
           py::arg( "normalization_constant" ) = 0.1112620426,
           py::arg( "scale_distance" ) = 2.808,
           py::arg( "exponent_m" ) = 2.15,
           py::arg( "exponent_n" ) = 5.093,
           py::arg( "exponent_k" ) = 4.6142,
           py::arg( "time_offset" ) = 0.0,
           R"doc(
Create settings for the Marsden non-gravitational acceleration.

Creates settings for the non-gravitational acceleration model of :cite:t:`marsden1973`, extended with the time offset
:math:`\tau` between perihelion and peak activity of :cite:t:`yeomans1989`. The acceleration is defined in the RSW frame
of the body w.r.t. the central body (Sun) as

.. math::
   \mathbf{a}_{RSW}(t) = \begin{pmatrix} A_1 \\ A_2 \\ A_3 \end{pmatrix} g\left(r(t-\tau)\right), \qquad
   g(r) = \alpha \left(\frac{r}{r_0}\right)^{-m} \left(1 + \left(\frac{r}{r_0}\right)^{n}\right)^{-k}

with :math:`r` the heliocentric distance in au. The distance at :math:`t-\tau` is computed from the current
heliocentric position :math:`\mathbf{r}(t)` and velocity :math:`\mathbf{v}(t)` using a linear motion approximation:

.. math::
   r(t-\tau) = \left\| \mathbf{r}(t) - \tau\,\mathbf{v}(t) \right\|

The acceleration is rotated to the inertial frame using the RSW frame at time :math:`t`.

.. note::
   The linear motion approximation of :math:`r(t-\tau)` is only accurate for :math:`|\tau| \ll r/v`.
   :cite:t:`yeomans1989` evaluate :math:`g` at the true heliocentric distance at :math:`t-\tau`, so for larger
   time offsets (in particular close to perihelion) this model is not equivalent to theirs, and published time offsets
   (e.g. the DT values of JPL) will not reproduce the published accelerations.

.. note::
   The coefficients :math:`A_1, A_2, A_3` are given in m/s^2, whereas published values (e.g. by JPL) are typically
   given in au/d^2.

Parameters
----------
a1 : float
    Radial acceleration coefficient :math:`A_1` [m/s^2].
a2 : float
    Transverse acceleration coefficient :math:`A_2` [m/s^2].
a3 : float
    Normal acceleration coefficient :math:`A_3` [m/s^2].
normalization_constant : float, default=0.1112620426
    Normalization constant :math:`\alpha` of g(r).
scale_distance : float, default=2.808
    Scale distance :math:`r_0` of g(r) [au].
exponent_m : float, default=2.15
    Exponent :math:`m` of g(r).
exponent_n : float, default=5.093
    Exponent :math:`n` of g(r).
exponent_k : float, default=4.6142
    Exponent :math:`k` of g(r).
time_offset : float, default=0.0
    Time offset :math:`\tau` between perihelion and peak activity [s].

Returns
-------
MarsdenAccelerationSettings
    Settings object for the Marsden acceleration.

    )doc" );

    m.def( "yarkovsky",
           &tss::yarkovskyAcceleration,
           py::arg( "yarkovsky_parameter" ),
           R"doc(

 Creates settings for the Yarkovsky acceleration.

 Creates settings for the Yarkovsky acceleration, which is calculated based on :cite:p:`perez2022`. The acceleration is computed to
 lie fully in the tangential direction :math:`\hat{\mathbf{t}}` and is computed as:

 .. math::

    \mathbf{a}=A_{2}\left(\frac{r_{0}}{r_{S}}\right)^{2}\hat{\mathbf{t}}

 where :math:`A_{2}` is the Yarkovsky parameter, :math:`r_{0} = 1` AU and :math:`r_{S}` is the heliocentric distance in AU.


 Parameters
 ----------
 yarkovsky_parameter : float
     Value of the Yarkovsky parameter.
 Returns
 -------
 AccelerationSettings
     Acceleration settings object.






     )doc" );

    m.def( "custom_acceleration",
           py::overload_cast< std::function< Eigen::Vector3d( const double ) > >( &tss::customAccelerationSettings ),
           py::arg( "acceleration_function" ),
           R"doc(

 Creates settings for custom acceleration.

 Creates settings for a custom accelerations, this acceleration must be parameterized as a function of time,
 and expressed with an inertial orientation.

 NOTE: the ``acceleration_function`` is called with a ``NaN`` input at the start of each function evaluation of the full state derivative.
 This signals the start of a new evaluation and can be used to make custom models more efficient if multiple (related) custom functions are
 implemented in a single class `custom model user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/custom-models.html>`_.
 However, this does require that calling the ``acceleration_function`` with NaN input does not result in an exception.


 Parameters
 ----------
 acceleration_function : callable[[float], numpy.ndarray[numpy.float64[3, 1]]]
     Custom acceleration function with time as an independent variable, returning the acceleration in an inertial frame (*e.g.* with global frame orientation) as a function of time.
 Returns
 -------
 CustomAccelerationSettings
     Custom acceleration settings object.





 Examples
 --------
 In this example, we define a simple, standalone, custom acceleration (depending only on time),
 with the following (arbitrary, for the sake of example) mathematical definition:

  .. math::

     \mathbf{a}=\begin{pmatrix}C\\0\\0 \end{pmatrix}\sin\left(\frac{t-t_{0}}{T}\right)

 with :math:`C=10^{-8}`, :math:`t_{0}=0` and :math:`T=86400`.
 More complex custom acceleration functions can be created by, for instance, extracting the
 custom function from a user-defined class, which may in turn have other simulation objects
 (*e.g.* :class:`SystemOfBodies`) as members, allowing the custom acceleration to depend on
 the current simulation state/environment

 .. code-block:: python

    # Define custom function
    def custom_function( current_time ):
        period = 86400.0
        reference_time = 0.0
        phase = np.pi * ( current_time - reference_time ) / period
        return np.array([1.0E-8, 0.0, 0.0]) * np.sin(phase)

    acceleration_settings_on_vehicle["Vehicle"] = [propagation_setup.acceleration.custom_acceleration(
        custom_function)]


     )doc" );

    m.def( "direct_tidal_dissipation_acceleration",
           &tss::directTidalDissipationAcceleration,
           py::arg( "k2_love_number" ),
           py::arg( "time_lag" ),
           py::arg( "include_direct_radial_component" ) = true,
           py::arg( "use_tide_raised_on_planet" ) = true,
           py::arg( "explicit_libraional_tide_on_satellite" ) = false,
           R"doc(

Creates settings for tidal acceleration.

Creates settings for tidal accelerations. The effect of tides in a satellite system is applied directly as
an acceleration (as opposed to a modification of spherical harmonic coefficients).
The model is based on Lainey et al. (2007, 2012). It can compute the acceleration due to tides, and in
particular tidal dissipation, on a planetary satellite. The acceleration computed can account for either the
effect of tide raised on the satellite by the planet or on the planet by the satellite. The satellite is assumed
to be tidally locked to the planet.

The acceleration acts on the satellite :math:`S` (body undergoing the acceleration) and is exerted by the planet
:math:`P` (body exerting the acceleration). The explicit expressions for both tides are given by :cite:t:`lari2018`.
With :math:`\mathbf{r}=\mathbf{r}_{S}-\mathbf{r}_{P}` and :math:`\mathbf{v}=\mathbf{v}_{S}-\mathbf{v}_{P}` the position
and velocity of the satellite w.r.t. the planet, and :math:`r=||\mathbf{r}||`, the acceleration due to the tide raised
on the planet (``use_tide_raised_on_planet`` true) is:

.. math::
    \mathbf{a}=-3k_{2,P}\frac{\mu_{S}R_{P}^{5}}{r^{8}}\left(\mathbf{r}+\Delta t_{P}\left(2\frac{\mathbf{r}\cdot\mathbf{v}}{r^{2}}\mathbf{r}+\mathbf{r}\times\boldsymbol{\omega}_{P}+\mathbf{v}\right)\right)

The acceleration due to the tide raised on the satellite (``use_tide_raised_on_planet`` false) is:

.. math::
    \mathbf{a}=-3k_{2,S}\frac{\mu_{P}^{2}R_{S}^{5}}{\mu_{S}r^{8}}\left(\mathbf{r}+7\Delta t_{S}\frac{\mathbf{r}\cdot\mathbf{v}}{r^{2}}\mathbf{r}\right)

where the factor 7 accounts for both the radial and the librational tide of a satellite in synchronous rotation, with the
dissipation due to the librational tide being 4/3 times that of the radial tide (:cite:t:`lari2018`). If
``explicit_libraional_tide_on_satellite`` is true, this averaging is not used. Instead, the expression for the tide on the
planet is used, scaled to the tide raised on the satellite:

.. math::
    \mathbf{a}=-3k_{2,S}\frac{\mu_{P}^{2}R_{S}^{5}}{\mu_{S}r^{8}}\left(\mathbf{r}+\Delta t_{S}\left(2\frac{\mathbf{r}\cdot\mathbf{v}}{r^{2}}\mathbf{r}+\mathbf{r}\times\boldsymbol{\omega}_{P}+\mathbf{v}\right)\right)

Here, :math:`\mu` denotes a gravitational parameter, :math:`k_{2}`, :math:`R` and :math:`\Delta t` the Love number,
reference radius of the spherical harmonic gravity field and tidal time lag of the deformed body, and
:math:`\boldsymbol{\omega}_{P}` the angular velocity vector of the planet. The first term in brackets, :math:`\mathbf{r}`,
is independent of the time lag, and is omitted if ``include_direct_radial_component`` is false.

Parameters
----------
k2_love_number : float
    Value of the k2 Love number.
time_lag : float
    Value of the tidal time lag (in seconds).
include_direct_radial_component : bool, default=True
    It denotes whether the term independent of the time lag is to be computed.
use_tide_raised_on_planet : bool, default=True
    It denotes whether the tide raised on the planet is to be modelled (if true) or the tide raised on the satellite (if false).
explicit_libraional_tide_on_satellite : bool, default=False
    It denotes whether the tide raised on the satellite is computed with the expression for the tide on the planet, scaled to the tide on the satellite (if true), instead of the averaged expression with the factor 7 (if false). Cannot be set to true if ``use_tide_raised_on_planet`` is true.
Returns
-------
DirectTidalDissipationAccelerationSettings
    Direct tidal dissipation acceleration settings object.

Examples
--------
In this example, we define the tidal dissipation exerted by Jupiter on Io directly, instead of computing it
through the spherical harmonic gravity:

.. code-block:: python

    # Define parameters
    love_number = 0.1
    time_lag = 100.0
    # Add entry to acceleration settings dict
    acceleration_settings_on_io["Jupiter"] = [propagation_setup.acceleration.direct_tidal_dissipation_acceleration(
        love_number,
        time_lag,
        False,
        False)]


     )doc" );

    m.def( "direct_tidal_dissipation_acceleration",
           &tss::directTidalDissipationAccelerationFromInvQ,
           py::arg( "k2_love_number" ),
           py::arg( "inverse_tidal_quality_factor" ),
           py::arg( "tidal_period" ),
           py::arg( "include_direct_radial_component" ) = true,
           py::arg( "use_tide_raised_on_planet" ) = true,
           py::arg( "explicit_libraional_tide_on_satellite" ) = false,
           R"doc(

Creates settings for tidal acceleration.

Creates settings for tidal accelerations. The effect of tides in a satellite system is applied directly as
an acceleration (as opposed to a modification of spherical harmonic coefficients).
The model is based on Lainey et al. (2007, 2012). It can compute the acceleration due to tides, and in
particular tidal dissipation, on a planetary satellite. The acceleration computed can account for either the
effect of tide raised on the satellite by the planet or on the planet by the satellite. The satellite is assumed
to be tidally locked to the planet.

In this overload, the tidal time lag is not provided directly, but is computed from the inverse tidal quality factor
:math:`Q^{-1}` and the tidal period :math:`T` as :math:`\Delta t = T\arctan(Q^{-1})/(2\pi)` (:cite:t:`lari2018`).
The equations of the acceleration model are given in the documentation of the overload of this function that
takes ``time_lag`` as input.

Parameters
----------
k2_love_number : float
    Value of the k2 Love number.
inverse_tidal_quality_factor : float
    Value of the inverse of the tidal quality factor :math:`Q`.
tidal_period : float
    Tidal period (in seconds) used to compute the tidal time lag from the tidal quality factor.
include_direct_radial_component : bool, default=True
    It denotes whether the term independent of the time lag is to be computed.
use_tide_raised_on_planet : bool, default=True
    It denotes whether the tide raised on the planet is to be modelled (if true) or the tide raised on the satellite (if false).
explicit_libraional_tide_on_satellite : bool, default=False
    It denotes whether the tide raised on the satellite is computed with the expression for the tide on the planet, scaled to the tide on the satellite (if true), instead of the averaged expression with the factor 7 (if false). Only used if ``use_tide_raised_on_planet`` is false.
Returns
-------
DirectTidalDissipationAccelerationSettings
    Direct tidal dissipation acceleration settings object.

Examples
--------
In this example, we define the tidal dissipation exerted by Jupiter on Io directly, instead of computing it
through the spherical harmonic gravity:

.. code-block:: python

    # Define parameters
    love_number = 0.1
    inverse_tidal_quality_factor = 0.01
    tidal_period = 1.77 * 86400.0
    # Add entry to acceleration settings dict
    acceleration_settings_on_io["Jupiter"] = [propagation_setup.acceleration.direct_tidal_dissipation_acceleration(
        love_number,
        inverse_tidal_quality_factor,
        tidal_period,
        False,
        False)]


     )doc" );

    m.def( "quasi_impulsive_shots_acceleration",
           &tss::momentumWheelDesaturationAcceleration,
           py::arg( "thrust_mid_times" ),
           py::arg( "delta_v_values" ),
           py::arg( "total_maneuver_time" ),
           py::arg( "maneuver_rise_time" ),
           R"doc(

 Creates settings for incorporating quasi-impulsive shots into the acceleration.

 The acceleration model is purpose-built to represent short bursts of thrust, such as a momentum wheel desaturation.
 A typical use case is precise orbit determination, but the functionality can be used just as well in propagation
 (for instance to model an impulsive manuever in a continuous manner when going from preliminary modelling to
 full modelling).

 The thrust is modelled similarly to Fig. 3 of :cite:p:`alessi2012`, with the main difference
 being that a third-order polynomial to go from zero acceleration to the maximum acceleration level is employed.
 By using a 3rd-order polynomial and imposing continuity in the value and first derivative of the acceleration,
 defining the rise time (time it takes acceleration to go from 0 to its maximum level), the total time where
 there is non-zero thrust (total maneuver time), and the total :math:`\Delta V` exerted by a single maneuver,
 the acceleration profile is fully defined.

 Specifically, for each thrust arc :math:`i` centered at :math:`t_{i}`, with :math:`\Delta \mathbf{V}_{i}`, maneuver duration
 :math:`t_{M}` and maneuver rise time :math:`t_{R}` a maximum acceleration :math:`\mathbf{a}_{i}` is
 computed from

 .. math::
    \mathbf{a}_{i}=\Delta \mathbf{V}_{i}/(t_{M}+t_{R})

 such that the integrated thrust over the maneuver duration equals :math:`\Delta \mathbf{V}_{i}`.
 The acceleration is only non-zero at a time :math:`t` if there exists an :math:`i`, such

 .. math::
    t_{i}-t_{M}/2-t_{R}\le t \le t_{i}+t_{M}/2+t_{R}

 if we have furthermore :math:`t_{i}-t_{M}/2\le t \le t_{i}-t_{M}/2`, we have

 .. math::
    \mathbf{a}=\mathbf{a}_{i}

 for this acceleration (thrust is at its maximum for the shot)
 Otherwise, if the epoch is during the rise time (either at the beginning or end of the thrust interval), we have

 .. math::
    \mathbf{a}=T^{2}(3-2T)\mathbf{a}_{i}

 with :math:`T=\Delta t/t_{R}` (for which by definition :math:`0\le T\le 1), with :math:`\Delta t` the positive time interval length from the maneuver start
 :math:`t_{i}-t_{M}/2-t_{R}` (or end :math:`t_{i}+t_{M}/2+t_{R}`)

 Parameters
 ----------
 thrust_mid_times : list[float]
     Set of middle point in times :math:`t_{i}` in the maneuver denoting the epoch of each maneuver.
 delta_v_values : list[numpy.ndarray]
     Set of delta V values :math:`\Delta \mathbf{V}_{i}`, one for each maneuver.
total_maneuver_time : float
     Total duration of every maneuver :math:`t_{M}`.
maneuver_rise_time : float
     :math:`t_{R}` taken by the acceleration to go from zero to its maximum level.
 Returns
 -------
 MomentumWheelDesaturationAccelerationSettings
     Momentum wheel desaturation acceleration settings object.




 Examples
 --------
 In this example, we define an acceleration model to represent two quasi-impulsive shots, with a total duration of
 30 seconds, and a rise time of 5 seconds. The maneuvers are to be done at :math:`t=86400` and :math:`t=2*86400`.
 The first maneuver is exclusively in :math:`x`-direction, and the second one exclusively in :math:`y`-direction,
 with both maneuvers having a magnitude of 1 mm/s

 .. code-block:: python

    # Define the quasi-impulsive shot settings
    mid_times = [ 86400.0, 2.0 * 86400.0]
    delta_v_values = [ np.array([1.0E-3, 0.0, 0.0]), np.array([0.0, 1.0E-3, 0.0]) ]
    maneuver_duration = 30
    maneuver_duration = 5

    # Create acceleration dict
    acceleration_settings_on_spacecraft = dict()

    # Add quasi-impulsive acceleration exerted by Spacecraft itself (!)
    acceleration_settings_on_spacecraft["Spacecraft"] = [propagation_setup.acceleration.quasi_impulsive_shots_acceleration(
         mid_times,
         delta_v_values,
         maneuver_duration,
         maneuver_duration)]


     )doc" );

    m.def( "thrust_from_engines",
           &tss::thrustAcceleration,
           py::arg( "engine_names" ),
           R"doc(

 Creates settings for thrust acceleration using a list of engine models.

 Creates settings for thrust acceleration using a list of engine models. See the `user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/thrust_models.html>`__
 for more details on the definition of a thrust model in Tudat.


 Parameters
 ----------
 engine_names : List[str]
     List of engine names to use when computing thrust.
 Returns
 -------
 ThrustAccelerationSettings
     Thrust acceleration settings object.






     )doc" );

    m.def( "thrust_from_engine",
           &tss::thrustAccelerationFromSingleEngine,
           py::arg( "engine_name" ),
           R"doc(

 Creates settings for thrust acceleration using a single engine models.

 Creates settings for thrust acceleration using a single engine models. See the `user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/thrust_models.html>`__
 for more details on the definition of a thrust model in Tudat.


 Parameters
 ----------
 engine_name : str
     Name of engine to use when computing thrust.
 Returns
 -------
 ThrustAccelerationSettings
     Thrust acceleration settings object.






     )doc" );

    m.def( "thrust_from_all_engines",
           &tss::thrustAccelerationFromAllEngines,
           R"doc(

 Creates settings for thrust acceleration using a single engine models.

 Creates settings for thrust acceleration by combining thrust from all engines defined in the body. See the `user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/propagation_setup/translational/thrust_models.html>`__
 for more details on the definition of a thrust model in Tudat.

 Returns
 -------
 ThrustAccelerationSettings
     Thrust acceleration settings object.






     )doc" );
}

}  // namespace acceleration
}  // namespace propagation_setup
}  // namespace dynamics
}  // namespace tudatpy
