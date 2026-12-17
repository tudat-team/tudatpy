/*    Copyright (c) 2010-2019, Delft University of Technology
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
#include "expose_ephemeris.h"
#include "tudat/simulation/environment_setup/createEphemeris.h"
#include "tudat/simulation/environment_setup/createSp3Ephemeris.h"

#include <tudat/astro/ephemerides/tleEphemeris.h>
#include <tudat/astro/reference_frames/referenceFrameTransformations.h>
#include <tudat/io/readSp3File.h>

#include "scalarTypes.h"

// #include <pybind11/chrono.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
// #include <pybind11/native_enum.h>
// #include <pybind11/numpy.h>
#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace tss = tudat::simulation_setup;
namespace te = tudat::ephemerides;
namespace ti = tudat::interpolators;

namespace tudat
{
namespace simulation_setup
{

}  // namespace simulation_setup
}  // namespace tudat

namespace tudatpy
{
namespace dynamics
{
namespace environment_setup
{
namespace ephemeris
{

void expose_ephemeris_types( py::module& m )
{
    py::class_< te::Tle, std::shared_ptr< te::Tle > >( m, "Tle", R"doc(

 Tle object containing the SGP/SDP model parameters as derived from the element set.

 .. note::

        This class is typically used together with the :func:`~tudatpy.dynamics.environment_setup.ephemeris.sgp4` function (or the :class:`~tudatpy.dynamics.environment.TleEphemeris` class), which use the TLE data to compute the state of a satellite at a given epoch.

 )doc" )
            .def( py::init<  // ctor 1
                          const std::string& >( ),
                  py::arg( "lines" ),
                  R"doc(

                Initialize TLE object from a single string containing the TLE data, delimited by a newline character.

                :type: str
                )doc" )
            .def( py::init<  // ctor 2
                          const std::string&,
                          const std::string& >( ),
                  py::arg( "line_1" ),
                  py::arg( "line_2" ),
                  R"doc(

                Initialize TLE object from separate strings for the first and second lines of the TLE.

                :type: str
                )doc" )
            .def( py::init<  // ctor 3
                          const double,
                          const double,
                          const double,
                          const double,
                          const double,
                          const double,
                          const double,
                          const double >( ),
                  py::arg( "reference_epoch" ),
                  py::arg( "b_star" ),
                  py::arg( "inclination" ),
                  py::arg( "right_ascension" ),
                  py::arg( "eccentricity" ),
                  py::arg( "argument_of_perigee" ),
                  py::arg( "mean_anomaly" ),
                  py::arg( "mean_motion" ),
                  R"doc(

                Initialize TLE object directly from SGP4 mean elements, for instance as provided by an Orbit Mean-Elements Message (OMM), for which no two-line representation is available.

                Parameters
                ----------
                reference_epoch : float
                    Reference epoch of the element set, in TDB seconds since J2000.
                b_star : float
                    B* drag coefficient, in inverse Earth radii.
                inclination : float
                    Inclination, in radians.
                right_ascension : float
                    Right ascension of the ascending node, in radians.
                eccentricity : float
                    Eccentricity.
                argument_of_perigee : float
                    Argument of perigee, in radians.
                mean_anomaly : float
                    Mean anomaly at the reference epoch, in radians.
                mean_motion : float
                    Mean motion, in radians per minute.
                )doc" )
            .def_property_readonly( "reference_epoch",
                                    &te::Tle::getEpoch,
                                    R"doc(

                **read-only**

                Reference epoch of the TLE element set in TDB seconds since J2000.

                :type: float
                )doc" )

            .def_property_readonly( "b_star",
                                    &te::Tle::getBStar,
                                    R"doc(

                **read-only**

                B*  coefficient used by the SGP4 propagator, as provided by the TLE.

                :type: float
                )doc" )

            .def_property_readonly( "inclination",
                                    &te::Tle::getInclination,
                                    R"doc(

                **read-only**

                Orbital inclination as provided by the TLE, in radians.

                :type: float
                )doc" )

            .def_property_readonly( "right_ascension",
                                    &te::Tle::getRightAscension,
                                    R"doc(

                **read-only**

                Right ascension of the ascending node of the orbit as provided by the TLE, in radians.

                :type: float
                )doc" )

            .def_property_readonly( "eccentricity",
                                    &te::Tle::getEccentricity,
                                    R"doc(

                **read-only**

                Orbital eccentricity as provided by the TLE.

                :type: float
                )doc" )

            .def_property_readonly( "argument_of_perigee",
                                    &te::Tle::getArgOfPerigee,
                                    R"doc(

                **read-only**

                Argument of perigee of the orbit as provided by the TLE, in radians.

                :type: float
                )doc" )

            .def_property_readonly( "mean_anomaly",
                                    &te::Tle::getMeanAnomaly,
                                    R"doc(

                **read-only**

                Mean anomaly of the orbit at the TLE epoch as provided by the TLE, in radians.

                :type: float
                )doc" )

            .def_property_readonly( "mean_motion",
                                    &te::Tle::getMeanMotion,
                                    R"doc(

                **read-only**

                Mean motion of the orbit in radians per minute, in radians per minute.

                :type: float
                )doc" )

            .def_property_readonly( "norad_catalog_number",
                                    &te::Tle::getNoradCatalogNumber,
                                    R"doc(

                **read-only**

                NORAD catalog number identifying the space object.

                :type: int
                )doc" )

            .def_property_readonly( "classification",
                                    &te::Tle::getClassification,
                                    R"doc(

                **read-only**

                Security classification of the TLE (e.g. ``'U'`` for unclassified).

                :type: str
                )doc" )

            .def_property_readonly( "international_designator_launch_year",
                                    &te::Tle::getInternationalDesignatorLaunchYear,
                                    R"doc(

                **read-only**

                International designator (COSPAR ID) launch year of the space object, as provided by the TLE.

                :type: int
                )doc" )

            .def_property_readonly( "international_designator_launch_number",
                                    &te::Tle::getInternationalDesignatorLaunchNumber,
                                    R"doc(

                **read-only**

                International designator (COSPAR ID) launch number of the space object, as provided by the TLE.

                :type: int
                )doc" )

            .def_property_readonly( "international_designator_piece",
                                    &te::Tle::getInternationalDesignatorPiece,
                                    R"doc(

                **read-only**

                International designator (COSPAR ID) launch piece of the space object, as provided by the TLE.

                :type: str
                )doc" )

            .def_property_readonly( "element_set_number",
                                    &te::Tle::getElementSetNumber,
                                    R"doc(

                **read-only**

                Element set number of the TLE, indicating successive updates.

                :type: int
                )doc" )

            .def_property_readonly( "revolution_number_at_epoch",
                                    &te::Tle::getRevolutionNumberAtEpoch,
                                    R"doc(

                **read-only**

                Revolution number of the orbit at the TLE epoch.

                :type: int
                )doc" )

            .def_property_readonly( "mean_motion_first_derivative",
                                    &te::Tle::getMeanMotionFirstDerivative,
                                    R"doc(

                **read-only**

                First time derivative of the mean motion as given in the TLE, in radians per minute^2.

                :type: float
                )doc" )

            .def_property_readonly( "mean_motion_second_derivative",
                                    &te::Tle::getMeanMotionSecondDerivative,
                                    R"doc(

                **read-only**

                Second time derivative of the mean motion as given in the TLE, in radians per minute^3.

                :type: float
                )doc" )

            .def_property_readonly( "ephemeris_type",
                                    &te::Tle::getEphemerisType,
                                    R"doc(

                **read-only**

                Ephemeris type indicator used by the TLE (typically zero for SGP4).

                :type: int
                )doc" )

            .def_property_readonly( "raw_line_1",
                                    &te::Tle::getRawLine1,
                                    R"doc(

                **read-only**

                Raw first line of the two-line element set.

                :type: str
                )doc" )

            .def_property_readonly( "raw_line_2",
                                    &te::Tle::getRawLine2,
                                    R"doc(

                **read-only**

                Raw second line of the two-line element set.

                :type: str
                )doc" )

            .def( "epoch", &te::Tle::getEpoch, R"doc(

         Retrieve the epoch of the two-line element set.

         Returns
         -------
         float
             Epoch in seconds since J2000 (TDB).

      )doc" )
            .def( "get_b_star", &te::Tle::getBStar, R"doc(

         Retrieve the B-star drag term of the two-line element set.

         Returns
         -------
         float
             B-star drag term used by SGP4, in inverse Earth radii.

      )doc" )
            .def( "get_epoch", &te::Tle::getEpoch, R"doc(

         Retrieve the epoch of the two-line element set.

         Returns
         -------
         float
             Epoch in seconds since J2000 (TDB).

      )doc" )
            .def( "get_inclination", &te::Tle::getInclination, R"doc(

         Retrieve the orbital inclination of the two-line element set.

         Returns
         -------
         float
             Inclination, in rad.

      )doc" )
            .def( "get_right_ascension", &te::Tle::getRightAscension, R"doc(

         Retrieve the right ascension of the ascending node of the two-line element set.

         Returns
         -------
         float
             Right ascension of the ascending node, in rad.

      )doc" )
            .def( "get_eccentricity", &te::Tle::getEccentricity, R"doc(

         Retrieve the eccentricity of the two-line element set.

         Returns
         -------
         float
             Orbital eccentricity.

      )doc" )
            .def( "get_arg_of_perigee", &te::Tle::getArgOfPerigee, R"doc(

         Retrieve the argument of perigee of the two-line element set.

         Returns
         -------
         float
             Argument of perigee, in rad.

      )doc" )
            .def( "get_mean_anomaly", &te::Tle::getMeanAnomaly, R"doc(

         Retrieve the mean anomaly at the epoch of the two-line element set.

         Returns
         -------
         float
             Mean anomaly, in rad.

      )doc" )
            .def( "get_mean_motion", &te::Tle::getMeanMotion, R"doc(

         Retrieve the mean motion of the two-line element set.

         Returns
         -------
         float
             Mean motion, in rad/min, as used by SGP4.

      )doc" );
}

//! Expose ephemeris settings factories, including environment-level SP3 ephemeris creation.
void expose_ephemeris_setup( py::module& m )
{
    py::module_::import( "tudatpy.kernel.dynamics.environment" ).attr( "Ephemeris" );

    // Types of ephemerides
    py::enum_< tss::EphemerisType >( m, "EphemerisType", R"doc(
        List of ephemeris objects available in simulations.

        An ephemeris model not defined by this enumeration cannot be used for automatic model setup
    )doc" )
            .value( "approximate_planet_positions", tss::EphemerisType::approximate_planet_positions )
            .value( "direct_spice_ephemeris", tss::EphemerisType::direct_spice_ephemeris )
            .value( "tabulated_ephemeris", tss::EphemerisType::tabulated_ephemeris )
            .value( "auto_generated_tabulated_ephemeris", tss::EphemerisType::auto_generated_tabulated_ephemeris )
            .value( "interpolated_spice", tss::EphemerisType::interpolated_spice )
            .value( "constant_ephemeris", tss::EphemerisType::constant_ephemeris )
            .value( "kepler_ephemeris", tss::EphemerisType::kepler_ephemeris )
            .value( "custom_ephemeris", tss::EphemerisType::custom_ephemeris )
            .value( "direct_tle_ephemeris", tss::EphemerisType::direct_tle_ephemeris )
            .value( "interpolated_tle_ephemeris", tss::EphemerisType::interpolated_tle_ephemeris )
            .value( "scaled_ephemeris", tss::EphemerisType::scaled_ephemeris );

    /////////////////////////////////////////////////////////////////////////////
    // createEphemeris.h (complete, unverified)
    /////////////////////////////////////////////////////////////////////////////
    py::class_< tss::EphemerisSettings, std::shared_ptr< tss::EphemerisSettings > >( m,
                                                                                     "EphemerisSettings",
                                                                                     R"doc(

         Base class for providing settings for ephemeris model.

         Functional (base) class for settings of ephemeris models that require no information in addition to their type (and frame origin and orientation).
         Ephemeris model classes requiring additional information must be created using an object derived from this class.





      )doc" )
            //            .def(py::init<const tss::EphemerisType,
            //                 const std::string &,
            //                 const std::string &>(),
            //                 py::arg("ephemeris_type"),
            //                 py::arg("frame_origin") = "SSB",
            //                 py::arg("frame_orientation") =
            //                 "ECLIPJ2000")
            .def_property( "frame_origin",
                           &tss::EphemerisSettings::getFrameOrigin,
                           &tss::EphemerisSettings::resetFrameOrigin,
                           R"doc(

         Origin of frame in which ephemeris data is to be defined.

         :type: str
      )doc" )
            .def_property( "frame_orientation",
                           &tss::EphemerisSettings::getFrameOrientation,
                           &tss::EphemerisSettings::resetFrameOrientation,
                           R"doc(

         Orientation of frame in which ephemeris data is to be defined.

         :type: str
      )doc" )
            .def_property( "make_multi_arc_ephemeris",
                           &tss::EphemerisSettings::getMakeMultiArcEphemeris,
                           &tss::EphemerisSettings::resetMakeMultiArcEphemeris,
                           R"doc(

         Boolean denoting whether the ephemeris that is to be created is a multi-arc ephemeris. If this is set to ``true`` (default is ``false``),
         the ephemeris settings object will be processed as though it were a :func:`~multi_arc_ephemeris` object initialized with a single arc
         (with that single arc defined using this object). This is required when doing a multi-arc propagation/estimation (:func:`~tudatpy.dynamics.propagation_setup.propagator.multi_arc`)
         in which the ephemeris of this body is to be reset.

         :type: bool
      )doc" )
            .def_property_readonly( "ephemeris_type",
                                    &tss::EphemerisSettings::getEphemerisType,
                                    R"doc(

         **read-only**

         Type of ephemeris that is to be created.

         :type: EphemerisType
      )doc" );

    py::class_< tss::DirectTleEphemerisSettings, std::shared_ptr< tss::DirectTleEphemerisSettings >, tss::EphemerisSettings >(
            m, "DirectTleEphemerisSettings", R"doc(

         Class for defining settings of an ephemeris linked directly to TLE data.

         `EphemerisSettings` derived class for ephemeris which are directly linked to TLE data.
         This is typically created through the :func:`~tudatpy.dynamics.environment_setup.ephemeris.sgp4` function, which creates TLE ephemeris settings objects from TLE data.

         )doc" )
            .def_property_readonly( "tle", &tss::DirectTleEphemerisSettings::getTle, R"doc(

            **read-only**

            TLE object containing the TLE data from which the ephemeris is to be created.

            :type: Tle

                )doc" );

    py::class_< tss::DirectSpiceEphemerisSettings, std::shared_ptr< tss::DirectSpiceEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "DirectSpiceEphemerisSettings",
            R"doc(

         Class for defining settings of an ephemeris linked directly to Spice.

         `EphemerisSettings` derived class for ephemeris which are directly linked to Spice.




      )doc" )
            //           .def(py::init<const std::string, const
            //           std::string, const bool,
            //                const bool, const bool, const
            //                tss::EphemerisType>(),
            //                py::arg("frame_origin") = "SSB",
            //                py::arg("frame_orientation") =
            //                "ECLIPJ2000",
            //                py::arg("correct_for_stellar_aberration")
            //                = false,
            //                py::arg("correct_for_light_time_aberration")
            //                = false,
            //                py::arg("converge_light_time_aberration")
            //                = false, py::arg("ephemeris_type") =
            //                tss::direct_spice_ephemeris)
            .def_property_readonly( "correct_for_stellar_aberration",
                                    &tss::DirectSpiceEphemerisSettings::getCorrectForStellarAberration,
                                    R"doc(

         **read-only**

         Boolean defining whether to correct for stellar aberrations in retrieved values (of observed state).

         :type: bool
      )doc" )
            .def_property_readonly( "correct_for_light_time_aberration",
                                    &tss::DirectSpiceEphemerisSettings::getCorrectForLightTimeAberration,
                                    R"doc(

         **read-only**

         Boolean defining whether to correct for light time in retrieved values (of observed state).

         :type: bool
      )doc" )
            .def_property_readonly( "converge_light_time_aberration",
                                    // TODO : Fix getConvergeLighTimeAberration typo in
                                    // Tudat.
                                    &tss::DirectSpiceEphemerisSettings::getConvergeLighTimeAberration,
                                    R"doc(

         **read-only**

         Boolean defining whether to use single iteration or max. 3 iterations for calculating light time correction.

         :type: bool
      )doc" );

    py::class_< tss::InterpolatedSpiceEphemerisSettings,
                std::shared_ptr< tss::InterpolatedSpiceEphemerisSettings >,
                tss::DirectSpiceEphemerisSettings >( m,
                                                     "InterpolatedSpiceEphemerisSettings",
                                                     R"doc(

         Class for defining settings of an ephemeris interpolated from Spice data.

         `DirectSpiceEphemerisSettings` derived class for setting ephemerides to be created from interpolated Spice ephemeris data.




      )doc" )
            //            .def(py::init<
            //                 double, double, double, std::string,
            //                 std::string,
            //                 std::shared_ptr<tudat::interpolators::InterpolatorSettings>>(),
            //                 py::arg("initial_time"),
            //                 py::arg("final_time"),
            //                 py::arg("time_step"),
            //                 py::arg("frame_origin") = "SSB",
            //                 py::arg("frame_orientation") =
            //                 "ECLIPJ2000",
            //                 py::arg("interpolator_settings") =
            //                 std::make_shared<
            //            tudat::interpolators::LagrangeInterpolatorSettings>(6))
            .def_property_readonly( "initial_time",
                                    &tss::InterpolatedSpiceEphemerisSettings::getInitialTime,
                                    R"doc(

         **read-only**

         Initial time from which interpolated data from Spice should be created.

         :type: float
      )doc" )
            .def_property_readonly( "final_time",
                                    &tss::InterpolatedSpiceEphemerisSettings::getFinalTime,
                                    R"doc(

         **read-only**

         Final time from which interpolated data from Spice should be created.

         :type: float
      )doc" )
            .def_property_readonly( "time_step",
                                    &tss::InterpolatedSpiceEphemerisSettings::getTimeStep,
                                    R"doc(

         **read-only**

         Time step setting to be used for the state interpolation.

         :type: float
      )doc" );

    py::class_< tss::ApproximateJplEphemerisSettings, std::shared_ptr< tss::ApproximateJplEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "ApproximateJplEphemerisSettings",
            R"doc(

         Class for creating settings of approximate ephemeris for major planets.

         `EphemerisSettings` derived class for approximate ephemeris for major planets as implemented in ApproximateJplEphemerisSettings class and derived class (described in `this document <https://ssd.jpl.nasa.gov/planets/approx_pos.html>`_).




      )doc" )
            .def_property_readonly( "body_name", &tss::ApproximateJplEphemerisSettings::getBodyName, R"doc(

         **read-only**

         Name of the body for which the approximate planetary ephemeris is defined.

         :type: str

      )doc" );

    py::class_< tss::ScaledEphemerisSettings, std::shared_ptr< tss::ScaledEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "ScaledEphemerisSettings",
            R"doc(

         Class for defining settings from scaling existing ephemeris settings.

         `EphemerisSettings` derived class for a new ephemeris created from scaling an existing ephemeris settings object. It allows the user to apply a scaling factor to the resulting Cartesian states (for instance for an uncertainty analysis).




      )doc" );

    py::class_< tss::ConstantEphemerisSettings, std::shared_ptr< tss::ConstantEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "ConstantEphemerisSettings",
            R"doc(

         Class for defining settings of constant ephemerides.

         `EphemerisSettings` derived class for ephemerides producing a constant (time-independent) state.




      )doc" );
    //            .def(py::init<const Eigen::Vector6d &,
    //                 const std::string &,
    //                 const std::string &>(),
    //                 py::arg("constant_state"),
    //                 py::arg("frame_origin") = "SSB",
    //                 py::arg("frame_orientation") =
    //                 "ECLIPJ2000");

    py::class_< tss::CustomEphemerisSettings, std::shared_ptr< tss::CustomEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "CustomEphemerisSettings",
            R"doc(

         Class for defining settings of a custom ephemeris.

         `EphemerisSettings` derived class for ephemerides which represent an ideal Kepler orbit.




      )doc" )
            //           .def(py::init<const
            //           std::function<Eigen::Vector6d(const
            //           double)>,
            //                const std::string &,
            //                const std::string &>(),
            //                py::arg("custom_state_function"),
            //                py::arg("frame_origin") = "SSB",
            //                py::arg("frame_orientation") =
            //                "ECLIPJ2000")
            .def_property_readonly( "get_custom_state_function",
                                    &tss::CustomEphemerisSettings::getCustomStateFunction,
                                    R"doc(

         **read-only**

         User-defined function returning the Cartesian state (position in m and velocity in m/s) at the requested time in seconds since J2000.

         :type: Callable[[float], numpy.ndarray[numpy.float64[6, 1]]]

      )doc" );

    py::class_< tss::KeplerEphemerisSettings, std::shared_ptr< tss::KeplerEphemerisSettings >, tss::EphemerisSettings >(
            m, "KeplerEphemerisSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.environment_setup.ephemeris.keplerian`,
         :func:`~tudatpy.dynamics.environment_setup.ephemeris.keplerian_from_spice`.

      )doc" )
            //            .def(py::init<const Eigen::Vector6d &,
            //            const double, const double,
            //                 const std::string &, const
            //                 std::string &, const double, const
            //                 double>(),
            //                 py::arg("initial_state_in_keplerian_elements"),
            //                 py::arg("epoch_of_initial_state"),
            //                 py::arg("central_body_gravitational_parameter"),
            //                 py::arg("frame_origin") = "SSB",
            //                 py::arg("frame_orientation") =
            //                 "ECLIPJ2000",
            //                 py::arg("root_finder_absolute_tolerance")
            //                 =
            //            200.0 *
            //            std::numeric_limits<double>::epsilon(),
            //                 py::arg("root_finder_maximum_number_of_iterations")
            //                 = 1000.0)
            .def_property_readonly( "initial_state_in_keplerian_elements",
                                    &tss::KeplerEphemerisSettings::getInitialStateInKeplerianElements,
                                    R"doc(

         **read-only**

         Initial Keplerian state, with entries semi-major axis, eccentricity, inclination, argument of periapsis, longitude of ascending node and true anomaly. The semi-major axis is in m and the angles are in rad.

         :type: numpy.ndarray[numpy.float64[6, 1]]

      )doc" )
            .def_property_readonly( "epoch_of_initial_state", &tss::KeplerEphemerisSettings::getEpochOfInitialState, R"doc(

         **read-only**

         Epoch of the initial Keplerian state, in seconds since J2000.

         :type: float

      )doc" )
            .def_property_readonly( "central_body_gravitational_parameter",
                                    &tss::KeplerEphemerisSettings::getCentralBodyGravitationalParameter,
                                    R"doc(

         **read-only**

         Gravitational parameter used for the two-body motion, in m^3/s^2.

         :type: float

      )doc" )
            .def_property_readonly( "root_finder_absolute_tolerance",
                                    &tss::KeplerEphemerisSettings::getRootFinderAbsoluteTolerance,
                                    R"doc(

         **read-only**

         Absolute convergence tolerance used when solving Kepler's equation for the eccentric anomaly.

         :type: float

      )doc" )
            .def_property_readonly( "root_finder_maximum_number_of_iterations",
                                    &tss::KeplerEphemerisSettings::getRootFinderMaximumNumberOfIterations,
                                    R"doc(

         **read-only**

         Maximum number of iterations used when solving Kepler's equation.

         :type: float

      )doc" );

    py::class_< tss::TabulatedEphemerisSettings, std::shared_ptr< tss::TabulatedEphemerisSettings >, tss::EphemerisSettings >(
            m,
            "TabulatedEphemerisSettings",
            R"doc(

         Class for defining settings of ephemeris to be created from tabulated data.

         `EphemerisSettings` derived class for ephemeris created from tabulated data. The provided data is interpolated into ephemerides.




      )doc" )
            //            .def(py::init<const std::map<double,
            //            Eigen::Vector6d> &, std::string,
            //                 std::string>())
            .def_property_readonly( "body_state_history",
                                    &tss::TabulatedEphemerisSettings::getBodyStateHistory,
                                    R"doc(

         **read-only**

         Dictionary of the discrete state history data from which ephemeris is to be created.

         :type: Dict[[float], numpy.ndarray[numpy.float64[6, 1]]]
      )doc" );

    m.def( "create_ephemeris",
           &tss::createBodyEphemeris< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "ephemeris_settings" ),
           py::arg( "body_name" ),
           R"doc(

         Function for creating an ephemeris model from ephemeris settings.

         Function for creating a :class:`~tudatpy.dynamics.environment.Ephemeris` object from the provided settings.
         The resulting ephemeris can be used to query Cartesian states without adding the body to a system of bodies.

         Parameters
         ----------
         ephemeris_settings : EphemerisSettings
             Settings defining the ephemeris model to create.
         body_name : str
             Name of the body for which the ephemeris is created. For models that retrieve external ephemeris data,
             this name is used when no alternative body name is specified in the settings.

         Returns
         -------
         tudatpy.dynamics.environment.Ephemeris
             Ephemeris object created from the specified settings.

      )doc" );

    m.def( "keplerian",
           &tss::keplerEphemerisSettings,
           py::arg( "initial_keplerian_state" ),
           py::arg( "initial_state_epoch" ),
           py::arg( "central_body_gravitational_parameter" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           py::arg( "root_finder_absolute_tolerance" ) = 200.0 * std::numeric_limits< double >::epsilon( ),
           py::arg( "root_finder_maximum_iterations" ) = 1000.0,
           R"doc(

 Function for creating Keplerian ephemeris model settings.

 Function for settings object, defining ephemeris model which represents an ideal Kepler orbit from the given Kepler elements.
 These are taken as the elements at the ``initial_state_epoch`` and propagated to any other time using the provided ``central_body_gravitational_parameter``.
 See `Element Types <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/available_state_definitions_conversions.html#element-types>`_ and the :ref:`astro` module for more details on orbital elements in tudat.


 Parameters
 ----------
 initial_state_in_keplerian_elements : numpy.ndarray[numpy.float64[6, 1]]
     Kepler elements at epoch given by ``initial_state_epoch``.

 initial_state_epoch : float
     Epoch at which ``initial_state_in_keplerian_elements`` represents the Keplerian state, in seconds since J2000 TDB.

 central_body_gravitational_parameter : float
     Effective gravitational parameter of the central body that is used in the computations. Note that when
     the Keplerian orbit is to represent the relative state of two massive bodies, with one of these bodies as the origin
     this values should be the *sum* of the two bodies' gravitational parameters

 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 root_finder_absolute_tolerance : float
     Convergence tolerance on iterative conversion from mean to eccentric anomaly;
     applies every time a cartesian state is requested from the kepler ephemeris, such as during propagation.

 root_finder_maximum_number_of_iterations : float
     Maximum iteration on iterative conversion from mean to eccentric anomaly;
     applies every time a cartesian state is requested from the kepler ephemeris, such as during propagation.

 Returns
 -------
 KeplerEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.KeplerEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for a simple, barycentric (SSB) Kepler orbit of Jupiter:

 .. code-block:: python

   # Define the computation of the Kepler orbit ephemeris
   initial_state_in_keplerian_elements = [100e9, 0.7, 1.0, 2.0, 2.0, 2.0]
   initial_state_epoch = Time(12345)
   central_body_gravitational_parameter = 1.3284e20 # (sum of Sun and Jupiter)
   # Define the ephemeris frame
   frame_origin = "SSB"
   frame_orientation = "J2000"
   # Create ephemeris settings and add to body settings of "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.keplerian(
       initial_state_in_keplerian_elements,
       initial_state_epoch,
       central_body_gravitational_parameter,
       frame_origin, frame_orientation )


     )doc" );

    m.def( "keplerian_from_spice",
           &tss::keplerEphemerisFromSpiceSettings,
           py::arg( "body" ),
           py::arg( "initial_state_epoch" ),
           py::arg( "central_body_gravitational_parameter" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           py::arg( "root_finder_absolute_tolerance" ) = 200.0 * std::numeric_limits< double >::epsilon( ),
           py::arg( "root_finder_maximum_iterations" ) = 1000.0,
           R"doc(

 Function for creating Keplerian ephemeris model settings with initial state from Spice.

 Function for settings object, defining ephemeris model which represents an ideal Kepler orbit from an initial state from Spice.
 The Kepler elements inferred from the initial state are propagated to any other time using the provided ``central_body_gravitational_parameter``.
 See `Element Types <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/available_state_definitions_conversions.html#element-types>`_ and the :ref:`astro` module for more details on orbital elements in tudat.


 Parameters
 ----------
 body : str
     Name of body for which to create ephemeris settings and infer initial state from Spice.
 initial_state_epoch : float
     Epoch at which the initial state is defined, in seconds since J2000 TDB.

 central_body_gravitational_parameter : float
     Gravitational parameter of the central body that is used in the computations.
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 root_finder_absolute_tolerance : float
     Convergence tolerance on iterative conversion from mean to eccentric anomaly;
     applies every time a cartesian state is requested from the kepler ephemeris, such as during propagation.

 root_finder_maximum_number_of_iterations : float
     Maximum iteration on iterative conversion from mean to eccentric anomaly;
     applies every time a cartesian state is requested from the kepler ephemeris, such as during propagation.

 Returns
 -------
 KeplerEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.KeplerEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for a simple, barycentric (SSB) Kepler orbit of Jupiter.
 The initial keplerian state is extracted from Spice as the state of ``body_name`` w.r.t. ``frame_origin``

 .. code-block:: python

   # Define the parameters for retrieval of the initial Kepler orbit elements from spice
   body_name = "Jupiter"
   initial_state_epoch = Time(12345)
   central_body_gravitational_parameter = 1.3284e20 # (sum of Sun and Jupiter)
   # Define the ephemeris frame
   frame_origin = "SSB"
   frame_orientation = 'J2000'
   # Make ephemeris the settings and add to body settings of "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.keplerian_from_spice(
       body_name,
       initial_state_epoch,
       central_body_gravitational_parameter,
       frame_origin,
       frame_orientation )


 Additionally, as is the case for the :func:`~tudatpy.dynamics.environment_setup.ephemeris.direct_spice`, :func:`~tudatpy.dynamics.environment_setup.ephemeris.approximate_jpl_model` and :func:`~tudatpy.dynamics.environment_setup.ephemeris.interpolated_spice` functions, the ephemeris model from Spice can be retrieved for some body and assigned to a custom body.


     )doc" );

    m.def( "approximate_jpl_model",
           py::overload_cast< const std::string >( &tss::approximateJplEphemerisSettings ),
           py::arg( "body_name" ),
           R"doc(

 Function for creating approximate ephemeris model settings for major planets.

 Function for settings object, defining approximate ephemeris model for major planets.
 In this highly simplified ephemeris model, Keplerian elements of the major solar system bodies are modelled as linear functions of time and several sinusoidal variations (described in `this document <https://ssd.jpl.nasa.gov/planets/approx_pos.html>`_).
 Note that this option is only available for solar system planets. For the case of the Earth the approximate ephemeris of the Earth-Moon barycenter is returned.


 Parameters
 ----------
 body_name : str
     String that is attempted to be matched to an identifier for the body that the ephemeris is to be created for.
 Returns
 -------
 ApproximateJplEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.ApproximateJplEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for Jupiter using JPL's approximate planet position model:

 .. code-block:: python

    # create ephemeris settings and add to body settings of body "Jupiter"
    body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.approximate_jpl_model( "Jupiter" )


 Alternatively, we can assign the ApproximateJplEphemerisSettings of Jupiter (or any other body for which an approximate JPL ephemeris is available) to any custom body:

 .. code-block:: python

    # create ephemeris settings (normally used for Jupiter) and add to body settings of body "CustomBody"
    body_settings.get( "CustomBody" ).ephemeris_settings = environment_setup.ephemeris.approximate_jpl_model( "Jupiter" )

                                ephemerides::ApproximatePlanetPositionsBase::jupiter, false );


     )doc" );

    m.def( "direct_spice",
           py::overload_cast< const std::string, const std::string, const std::string >( &tss::directSpiceEphemerisSettings ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           py::arg( "body_name_to_use" ) = "",
           R"doc(

 Function for creating ephemeris model settings entirely from Spice.

 Function for settings object, defining ephemeris model directly and entirely from Spice.
 Requires an appropriate Spice kernel to be loaded.


 Parameters
 ----------
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 body_name_to_use : str, default = ""
     Body from which Spice ephemeris is to be created (if empty, it uses the name of the body to which the settings are assigned, see below for example).
 Returns
 -------
 DirectSpiceEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.DirectSpiceEphemerisSettings` class





 Examples
 --------
 In this example, we create barycentric (origin: SSB) :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` with axes along J2000, using data directly from spice:

 .. code-block:: python

    frame_origin = "SSB"
    frame_orientation = "J2000"
    body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.direct_spice(
        frame_origin, frame_orientation)


 Alternatively, we can assign the DirectSpiceEphemerisSettings of Jupiter (or any other body for which a direct Spice ephemeris is available) to any custom body:

 .. code-block:: python

    frame_origin = "SSB"
    frame_orientation = "J2000"
    body_name_to_use =  "Jupiter"
    # create ephemeris settings from "Jupiter" spice data and add to body settings of body "CustomBody"
    body_settings.get( "CustomBody" ).ephemeris_settings = environment_setup.ephemeris.direct_spice(
        frame_origin, frame_orientation, body_name_to_use )


     )doc" );

    m.def( "interpolated_spice",
           &tss::interpolatedSpiceEphemerisSettings,
           py::arg( "initial_time" ),
           py::arg( "final_time" ),
           py::arg( "time_step" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           py::arg_v( "interpolator_settings", std::make_shared< ti::LagrangeInterpolatorSettings >( 6 ), "..." ),
           py::arg( "body_name_to_use" ) = "",
           py::arg( "buffer_time" ) = 0.0,
           R"doc(

 Function for creating ephemeris model settings using interpolated Spice data.

 Function for settings object defining an ephemeris model from interpolated Spice data.
 Using this option the state of the body is retrieved from Spice at regular intervals `before` the environment propagation (as opposed to during the propagation).
 These data are then used to create an interpolator, which is put into the environment, and called during the propagation.
 This option has the downside of being applicable only during a limited time interval and requiring the tabulated data to be stored in RAM,
 but may for `some special cases <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/default_env_models/default_bodies_limited_time_range.html>`_
 offer an advantage over a direct Spice ephemeris (:func:`~tudatpy.dynamics.environment_setup.ephemeris.direct_spice`).


 Parameters
 ----------
 initial_time : float
     Initial epoch from which interpolated data from Spice should be created, in seconds since J2000 TDB.
 final_time : float
     Final epoch through which interpolated data from Spice should be created, in seconds since J2000 TDB.
 time_step : float
     Time step with which interpolated data from Spice should be created.
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 interpolator_settings : math.interpolators.InterpolatorSettings, default = math.interpolators.lagrange_interpolation(6, boundary_interpolation=math.interpolators.extrapolate_at_boundary)
     Settings to be used for the state interpolation.
 body_name_to_use : str, default = ""
     Body from which Spice ephemeris is to be created.
 buffer_time : float, default = 0.0
     Time [s] by which the interval is extended before ``initial_time`` and after ``final_time``.
 Returns
 -------
 InterpolatedSpiceEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.DirectSpiceEphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.InterpolatedSpiceEphemerisSettings` class





 Examples
 --------
 In this example, we define :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for Jupiter by retrieving ephemeris data from Spice at 3600 s intervals between t=0 and t=1.0E8:

 .. code-block:: python

   # Define the interpolation settings
   initial_time = Time(0.0)
   final_time = Time(1.0E8)
   time_step = 3600.0
   # Define the ephemeris frame
   frame_origin = "SSB"
   frame_orientation = "J2000"
   # create ephemeris settings and add to body settings of body "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.interpolated_spice(
     initial_time, final_time, time_step, frame_origin, frame_orientation )


 By default, a 6th order Lagrange interpolator is used (NOTE: the Lagrange interpolator is not reliable at the edges of the interpolation interval, as discussed here: :func:`~tudatpy.math.interpolators.lagrange_interpolation`).
 Settings for an alternative interpolator can be use by specifying the optional input argument.
 Additionally, as is the case for the :func:`~tudatpy.dynamics.environment_setup.ephemeris.direct_spice` and :func:`~tudatpy.dynamics.environment_setup.ephemeris.approximate_jpl_model` functions, an optional input argument ``body_name_to_use`` allows to use an ephemeris model from Spice for some body and assign it to a custom body.


     )doc" );

    m.def( "tabulated",
           py::overload_cast< const std::map< double, Eigen::Vector6d >&, std::string, std::string >( &tss::tabulatedEphemerisSettings ),
           py::arg( "body_state_history" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function for creating ephemeris model settings from tabulated data.

 Function for settings object, defining ephemeris model to be created from tabulated data.
 Currently the data that is provided gets interpolated by a 6th order Lagrange interpolator (hardcoded).
 At the edges of the interpolation interval a cubic spline interpolator is used to suppress the influence of Runge's phenomenon.


 Parameters
 ----------
 body_state_history : dict[float, numpy.ndarray[numpy.float64[6, 1]]]
     Dictionary of the discrete state history data from which ephemeris is to be created. Keys representing the time (float) and values representing Cartesian states (numpy.ndarray).
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 Returns
 -------
 TabulatedEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.TabulatedEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for Jupiter from tabulated state history data:

 .. code-block:: python

   # Define the Dict containing Jupiter's tabulated state history
   body_state_history = {
       0: [7.4713e11, 0, 0, 13.5e3, 0, 0],
       1000: [7.4711e11, 5e9, 0, 13.4998e3, 75, 0],
       2150: [7.4671e11, 2.5e10, 0, 13.498e3, 200, 0],
       # ... truncated
       15650: [7.3899e11, 1.1e11, 0, 13.416e3, 1.5e3, 0]
   }
   # Define the ephemeris frame
   frame_origin = "SSB"
   frame_orientation = "J2000"
   # Create the tabulated ephemeris settings and add them to the body "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.tabulated( body_state_history,
       frame_origin,
       frame_orientation )


     )doc" );

    m.def( "sp3_from_file_name",
           py::overload_cast< const std::string&, const std::string&, const std::string&, const std::string&, const double >(
                   &tss::sp3EphemerisSettings ),
           py::arg( "file_name" ),
           py::arg( "satellite_id" ),
           py::arg( "frame_origin" ) = "Earth",
           py::arg( "frame_orientation" ) = "",
           py::arg( "reference_julian_day" ) = tudat::basic_astrodynamics::JULIAN_DAY_ON_J2000,
           R"doc(
Create tabulated ephemeris settings from an SP3 precise-orbit file.

The file is loaded and processed by
:func:`~tudatpy.data_input.environment_data.sp3.read_sp3_file`, which
reconstructs the velocities of position-only files using second-order finite
differences. When ``frame_orientation`` is empty, the reference-frame
name declared in the SP3 header is used. Otherwise, supported ITRF realization
or terrestrial/inertial transformations are applied to the states. Epochs
remain expressed in the time system declared by the file.

Parameters
----------
file_name : str
    Path to the SP3 file.
satellite_id : str
    ID of the satellite, as written in the file without surrounding whitespace (for instance ``G01``). An error is raised
    if the satellite is not in the file, or if one of its states contains a missing value.
frame_origin : str, default="Earth"
    Origin of the frame in which the ephemeris is defined. The states are not translated to this origin.
frame_orientation : str, default=""
    Orientation of the frame in which the ephemeris is defined. If empty, the frame tag declared in the file is used.
    Otherwise, the states are transformed to this frame, which can be: ``GCRS`` (or ``GCRF``), ``J2000`` (or ``EME00``,
    ``EME2K``, ``EME2000``), ``ECLIPJ2000``, ``ITRS`` (or ``ECEF``), an ITRF realization from ``ITRF88`` to ``ITRF2020``,
    or an analysis product tag ending in the two-digit year of its ITRF realization (for instance ``IGS14``). An error is
    raised for any other frame, or for a transformation between ``ITRS`` and a specific ITRF realization.
reference_julian_day : float, default=2451545.0
    Julian day relative to which the epochs of the ephemeris are expressed. The default value is J2000.

Returns
-------
TabulatedEphemerisSettings
    Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived
    :class:`~tudatpy.dynamics.environment_setup.ephemeris.TabulatedEphemerisSettings` class.
)doc" );

    m.def( "sp3_from_file_contents",
           py::overload_cast< const std::shared_ptr< tudat::input_output::Sp3FileContents >&,
                              const std::string&,
                              const std::string&,
                              const std::string& >( &tss::sp3EphemerisSettings ),
           py::arg( "file_contents" ),
           py::arg( "satellite_id" ),
           py::arg( "frame_origin" ) = "Earth",
           py::arg( "frame_orientation" ) = "",
           R"doc(
Create tabulated ephemeris settings from parsed SP3 contents.

The ``file_contents`` must have been loaded with
:func:`~tudatpy.data_input.environment_data.sp3.read_sp3_file`. For
position-only files, they contain the velocities that this function
reconstructed using second-order finite differences. When ``frame_orientation``
is empty, the reference-frame name declared in the SP3 header is used.
Otherwise, supported ITRF realization or terrestrial/inertial transformations
are applied to the states. Epochs remain expressed in the time system declared
by the file.

Parameters
----------
file_contents : :class:`~tudatpy.data_input.environment_data.sp3.Sp3FileContents`
    Contents of the SP3 file.
satellite_id : str
    ID of the satellite, as written in the file without surrounding whitespace (for instance ``G01``). An error is raised
    if the satellite is not in the file, or if one of its states contains a missing value.
frame_origin : str, default="Earth"
    Origin of the frame in which the ephemeris is defined. The states are not translated to this origin.
frame_orientation : str, default=""
    Orientation of the frame in which the ephemeris is defined. If empty, the frame tag declared in the file is used.
    Otherwise, the states are transformed to this frame, which can be: ``GCRS`` (or ``GCRF``), ``J2000`` (or ``EME00``,
    ``EME2K``, ``EME2000``), ``ECLIPJ2000``, ``ITRS`` (or ``ECEF``), an ITRF realization from ``ITRF88`` to ``ITRF2020``,
    or an analysis product tag ending in the two-digit year of its ITRF realization (for instance ``IGS14``). An error is
    raised for any other frame, or for a transformation between ``ITRS`` and a specific ITRF realization.

Returns
-------
TabulatedEphemerisSettings
    Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived
    :class:`~tudatpy.dynamics.environment_setup.ephemeris.TabulatedEphemerisSettings` class.
)doc" );

    m.def( "tabulated_from_existing",
           py::overload_cast< const std::shared_ptr< tss::EphemerisSettings >,
                              const double,
                              const double,
                              const double,
                              const std::shared_ptr< ti::InterpolatorSettings > >( &tss::tabulatedEphemerisSettings ),
           py::arg( "ephemeris_settings" ),
           py::arg( "start_time" ),
           py::arg( "end_time" ),
           py::arg( "time_step" ),
           py::arg_v( "interpolator_settings", std::make_shared< ti::LagrangeInterpolatorSettings >( 8 ), "..." ),
           R"doc(

 Function for creating tabulated ephemeris model settings from existing ephemeris.

 Function for creating tabulated ephemeris model settings from existing ephemeris.
 The ephemeris that is provided gets tabulated in a given time frame, for a given time step.
 When called, this tabulated ephemeris will use interpolation, when needed, from the specified interpolator.

 .. note:: Creating tabulated ephemeris from existing ephemeris can for instance be used when combined with estimation.
           This is because estimation needs the ephemeris to be tabulated to work.


 Parameters
 ----------
 ephemeris_settings : tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings
     Existing ephemeris settings that have to be tabulated.
 start_time : float
     Initial epoch for which to create the tabulated ephemeris, in seconds since J2000 TDB.
 end_time : float
     Final epoch for which to create the tabulated ephemeris, in seconds since J2000 TDB.
 time_step : float
     Time step to use to tabulate the existing ephemeris.
 interpolator_settings : tudatpy.math.interpolators.InterpolatorSettings, default = tudatpy.math.interpolators.lagrange_interpolation(8, boundary_interpolation=tudatpy.math.interpolators.extrapolate_at_boundary)
     Interpolator settings to use when interpolating between two tabulated ephemeris.
 Returns
 -------
 TabulatedEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.TabulatedEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for Io.
 First, we extract the existing ephemeris. Then, we define new tabulated ephemeris settings, from the original settings.

 .. code-block:: python

   # Get the original ephemeris settings
   original_io_ephemeris_settings = body_settings.get( "Io" ).ephemeris_settings
   # Apply new tabulated ephemeris settings
   body_settings.get( "Io" ).ephemeris_settings =  environment_setup.ephemeris.tabulated_from_existing(
     original_io_ephemeris_settings,
     initial_time,
     final_time,
     time_step )


     )doc" );

    m.def( "sgp4",
           &tss::directTleEphemerisSettingsFromTleLines,
           py::arg( "tle_line_1" ),
           py::arg( "tle_line_2" ),
           py::arg( "frame_origin" ) = "Earth",
           py::arg( "frame_orientation" ) = "J2000",
           R"doc(

 Function for creating ephemeris model settings for an SGP4-propagated TLE.

 Function for creating ephemeris model settings for an SGP4-propagated two-line element (TLE). Our implementation uses the `evsgp4_c`_ function of the SPICE library
 to perform the SGP4 propagation, and the :func:`~tudatpy.astro.element_conversion.teme_to_j2000` function to rotate the resulting state from the TEME frame to the J2000 frame
 (and, if required for this ephemeris model, a subsequent different inertial frame).

 .. _`evsgp4_c`: https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/evsgp4_c.html

 Parameters
 ----------
 tle_line_1 : str
     First line of the two-line element set
 tle_line_2 : str
     second line of the two-line element set
 frame_origin : str, default="Earth"
     Origin of frame in which ephemeris data is defined. At present, only "Earth" is supported.
 frame_orientation : str, default="J2000"
     Orientation of frame in which ephemeris data is defined.
 Returns
 -------
 DirectTleEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.DirectTleEphemerisSettings` class



 Examples
 --------
 In this example, we create ephemeris settings for Delfi-C3, using the two lines of the TLE formatted as strings:

 .. code-block:: python

   # Create ephemeris settings for Delfi C-3 spacecraft using launch TLE
    body_settings.get( "Delfi-C3" ).ephemeris_settings =  environment_setup.ephemeris.sgp4(
         '1 32789U 07021G   08119.60740078 -.00000054  00000-0  00000+0 0  9999',
         '2 32789 098.0082 179.6267 0015321 307.2977 051.0656 14.81417433    68' )
  )

     )doc" );

    m.def( "sgp4",
           &tss::directTleEphemerisSettings,
           py::arg( "tle" ),
           py::arg( "frame_origin" ) = "Earth",
           py::arg( "frame_orientation" ) = "J2000",
           R"doc(

 Function for creating ephemeris model settings for an SGP4-propagated TLE object.

 As the version of this function that takes the two lines of the TLE as input, but taking a :class:`~tudatpy.dynamics.environment_setup.ephemeris.Tle` object instead.
 This allows SGP4 ephemerides to be created for element sets without a two-line representation (for instance from an Orbit Mean-Elements Message),
 using the element-based constructor of :class:`~tudatpy.dynamics.environment_setup.ephemeris.Tle`.

 Parameters
 ----------
 tle : Tle
     TLE object containing the SGP4 mean elements
 frame_origin : str, default="Earth"
     Origin of frame in which ephemeris data is defined. At present, only "Earth" is supported.
 frame_orientation : str, default="J2000"
     Orientation of frame in which ephemeris data is defined.
 Returns
 -------
 DirectTleEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.DirectTleEphemerisSettings` class

     )doc" );

    m.def( "constant",
           &tss::constantEphemerisSettings,
           py::arg( "constant_state" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function for creating constant ephemeris model settings.

 Function for settings object, defining ephemeris model with a constant, time-independent state.


 Parameters
 ----------
 constant_state : numpy.ndarray[numpy.float64[6, 1]]
     Constant state that will be provided as output of the ephemeris at all times.
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 Returns
 -------
 ConstantEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.ConstantEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for a time-independent, constant state of Jupiter:

 .. code-block:: python

    # Define the constant cartesian state
    constant_cartesian_state = [100.0e9, 100.0e9, 100.0e9, 10.0e3, 10.0e3, 10.0e3]
    # Define the ephemeris frame
    frame_origin = "SSB"
    frame_orientation = "J2000"
    # Make the ephemeris settings
    body_settings.get( "Jupiter" ).ephemeris_settings = environment_setup.ephemeris.constant(
      constant_cartesian_state,
      frame_origin, frame_orientation)


     )doc" );

    m.def( "scaled_by_constant",
           py::overload_cast< const std::shared_ptr< tss::EphemerisSettings >, const double, const bool >( &tss::scaledEphemerisSettings ),
           py::arg( "unscaled_ephemeris_settings" ),
           py::arg( "scaling_constant" ),
           py::arg( "is_scaling_absolute" ) = false,
           R"doc(

 Function for creating scaled ephemeris model settings.

 Function for settings object, defining ephemeris model based on an scaling of an existing ephemeris settings object.
 The user can apply a scaling factor (or an absolute value) to the resulting Cartesian states (for instance for an uncertainty analysis).


 Parameters
 ----------
 unscaled_ephemeris_settings : EphemerisSettings
     Sets base settings of ephemeris to be scaled.
 scaling_constant : float
     Constant scaling factor to be applied to all elements of the Cartesian state.
 is_scaling_absolute : bool, default=false
     Boolean indicating whether ephemeris scaling is absolute. Setting this boolean to true will add the scaling value to the state, instead of the default behaviour of multiplying the state by the scaling value.
 Returns
 -------
 ScaledEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.ScaledEphemerisSettings` class





 Examples
 --------
 In this example, we create ephemeris settings for Jupiter, by scaling an existing :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettingsObject` with a constant factor:

 .. code-block:: python

    # define variable for scaling factor
    scaling_constant = 1.001
    # define variables containing the existing ephemeris settings
    unscaled_ephemeris_settings = body_settings.get( "Jupiter" ).ephemeris_settings
    # make new ephemeris settings
    body_settings.get( "Jupiter" ).ephemeris_settings =  environment_setup.ephemeris.scaled_by_constant(
           unscaled_ephemeris_settings, scaling_constant )

 In the above case, the original Jupiter ephemeris setting is taken and each state element (x,y,z position and velocity) from the original ephemeris is multiplied by a factor 1.001.


     )doc" );

    m.def( "scaled_by_vector",
           py::overload_cast< const std::shared_ptr< tss::EphemerisSettings >, const Eigen::Vector6d, const bool >(
                   &tss::scaledEphemerisSettings ),
           py::arg( "unscaled_ephemeris_settings" ),
           py::arg( "scaling_vector" ),
           py::arg( "is_scaling_absolute" ) = false,
           R"doc(

 Function for creating scaled ephemeris model settings.

 Function for settings object, defining ephemeris model based on an scaling of an existing ephemeris settings object.
 The user can apply a scaling factor (or an absolute value) to the resulting Cartesian states (for instance for an uncertainty analysis).


 Parameters
 ----------
 unscaled_ephemeris_settings : EphemerisSettings
     Sets base settings of ephemeris to be scaled.
 scaling_vector : numpy.ndarray[numpy.float64[6, 1]]
     Vector containing scaling factors to be applied to each element of the Cartesian state.
 is_scaling_absolute : bool, default=false
     Boolean indicating whether ephemeris scaling is absolute. Setting this boolean to true will add the scaling value to the state, instead of the default behaviour of multiplying the state by the scaling value.
 Returns
 -------
 ScaledEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.ScaledEphemerisSettings` class





 Examples
 --------
 In this example, we create ephemeris settings for Jupiter, by scaling an existing :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettingsObject` with the constant elements of a vector:

 .. code-block:: python

   # Define the scaling vector
   scaling_vector = [1.01, 0.99, 1, 1, 1, 0]
   # Extract the unscaled ephemeris settings from Jupiter
   unscaled_ephemeris_settings = body_settings.get( "Jupiter" ).ephemeris_settings
   # Create the scaled ephemeris settings and apply to the body "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings =  environment_setup.ephemeris.scaled_by_vector(
       unscaled_ephemeris_settings,
       scaling_vector)

 In the above case, the original Jupiter ephemeris setting is taken and each state element (x,y,z position and velocity) from the original ephemeris is multiplied by the corresponding scaling factor in ``scaling_vector``.


     )doc" );

    m.def( "scaled_by_vector_function",
           py::overload_cast< const std::shared_ptr< tss::EphemerisSettings >,
                              const std::function< Eigen::Vector6d( const double ) >,
                              const bool >( &tss::scaledEphemerisSettings ),
           py::arg( "unscaled_ephemeris_settings" ),
           py::arg( "scaling_vector_function" ),
           py::arg( "is_scaling_absolute" ) = false,
           R"doc(

 Function for creating scaled ephemeris model settings.

 Function for settings object, defining ephemeris model based on an scaling of an existing ephemeris settings object.
 The user can apply a scaling factor (or an absolute value) to the resulting Cartesian states (for instance for an uncertainty analysis).


 Parameters
 ----------
 unscaled_ephemeris_settings : EphemerisSettings
     Sets base settings of ephemeris to be scaled.
 scaling_vector_function : callable[[float], numpy.ndarray[numpy.float64[6, 1]]]
     Function returning a vector with the scaling factors to be applied to each element of the Cartesian state.
 is_scaling_absolute : bool, default=false
     Boolean indicating whether ephemeris scaling is absolute. Setting this boolean to true will add the scaling value to the state, instead of the default behaviour of multiplying the state by the scaling value.
 Returns
 -------
 ScaledEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.ScaledEphemerisSettings` class





 Examples
 --------
 In this example, we create ephemeris settings for Jupiter, by scaling an existing :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` object with factors from a custom function:

 .. code-block:: python

   # Define the scaling vector function
   def scaling_vector_function(time):
       # Add a wobble in the x and y coordinates
       wobble = 1 + 0.1 * np.cos(time/50)
       return [wobble, wobble, 1, 1, 1, 1]
   # Extract the existing unscaled ephemeris settings
   unscaled_ephemeris_settings = body_settings.get( "Jupiter" ).ephemeris_settings
   # Create the scaled ephemeris settings and apply to the body "Jupiter"
   body_settings.get( "Jupiter" ).ephemeris_settings =  environment_setup.ephemeris.scaled_by_vector_function(
       unscaled_ephemeris_settings,
       scaling_vector_function )

 In the above case, the original Jupiter ephemeris setting is taken and each state element (x,y,z position and velocity) from the original ephemeris is multiplied by the corresponding scaling factor in the vector returned by ``vector_scaling_function``.


     )doc" );

    m.def( "custom_ephemeris",
           &tss::customEphemerisSettings,
           py::arg( "custom_state_function" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           R"doc(

 Function for creating custom ephemeris model settings.

 Function for settings object, defining ephemeris model with a custom state.
 This allows the user to provide a custom state function as ephemeris model.


 Parameters
 ----------
 custom_state_function : callable[[float], numpy.ndarray[numpy.float64[6, 1]]]
     Function returning the state as a function of time.
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 Returns
 -------
 CustomEphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` derived :class:`~tudatpy.dynamics.environment_setup.ephemeris.CustomEphemerisSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` for Earth from a custom state history function:

 .. code-block:: python

   # Define the custom state function for Earth
   def custom_state_function(time):
       # Compute what fraction of the year it is
       frac_year = (time - 2451545) % (365.25*24*3600)
       # Distance and velocity of the Earth w.r.t. the Sun
       AU, v_E = 1.496e11, 30e3
       # Compute the position and velocity of the Earth in a 2D circle
       x_pos = np.sin(frac_year*np.pi) * AU
       y_pos = np.cos(frac_year*np.pi) * AU
       x_vel = np.cos(frac_year*np.pi) * v_E
       y_vel = np.sin(frac_year*np.pi) * v_E
       return [x_pos, y_pos, 0, x_vel, y_vel, 0]
   # Define the ephemeris frame
   frame_origin = "SSB"
   frame_orientation = "J2000"
   # Make the ephemeris settings
   body_settings.get("Earth").ephemeris_settings = environment_setup.ephemeris.custom_ephemeris(
       custom_state_function,
       frame_origin,
       frame_orientation)


     )doc" );

    m.def( "multi_arc_ephemeris",
           &tss::multiArcEphemerisSettings,
           py::arg( "single_arc_ephemeris_settings" ),
           py::arg( "frame_origin" ) = "SSB",
           py::arg( "frame_orientation" ) = "ECLIPJ2000",
           py::arg_v( "default_ephemeris_settings", std::shared_ptr< tss::EphemerisSettings >( ), "None" ),
           R"doc(

 Function for creating multi-arc ephemeris model settings.

 Function for creating multi-arc ephemeris model settings, in which different ephemerides are used over different time
 intervals to compute the state of a given object. This object is typically used in conjunction with
 a multi-arc propagation (settings for which are defined using :func:`~tudatpy.dynamics.propagation_setup.propagator.multi_arc`)
 and/or estimation. Then, the propagation results of the different arcs can be used to reset the ephemeris of the body, using this
 multi-arc ephemeris model

 The ``single_arc_ephemeris_settings`` input is a dictionary to define the arc ephemeris settings,
 with key the arc initial epoch :math:`t_{i,0}` of arc :math:`i`, and with value the
 ephemeris settings defining the state function :math:`\mathbf{x}_{i}(t)` of the associated arc :math:`i`. The time interval during
 which the arc is 'valid' (e.g during which the state function :math:`\mathbf{x}_{i}(t)` can be queried) depends on the underlying
 ephemeris model. If :math:`\mathbf{x}_{i}(t)` is an ephemeris model that does not have any specific boundaries of validity (such
 as a Keplerian ephemeris or a constant ephemeris), then arc :math:`i` is defined to be the time interval :math:`[t_{i}, t_{i+1})`
 for all but the first and last arc. For the first arc, the boundary is then :math:`[-\infty, t_{i+1})` final arc, the
 boundary in this case becomes :math:`[t_{i}, \infty)`. As a result, if the underlying arc-wise ephemerides are defined everywhere, the
 multi-arc ephemeris is defined everywhere.

 For the case where the underlying ephemeris is not defined everywhere (for instance a tabulated ephemeris), the minimum and maximum
 epoch of the underlying ephemeris :math:`t_{\min,i},t_{\max,i}` are extracted, and the valid time interval of arc :math:`i` becomes
 :math:`[\max(t_{0,i},t_{\min,i}),\min(t_{0,i+1},t_{\max,i})`. Note that, for a Lagrange interpolator underlying the tabulated ephemeris
 (as is the default for a numerical propagation result stored in an ephemeris), the interpolator can use a cubic spline interpolator at
 the boundaries of the domain to avoid Runge's phenomenon (see :func:`~tudatpy.math.interpolators.lagrange_interpolation`). In this case,
 the interpolator is defined to be valid over the full propagation domain (even if the cubic spine interpolator will be much less accurate than
 the Lagrange interpolator).

 For cases where there are 'gaps' in the coverage of the multi-arc ephemeris, we provide the option to set a default ephemeris that gets
 queried if a state is requested at an epoch that is not a valid epoch for any of the arcs (using the ``default_ephemeris_settings`` input).
 If the state is queried at an epoch where not arc is valid, and no default ephemeris is provided, an exception is thrown.

 Note that, when resetting the arc-wise ephemerides (for instance as a result of a repropagation and resetting of the dynamics), both
 the number of arcs and the initial/final epochs of the arc may change.


 Parameters
 ----------
 single_arc_ephemeris_settings : dict[float, EphemerisSettings]
     Dictionary of underlying single-arc ephemeris, with the key providing :math:`t_{i,0}` and the value the settings
     for the ephemeris settings from which the state function :math:`\mathbf{x}(t_{i})` is created
 frame_origin : str, default="SSB"
     Origin of frame in which ephemeris data is defined.
 frame_orientation : str, default="ECLIPJ2000"
     Orientation of frame in which ephemeris data is defined.
 default_ephemeris_settings: EphemerisSettings, default = None
     Settings to create a default ephemeris model that is use when the multi-arc ephemeris is queried at an epoch at which none of the
     arcs are valid
 Returns
 -------
 EphemerisSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.ephemeris.EphemerisSettings` class with the required settings


     )doc" );
}

}  // namespace ephemeris
}  // namespace environment_setup
}  // namespace dynamics
}  // namespace tudatpy
