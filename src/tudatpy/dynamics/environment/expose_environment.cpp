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
#include "expose_environment.h"

#include <pybind11/chrono.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <tudat/basics/deprecationWarnings.h>
#include <tudat/astro/aerodynamics/aerodynamicCoefficientGenerator.h>
#include <tudat/astro/aerodynamics/aerodynamicCoefficientInterface.h>
#include <tudat/astro/aerodynamics/atmosphereModel.h>
#include <tudat/astro/aerodynamics/controlSurfaceAerodynamicCoefficientInterface.h>
#include <tudat/astro/aerodynamics/flightConditions.h>
#include <tudat/astro/aerodynamics/hypersonicLocalInclinationAnalysis.h>
#include <tudat/astro/basic_astro/frequencyBands.h>
#include <tudat/astro/aerodynamics/nrlmsise00Atmosphere.h>
#include <tudat/astro/basic_astro/ionosphereModel.h>
#include <tudat/astro/basic_astro/sphericalBodyShapeModel.h>
#include <tudat/astro/basic_astro/triAxialEllipsoidBodyShapeModel.h>
#include <tudat/astro/earth_orientation/earthOrientationCalculator.h>
#include <tudat/astro/electromagnetism/radiationPressureTargetModel.h>
#include <tudat/astro/electromagnetism/radiationSourceModel.h>
#include <tudat/astro/ephemerides/aeordynamicAngleRotationalEphemeris.h>
#include <tudat/astro/ephemerides/constantEphemeris.h>
#include <tudat/astro/ephemerides/ephemeris.h>
#include <tudat/astro/ephemerides/itrsToGcrsRotationModel.h>
#include <tudat/astro/ephemerides/keplerEphemeris.h>
#include <tudat/astro/ephemerides/multiArcEphemeris.h>
#include <tudat/astro/ephemerides/rotationalEphemeris.h>
#include <tudat/astro/ephemerides/synchronousRotationalEphemeris.h>
#include <tudat/astro/ephemerides/tabulatedEphemeris.h>
#include <tudat/astro/ephemerides/timeEphemeris.h>
#include <tudat/astro/ephemerides/tleEphemeris.h>
#include <tudat/astro/ephemerides/tleFitting.h>
#include <tudat/astro/gravitation/gravityFieldModel.h>
#include <tudat/astro/gravitation/gravityFieldVariations.h>
#include <tudat/astro/gravitation/polyhedronGravityField.h>
#include <tudat/astro/gravitation/sphericalHarmonicsGravityField.h>
#include <tudat/astro/gravitation/timeDependentSphericalHarmonicsGravityField.h>
#include <tudat/astro/reference_frames/aerodynamicAngleCalculator.h>
#include <tudat/astro/reference_frames/referenceFrameTransformations.h>
#include <tudat/math/basic/linearAlgebra.h>

#include "scalarTypes.h"

#include "tudat/astro/ground_stations/groundStation.h"
#include "tudat/astro/system_models/camera.h"
#include "tudat/astro/system_models/transponderTurnaroundRatios.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/environment_setup/createGroundStations.h"

namespace py = pybind11;
namespace tba = tudat::basic_astrodynamics;
namespace ta = tudat::aerodynamics;
namespace tr = tudat::reference_frames;
namespace te = tudat::ephemerides;
namespace teo = tudat::earth_orientation;
namespace tgs = tudat::ground_stations;
namespace tg = tudat::gravitation;
namespace trf = tudat::reference_frames;
namespace tss = tudat::simulation_setup;
namespace ti = tudat::interpolators;
namespace tsm = tudat::system_models;
namespace tem = tudat::electromagnetism;

namespace tudat
{

namespace aerodynamics
{

double getTotalSurfaceArea( const std::shared_ptr< HypersonicLocalInclinationAnalysis > coefficientGenerator )
{
    double totalSurfaceArea = 0.0;
    for( int i = 0; i < coefficientGenerator->getNumberOfVehicleParts( ); i++ )
    {
        totalSurfaceArea += std::fabs( coefficientGenerator->getVehiclePart( i )->getTotalArea( ) );
    }
    return totalSurfaceArea;
}

//! Function that saves the vehicle mesh data used for a
//! HypersonicLocalInclinationAnalysis to a file
std::pair< std::vector< Eigen::Vector3d >, std::vector< Eigen::Vector3d > > getVehicleMesh(
        const std::shared_ptr< HypersonicLocalInclinationAnalysis > localInclinationAnalysis )
{
    std::vector< boost::multi_array< Eigen::Vector3d, 2 > > meshPoints = localInclinationAnalysis->getMeshPoints( );
    std::vector< boost::multi_array< Eigen::Vector3d, 2 > > meshSurfaceNormals = localInclinationAnalysis->getPanelSurfaceNormals( );

    //    std::array< int, 3 > independentVariables;
    //    independentVariables[ 0 ] = 0;
    //    independentVariables[ 1 ] = 6;
    //    independentVariables[ 2 ] = 0;

    //    std::vector< std::vector< std::vector< double > > >
    //    pressureCoefficients =
    //            localInclinationAnalysis->getPressureCoefficientList(
    //            independentVariables );

    std::vector< Eigen::Vector3d > meshPointsList;
    std::vector< Eigen::Vector3d > surfaceNormalsList;
    //    std::map< int, Eigen::Vector1d > pressureCoefficientsList;

    // int counter = 0;
    for( unsigned int i = 0; i < meshPoints.size( ); i++ )
    {
        for( unsigned int j = 0; j < meshPoints.at( i ).shape( )[ 0 ] - 1; j++ )
        {
            for( unsigned int k = 0; k < meshPoints.at( i ).shape( )[ 1 ] - 1; k++ )
            {
                meshPointsList.push_back( meshPoints[ i ][ j ][ k ] );
                surfaceNormalsList.push_back( meshSurfaceNormals[ i ][ j ][ k ] );
                //                pressureCoefficientsList[ counter ] =
                //                ( Eigen::Vector1d( ) <<
                //                pressureCoefficients[ i ][ j ][ k ]
                //                ).finished( );
                // counter++;
            }
        }
    }

    return std::make_pair( meshPointsList, surfaceNormalsList );
}

}  // namespace aerodynamics

}  // namespace tudat

namespace tudatpy
{
namespace dynamics
{
namespace environment
{

//! Function to retrieve the single existing interpolator of a multi-band interpolator, to call a deprecated function on
std::shared_ptr< tgs::PiecewiseLinearFrequencyInterpolator > getSingleInterpolator( const tgs::MultiBandFrequencyInterpolator& multiBand,
                                                                                    const std::string& functionName )
{
    const auto& interpolators = multiBand.getBandInterpolators( );
    auto interpolator = std::dynamic_pointer_cast< tgs::PiecewiseLinearFrequencyInterpolator >( interpolators.begin( )->second );
    if( interpolators.size( ) != 1 || interpolator == nullptr )
    {
        throw py::attribute_error( functionName +
                                   " is only available if the calculator has a single (piecewise linear) frequency band, use "
                                   "get_band_interpolator(band) instead." );
    }
    tudat::utilities::printDeprecationWarning( "MultiBandFrequencyInterpolator." + functionName,
                                               "MultiBandFrequencyInterpolator.get_band_interpolator(band)." + functionName );
    return interpolator;
}

void expose_environment( py::module& m )
{
    // Register types that occur in signatures before their detailed binding
    // sections below. Keep a class handle only when members are added later.
    py::class_< ta::ControlSurfaceIncrementAerodynamicInterface, std::shared_ptr< ta::ControlSurfaceIncrementAerodynamicInterface > >(
            m, "ControlSurfaceIncrementAerodynamicInterface", "<no_doc, only_dec>" );
    py::class_< te::InertialBodyFixedDirectionCalculator, std::shared_ptr< te::InertialBodyFixedDirectionCalculator > >(
            m, "InertialBodyFixedDirectionCalculator", R"doc(

         Base class for computing the inertial direction of a body-fixed axis.

         Object used by a direction-based rotational ephemeris to determine the direction in the inertial frame with which
         a selected body-fixed axis is aligned.

      )doc" );
    auto timing_system = py::class_< tsm::TimingSystem, std::shared_ptr< tsm::TimingSystem > >(
            m, "TimingSystem", R"doc(Clock model combining polynomial drift and optional stochastic noise over successive time arcs.)doc" );
    auto engine_model = py::class_< tsm::EngineModel, std::shared_ptr< tsm::EngineModel > >( m, "EngineModel", R"doc(

         Object defining the thrust produced by an engine.

         Object containing the thrust magnitude calculator and the thrust direction associated with a single engine.
         Engines are stored in the body's :class:`~VehicleSystems` and can be used to define thrust accelerations.

      )doc" );
    auto gravity_field_variations =
            py::class_< tg::GravityFieldVariations, std::shared_ptr< tg::GravityFieldVariations > >( m,
                                                                                                     "GravityFieldVariationModel",
                                                                                                     R"doc(

         Collection of time-dependent variations applied to a body's spherical harmonic gravity field coefficients.

      )doc" );
    auto camera = py::class_< tsm::Camera, std::shared_ptr< tsm::Camera > >(
            m, "Camera", R"doc(Camera geometry and calibration used to convert viewing directions into image coordinates.)doc" );
    auto station_frequency_interpolator =
            py::class_< tgs::StationFrequencyInterpolator, std::shared_ptr< tgs::StationFrequencyInterpolator > >(
                    m,
                    "TransmittingFrequencyCalculator",
                    R"doc(Interface for evaluating a ground station's transmitted frequency at an epoch.)doc" );

    py::enum_< tba::FrequencyBands >( m, "FrequencyBands", R"doc(
        Enumeration of frequency bands.

        This enum lists common frequency bands used in deep space navigation.
        )doc" )
            .value( "s_band", tba::FrequencyBands::s_band )
            .value( "x_band", tba::FrequencyBands::x_band )
            .value( "ka_band", tba::FrequencyBands::ka_band )
            .value( "ku_band", tba::FrequencyBands::ku_band );

    /*!
     **************   EPHEMERIDES  ******************
     */

    py::class_< te::Ephemeris, std::shared_ptr< te::Ephemeris > >( m, "Ephemeris", R"doc(

         Object that computes the state of a body as a function of time


         Object (typically stored inside a :class:`~Body` object) that computes the state of a body as a function of time,
         both outside of a propagation, and during a propagation if the given body's translational state is not propagated.
         Note that this object computes the state w.r.t. its own origin (defined by ``frame_origin``), which need not be the same as the global frame origin
         of the environment.





      )doc" )
            .def( "cartesian_state",
                  &te::Ephemeris::getCartesianState,
                  py::arg( "current_time" ),
                  R"doc(

         This function returns the Cartesian state (position and velocity) at the given time, w.r.t. the ``frame_origin``.


         Parameters
         ----------
         current_time : float
             Time (in seconds since J2000 in TDB time scale) at which the state is to be computed.

         Returns
         -------
         numpy.ndarray
             Requested Cartesian state





     )doc" )
            .def( "cartesian_position",
                  &te::Ephemeris::getCartesianPosition,
                  py::arg( "current_time" ),
                  R"doc(

         As ``cartesian_state``, but only the three position components


         Parameters
         ----------
         current_time : float
             Time (in seconds since J2000 in TDB time scale) at which the state is to be computed.

         Returns
         -------
         numpy.ndarray
             Requested Cartesian position





     )doc" )
            .def( "cartesian_velocity",
                  &te::Ephemeris::getCartesianVelocity,
                  py::arg( "current_time" ),
                  R"doc(

         As ``cartesian_state``, but only the three velocity components


         Parameters
         ----------
         current_time : float
             Time (in seconds since J2000 in TDB time scale) at which the state is to be computed.

         Returns
         -------
         numpy.ndarray
             Requested Cartesian velocity





     )doc" )
            .def_property_readonly( "frame_origin",
                                    &te::Ephemeris::getReferenceFrameOrigin,
                                    R"doc(

         **read-only**

         Name of the reference body/point w.r.t. which this object provides its states


         :type: str
      )doc" )
            .def_property_readonly( "frame_orientation",
                                    &te::Ephemeris::getReferenceFrameOrientation,
                                    R"doc(

         **read-only**

         Name of the frame orientation w.r.t which this object provides its states



         :type: str
      )doc" );

    py::class_< tudat::TimeEphemeris, std::shared_ptr< tudat::TimeEphemeris > >( m, "TimeEphemeris", R"doc(

         Relativistic time-scale converter for a body (and optional reference points on bodies,
         such as ground stations).

         This object is created/populated from relativistic time propagator settings
         after propagation of the associated proper-time differential equations.
         Depending on the selected model, it provides either direct barycentric↔proper-time
         conversion, or chained barycentric↔planet-centered↔proper-time conversion
         for configured reference points.

         Time-ephemeris data are generated from settings created with:
         :func:`~tudatpy.dynamics.propagation_setup.propagator.first_order_bodycentric_relativistic_time_settings`,
         :func:`~tudatpy.dynamics.propagation_setup.propagator.bodycentered_to_topocentric_time_settings`,
         and :func:`~tudatpy.dynamics.propagation_setup.propagator.direct_relativistic_time_settings`.
         These settings are then attached through
         :func:`~tudatpy.dynamics.environment_setup.set_relativistic_time_converters`.

         Two conversion structures are used in Tudat:

         1. Direct-from-metric (no planet-centered coordinate time available):

         .. math::

             \Delta_{B\tau}^{\mathrm{direct}}(t_B)=\tau-t_B,\qquad
             \Delta_{\tau B}^{\mathrm{direct}}(\tau)=t_B-\tau.

         2. Post-Newtonian chained conversion (with planet-centered coordinate time :math:`t_P`):

         .. math::

             \Delta_{B\tau}(t_B)=\Delta_{BC}(t_B)+\Delta_{PT}(t_P)+\Delta_{\mathrm{direct}}(t_P),
             \qquad t_P=t_B+\Delta_{BC}(t_B),

         where :math:`\Delta_{BC}=t_P-t_B`, :math:`\Delta_{PT}=\tau-t_P`, and for first-order direct conversion
         :math:`\Delta_{\mathrm{direct}}=-\mathbf{v}_C\cdot\mathbf{r}/c^2`.
         For :math:`\tau\rightarrow t_B`, the inverse conversion applies the inverse/interpolated
         :math:`\Delta_{PT}` and :math:`\Delta_{BC}` terms with the opposite-sign direct correction.

         The object is typically set up via
         :func:`~tudatpy.dynamics.environment_setup.set_relativistic_time_converters`
         using settings created from the
         :ref:`propagator` module.

      )doc" )
            .def( "get_time_difference",
                  static_cast< double ( tudat::TimeEphemeris::* )( const tudat::basic_astrodynamics::TimeScales,
                                                                   const tudat::basic_astrodynamics::TimeScales,
                                                                   const double,
                                                                   const std::string& ) >( &tudat::TimeEphemeris::getTimeDifference ),
                  py::arg( "input_scale" ),
                  py::arg( "output_scale" ),
                  py::arg( "input_time" ),
                  py::arg( "point_identifier" ) = "",
                  R"doc(

         Get time difference :math:`t_{output} - t_{input}` at a given input epoch.

         Parameters
         ----------
         input_scale : TimeScales
             Input time scale.
         output_scale : TimeScales
             Output time scale.
         input_time : float
             Input time value in seconds since J2000.
         point_identifier : str, default = ""
             Optional reference point identifier (for topocentric/local proper time).

         Returns
         -------
         float
             Time difference in seconds.

      )doc" )
            .def( "get_time_difference_from_time",
                  static_cast< tudat::Time ( tudat::TimeEphemeris::* )( const tudat::basic_astrodynamics::TimeScales,
                                                                        const tudat::basic_astrodynamics::TimeScales,
                                                                        const tudat::Time,
                                                                        const std::string& ) >(
                          &tudat::TimeEphemeris::getTimeDifference< tudat::Time > ),
                  py::arg( "input_scale" ),
                  py::arg( "output_scale" ),
                  py::arg( "input_time" ),
                  py::arg( "point_identifier" ) = "",
                  R"doc(

         Get time difference :math:`t_{output} - t_{input}` at a given input epoch.

         This overload takes and returns a :class:`~tudatpy.astro.time_representation.Time`
         object.

         Parameters
         ----------
         input_scale : TimeScales
             Input time scale.
         output_scale : TimeScales
             Output time scale.
         input_time : Time
             Input time value as a :class:`~tudatpy.astro.time_representation.Time` object.
         point_identifier : str, default = ""
             Optional reference point identifier (for topocentric/local proper time).

         Returns
         -------
         Time
             Time difference as a :class:`~tudatpy.astro.time_representation.Time` object.

      )doc" );

    py::class_< te::ConstantEphemeris, std::shared_ptr< te::ConstantEphemeris >, te::Ephemeris >( m,
                                                                                                  "ConstantEphemeris",
                                                                                                  R"doc(

         Model created from settings returned by :func:`~tudatpy.dynamics.environment_setup.ephemeris.constant`.

      )doc" )
            .def( py::init< const std::function< Eigen::Vector6d( ) >,  //<pybind11/functional.h>,<pybind11/eigen.h>
                            const std::string&,
                            const std::string& >( ),
                  py::arg( "constant_state_function" ),
                  py::arg( "reference_frame_origin" ) = "SSB",
                  py::arg( "reference_frame_orientation" ) = "ECLIPJ2000" )
            .def( py::init< const Eigen::Vector6d,  //<pybind11/eigen.h>
                            const std::string&,
                            const std::string& >( ),
                  py::arg( "constant_state" ),
                  py::arg( "reference_frame_origin" ) = "SSB",
                  py::arg( "reference_frame_orientation" ) = "ECLIPJ2000" )
            .def( "update_constant_state",
                  &te::ConstantEphemeris::updateConstantState,
                  py::arg( "new_state" ),
                  R"doc(

         Reset the Cartesian state returned by the constant ephemeris.

         Parameters
         ----------
         new_state : numpy.ndarray[numpy.float64[6, 1]]
             New Cartesian state, containing position in m and velocity in m/s, expressed in the ephemeris reference frame.

      )doc" );

    py::class_< te::KeplerEphemeris, std::shared_ptr< te::KeplerEphemeris >, te::Ephemeris >( m, "KeplerEphemeris", R"doc(

         Model created from settings returned by :func:`~tudatpy.dynamics.environment_setup.ephemeris.keplerian`,
         :func:`~tudatpy.dynamics.environment_setup.ephemeris.keplerian_from_spice`.

      )doc" );

    py::class_< te::MultiArcEphemeris, std::shared_ptr< te::MultiArcEphemeris >, te::Ephemeris >( m, "MultiArcEphemeris", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.ephemeris.multi_arc_ephemeris`.

      )doc" )
            .def( py::init< const std::map< double, std::shared_ptr< te::Ephemeris > >&, const std::string&, const std::string& >( ),
                  py::arg( "single_arc_ephemerides" ),
                  py::arg( "reference_frame_origin" ) = "SSB",
                  py::arg( "reference_frame_orientation" ) = "ECLIPJ2000" );

    py::class_< te::TabulatedCartesianEphemeris< double, double >,
                std::shared_ptr< te::TabulatedCartesianEphemeris< double, double > >,
                te::Ephemeris >( m, "TabulatedEphemeris", R"doc(

         Model created from settings returned by :func:`~tudatpy.dynamics.environment_setup.ephemeris.tabulated`,
         :func:`~tudatpy.dynamics.environment_setup.ephemeris.tabulated_from_existing`,
         :func:`~tudatpy.dynamics.environment_setup.ephemeris.interpolated_spice`.

      )doc" )
            .def_property( "interpolator",
                           &te::TabulatedCartesianEphemeris< double, double >::getDynamicVectorSizeInterpolator,
                           py::overload_cast< const std::shared_ptr< ti::OneDimensionalInterpolator< double, Eigen::VectorXd > > >(
                                   &te::TabulatedCartesianEphemeris< double, double >::resetInterpolator ),
                           R"doc(

         Interpolator returning the Cartesian state (position in m and velocity in m/s) from the requested epoch in seconds since J2000. Resetting this property replaces the ephemeris interpolator.

         :type: tudatpy.math.interpolators.OneDimensionalInterpolatorVector

      )doc" );

    py::class_< te::TleEphemeris, std::shared_ptr< te::TleEphemeris >, te::Ephemeris >( m, "TleEphemeris", R"doc(

         Model created from settings returned by :func:`~tudatpy.dynamics.environment_setup.ephemeris.sgp4`.

      )doc" )
            .def( py::init< const std::string&, const std::string&, const std::shared_ptr< te::Tle >, const bool >( ),
                  py::arg( "frame_origin" ) = "Earth",
                  py::arg( "frame_orientation" ) = "J2000",
                  py::arg_v( "tle", std::shared_ptr< te::Tle >( ), "None" ),
                  py::arg( "use_sdp" ) = false )
            .def_property_readonly( "tle", &te::TleEphemeris::getTle, R"doc(

                **read-only**

                Tle object which holds the properties of the TLE set.

                :type: tudatpy.dynamics.environment_setup.ephemeris.Tle
                )doc" );

    // TLE fitting settings
    py::class_< te::TleFitSettings >( m, "TleFitSettings", R"doc(

         Class for defining settings for fitting a two-line element set to Cartesian states.

         Settings defining the epoch, initial estimate and numerical controls used by the TLE fitting procedure.
         The fit minimizes Cartesian position residuals.
         The B-star drag term can either be held fixed or estimated together with the orbital elements.

      )doc" )
            .def( py::init<>( ), R"doc(Create a TleFitSettings object with its default field values.)doc" )
            .def_readwrite( "tle_epoch", &te::TleFitSettings::tleEpoch_, R"doc(

         Requested epoch of the fitted TLE, in seconds since J2000 (TDB). When initializing from Cartesian states, the nearest available state epoch is used; NaN selects the middle sample.

         :type: float, default=NaN

      )doc" )
            .def_readwrite( "initial_tle", &te::TleFitSettings::initialTle_, R"doc(

         Optional initial TLE used by the fit. If None, the initial orbital parameters are obtained from the Cartesian state history.

         :type: tudatpy.dynamics.environment_setup.ephemeris.Tle, default=None

      )doc" )
            .def_readwrite( "estimate_b_star", &te::TleFitSettings::estimateBStar_, R"doc(

         Boolean indicating whether the B-star drag term is estimated together with the six orbital parameters.

         :type: bool, default=False

      )doc" )
            .def_readwrite( "initial_b_star", &te::TleFitSettings::initialBStar_, R"doc(

         B-star drag term used when initializing from Cartesian states, in inverse Earth radii. This value is ignored when an initial TLE is supplied.

         :type: float, default=0.0

      )doc" )
            .def_readwrite( "maximum_number_of_iterations", &te::TleFitSettings::maximumNumberOfIterations_, R"doc(

         Maximum number of Levenberg-Marquardt iterations used in the fit.

         :type: int, default=25

      )doc" )
            .def_readwrite( "convergence_tolerance", &te::TleFitSettings::convergenceTolerance_, R"doc(

         Convergence tolerance applied to the parameter update in the fitting procedure.

         :type: float, default=1.0e-8

      )doc" )
            .def_readwrite( "initial_damping", &te::TleFitSettings::initialDamping_, R"doc(

         Initial damping parameter of the Levenberg-Marquardt fitting procedure.

         :type: float, default=1.0e-6

      )doc" )
            .def_readwrite( "b_star_scale", &te::TleFitSettings::bStarScale_, R"doc(

         Scale factor relating the B-star solve-for parameter to the physical B-star drag term. This factor is used for numerical conditioning of the fit.

         :type: float, default=1.0e-4

      )doc" )
            .def_readwrite( "logarithmic_mean_motion_step", &te::TleFitSettings::logarithmicMeanMotionStep_, R"doc(

         Central finite-difference step used for the logarithm of mean motion in the numerical design matrix.

         :type: float, default=1.0e-6

      )doc" )
            .def_readwrite( "equinoctial_element_step", &te::TleFitSettings::equinoctialElementStep_, R"doc(

         Central finite-difference step used for the four nonsingular eccentricity and inclination parameters.

         :type: float, default=1.0e-6

      )doc" )
            .def_readwrite( "mean_longitude_step", &te::TleFitSettings::meanLongitudeStep_, R"doc(

         Central finite-difference step used for mean longitude, in rad.

         :type: float, default=1.0e-6

      )doc" )
            .def_readwrite( "b_star_step", &te::TleFitSettings::bStarStep_, R"doc(

         Central finite-difference step for the scaled B-star parameter. The corresponding physical B-star perturbation is this value multiplied by ``b_star_scale``.

         :type: float, default=1.0e-3

      )doc" )
            .def_readwrite( "norad_catalog_number",
                            &te::TleFitSettings::noradCatalogNumber_,
                            R"doc(
                    NORAD catalog number to embed in the fitted TLE's identification fields. This cannot be derived
                    from the Cartesian state history being fit; it defaults to 0 (serialized as ``"00000"``) when left
                    unset.

                    :type: int
                    )doc" )
            .def_readwrite( "classification",
                            &te::TleFitSettings::classification_,
                            R"doc(
                    Security classification character to embed in the fitted TLE, typically ``"U"`` (unclassified),
                    ``"C"`` or ``"S"``.

                    :type: str
                    )doc" )
            .def_readwrite( "international_designator_launch_year",
                            &te::TleFitSettings::internationalDesignatorLaunchYear_,
                            R"doc(
                    International designator launch year to embed in the fitted TLE (either 2- or 4-digit; only the
                    last two digits are serialized).

                    :type: int
                    )doc" )
            .def_readwrite( "international_designator_launch_number",
                            &te::TleFitSettings::internationalDesignatorLaunchNumber_,
                            R"doc(
                    International designator launch number to embed in the fitted TLE.

                    :type: int
                    )doc" )
            .def_readwrite( "international_designator_piece",
                            &te::TleFitSettings::internationalDesignatorPiece_,
                            R"doc(
                    International designator launch piece to embed in the fitted TLE (up to 3 characters,
                    space-padded if shorter).

                    :type: str
                    )doc" )
            .def_readwrite( "element_set_number",
                            &te::TleFitSettings::elementSetNumber_,
                            R"doc(
                    Element set number to embed in the fitted TLE.

                    :type: int
                    )doc" );

    // TLE fitting result
    py::class_< te::TleFitResult >( m,
                                    "TleFitResult",
                                    R"doc(

Result and convergence diagnostics of a Cartesian-state-history-to-TLE fit.

Instances of this class are returned by :func:`~tudatpy.dynamics.environment.fit_tle_to_cartesian_state_history`.

                                    )doc" )
            .def_readonly( "fitted_tle",
                           &te::TleFitResult::fittedTle_,
                           R"doc(

**read-only**

Full-precision fitted TLE, including serialized raw TLE lines.

:type: tudatpy.dynamics.environment_setup.ephemeris.Tle
                           )doc" )
            .def_readonly( "position_residuals",
                           &te::TleFitResult::positionResiduals_,
                           R"doc(

**read-only**

Position residual vectors, defined as input position minus fitted SGP4 position, in metres and ordered by input epoch.

:type: list[numpy.ndarray]
                           )doc" )
            .def_readonly( "position_rms",
                           &te::TleFitResult::positionRms_,
                           R"doc(

**read-only**

Root-mean-square norm of the final position residuals, in metres.

:type: float
                           )doc" )
            .def_readonly( "initial_position_rms",
                           &te::TleFitResult::initialPositionRms_,
                           R"doc(

**read-only**

Root-mean-square position residual of the supplied or generated initial TLE, in metres.

:type: float
                           )doc" )
            .def_readonly( "number_of_iterations",
                           &te::TleFitResult::numberOfIterations_,
                           R"doc(

**read-only**

Number of Levenberg-Marquardt iterations performed.

:type: int
                           )doc" )
            .def_readonly( "converged",
                           &te::TleFitResult::converged_,
                           R"doc(

**read-only**

Whether the final parameter update met the configured convergence tolerance.

:type: bool
                           )doc" );

    // Fit TLE to Cartesian state history
    // TLE fitting with default settings
    m.def(
            "fit_tle_to_cartesian_state_history",
            []( const std::map< double, Eigen::Vector6d >& cartesianStateHistory, const std::string& frameOrientation ) {
                return te::fitTleToCartesianStateHistory( cartesianStateHistory, frameOrientation, te::TleFitSettings( ) );
            },
            py::arg( "cartesian_state_history" ),
            py::arg( "frame_orientation" ),
            R"doc(

Fit a full-precision numerical TLE to an Earth-centred Cartesian state history using the default fit settings.

The fit minimizes Cartesian position residuals with a damped Levenberg-Marquardt solve. It evaluates a full-precision
SGP4 model using nonsingular equinoctial solve-for parameters and a central-difference Jacobian.

Parameters
----------
cartesian_state_history : dict
    Mapping from epoch to Cartesian state.
frame_orientation : str
    Either "J2000" or "ECLIPJ2000".

Returns
-------
TleFitResult
    The fitted TLE and residual diagnostics.

            )doc" );

    // TLE fitting with explicit settings
    m.def( "fit_tle_to_cartesian_state_history",
           &te::fitTleToCartesianStateHistory,
           py::arg( "cartesian_state_history" ),
           py::arg( "frame_orientation" ),
           py::arg( "settings" ),
           R"doc(

Fit a full-precision numerical TLE to an Earth-centred Cartesian
state history.

The fit minimizes Cartesian position residuals with a damped Levenberg-Marquardt solve. It evaluates a full-precision
SGP4 model using nonsingular equinoctial solve-for parameters and a central-difference Jacobian.

Parameters
----------
cartesian_state_history : dict
    Mapping from epoch to Cartesian state.

frame_orientation : str
    Either "J2000" or "ECLIPJ2000".

settings : TleFitSettings
    Configuration settings for the nonlinear fit.

Returns
-------
TleFitResult
    The fitted TLE and residual diagnostics.

    )doc" );
    /*!
     **************   END EPHEMERIDES  ******************
     */

    py::class_< tudat::environment::IonosphereModel, std::shared_ptr< tudat::environment::IonosphereModel > >( m,
                                                                                                               "IonosphereModel",
                                                                                                               R"doc(
Base class for ionospheric models.

Provides the vertical total electron content (VTEC) in TECU (1 TECU = 1e16 e-/m^2) based on geodetic position
(latitude, longitude in degrees) and time (seconds since J2000 TDB).

This is the base class from which models like ``TabulatedIonosphereModel`` (IONEX-backed) retrieve electron
content data. The model is stored inside a ``Body`` instance (via ``body.get_ionosphere_model()``) and
used internally by ionospheric light-time corrections. It can also be queried directly for VTEC sampling
(e.g., for plotting global ionospheric maps).
)doc" )
            .def( "get_vertical_total_electron_content",
                  &tudat::environment::IonosphereModel::getVerticalTotalElectronContent,
                  py::arg( "latitude" ),
                  py::arg( "longitude" ),
                  py::arg( "time" ),
                  R"doc(

Get the vertical total electron content at a given location and time.

Parameters
----------
latitude : float
    Geodetic latitude [degrees].
longitude : float
    Geodetic longitude [degrees].
time : float
    Time [seconds since J2000 TDB].

Returns
-------
float
    Vertical TEC in TECU (1 TECU = 1e16 electrons/m^2).

)doc" )
            .def( "get_reference_ionosphere_height",
                  &tudat::environment::IonosphereModel::getReferenceIonosphereHeight,
                  R"doc(

Get the reference ionosphere shell height.

Returns
-------
float
    Reference height [m].

)doc" );

    py::class_< tudat::environment::TabulatedIonosphereModel,
                std::shared_ptr< tudat::environment::TabulatedIonosphereModel >,
                tudat::environment::IonosphereModel >( m,
                                                       "TabulatedIonosphereModel",
                                                       R"doc(

Ionospheric model backed by tabulated IONEX global ionosphere map data.

Provides VTEC via 3D interpolation over [time, latitude, longitude]. When RMS/uncertainty
maps are loaded (automatically from IONEX files), they can be queried via
:func:`get_vertical_tec_rms`.

Instances are created internally by
:func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.set_ionosphere_model_from_ionex`
and stored on the Earth body. Access via ``bodies.get("Earth").get_ionosphere_model()``.

)doc" )
            .def( "get_vertical_tec_rms",
                  &tudat::environment::TabulatedIonosphereModel::getVerticalTecRms,
                  py::arg( "latitude" ),
                  py::arg( "longitude" ),
                  py::arg( "time" ),
                  R"doc(

Get the RMS uncertainty of the vertical TEC at a given location and time.

Returns NaN if no RMS data is available (e.g., if the IONEX file did not contain RMS maps).

Parameters
----------
latitude : float
    Geodetic latitude [degrees].
longitude : float
    Geodetic longitude [degrees].
time : float
    Time [seconds since J2000 TDB].

Returns
-------
float
    Vertical TEC RMS in TECU, or NaN if unavailable.

)doc" )
            .def( "has_rms_data",
                  &tudat::environment::TabulatedIonosphereModel::hasRmsData,
                  R"doc(

Check whether RMS/uncertainty data is available.

Returns
-------
bool
    True if RMS maps were loaded from the IONEX file(s).

)doc" );

    py::class_< ta::AtmosphereModel, std::shared_ptr< ta::AtmosphereModel > >( m,
                                                                               "AtmosphereModel",
                                                                               R"doc(

         Object that provides the atmospheric properties of the body.

         Object that provides the atmospheric properties of the body, as a function of altitude, latitude, longitude and time. Depending on the implementation, the
         this dependence may be limited to altitude-only (e.g. standard atmosphere models). This object can be accessed directly by the user to compute atmospheric properties
         outside the loop of the propagation by calling one of its member functions. During the propagation, each body undergoing aerodynamic forces has a :class:`AtmosphericFlightConditions`
         object associated with it (accessed from a boyd through :attr:`~Body.flight_condition`) that links the atmosphere model to the aerodynamic model.

     )doc" )
            .def( "get_density",
                  &ta::AtmosphereModel::getDensity,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream density at a given location.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream density at the given time and location


     )doc" )
            .def( "get_pressure",
                  &ta::AtmosphereModel::getPressure,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream static pressure at a given location.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream static pressure at the given time and location


     )doc" )
            .def( "get_temperature",
                  &ta::AtmosphereModel::getTemperature,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream temperature at a given location.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream temperature at the given time and location


     )doc" )
            .def( "get_speed_of_sound",
                  &ta::AtmosphereModel::getSpeedOfSound,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream speed of sound at a given location.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream speed of sound at the given time and location


     )doc" )
            .def( "get_specific_gas_constant",
                  &ta::AtmosphereModel::getSpecificGasConstant,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the specific gas constant :math:`R` of the atmosphere at a given location.

         The density, pressure and temperature of the atmosphere model follow the ideal gas law, :math:`p = \rho R T`, with this
         value, unless the model takes :math:`R` (or the mean molar mass) from input data that are independent of its density,
         pressure and temperature. How each atmosphere model defines :math:`R`, including these exceptions, is described with its
         settings in the :mod:`~tudatpy.dynamics.environment_setup.atmosphere` module. An error is thrown if the atmosphere model
         does not provide it.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Specific gas constant (in J/(kg K)) at the given time and location


     )doc" )
            .def( "get_ratio_of_specific_heats",
                  &ta::AtmosphereModel::getRatioOfSpecificHeats,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the ratio of specific heats :math:`\gamma` of the atmosphere at a given location.

         The speed of sound of the atmosphere model is :math:`\sqrt{\gamma R T}`, with :math:`\gamma` the ratio of the specific heats at
         constant pressure and constant volume. How each atmosphere model defines :math:`\gamma` is described with its settings in the
         :mod:`~tudatpy.dynamics.environment_setup.atmosphere` module. An error is thrown if the atmosphere model does not provide it.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Ratio of specific heats at the given time and location


     )doc" )
            .def( "get_mean_molar_mass",
                  &ta::AtmosphereModel::getMeanMolarMass,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the mean molar mass of the atmosphere at a given location.

         The mean molar mass :math:`M` is consistent with the specific gas constant :math:`R` given by
         :meth:`~tudatpy.dynamics.environment.AtmosphereModel.get_specific_gas_constant`, :math:`R = R_{u} / M`, with :math:`R_{u}` the
         molar gas constant (:data:`~tudatpy.constants.MOLAR_GAS_CONSTANT`). An error is thrown if the atmosphere model does not
         provide it.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Mean molar mass (in kg/mol) at the given time and location


     )doc" )
            .def( "get_total_number_density",
                  &ta::AtmosphereModel::getTotalNumberDensity,
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream total number density at a given location.

         Parameters
         ----------
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream total number density at the given time and location


     )doc" )
            .def( "get_number_density",
                  py::overload_cast< const ta::AtmosphericCompositionSpecies, const double, const double, const double, const double >(
                          &ta::AtmosphereModel::getNumberDensity ),
                  py::arg( "species" ),
                  py::arg( "altitude" ),
                  py::arg( "longitude" ),
                  py::arg( "latitude" ),
                  py::arg( "time" ),
                  R"doc(

         Function to compute the atmospheric freestream number density of a given specie at a given location.

         Parameters
         ----------
         species : AtmosphericCompositionSpecies
             Atmospheric species for which the number density is to be computed
         altitude : float
             Local altitude above the body surface at which the property is to be computed
         latitude : float
             Geographic latitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         longitude : float
             Geographic longitude (in the body-fixed frame of the body with the atmosphere) at which the property is to be computed
         time : float
             Epoch in seconds since J2000 (TDB) at which the property is to be computed.

         Returns
         -------
         float
             Freestream number density of the requested specie at the given time and location


     )doc" );

    py::class_< ta::NRLMSISE00Atmosphere, std::shared_ptr< ta::NRLMSISE00Atmosphere >, ta::AtmosphereModel >(
            m, "NRLMSISE00Atmosphere", R"doc(

         AtmosphereModel derived class created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.atmosphere.nrlmsise00`.

         The model is created during environment setup and can be accessed through
         :attr:`~Body.atmosphere_model`. Atmospheric properties can be queried using the inherited
         :class:`~AtmosphereModel` methods.

      )doc" )
            .def( py::init< const tudat::input_output::solar_activity::SolarActivityDataMap, const bool, const bool, const bool >( ),
                  py::arg( "solar_activity_data" ),
                  py::arg( "use_ideal_gas_law" ) = true,
                  py::arg( "use_storm_conditions" ) = false,
                  py::arg( "use_anomalous_oxygen" ) = true,
                  R"doc(

         Create an NRLMSISE-00 atmosphere model directly from solar activity data.

         The GTD7 function of NRLMSISE-00 is used to compute the atmospheric density and temperature, from the surface to
         the lower exosphere. The mean molar mass and the ratio of specific heats follow from the number densities of the
         species, with three degrees of freedom for the atoms and five for N2 and O2.

         Parameters
         ----------
         solar_activity_data : dict[float, SolarActivityData]
             Solar activity data for a range of epochs, as produced by :func:`~tudatpy.data_input.environment_data.space_weather.read_solar_activity_data`.
         use_ideal_gas_law : bool, default = True
             Whether to use the ideal gas law to compute the pressure and speed of sound.
         use_storm_conditions : bool, default = False
             Whether to include the geomagnetic storm-time contribution in the model inputs.
         use_anomalous_oxygen : bool, default = True
             Whether to include anomalous oxygen in the computed total mass density (and so in the total number density, mean
             molar mass, ratio of specific heats and mean free path).

      )doc" )
            .def( "set_use_geodetic_latitude", &ta::NRLMSISE00Atmosphere::setUseGeodeticLatitude, R"doc(

         Set whether the atmosphere model uses geodetic latitude.

         When True, geodetic latitude is used when obtaining the coordinates for atmosphere model evaluation; when
         False, geocentric latitude is used.

         Parameters
         ----------
         use_geodetic_latitude : bool
             Whether to use geodetic latitude (True) or geocentric latitude (False).

      )doc" )
            .def( "get_use_geodetic_latitude", &ta::NRLMSISE00Atmosphere::getUseGeodeticLatitude, R"doc(

         Retrieve the latitude convention used by the atmosphere model.

         Returns
         -------
         bool
             True if geodetic latitude is used, or False if geocentric latitude is used.

      )doc" )
            .def( "set_use_utc", &ta::NRLMSISE00Atmosphere::setUseUtc, R"doc(

         Set whether UTC epochs are used for atmosphere model evaluation.

         When True, the epoch is converted to UTC when preparing the time input for the atmosphere model; when False,
         TDB is used.

         Parameters
         ----------
         use_utc : bool
             Whether to use UTC (True) or TDB (False) when evaluating the atmosphere inputs.

      )doc" )
            .def( "get_use_utc", &ta::NRLMSISE00Atmosphere::getUseUtc, R"doc(

         Retrieve whether the atmosphere model uses UTC epochs.

         Returns
         -------
         bool
             True if UTC is used for the time input to the atmosphere model.

      )doc" );

    py::class_< ta::AerodynamicCoefficientInterface, std::shared_ptr< ta::AerodynamicCoefficientInterface > >(
            m,
            "AerodynamicCoefficientInterface",
            R"doc(

         Base class for computing the current aerodynamic coefficients of the body


         Base class for computing the current aerodynamic coefficients of the body. The implementation of the computation
         depends on the choice of aerodynamic coefficient model (see :ref:`aerodynamic_coefficients` for available options).
         During the propagation, this object is automatically updated to the current state by the :class:`~AtmosphericFlightConditions` object.
         The user may override the current aerodynamic coefficients when using, for instance, a custom aerodynamic guidance model
         (see `here <https://docs.tudat.space/en/latest/_src_getting_started/_src_examples/notebooks/propagation/reentry_trajectory.html>`_ for an example).
         using the member functions of this class.





      )doc" )
            .def_property_readonly( "reference_area",
                                    &ta::AerodynamicCoefficientInterface::getReferenceArea,
                                    R"doc(

         **read-only**

         The aerodynamic reference area :math:`A` of the coefficients


         :type: float
      )doc" )
            .def_property_readonly( "current_force_coefficients",
                                    &ta::AerodynamicCoefficientInterface::getCurrentForceCoefficients,
                                    R"doc(

         **read-only**

         The current aerodynamic force coefficients, in the frame defined by the :attr:`~force_coefficient_frame` attribute,
         as computed by the last call to the :meth:`~update_coefficients` function.


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "current_moment_coefficients",
                                    &ta::AerodynamicCoefficientInterface::getCurrentMomentCoefficients,
                                    R"doc(

         **read-only**

         The current aerodynamic moment coefficients, in the frame defined by the :attr:`~moment_coefficient_frame` attribute,
         as computed by the last call to the :meth:`~update_coefficients` function.


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "current_coefficients",
                                    &ta::AerodynamicCoefficientInterface::getCurrentAerodynamicCoefficients,
                                    R"doc(

         **read-only**

         Concatenation of :attr:`~current_force_coefficients` and :attr:`~current_moment_coefficients`


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "force_coefficient_frame",
                                    &ta::AerodynamicCoefficientInterface::getForceCoefficientsFrame,
                                    R"doc(

         **read-only**

         Reference frame in which the  :attr:`~current_force_coefficients` are defined


         :type: AerodynamicCoefficientFrames
      )doc" )
            .def_property_readonly( "moment_coefficient_frame",
                                    &ta::AerodynamicCoefficientInterface::getMomentCoefficientsFrame,
                                    R"doc(

         **read-only**

         Reference frame in which the  :attr:`~current_moment_coefficients` are defined


         :type: AerodynamicCoefficientFrames
      )doc" )
            .def_property_readonly( "independent_variable_names",
                                    &ta::AerodynamicCoefficientInterface::getIndependentVariableNames,
                                    R"doc(

         **read-only**

         List of independent variables from which the aerodynamic coefficients are computed (e.g. required input to :meth:`~update_coefficients` function).


         :type: list[AerodynamicCoefficientsIndependentVariables]
      )doc" )
            .def_property_readonly( "current_control_surface_free_force_coefficients",
                                    &ta::AerodynamicCoefficientInterface::getCurrentControlSurfaceFreeForceCoefficients,
                                    R"doc(

         **read-only**

         Same as :attr:`current_force_coefficients`, but without contribution (if any) from control surfaces


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "current_control_surface_free_moment_coefficients",
                                    &ta::AerodynamicCoefficientInterface::getCurrentControlSurfaceFreeMomentCoefficients,
                                    R"doc(

         **read-only**

         Same as :attr:`current_moment_coefficients`, but without contribution (if any) from control surfaces


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "control_surface_independent_variable_names",
                                    &ta::AerodynamicCoefficientInterface::getControlSurfaceIndependentVariables,
                                    R"doc(

         **read-only**

         List of independent variables from which the aerodynamic coefficients of each control surface are computed, with dictionary key being the control surface name (e.g. required input to :meth:`~update_full_coefficients` function).


         :type: dict[str,list[AerodynamicCoefficientsIndependentVariables]]
      )doc" )
            .def( "current_control_surface_force_coefficient_increment",
                  &ta::AerodynamicCoefficientInterface::getCurrentForceCoefficientIncrement,
                  py::arg( "control_surface_name" ),
                  R"doc(

         Function to get the contribution from a single control surface to the aerodynamic force coefficient, as compute by last call to :meth:`~update_full_coefficients`



         Parameters
         ----------
         control_surface_name : str
             The name of the control surface for which the contribution is to be retrieved

         Returns
         -------
         numpy.ndarray
             Contribution from the requested control surface to the aerodynamic force coefficient





     )doc" )
            .def( "current_control_surface_moment_coefficient_increment",
                  &ta::AerodynamicCoefficientInterface::getCurrentMomentCoefficientIncrement,
                  py::arg( "control_surface_name" ),
                  R"doc(

         Function to get the contribution from a single control surface to the aerodynamic moment coefficients, as compute by last call to :meth:`~update_full_coefficients`



         Parameters
         ----------
         control_surface_name : str
             The name of the control surface for which the contribution is to be retrieved

         Returns
         -------
         numpy.ndarray
             Contribution from the requested control surface to the aerodynamic moment coefficients.





     )doc" )
            .def( "set_control_surface_increments",
                  &ta::AerodynamicCoefficientInterface::setControlSurfaceIncrements,
                  py::arg( "control_surface_list" ),
                  R"doc(

         Set the aerodynamic coefficient increment models for the control surfaces.

         This function replaces the existing collection of control surface increment models.

         Parameters
         ----------
         control_surface_list : dict[str, ControlSurfaceIncrementAerodynamicInterface]
             Dictionary mapping each control surface name to its aerodynamic coefficient increment model.

      )doc" )
            .def( "update_coefficients",
                  &ta::AerodynamicCoefficientInterface::updateCurrentCoefficients,
                  py::arg( "independent_variables" ),
                  py::arg( "time" ),
                  R"doc(

         Function to update the aerodynamic coefficients of the body only


         Function to update the aerodynamic coefficients of the body only (without the control surface contribution),
         based on the current state. This function may be called by the user, but will set *only* the
         :attr:`~current_force_coefficients` and :attr:`~current_moment_coefficients` (while leaving the
         :attr:`~current_control_surface_free_force_coefficients` and :attr:`~current_control_surface_free_moment_coefficients` unchanged)


         Parameters
         ----------
         independent_variables : list[float]
             List of inputs from which the aerodynamic coefficients are to be computed, with each entry corresponding to the
             value of the physical variable defined by the :attr:`independent_variable_names` attribute.

         time : float
             Epoch in seconds since J2000 (TDB).

         Returns
         -------
         None
             This method updates the stored aerodynamic coefficients in place.





     )doc" )
            .def( "update_full_coefficients",
                  &ta::AerodynamicCoefficientInterface::updateFullCurrentCoefficients,
                  py::arg( "independent_variables" ),
                  py::arg( "control_surface_independent_variables" ),
                  py::arg( "time" ),
                  py::arg( "check_force_contribution" ) = true,
                  R"doc(

         Function to update the aerodynamic coefficients, from both the body and its control surfaces


         Function to update the aerodynamic coefficients of both the body and its control surfaces,
         based on the current state. This function will call the :meth:`~update_coefficients` function to update the body coefficients.
         This function may be called by the user, and will set the following attributes:
         :attr:`~current_force_coefficients`, :attr:`~current_moment_coefficients` ,
         :attr:`~current_control_surface_free_force_coefficients` and :attr:`~current_control_surface_free_moment_coefficients`.
         In addition, it will modify the coefficients returned by the :meth:`~current_control_surface_force_coefficient_increment` and
         :meth:`~current_control_surface_moment_coefficient_increment` functions


         Parameters
         ----------
         independent_variables : list[float]
             List of inputs from which the aerodynamic coefficients of the body are to be computed, with each entry corresponding to the
             value of the physical variable defined by the :attr:`independent_variable_names` attribute.

         control_surface_independent_variables : dict[str,list[float]]
             Dictionary of input lists from which the control surface aerodynamic coefficients are to be computed, keyed by control surface name,
             with each entry corresponding to the
             value of the physical variable defined by the :attr:`control_surface_independent_variable_names` attribute.

         time : float
             Epoch in seconds since J2000 (TDB).

         check_force_contribution : bool, default = True
             Boolean that determines if the force contribution to the aerodynamic moments should be added. Note that this input is
             only used if the :attr:`~tudatpy.dynamics.environment_setup.aerodynamic_coefficients.AerodynamicCoefficientSettings.add_force_contribution_to_moments` attribute is set to True.





     )doc" );

    py::class_< ta::AerodynamicCoefficientGenerator< 3, 6 >,
                std::shared_ptr< ta::AerodynamicCoefficientGenerator< 3, 6 > >,
                ta::AerodynamicCoefficientInterface >( m, "AerodynamicCoefficientGenerator36", "<no_doc, only_dec>" );

    py::class_< ta::HypersonicLocalInclinationAnalysis,
                std::shared_ptr< ta::HypersonicLocalInclinationAnalysis >,
                ta::AerodynamicCoefficientGenerator< 3, 6 > >( m, "HypersonicLocalInclinationAnalysis", R"doc(

         Model created by :meth:`~HypersonicLocalInclinationAnalysis.__init__`.

         See the constructor documentation for the vehicle geometry, discretization and local inclination methods.

      )doc" )
            .def( py::init< const std::vector< std::vector< double > >&,
                            const std::shared_ptr< tudat::SurfaceGeometry >,
                            const std::vector< int >&,
                            const std::vector< int >&,
                            const std::vector< bool >&,
                            const std::vector< std::vector< int > >&,
                            const double,
                            const double,
                            const Eigen::Vector3d&,
                            const bool >( ),
                  py::arg( "independent_variable_points" ),
                  py::arg( "body_shape" ),
                  py::arg( "number_of_lines" ),
                  py::arg( "number_of_points" ),
                  py::arg( "invert_orders" ),
                  py::arg( "selected_methods" ),
                  py::arg( "reference_area" ),
                  py::arg( "reference_length" ),
                  py::arg( "moment_reference_point" ),
                  py::arg( "save_pressure_coefficients" ) = false,
                  R"doc(

         Class constructor, taking the shape of the vehicle, and various analysis options as input.


         Parameters
         ----------
         independent_variable_points : list[list[float]]
             List containing three lists, with each sublist containing the data points of each of the
             independent variables for the coefficient generation. The physical meaning of each of the
             three independent variables is: 0 = mach number, 1 = angle of attack, 2 = angle of sideslip.
             Each of the subvectors must be sorted in ascending order.

         body_shape : SurfaceGeometry
             Class that defines the shape of the vehicle as a continuous surface. The local inclination analysis
             discretizes the surface of the vehicle into quadrilateral panels, defined by the other inputs to
             this constructor. In case the :class:`tudat.geometry.SurfaceGeometry` object is made up of multiple
             sub-shapes, different settings may be used for each

         number_of_lines : list[int]
             Number of discretization points in the first independent surface variable of each of the subparts of body_shape.
             The size of this list should match the number of parts of which the body_shape is composed. The first independent
             variable of a subpart typically runs along the longitudinal vehicle direction

         number_of_points : list[int]
             Number of discretization points in the second independent surface variable of each of the subparts of body_shape.
             The size of this list should match the number of parts of which the body_shape is composed. The first independent
             variable of a subpart typically runs along the lateral vehicle direction

         invert_orders : List[ bool ]
             Booleans to denote whether the surface normals of the panels of each discretized body_shape subpart are to be inverted
             (i.e. inward-facing->outward facing or vice versa). The size of this list should match the number of parts of which the body_shape is composed.

         selected_methods : List[ List[ int ] ]
             Double list of selected local inclination methods, the first index (outer list) represents compression or expansion (0 and 1),
             the second index (inner list) denotes the vehicle part index. The size of this inner list should match the number of parts of which the body_shape is composed.
             The int defining the method type is interpreted as follows.
             For the compression methods, the following are available:
             *  0: Newtonian Method.
             *  1: Modified Newtonian.
             *  2 and 3: not available at this moment.
             *  4: Tangent-wedge method.
             *  5: Tangent-cone method.
             *  6: Modified Dahlem-Buck method.
             *  7: VanDyke unified pressure method.
             *  8: Smyth Delta Wing method.
             *  9: Hankey flat surface method
             The expansion method has the following options:
             *  0: Vacuum Pressure coefficient method.
             *  1: Zero Pressure function.
             *  4: High Mach base pressure method.
             *  3 or 5: Prandtl-Meyer method.
             *  6: ACM empirical pressure coefficient.

         reference_area : float
             Reference area used to non-dimensionalize aerodynamic forces and moments.

         moment_reference_point : numpy.ndarray
             Reference point wrt which aerodynamic moments are calculated.

         save_pressure_coefficients : bool
             Boolean denoting whether to save the pressure coefficients that are computed to files





     )doc" )
            .def( "clear_data", &ta::HypersonicLocalInclinationAnalysis::clearData, R"doc(

         Clear the stored local inclination analysis data.

         Clears the coefficient-generation data, cached panel inclinations and pressure coefficients. This function is used
         to release analysis data that are no longer required.

      )doc" );

    py::class_< ta::CustomControlSurfaceIncrementAerodynamicInterface,
                std::shared_ptr< ta::CustomControlSurfaceIncrementAerodynamicInterface >,
                ta::ControlSurfaceIncrementAerodynamicInterface >(
            m, "CustomControlSurfaceIncrementAerodynamicInterface", "<no_doc, only_dec>" )
            .def( py::init< const std::function< Eigen::Vector6d( const std::vector< double >& ) >,
                            const std::vector< ta::AerodynamicCoefficientsIndependentVariables > >( ),
                  py::arg( "coefficient_function" ),
                  py::arg( "independent_variable_names" ),
                  R"doc(

         Create a control-surface interface from ``coefficient_function`` returning six force and moment coefficient
         increments for the specified independent variable values.

         Parameters
         ----------
         coefficient_function : Callable[[list[float]], numpy.ndarray[numpy.float64[6, 1]]]
             Function of the independent-variable values returning the six force and moment coefficient increments.
         independent_variable_names : list[AerodynamicCoefficientsIndependentVariables]
             Types of aerodynamic independent variables, in the order expected by the coefficient function.

      )doc" );

    m.def( "get_default_local_inclination_mach_points",
           &ta::getDefaultHypersonicLocalInclinationMachPoints,
           py::arg( "mach_regime" ) = "Full" );

    m.def( "get_default_local_inclination_angle_of_attack_points", &ta::getDefaultHypersonicLocalInclinationAngleOfAttackPoints, R"doc(

         Retrieve the default angle of attack grid for a hypersonic local inclination analysis.

         Returns
         -------
         list[float]
             Angles of attack, in rad, corresponding to 0 through 50 degrees in steps of 5 degrees.

      )doc" );

    m.def( "get_default_local_inclination_sideslip_angle_points", &ta::getDefaultHypersonicLocalInclinationAngleOfSideslipPoints, R"doc(

         Retrieve the default sideslip angle grid for a hypersonic local inclination analysis.

         Returns
         -------
         list[float]
             Sideslip angles, in rad, corresponding to 0 and 1 degree.

      )doc" );

    m.def( "save_vehicle_mesh_to_file",
           &ta::saveVehicleMeshToFile,
           py::arg( "local_inclination_analysis_object" ),
           py::arg( "output_directory" ),
           py::arg( "output_file_prefix" ) = "",
           R"doc(

 Function to save the mesh used for a hypersonic local inclination analysis to a file.

 Function to save the mesh used for a hypersonic local inclination analysis to a file. This function saves
 two files to the specified directory, with filenames: "ShapeFile.dat" and "SurfaceNormalFile.dat", where these
 files names may be prefixed by an optional string (see below). The first of these files contains four columns defining
 the surface points that define mesh, with Column 0: point index; Column 1: x-position of point; Column 1: y-position of point;
 Column 2: z-position of point. The second file contains four columns with Column 0: point index; Column 1: x-component of surface normal;
 Column 1: y-position of surface normal; Column 2: z-position of surface normal.


 Parameters
 ----------
 local_inclination_analysis_object : HypersonicLocalInclinationAnalysis
     Object used to calculate the aerodynamics of the vehicle

 output_directory : str
     Directory to which the files are to be saved

 output_file_prefix : str, default=''
     Optional prefix of output file names






     )doc" );

    m.def( "get_local_inclination_total_vehicle_area", &ta::getTotalSurfaceArea, py::arg( "local_inclination_analysis_object" ), R"doc(

         Retrieve the total surface area of the vehicle used in a local inclination analysis.

         Parameters
         ----------
         local_inclination_analysis_object : HypersonicLocalInclinationAnalysis
             Local inclination analysis object containing the discretized vehicle geometry.

         Returns
         -------
         float
             Sum of the surface areas of all vehicle parts, in m^2.

      )doc" );

    m.def( "get_local_inclination_mesh", &ta::getVehicleMesh, py::arg( "local_inclination_analysis_object" ), R"doc(

         Retrieve the vehicle mesh points and surface normals used in a local inclination analysis.

         Parameters
         ----------
         local_inclination_analysis_object : HypersonicLocalInclinationAnalysis
             Local inclination analysis object containing the discretized vehicle geometry.

         Returns
         -------
         tuple[list[numpy.ndarray], list[numpy.ndarray]]
             Lists of three-component mesh point coordinates and corresponding panel surface normals, concatenated over
             the vehicle parts. Coordinates are in m, in the frame in which the vehicle geometry is defined.

      )doc" );

    py::class_< tsm::VehicleSystems, std::shared_ptr< tsm::VehicleSystems > >( m, "VehicleSystems", R"doc(

         Object used to store physical (hardware) properties of a vehicle.






      )doc" )
            .def( py::init<>( ), R"doc(Create a VehicleSystems object with its default field values.)doc" )
            .def( "set_control_surface_deflection",
                  &tsm::VehicleSystems::setCurrentControlSurfaceDeflection,
                  py::arg( "control_surface_id" ),
                  py::arg( "deflection_angle" ),
                  R"doc(

         Function to set the current deflection of an aerodynamic control surface.


         Function to set the current deflection of an aerodynamic control surface,
         identified by its name. To set the control surface deflection, the control
         surface has to exist. A control surface is created whenever control surfaces are
         defined in a body's aerodynamic coefficient interface.


         Parameters
         ----------
         control_surface_id : str
             The identified (name) of the given control surface

         deflection_angle : float
             The deflection (in radians) that the control surface is to be set to. This will
             typically influence the aerodynamic coefficients of the vehicle





     )doc" )
            .def( "set_transponder_turnaround_ratio",
                  py::overload_cast< const std::map< std::pair< tba::FrequencyBands, tba::FrequencyBands >, double >& >(
                          &tsm::VehicleSystems::setTransponderTurnaroundRatio ),
                  py::arg( "transponder_ratio_per_uplink_and_downlink_"
                           "frequency_band" ),
                  R"doc(
         Set the transponder turnaround ratio of the vehicle from a dictionary of uplink/downlink frequency band combinations.

         Parameters
         ----------
         transponder_ratio_per_uplink_and_downlink_frequency_band : dict[tuple[FrequencyBands, FrequencyBands], float]
             Turnaround ratio for each (uplink band, downlink band) combination. Requesting the turnaround ratio for a
             combination that is not in the table raises an error.
     )doc" )
            .def( "set_transponder_turnaround_ratio",
                  py::overload_cast< std::function< double( tba::FrequencyBands, tba::FrequencyBands ) > >(
                          &tsm::VehicleSystems::setTransponderTurnaroundRatio ),
                  py::arg( "transponder_ratio_function" ),
                  R"doc(
         Set the transponder turnaround ratio of the vehicle as a function of the uplink and downlink frequency band.

         Parameters
         ----------
         transponder_ratio_function : Callable[[FrequencyBands, FrequencyBands], float]
             Function returning the turnaround ratio for a given uplink and downlink band, for instance
             :func:`~tudatpy.dynamics.environment.dsn_default_turnaround_ratios` or
             :func:`~tudatpy.dynamics.environment.cassini_turnaround_ratios`.
     )doc" )
            .def( "get_transponder_turnaround_ratio_function",
                  &tsm::VehicleSystems::getTransponderTurnaroundRatio,
                  R"doc(
        Get the transponder turnaround ratio of the vehicle as a function of the uplink and downlink frequency band.

        Returns
        -------
        Callable[[FrequencyBands, FrequencyBands], float]
            Function returning the turnaround ratio for a given uplink and downlink band.

     )doc" )
            .def( "set_default_transponder_turnaround_ratio_function",
                  &tsm::VehicleSystems::setDefaultTransponderTurnaroundRatio,
                  R"doc(Retrieve standard, DSN turnaround ratios based on the frequency bands of the link)doc" )
            .def_property( "transponder_delay",
                           &tsm::VehicleSystems::getTransponderDelay,
                           &tsm::VehicleSystems::setTransponderDelay,
                           R"doc(
         Transponder retransmission delay for the vehicle, in seconds.

         :type: float
     )doc" )
            .def( "is_transponder_delay_defined",
                  &tsm::VehicleSystems::isTransponderDelayDefined,
                  R"doc(
         Check whether a transponder retransmission delay has been defined for the vehicle.

         Returns
         -------
         bool
             True if a transponder delay is defined.
     )doc" )
            .def( "set_transmitted_frequency_calculator",
                  &tsm::VehicleSystems::setTransmittedFrequencyCalculator,
                  py::arg( "transmitted_frequency_calculator" ),
                  R"doc(
                    Set the transmitted frequency calculator for the vehicle.
                    This function assigns a frequency calculator to the vehicle, which can be used
                    to determine the frequency transmitted by an onboard station or system.
                    Parameters
                    ----------
                    transmitted_frequency_calculator : TransmittingFrequencyCalculator
                        The frequency calculator object to be associated with the vehicle.
                    )doc" )
            .def( "add_transmitted_frequency_calculator",
                  &tsm::VehicleSystems::addTransmittedFrequencyCalculator,
                  py::arg( "transmitted_frequency_calculator" ),
                  py::arg( "frequency_band" ) = std::nullopt,
                  R"doc(
                    Add a transmitted frequency calculator to the vehicle, combining it with any existing calculator.

                    If a frequency band is provided, the calculator is stored for that band in a
                    :class:`~MultiBandFrequencyInterpolator` (which is created if needed). Piecewise linear calculators
                    for the same band are merged. If no band is provided, the calculator is set (if none exists) or
                    merged with the existing piecewise linear calculator. Band-specific and band-independent calculators
                    cannot be combined. If an exception is raised, the existing calculator is unchanged.

                    The calculator is stored as given (not copied), and later additions are merged into the stored
                    calculator in place. Objects that refer to it, including the calculator passed here, therefore reflect
                    these additions.

                    Parameters
                    ----------
                    transmitted_frequency_calculator : TransmittingFrequencyCalculator
                        The frequency calculator to add.
                    frequency_band : FrequencyBands, optional
                        Frequency band in which the calculator applies.
                    )doc" )
            .def( "get_control_surface_deflection",
                  &tsm::VehicleSystems::getCurrentControlSurfaceDeflection,
                  py::arg( "control_surface_id" ),
                  R"doc(

         Function to retrieve the current deflection of an aerodynamic control surface.


         Function to retrieve the current deflection of an aerodynamic control surface,
         identified by its name. To extract the control surface deflection, the control
         surface has to exist. A control surface is created whenever control surfaces are
         defined in a body's aerodynamic coefficient interface.


         Parameters
         ----------
         control_surface_id : str
             The identified (name) of the given control surface

         Returns
         -------
         float
             Current deflection (in radians) that the control surface





     )doc" )
            .def( "set_reference_point",
                  py::overload_cast< const std::string, const Eigen::Vector3d&, const std::string, const std::string >(
                          &tsm::VehicleSystems::setReferencePointPosition ),
                  py::arg( "reference_point" ),
                  py::arg( "location" ),
                  py::arg( "frame_origin" ) = "",
                  py::arg( "frame_orientation" ) = "",
                  R"doc(

         Set a fixed body-frame location for an antenna or instrument on the vehicle.

         The location is stored as a constant ephemeris with zero body-fixed velocity. An existing entry with the same name
         is replaced.

         Parameters
         ----------
         reference_point : str
             Identifier of the antenna or instrument location.
         location : numpy.ndarray[numpy.float64[3, 1]]
             Cartesian location in the body-fixed frame, in m.
         frame_origin : str, default=""
             Frame origin label stored in the constant ephemeris.
         frame_orientation : str, default=""
             Frame orientation label stored in the constant ephemeris.

      )doc" )
            .def( "set_reference_point",
                  py::overload_cast< const std::string, std::shared_ptr< te::Ephemeris > >(
                          &tsm::VehicleSystems::setReferencePointPosition ),
                  py::arg( "reference_point" ),
                  py::arg( "ephemeris" ),
                  R"doc(

         Set a body-fixed ephemeris for an antenna or instrument on the vehicle.

         The ephemeris defines the position and velocity of the named location relative to the vehicle. An existing entry
         with the same name is replaced.

         Parameters
         ----------
         reference_point : str
             Identifier of the antenna or instrument location.
         ephemeris : Ephemeris
             Ephemeris returning the body-fixed position in m and velocity in m/s of the specified location.

      )doc" )

            .def( "get_engine_model",
                  &tsm::VehicleSystems::getEngineModel,
                  py::arg( "engine_name" ),
                  R"doc(

         Function to retrieve an engine model from the vehicle



         Parameters
         ----------
         engine_name : str
             The identifier for the engine model that is to be retrieved

         Returns
         -------
         EngineModel
             Model for the engine that is requested





     )doc" )
            .def( "set_timing_system", &tsm::VehicleSystems::setTimingSystem, py::arg( "timing_system" ), R"doc(

         Assign a timing system to the vehicle.

         Parameters
         ----------
         timing_system : TimingSystem
             Timing system defining the vehicle clock errors.

      )doc" )
            .def( "get_camera",
                  &tsm::VehicleSystems::getCamera,
                  py::arg( "camera_name" ),
                  R"doc(

            This function extracts a camera object from the body.

            This function extracts a camera object, for a camera of a given name, from the body.
            If no camera of this name exists, an exception is thrown.

            Parameters
            ----------
            camera_name : str
                Name of the camera that is to be retrieved.
            Returns
            -------
            Camera
                Camera object of the camera of requested name
        )doc" )
            .def_property_readonly( "camera_dict",
                                    &tsm::VehicleSystems::getCameraMap,
                                    R"doc(

         Dictionary of all cameras that exist in the body, with dictionary key being the name of the camera,
         and the camera object the value of the dictionary.

         :type: dict[str, Camera]
        )doc" );

    m.def( "dsn_default_turnaround_ratios",
           &tsm::getDsnDefaultTurnaroundRatios,
           py::arg( "uplink_band" ),
           py::arg( "downlink_band" ),
           R"doc(

        Get the default DSN turnaround ratio for given uplink and downlink bands, according to :cite:p:`moyer2005`, table 13-1.

        Parameters
        ----------
        uplink_band : FrequencyBands
            Uplink frequency band.
        downlink_band : FrequencyBands
            Downlink frequency band.

        Returns
        -------
        float
            The turnaround ratio.
        )doc" );

    m.def( "cassini_turnaround_ratios",
           &tsm::getCassiniTurnaroundRatio,
           py::arg( "uplink_band" ),
           py::arg( "downlink_band" ),
           R"doc(

        Get the Cassini turnaround ratio for given uplink and downlink bands.

        This function returns the specific Ka-band turnaround ratio for Cassini if both bands are Ka-band,
        otherwise it falls back to the DSN default turnaround ratios (:cite:p:`moyer2005`, section 13.2.2).

        Parameters
        ----------
        uplink_band : FrequencyBands
            Uplink frequency band.
        downlink_band : FrequencyBands
            Downlink frequency band.

        Returns
        -------
        float
            The turnaround ratio.
        )doc" );

    py::class_< tss::RigidBodyProperties, std::shared_ptr< tss::RigidBodyProperties > >( m, "RigidBodyProperties", R"doc(

         Object that defines the mass, center of mass, and inertia tensor (and its time derivative) as a function of time.

         Object that defines the mass, center of mass, and inertia tensor (and its time derivative) as a function of time, typically used for evaluation of torques and non-conservative forces
         in numerical state propagation. Note that this object does *not* define properties of a gravity field (it defines the inertial mass rather than the gravitational mass).
         When these properties are derived from the body's gravity field, they are recomputed from the gravity field by the ``update`` function.

      )doc" )
            .def( "update",
                  &tss::RigidBodyProperties::update,
                  py::arg( "time" ),
                  R"doc(

         Function to update the body properties to the current time. This function is called automatically during a propagation loop.
         In case these properties are not time-dependent (e.g. when using the :func:`~tudatpy.dynamics.environment_setup.rigid_body.constant_rigid_body_properties` settings)
         this function does nothing (since no update is needed).

         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) to which this object is to be updated.

         Returns
         -------

      )doc" )
            .def_property_readonly( "current_mass",
                                    &tss::RigidBodyProperties::getCurrentMass,
                                    R"doc(

         Mass of the object, as set by the latest call to the ``update`` function of this object.
      )doc" )
            .def_property_readonly( "current_center_of_mass",
                                    &tss::RigidBodyProperties::getCurrentCenterOfMass,
                                    R"doc(

         Position of the center of mass of the object (in the body-centered, body-fixed frame), as set by the latest call to the ``update`` function of this object.

      )doc" )
            .def_property_readonly( "current_inertia_tensor",
                                    &tss::RigidBodyProperties::getCurrentInertiaTensor,
                                    R"doc(

        Inertia tensor of the object (with axes along those of the body-fixed frame), as set by the latest call to the ``update`` function of this object.
        An exception is thrown if no inertia tensor is defined (see ``inertia_tensor_available``).

        :type: numpy.ndarray[numpy.float64[3, 3]]
      )doc" )
            .def_property_readonly( "current_inertia_tensor_derivative",
                                    &tss::RigidBodyProperties::getCurrentDerivativeInertiaTensor,
                                    R"doc(

        Time derivative of the inertia tensor of the object (with axes along those of the body-fixed frame), as set by the latest call to the ``update`` function of this object.
        An exception is thrown if no inertia tensor derivative is defined (see ``inertia_tensor_derivative_available``).

        :type: numpy.ndarray[numpy.float64[3, 3]]
      )doc" )
            .def_property_readonly( "inertia_tensor_available",
                                    &tss::RigidBodyProperties::isInertiaTensorAvailable,
                                    R"doc(

        Boolean denoting whether these properties define an inertia tensor. For properties derived from a gravity field, this is
        the case for a polyhedron field, and for a spherical harmonic field with degree 2 coefficients and a defined scaled mean moment of inertia.

        :type: bool
      )doc" )
            .def_property_readonly( "inertia_tensor_derivative_available",
                                    &tss::RigidBodyProperties::isInertiaTensorDerivativeAvailable,
                                    R"doc(

        Boolean denoting whether these properties define a time derivative of the inertia tensor.

        :type: bool
      )doc" );

    timing_system.doc( ) = R"doc(

         Clock model combining polynomial drift and optional stochastic noise over successive time arcs. See the
         TimingSystem constructors for arc boundaries and coefficient definitions.

      )doc";
    timing_system
            .def(  // ctor 1
                    py::init< const std::vector< tudat::Time >,
                              const std::vector< double >,
                              const std::function< std::function< double( const double ) >( const double, const double, const double ) >,
                              const double >( ),
                    py::arg( "arc_times" ),
                    py::arg( "all_arcs_polynomial_drift_coefficients" ) = std::vector< double >( ),
                    py::arg_v( "clock_noise_generation_function",
                               std::function< std::function< double( const double ) >( const double, const double, const double ) >( ),
                               "None" ),
                    py::arg( "clock_noise_time_step" ) = 1.0E-3,
                    R"doc(

         Create a timing system with common polynomial drift coefficients on the specified time arcs, optional clock
         noise generation and noise sampling interval in seconds.

         Parameters
         ----------
         arc_times : list[Time]
             Clock arc boundaries in seconds since J2000, with one more boundary than the number of arcs.
         all_arcs_polynomial_drift_coefficients : list[float], default = []
             Polynomial clock-drift coefficients, ordered by increasing power of elapsed time and shared by all arcs.
         clock_noise_generation_function : Callable[[float, float, float], Callable[[float], float]], default = None
             Optional function of arc start time, arc end time and sampling step, returning a function of time that evaluates clock noise in seconds.
         clock_noise_time_step : float, default = 1.0E-3
             Sampling interval for clock-noise generation, in seconds.

      )doc" )
            .def(  // ctor 2
                    py::init< const std::vector< tudat::Time >,
                              const std::vector< std::vector< double > >,
                              const std::function< std::function< double( const double ) >( const double, const double, const double ) >,
                              const double >( ),
                    py::arg( "arc_times" ),
                    py::arg( "polynomial_drift_coefficients" ),
                    py::arg_v( "clock_noise_generation_function",
                               std::function< std::function< double( const double ) >( const double, const double, const double ) >( ),
                               "None" ),
                    py::arg( "clock_noise_time_step" ) = 1.0E-3,
                    R"doc(

         Create a timing system with separate polynomial drift coefficients on each specified time arc, optional clock
         noise generation and noise sampling interval in seconds.

         Parameters
         ----------
         arc_times : list[Time]
             Clock arc boundaries in seconds since J2000, with one more boundary than the number of arcs.
         polynomial_drift_coefficients : list[list[float]]
             Polynomial clock-drift coefficients for each arc, ordered by increasing power of elapsed time within the arc.
         clock_noise_generation_function : Callable[[float, float, float], Callable[[float], float]], default = None
             Optional function of arc start time, arc end time and sampling step, returning a function of time that evaluates clock noise in seconds.
         clock_noise_time_step : float, default = 1.0E-3
             Sampling interval for clock-noise generation, in seconds.

      )doc" )
            .def(  // ctor 3
                    py::init< const std::vector< std::vector< double > >,
                              const std::vector< std::function< double( const double ) > >,
                              const std::vector< tudat::Time > >( ),
                    py::arg( "polynomial_drift_coefficients" ),
                    py::arg( "stochastic_clock_noise_functions" ),
                    py::arg( "arc_times" ),
                    R"doc(

         Create a timing system from separate polynomial drift coefficients and stochastic noise functions for the
         specified time arcs.

         Parameters
         ----------
         polynomial_drift_coefficients : list[list[float]]
             Polynomial clock-drift coefficients for each arc, ordered by increasing power of elapsed time within the arc.
         stochastic_clock_noise_functions : list[Callable[[float], float]]
             One function per arc returning the stochastic clock error, in seconds, from the epoch.
         arc_times : list[Time]
             Clock arc boundaries in seconds since J2000, with one more boundary than the number of arcs.

      )doc" );

    engine_model.def_property_readonly( "thrust_magnitude_calculator", &tsm::EngineModel::getThrustMagnitudeWrapper, R"doc(

         **read-only**

         Thrust magnitude calculator associated with this engine. This object supplies the engine thrust magnitude and mass flow rate.

         :type: tudatpy.dynamics.propagation.ThrustMagnitudeWrapper

      )doc" );

    /*!
     **************   FLIGHT CONDITIONS AND ASSOCIATED FUNCTIONALITY
     *******************
     */

    py::class_< trf::AerodynamicAngleCalculator, std::shared_ptr< trf::AerodynamicAngleCalculator > >(
            m, "AerodynamicAngleCalculator", R"doc(

         Object to calculate (aerodynamic) orientation angles, and frame transformations,
         from current vehicle state.


         Object to calculate (aerodynamic) orientation angles (list given by the :class:`~AerodynamicsReferenceFrameAngles` enum)
         and transformations between frames (list given by the :class:`~AerodynamicsReferenceFrames` enum) from current vehicle state.





      )doc" )
            .def( "get_rotation_matrix_between_frames",
                  &trf::AerodynamicAngleCalculator::getRotationMatrixBetweenFrames,
                  py::arg( "original_frame" ),
                  py::arg( "target_frame" ),
                  R"doc(

         Function to get the rotation matrix between two frames.


         Function to get the rotation matrix between two frames. This function
         is meant to be used only *during* a numerical propagation, in particular
         for the definition of a custom (e.g. guidance) model.


         Parameters
         ----------
         original_frame : AerodynamicsReferenceFrames
             The frame :math:`A` from which the rotation matrix is to be calculated

         target_frame : AerodynamicsReferenceFrames
             The frame :math:`B` to which the rotation matrix is to be calculated

         Returns
         -------
         numpy.ndarray
             Rotation matrix :math:`\mathbf{R}^{B/A}` from frame :math:`A` to frame `B`





     )doc" )
            .def( "get_angle",
                  &trf::AerodynamicAngleCalculator::getAerodynamicAngle,
                  py::arg( "angle_type" ),
                  R"doc(

         Function to get a single orientation angle


         Function to get a single orientation angle. This function
         is meant to be used only *during* a numerical propagation, in particular
         for the definition of a custom (e.g. guidance) model.


         Parameters
         ----------
         original_frame : AerodynamicsReferenceFrameAngles
             The identifier for the angle that is to be returned

         Returns
         -------
         double
             Value of requested angle





     )doc" );

    py::class_< ta::FlightConditions, std::shared_ptr< ta::FlightConditions > >( m, "FlightConditions", R"doc(

         Object that calculates various state-derived quantities typically
         relevant for flight dynamics.


         Object that calculates various state-derived quantities typically
         relevant for flight dynamics, such as latitude, longitude,
         altitude, etc. It also contains an
         :py:class:`~AerodynamicAngleCalculator` that computes derived
         angles (flight path, heading angle, etc.). This object is limited
         to non-atmospheric flight. For flight through Body objects
         endowed with an atmosphere model, the derived class
         :py:class:`~AtmosphericFlightConditions` is used. This object is
         stored inside a Body object, and represents the flight conditions
         of a single body w.r.t. a single central body.





      )doc" )
            //            .def(py::init<
            //                 const
            //                 std::shared_ptr<tudat::basic_astrodynamics::BodyShapeModel>,
            //                 const
            //                 std::shared_ptr<tudat::reference_frames::AerodynamicAngleCalculator>>(),
            //                 py::arg("shape_model"),
            //                 py::arg("aerodynamic_angle_calculator") =
            //                 std::shared_ptr<
            //                 tr::AerodynamicAngleCalculator>())
            .def( "update_conditions", &ta::FlightConditions::updateConditions, py::arg( "current_time" ), R"doc(

         Update the flight conditions at the requested time.

         The flight conditions are evaluated from the current body states and environment models. This function updates
         the stored quantities exposed by the flight conditions object; it does not propagate the body states.

         Parameters
         ----------
         current_time : float
             Epoch at which the flight conditions are evaluated, in seconds since J2000.

      )doc" )
            .def_property_readonly( "aerodynamic_angle_calculator",
                                    &ta::FlightConditions::getAerodynamicAngleCalculator,
                                    R"doc(

         **read-only**

         The object that is responsible for computing various relevant
         flight dynamics angles and frame rotations.


         :type: AerodynamicAngleCalculator
      )doc" )
            .def_property_readonly( "longitude",
                                    &ta::FlightConditions::getCurrentLongitude,
                                    R"doc(

         **read-only**

         The body-fixed longitude of the body w.r.t. its central body.


         :type: float
      )doc" )
            .def_property_readonly( "latitude",
                                    &ta::FlightConditions::getCurrentLatitude,
                                    R"doc(

         **read-only**

         The body-fixed geographic latitude of the body w.r.t. its
         central body.


         :type: float
      )doc" )
            .def_property_readonly( "geodetic_latitude",
                                    &ta::FlightConditions::getCurrentGeodeticLatitude,
                                    R"doc(

         **read-only**

         The body-fixed geographic latitude of the body w.r.t. its
         central body.


         :type: float
      )doc" )
            .def_property_readonly( "time", &ta::FlightConditions::getCurrentTime, R"doc(

         **read-only**

         The current time, at which this object was last updated


         :type: float
      )doc" )
            .def_property_readonly( "body_centered_body_fixed_state",
                                    &ta::FlightConditions::getCurrentBodyCenteredBodyFixedState,
                                    R"doc(

         **read-only**

         Cartesian translational state, expressed in a frame centered
         at, and fixed to, the central body. Note that, due to the
         rotation of the central body, the norm of the body-fixed,
         body-centered, velocity differs from the norm of the inertial
         body-centered velocity.


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "altitude",
                                    &ta::FlightConditions::getCurrentAltitude,
                                    R"doc(

         **read-only**

         The current time, at which this object was last updated


         :type: float
      )doc" );

    py::class_< ta::AtmosphericFlightConditions, std::shared_ptr< ta::AtmosphericFlightConditions >, ta::FlightConditions >(
            m, "AtmosphericFlightConditions", R"doc(

         Object that calculates various state-derived quantities typically
         relevant for flight dynamics, for flight in an atmosphere.


         Object that calculates various state-derived quantities typically
         relevant for flight dynamics, for flight in an atmosphere, such
         as latitude,  longitude, altitude, density, Mach number etc. It
         also contains an ``AerodynamicAngleCalculator`` that computes
         derived angles (flight path, heading angle, etc.). This object is
         derived from ``FlightConditions``, which performs computations for
         non-atmospheric flight only. This object is stored inside a Body
         object, and represents the flight conditions of a single body
         w.r.t. a single central body.





      )doc" )
            .def_property_readonly( "density",
                                    &ta::AtmosphericFlightConditions::getCurrentDensity,
                                    R"doc(

         **read-only**

         The freestream atmospheric density at the body's current
         location.


         :type: float
      )doc" )
            .def_property_readonly( "temperature",
                                    &ta::AtmosphericFlightConditions::getCurrentFreestreamTemperature,
                                    R"doc(

         **read-only**

         The freestream atmospheric temperature at the body's current
         location.


         :type: float
      )doc" )
            .def_property_readonly( "dynamic_pressure",
                                    &ta::AtmosphericFlightConditions::getCurrentDynamicPressure,
                                    R"doc(

         **read-only**

         The freestream atmospheric dynamic pressure at the body's
         current location.


         :type: float
      )doc" )
            .def_property_readonly( "pressure",
                                    &ta::AtmosphericFlightConditions::getCurrentPressure,
                                    R"doc(

         **read-only**

         The freestream atmospheric static pressure at the body's
         current location.


         :type: float
      )doc" )
            .def_property_readonly( "airspeed",
                                    &ta::AtmosphericFlightConditions::getCurrentAirspeed,
                                    R"doc(

         **read-only**

         The airspeed of the body w.r.t. the atmosphere.


         :type: float
      )doc" )
            .def_property_readonly( "mach_number",
                                    &ta::AtmosphericFlightConditions::getCurrentMachNumber,
                                    R"doc(

         **read-only**

         The freestream Mach number of the body.


         :type: float
      )doc" )
            .def_property_readonly( "airspeed_velocity",
                                    &ta::AtmosphericFlightConditions::getCurrentAirspeedBasedVelocity,
                                    R"doc(

         **read-only**

         The velocity vector of the body w.r.t. the freestream
         atmosphere (e.g. vectorial counterpart of airspeed).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "speed_of_sound",
                                    &ta::AtmosphericFlightConditions::getCurrentSpeedOfSound,
                                    R"doc(

         **read-only**

         The freestream atmospheric speed of sound at the body's current
         location.


         :type: float
      )doc" )
            .def_property_readonly( "aero_coefficient_independent_variables",
                                    &ta::AtmosphericFlightConditions::getAerodynamicCoefficientIndependentVariables,
                                    R"doc(

         **read-only**

         List of current values of independent variables of aerodynamic
         coefficients. This list is only defined if the body has an
         :py:class:`~AerodynamicCoefficientInterface` that has
         dependencies on environmental variables (e.g. Mach number,
         angle of attack, etc.).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly(
                    "control_surface_aero_coefficient_independent_"
                    "variables",
                    &ta::AtmosphericFlightConditions::getControlSurfaceAerodynamicCoefficientIndependentVariables,
                    R"doc(

         **read-only**

         List of lists current values of independent variables of
         aerodynamic coefficients for control surfaces. The outer list
         defines the control surface, the inner list the values of the
         independent variables. This list is only defined if the body
         has an :py:class:`~AerodynamicCoefficientInterface` with
         control surfaces that have dependencies on environmental
         variables (e.g. Mach number, angle of attack, etc.).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "aerodynamic_coefficient_interface",
                                    &ta::AtmosphericFlightConditions::getAerodynamicCoefficientInterface,
                                    R"doc(

         **read-only**

         Object extracted from the same Body object as this
         :py:class:`~AtmosphericFlightConditions` object, which defines
         the aerodynamic coefficients.


         :type: AerodynamicCoefficientInterface
      )doc" );

    /*!
     **************   ROTATION MODELS  ******************
     */

    py::enum_< te::EarthOrientationIntermediateFrame >( m, "EarthOrientationIntermediateFrame", R"doc(

         Intermediate frame in the IERS Earth-orientation rotation chain.

         The ``icrs`` value denotes the GCRS-side endpoint of the IERS 2010 ITRS->TIRS->CIRS->GCRS rotation sequence used by Tudat's high-accuracy Earth rotation model.

     )doc" )
            .value( "itrs",
                    te::EarthOrientationIntermediateFrame::itrs,
                    R"doc(International Terrestrial Reference System, fixed to the rotating Earth.)doc" )
            .value( "tirs", te::EarthOrientationIntermediateFrame::tirs, R"doc(Terrestrial Intermediate Reference System.)doc" )
            .value( "cirs", te::EarthOrientationIntermediateFrame::cirs, R"doc(Celestial Intermediate Reference System.)doc" )
            .value( "icrs", te::EarthOrientationIntermediateFrame::icrs, R"doc(International Celestial Reference System.)doc" );

    py::class_< te::RotationalEphemeris, std::shared_ptr< te::RotationalEphemeris > >( m, "RotationalEphemeris", R"doc(

         Object that stores the rotational state of the bodies.


         Object that stores the rotational state of the bodies. This object can be used to calculate rotation matrices,
         which are used to transform coordinates between reference frames.





      )doc" )
            .def( "body_fixed_to_inertial_rotation",
                  &te::RotationalEphemeris::getRotationMatrixToBaseFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get rotation matrix from body-fixed frame to inertial frame over time.


         Function to get rotation matrix from body-fixed (target) frame to inertial (base) frame over time.
         The calculation of this rotation matrix depends on the specific rotation model that has been defined,
         either from an a priori definition (see :ref:`rotation_model` submodule) or from processing
         the results of propagation of the rotational equations of motion.


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the rotation matrix is evaluated.

         Returns
         -------
         numpy.ndarray
             Rotation matrix :math:`\mathbf{R}^{I/B}` from body-fixed frame :math:`B` to inertial frame `I`





     )doc" )
            .def( "time_derivative_body_fixed_to_inertial_rotation",
                  &te::RotationalEphemeris::getDerivativeOfRotationToBaseFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get time derivative of rotation matrix from body-fixed frame to inertial frame over time.


         Function to get time derivative of rotation matrix from body-fixed frame to inertial frame over time (see ``body_fixed_to_inertial_rotation``),
         denoted :math:`\dot{\mathbf{R}}^{(I/B)}`,


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the rotation matrix derivative is evaluated.

         Returns
         -------
         numpy.ndarray
             Rotation matrix :math:`\dot{\mathbf{R}}^{I/B}` from body-fixed frame :math:`B` to inertial frame `I`





     )doc" )
            .def( "inertial_to_body_fixed_rotation",
                  &te::RotationalEphemeris::getRotationMatrixToTargetFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get rotation matrix from inertial frame to body-fixed frame over time.


         Function computes the inverse (equal to transpose) rotation of the ``body_fixed_to_inertial_rotation`` function.


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the rotation matrix is evaluated.





     )doc" )
            .def( "time_derivative_inertial_to_body_fixed_rotation",
                  &te::RotationalEphemeris::getDerivativeOfRotationToTargetFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get time derivative of rotation matrix from inertial frame to body-fixed frame over time.


         Function to get time derivative of rotation matrix from inertial frame to body-fixed frame over time (see ``inertial_to_body_fixed_rotation``),
         denoted :math:`\dot{\mathbf{R}}^{(B/I)}`,


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the rotation matrix derivative is evaluated.

         Returns
         -------
         numpy.ndarray
             Rotation matrix :math:`\dot{\mathbf{R}}^{B/I}` from inertial frame `I` to body-fixed frame :math:`B`





     )doc" )
            .def( "angular_velocity_in_body_fixed_frame",
                  &te::RotationalEphemeris::getRotationalVelocityVectorInTargetFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get the body's angular velocity vector, expressed in the body-fixed frame.


         Function to get the body's angular velocity vector :math:`\boldsymbol{\omega}^{(B)}`, expressed in the body-fixed frame :math:`B`.
         The calculation of the angular velocity depends on the specific rotation model that has been defined,
         either from an a priori definition (see :ref:`rotation_model` submodule) or from processing
         the results of propagation of the rotational equations of motion.
         Note that when numerically propagating rotational dynamics, this angular velocity vector is typically directly defined
         in the last three entries of the state vector.


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the angular velocity vector is evaluated.

         Returns
         -------
         numpy.ndarray
             Angular velocity vector of the body  :math:`\boldsymbol{\omega}^{(B)}` expressed in the body-fixed frame :math:`B`





     )doc" )
            .def( "angular_velocity_in_inertial_frame",
                  &te::RotationalEphemeris::getRotationalVelocityVectorInBaseFrame,
                  py::arg( "time" ),
                  R"doc(

         Function to get the body's angular velocity vector, expressed in the inertial frame.


         Function to get the body's angular velocity vector :math:`\boldsymbol{\omega}^{(I)}`, expressed in the body-fixed frame :math:`I`.
         This quantity is computed from :math:`\mathbf{R}^{I/B}\boldsymbol{\omega}^{(B)}`, see the ``angular_velocity_in_body_fixed_frame`` and
         ``body_fixed_to_inertial_rotation`` functions.


         Parameters
         ----------
         time : float
             Epoch in seconds since J2000 (TDB) at which the angular velocity vector is evaluated.

         Returns
         -------
         numpy.ndarray
             Angular velocity vector of the body  :math:`\boldsymbol{\omega}^{(B)}` expressed in the body-fixed frame :math:`B`





     )doc" )
            .def_property_readonly( "body_fixed_frame_name",
                                    &te::RotationalEphemeris::getTargetFrameOrientation,
                                    R"doc(

         **read-only**

         The identifier of the body-fixed frame, used in other parts of the simulation to identify it.


         :type: str
      )doc" )
            .def_property_readonly( "inertial_frame_name",
                                    &te::RotationalEphemeris::getBaseFrameOrientation,
                                    R"doc(

         **read-only**

         The identifier of the inertial frame, used in other parts of the simulation to identify it.


         :type: str
      )doc" );

    m.def( "transform_to_inertial_orientation",
           &te::transformStateToInertialOrientation< double, double >,
           py::arg( "state_in_body_fixed_frame" ),
           py::arg( "current_time" ),
           py::arg( "rotational_ephemeris" ),
           R"doc(

 Function to convert a Cartesian state vector from a body-fixed to an inertial frame

 Function to convert a Cartesian state vector from a body-fixed to an inertial frame, using a :class:`~tudatpy.dynamics.environment.RotationalEphemeris`
 object as a model for the rotation. The body-fixed frame from which the conversion takes place is the :attr:`~tudatpy.dynamics.environment.RotationalEphemeris.body_fixed_frame_name` frame,
 the (assumedly) inertial frame to which the conversion is done is :attr:`~tudatpy.dynamics.environment.RotationalEphemeris.inertial_frame_name`.

 This function calls :func:`~tudatpy.astro.element_conversion.rotate_state_to_frame` (with frame :math:`A` the inertial frame, and frame :math:`B` the body-fixed frame). The present function
 computes the required rotation matrix and its time derivative from the ``rotational_ephemeris`` input given here.

 Parameters
 ----------
 state_in_body_fixed_frame : numpy.ndarray[numpy.float64[6, 1]]
     Cartesian state (position and velocity) in the body-fixed frame

 current_time : float
     Epoch in seconds since J2000 (TDB) at which the transformation is to be computed.

 rotational_ephemeris : RotationalEphemeris
     Boy rotation model that is to be used to convert the body-fixed state to inertial state

 Returns
 -------
 numpy.ndarray[numpy.float64[6, 1]]
     Cartesian state transformed to inertial frame, using ``rotational_ephemeris`` model, from body-fixed ``state_in_body_fixed_frame``






     )doc" );

    py::class_< te::LongitudeLibrationCalculator, std::shared_ptr< te::LongitudeLibrationCalculator > >(
            m, "LongitudeLibrationCalculator", R"doc(

         Base class for calculating longitudinal libration angles.

         Object used by :class:`~SynchronousRotationalEphemeris` to add longitudinal libration to the synchronous orientation.

      )doc" );

    py::class_< te::DirectLongitudeLibrationCalculator,
                std::shared_ptr< te::DirectLongitudeLibrationCalculator >,
                te::LongitudeLibrationCalculator >( m, "DirectLongitudeLibrationCalculator", R"doc(

         Calculator for adding direct longitudinal libration to synchronous rotation.

         See :func:`~tudatpy.dynamics.environment_setup.rotation_model.synchronous` for the mathematical model
         and the definition of ``scaled_libration_amplitude``. Assign this calculator to
         :attr:`~SynchronousRotationalEphemeris.libration_calculator` on the resulting rotation model.

      )doc" )
            .def( py::init< const double >( ),
                  py::arg( "scaled_libration_amplitude" ),
                  R"doc(

         Create a direct longitude libration model with the specified scaled libration amplitude.

         Parameters
         ----------
         scaled_libration_amplitude : float
             Dimensionless amplitude :math:`A` in the angle model documented in :func:`~tudatpy.dynamics.environment_setup.rotation_model.synchronous`.

      )doc" );

    py::class_< te::SynchronousRotationalEphemeris, std::shared_ptr< te::SynchronousRotationalEphemeris >, te::RotationalEphemeris >(
            m, "SynchronousRotationalEphemeris", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.synchronous`.

      )doc" )
            .def_property( "libration_calculator",
                           &te::SynchronousRotationalEphemeris::getLongitudeLibrationCalculator,
                           &te::SynchronousRotationalEphemeris::setLibrationCalculation,
                           R"doc(

         Model used to compute the longitudinal libration added to the synchronous rotation.

         :type: LongitudeLibrationCalculator

      )doc" );

    py::class_< te::AerodynamicAngleRotationalEphemeris,
                std::shared_ptr< te::AerodynamicAngleRotationalEphemeris >,
                te::RotationalEphemeris >( m, "AerodynamicAngleRotationalEphemeris", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.aerodynamic_angle_based`,
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.zero_pitch_moment_aerodynamic_angle_based`.

      )doc" )
            .def( "reset_aerodynamic_angle_function", &te::AerodynamicAngleRotationalEphemeris::setAerodynamicAngleFunction, R"doc(

         Reset the function defining the aerodynamic orientation angles.

         Parameters
         ----------
         aerodynamic_angle_function : Callable[[float], numpy.ndarray[numpy.float64[3, 1]]]
             Function returning angle of attack, sideslip angle and bank angle, in rad, from time in seconds since J2000.

      )doc" );

    py::class_< teo::EarthOrientationAnglesCalculator, std::shared_ptr< teo::EarthOrientationAnglesCalculator > >(
            m, "EarthOrientationAnglesCalculator", R"doc(

         Object for computing high-accuracy Earth orientation angles

     )doc" )
            .def( "get_gcrs_to_itrs_rotation_angles",
                  &teo::EarthOrientationAnglesCalculator::getRotationAnglesFromItrsToGcrs< TIME_TYPE >,
                  py::arg( "epoch" ),
                  py::arg( "time_scale" ) = tba::tdb_scale,
                  R"doc(

         Function to compute high-accuracy Earth orientation angles

         Function to compute high-accuracy Earth orientation angle quantities :math:`X,Y,s,x_{p},y_{p}` and UT1 (from which :math:`\theta_{E}` is computed)
         as described in :func:`~tudatpy.dynamics.environment_setup.rotation_model.gcrs_to_itrs`

         Parameters
         ----------
         epoch : astro.time_representation.Time
             Time object representing seconds since J2000 at which the Earth orientation angles are to be compute
         time_scale : TimeScales
             Time scale in which the input epoch is given

         Returns
         -------
         tuple[numpy.ndarray[numpy.float64[5, 1]], astro.time_representation.Time]
             Pair (tuple of size two) with the first entry a list of orientation angles :math:`X,Y,s,x_{p},y_{p}` (in that order) and the second entry the current UT1.

     )doc" );

    py::class_< te::GcrsToItrsRotationModel, std::shared_ptr< te::GcrsToItrsRotationModel >, te::RotationalEphemeris >(
            m, "GcrsToItrsRotationModel", R"doc(

         Object for high-accuracy GCRS<->ITRS rotation.

         Object derived from :class:`~RotationalEphemeris` that implements the high-accuracy GCRS<->ITRS rotation as per the IERS 2010 Conventions. The details of the model are described in
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.gcrs_to_itrs`
         With the exception of :math:`s'`, the list of angles used to compute the full rotation are computed by an object of type :class:`~EarthOrientationAnglesCalculator` (which can be retrieved from this rotation model
         through :attr:`~GcrsToItrsRotationModel.angles_calculator`.

     )doc" )
            .def_property_readonly( "angles_calculator",
                                    &te::GcrsToItrsRotationModel::getAnglesCalculator,
                                    R"doc(

         **read-only**

         Object that computes the Earth rotation angles :math:`X,Y,s,\theta_{E},x_{p},y_{p}`


         :type: EarthOrientationAnglesCalculator

     )doc" )
            .def(
                    "get_rotation_between_intermediate_frames",
                    []( te::GcrsToItrsRotationModel& self,
                        const te::EarthOrientationIntermediateFrame originalFrame,
                        const te::EarthOrientationIntermediateFrame targetFrame,
                        const double epoch ) {
                        return self.getRotationBetweenIntermediateFrames( originalFrame, targetFrame, epoch ).toRotationMatrix( );
                    },
                    py::arg( "original_frame" ),
                    py::arg( "target_frame" ),
                    py::arg( "epoch" ),
                    R"doc(

         Function to compute a rotation matrix between two IERS Earth-orientation intermediate frames.


         Parameters
         ----------
         original_frame : EarthOrientationIntermediateFrame
             Frame from which the rotation is computed.
         target_frame : EarthOrientationIntermediateFrame
             Frame to which the rotation is computed.
         epoch : float
             Seconds since J2000 at which the rotation matrix is evaluated.

         Returns
         -------
         numpy.ndarray
             Rotation matrix from ``original_frame`` to ``target_frame``.

     )doc" );

    py::class_< te::DirectionBasedRotationalEphemeris, std::shared_ptr< te::DirectionBasedRotationalEphemeris >, te::RotationalEphemeris >(
            m, "CustomInertialDirectionBasedRotationalEphemeris", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.custom_inertial_direction_based`,
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.orbital_state_direction_based`.

      )doc" )
            .def_property_readonly(
                    "inertial_body_axis_calculator", &te::DirectionBasedRotationalEphemeris::getInertialBodyAxisDirectionCalculator, R"doc(

         **read-only**

         Object computing the inertial direction with which the selected body-fixed axis is aligned.

         :type: InertialBodyFixedDirectionCalculator

      )doc" );

    py::class_< te::CustomBodyFixedDirectionCalculator,
                std::shared_ptr< te::CustomBodyFixedDirectionCalculator >,
                te::InertialBodyFixedDirectionCalculator >( m, "CustomBodyFixedDirectionCalculator", R"doc(

         Object computing a body-fixed axis direction from a user-provided function.

         :class:`~InertialBodyFixedDirectionCalculator` derived class defining the inertial direction of a selected body-fixed axis
         as a function of time. This object is used by a direction-based rotational ephemeris.

      )doc" )
            .def_property( "inertial_body_axis_direction_function",
                           &te::CustomBodyFixedDirectionCalculator::getInertialBodyAxisDirectionFunction,
                           &te::CustomBodyFixedDirectionCalculator::resetInertialBodyAxisDirectionFunction,
                           R"doc(

         Function returning the direction of the body-fixed axis in the inertial frame, as a function of time in seconds since J2000.

         :type: Callable[[float], numpy.ndarray[numpy.float64[3, 1]]]

      )doc" );

    /*!
     **************   GRAVITY FIELD  ******************
     */

    py::class_< tg::GravityFieldModel, std::shared_ptr< tg::GravityFieldModel > >( m,
                                                                                   "GravityFieldModel",
                                                                                   R"doc(

         Object that provides the gravity field of a body


         Object (typically stored inside a :class:`~Body` object) that provides the gravity field of a body, typically (but not exclusively) for
         use in gravitational acceleration and torque models. This base class allows access to the gravitational parameter of the body.
         Specific derived classes are implemented to provide models for more detailed gravity field models (e.g. spherical harmonics, polyhedron).




     )doc" )
            .def( py::init< const double >( ),
                  py::arg( "gravitational_parameter" ),
                  R"doc(

         Create a central gravity field with gravitational parameter in cubic meters per second squared.

         Parameters
         ----------
         gravitational_parameter : float
             Gravitational parameter of the body, in cubic meters per second squared.

      )doc" )
            .def( "get_gravitational_parameter", &tg::GravityFieldModel::getGravitationalParameter, R"doc(

         Retrieve the gravitational parameter of the body.

         Returns
         -------
         float
             Gravitational parameter, in m^3/s^2.

      )doc" )
            .def_property( "gravitational_parameter",
                           &tg::GravityFieldModel::getGravitationalParameter,
                           &tg::GravityFieldModel::resetGravitationalParameter,
                           R"doc(

         Value of the gravity field's gravitational parameters :math:`\mu`


         :type: float





      )doc" );

    py::class_< tg::SphericalHarmonicsGravityField, std::shared_ptr< tg::SphericalHarmonicsGravityField >, tg::GravityFieldModel >(
            m, "SphericalHarmonicsGravityField", R"doc(

         Object that provides a spherical harmonic gravity field of a body.

         Object (typically stored inside a :class:`~Body` object) that provides a spherical harmonic gravity field of a body, typically (but not exclusively) for
         use in gravitational acceleration and torque models. This class is derived from :class:`~GravityFieldModel`.  This object is typically created using the :func:`~tudatpy.dynamics.environment_setup.gravity_field.spherical_harmonic`
         settings function. If any time variations of the gravity field are provided, an object of the derived class :class:`~TimeVariableSphericalHarmonicsGravityField` is created.

     )doc" )
            .def_property_readonly( "reference_radius",
                                    &tg::SphericalHarmonicsGravityField::getReferenceRadius,
                                    R"doc(

         **read-only**

         Reference radius :math:`R` of the gravity field

         :type: float
      )doc" )
            .def_property_readonly( "maximum_degree",
                                    &tg::SphericalHarmonicsGravityField::getDegreeOfExpansion,
                                    R"doc(

         **read-only**

         Maximum spherical harmonic degree :math:`l_{max}` for which coefficients are defined

         :type: int
      )doc" )
            .def_property_readonly( "maximum_order",
                                    &tg::SphericalHarmonicsGravityField::getOrderOfExpansion,
                                    R"doc(

         **read-only**

         Maximum spherical harmonic order :math:`m_{max}` for which coefficients are defined

         :type: int
      )doc" )
            .def_property( "cosine_coefficients",
                           &tg::SphericalHarmonicsGravityField::getCosineCoefficients,
                           &tg::SphericalHarmonicsGravityField::setCosineCoefficients,
                           R"doc(

         Matrix with cosine spherical harmonic coefficients :math:`\bar{C}_{lm}` (geodesy normalized). Entry :math:`(i,j)` denotes coefficient at degree :math:`i` and order :math:`j`.

         :type: numpy.ndarray[numpy.float64[l, m]]
      )doc" )
            .def_property( "sine_coefficients",
                           &tg::SphericalHarmonicsGravityField::getSineCoefficients,
                           &tg::SphericalHarmonicsGravityField::setSineCoefficients,
                           R"doc(

         Matrix with sine spherical harmonic coefficients :math:`\bar{S}_{lm}` (geodesy normalized). Entry :math:`(i,j)` denotes coefficient at degree :math:`i` and order :math:`j`.

         :type: numpy.ndarray[numpy.float64[l, m]]
      )doc" );

    py::class_< tg::TimeDependentSphericalHarmonicsGravityField,
                std::shared_ptr< tg::TimeDependentSphericalHarmonicsGravityField >,
                tg::SphericalHarmonicsGravityField >( m, "TimeDependentSphericalHarmonicsGravityField", R"doc(

            Derived class of :class:`~SphericalHarmonicsGravityField` that is created when any gravity field variations are detected.

            Derived class of :class:`~SphericalHarmonicsGravityField` that is created instead when any gravity field variations are detected during object creation
            (typically during a call of :func:`~tudatpy.dynamics.environment_setup.create_system_of_bodies`)
            This object computes the time-variability of spherical harmonic coefficients from a list of :class:`~GravityFieldVariationModel` objects.
            The ``cosine_coefficients`` and ``sine_coefficients`` attributes provide the instantaneous coefficients (including the time-variability)
            The ``nominal_cosine_coefficients`` and ``nominal_sine_coefficients`` provide the static (e.g. without time-variations) coefficients.

            )doc" )

            .def_property( "nominal_cosine_coefficients",
                           &tg::TimeDependentSphericalHarmonicsGravityField::getNominalCosineCoefficients,
                           &tg::TimeDependentSphericalHarmonicsGravityField::setNominalCosineCoefficients,
                           R"doc(

         Matrix with cosine spherical harmonic coefficients :math:`\bar{C}_{lm}` (geodesy normalized) *excluding* time-variations. Entry :math:`(i,j)` denotes coefficient at degree :math:`i` and order :math:`j`.

         :type: numpy.ndarray[numpy.float64[l, m]]
      )doc" )
            .def_property( "nominal_sine_coefficients",
                           &tg::TimeDependentSphericalHarmonicsGravityField::getNominalSineCoefficients,
                           &tg::TimeDependentSphericalHarmonicsGravityField::setNominalSineCoefficients,
                           R"doc(

         Matrix with sine spherical harmonic coefficients :math:`\bar{S}_{lm}` (geodesy normalized) *excluding* time-variations. Entry :math:`(i,j)` denotes coefficient at degree :math:`i` and order :math:`j`.

         :type: numpy.ndarray[numpy.float64[l, m]]
      )doc" )

            .def_property_readonly( "gravity_field_variation_models",
                                    &tg::TimeDependentSphericalHarmonicsGravityField::getGravityFieldVariations,
                                    R"doc(

         **read-only**

         List of gravity field variation models that the object uses to update the spherical harmonic coefficients at every time step

         :type: list[GravityFieldVariationModel]
        )doc" );

    py::class_< tg::PolyhedronGravityField, std::shared_ptr< tg::PolyhedronGravityField >, tg::GravityFieldModel >(
            m, "PolyhedronGravityField", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.gravity_field.polyhedron_from_mu`,
         :func:`~tudatpy.dynamics.environment_setup.gravity_field.polyhedron_from_density`.

      )doc" )
            .def_property_readonly( "volume", &tg::PolyhedronGravityField::getVolume, R"doc(

         **read-only**

         Volume enclosed by the polyhedron, in m^3.

         :type: float

      )doc" )
            .def_property_readonly( "vertices_coordinates", &tg::PolyhedronGravityField::getVerticesCoordinates, R"doc(

         **read-only**

         Body-fixed Cartesian coordinates of the polyhedron vertices, in m. Each row contains the three coordinates of one vertex.

         :type: numpy.ndarray[numpy.float64[m, 3]]

      )doc" )
            .def_property_readonly( "vertices_defining_each_facet", &tg::PolyhedronGravityField::getVerticesDefiningEachFacet, R"doc(

         **read-only**

         Indices of the three vertices defining each triangular facet. Each row corresponds to one facet and indices start at zero.

         :type: numpy.ndarray[numpy.int32[m, 3]]

      )doc" );

    gravity_field_variations.doc( ) = R"doc(

        Object that computes a single type of gravity field variation.

        Object that computes a single type of gravity field variation. This object is typically not used directly, but internally by the :class:`~TimeDependentSphericalHarmonicsGravityField` class.
    )doc";

    /*!
     **************   RADIATION MODELS  ******************
     */
    py::class_< tem::RadiationPressureTargetModel, std::shared_ptr< tem::RadiationPressureTargetModel > >(
            m, "RadiationPressureTargetModel", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target`,
         :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.panelled_radiation_target`.

      )doc" );

    py::class_< tem::CannonballRadiationPressureTargetModel,
                std::shared_ptr< tem::CannonballRadiationPressureTargetModel >,
                tem::RadiationPressureTargetModel >( m, "CannonballRadiationPressureTargetModel", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target`.

      )doc" )
            .def_property( "radiation_pressure_coefficient",
                           &tem::CannonballRadiationPressureTargetModel::getCoefficient,
                           &tem::CannonballRadiationPressureTargetModel::resetCoefficient,
                           R"doc(

         Dimensionless radiation pressure coefficient used to scale the force on the cannonball target.

         :type: float

         See :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.cannonball_radiation_target`
         for the coefficient definition and target model.

      )doc" );

    py::class_< tem::RadiationSourceModel, std::shared_ptr< tem::RadiationSourceModel > >( m, "RadiationSourceModel", R"doc(

         Model created from settings returned by
         :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.isotropic_radiation_source`,
         :func:`~tudatpy.dynamics.environment_setup.radiation_pressure.panelled_extended_radiation_source`.

      )doc" );
    /*!
     **************   SHAPE MODELS  ******************
     */

    py::class_< tba::BodyShapeModel, std::shared_ptr< tba::BodyShapeModel > >( m,
                                                                               "BodyShapeModel",
                                                                               R"doc(

         Object that provides a shape model for a natural body.

         Object (typically stored inside a :class:`~Body` object) that provides a shape model for a body, for instance to compute the altitude from a body-centered state, or w.r.t. which
         to place ground stations. This shape model is typically only associated with natural bodies. Shape models for spacecraft (for non-conservative force models) use properties stored inside the
         :class:`~VehicleSystems` object.

     )doc" )
            .def_property_readonly( "average_radius", &tba::BodyShapeModel::getAverageRadius, R"doc(

         **read-only**

         Average radius of the body, for use in computations that assume a spherical body shape.

         :type: float


     )doc" );

    py::class_< tba::SphericalBodyShapeModel, std::shared_ptr< tba::SphericalBodyShapeModel >, tba::BodyShapeModel >(
            m,
            "SphericalBodyShapeModel",
            R"doc(

         Body shape model defined as a sphere.

     )doc" )
            .def( py::init< const double >( ), py::arg( "radius" ) )
            .def_property_readonly( "radius", &tba::SphericalBodyShapeModel::getAverageRadius, R"doc(

         **read-only**

         Radius of the sphere [m].

         :type: float

     )doc" );

    py::class_< tba::TriAxialEllipsoidBodyShapeModel, std::shared_ptr< tba::TriAxialEllipsoidBodyShapeModel >, tba::BodyShapeModel >(
            m,
            "TriAxialEllipsoidBodyShapeModel",
            R"doc(

         Body shape model defined as a tri-axial ellipsoid, with semi-axes aligned with the body-fixed x-, y- and z-axes.

     )doc" )
            .def( py::init< const double, const double, const double >( ),
                  py::arg( "semi_axis_a" ),
                  py::arg( "semi_axis_b" ),
                  py::arg( "semi_axis_c" ) )
            .def_property_readonly( "semi_axes", &tba::TriAxialEllipsoidBodyShapeModel::getSemiAxes, R"doc(

         **read-only**

         Semi-axes of the ellipsoid along the body-fixed x-, y- and z-axes [m].

         :type: numpy.ndarray[numpy.float64[3, 1]]

     )doc" );

    camera.doc( ) = R"doc(
        Object that defines a camera for use in observation models.

        Object that defines a camera for use in observation models. This object is typically stored inside a :class:`~Body` object,
        and used to define the properties of a camera on a spacecraft, for instance for use in optical observation models.
     )doc";
    camera.def_property_readonly( "id", &tsm::Camera::getCameraId, R"doc(

         **read-only**

         Identifier of the camera, used in other parts of the simulation to refer to this camera.

         :type: str
         )doc" )
            .def( "get_optical_center",
                  &tsm::Camera::getOpticalCenter,
                  py::arg( "time" ) = TUDAT_NAN,
                  R"doc(

         Function to get the optical center of the camera at a given time, typically expressed in pixel coordinates.

         Parameters
         ----------
         time : float, default=nan
             Time at which the optical center is retrieved. Only required when the calibration changes between pictures.

         Returns
         -------
         numpy.ndarray[numpy.float64[2, 1]]
             Optical center of the camera.
         )doc" )
            .def( "get_focal_lengths",
                  &tsm::Camera::getFocalLengthsMatrix,
                  py::arg( "time" ) = TUDAT_NAN,
                  R"doc(

         Function to get the focal lengths of the camera on the x and y axis at a given time.

         Parameters
         ----------
         time : float, default=nan
             Time at which the focal lengths are retrieved. Only required when the calibration changes between pictures.

         Returns
         -------
         numpy.ndarray[numpy.float64[2, 2]]
             Diagonal matrix of the focal lengths of the camera.
         )doc" )
            .def_property_readonly(
                    "optical_center",
                    []( const tsm::Camera& self ) {
                        tudat::utilities::printDeprecationWarning( "tudatpy.dynamics.environment.Camera.optical_center",
                                                                   "tudatpy.dynamics.environment.Camera.get_optical_center" );
                        return self.getOpticalCenter( );
                    },
                    R"doc(Deprecated. Use :meth:`~Camera.get_optical_center` instead.)doc" )
            .def_property_readonly(
                    "focal_lengths",
                    []( const tsm::Camera& self ) {
                        tudat::utilities::printDeprecationWarning( "tudatpy.dynamics.environment.Camera.focal_lengths",
                                                                   "tudatpy.dynamics.environment.Camera.get_focal_lengths" );
                        return self.getFocalLengthsMatrix( );
                    },
                    R"doc(Deprecated. Use :meth:`~Camera.get_focal_lengths` instead.)doc" )
            .def( "calculate_observable_body_fixed_position",
                  &tsm::Camera::calculateObservableFromBodyFixed,
                  py::arg( "body_fixed_observable_position" ),
                  py::arg( "time" ) = TUDAT_NAN,
                  R"doc(

         Function to compute the pixel coordinates of a point, for a camera fixed to its host body.

         Function to compute the pixel coordinates of a point, given its position relative to the camera in the body-fixed frame of
         the camera's host body. The position is rotated to the camera frame using the camera orientation w.r.t. its host body (given
         by :attr:`~Camera.quaternion`) and the pointing correction at the given time (see :attr:`~Camera.pointing_correction`), and
         projected with the calibration of the camera at that time. Not available for a camera whose orientation is given directly
         w.r.t. the inertial frame (such as a camera created from SUM or PSF data); use
         :meth:`~Camera.calculate_observable_inertial_position` instead.

         Parameters
         ----------
         body_fixed_observable_position : numpy.ndarray[numpy.float64[3, 1]]
             Cartesian position of the point to be observed relative to the camera, expressed in the body-fixed frame of the camera's
             host body.
         time : float, default=nan
             Time at which the pixel coordinates are computed. Only required for a camera with several pictures.

         Returns
         -------
         numpy.ndarray[numpy.float64[2, 1]]
             Pixel coordinates of the point.
        )doc" )
            .def(
                    "calculate_observable_inertial_position",
                    []( const tsm::Camera& self,
                        const Eigen::Vector3d& inertialObservablePosition,
                        const Eigen::Vector4d& rotationFromInertialToBodyFixed,
                        const double time ) {
                        return self.calculateObservableFromInertial( inertialObservablePosition,
                                                                     Eigen::Quaterniond( rotationFromInertialToBodyFixed( 0 ),
                                                                                         rotationFromInertialToBodyFixed( 1 ),
                                                                                         rotationFromInertialToBodyFixed( 2 ),
                                                                                         rotationFromInertialToBodyFixed( 3 ) ),
                                                                     time );
                    },
                    py::arg( "inertial_observable_position" ),
                    py::arg( "rotation_from_inertial_to_body_fixed" ),
                    py::arg( "time" ) = TUDAT_NAN,
                    R"doc(

         Function to compute the pixel coordinates of a point, given its position relative to the camera in the inertial frame.

         Function to compute the pixel coordinates of a point, given its position relative to the camera in the inertial frame. The
         position is rotated to the camera frame using the camera orientation and the pointing correction at the given time (see
         :attr:`~Camera.pointing_correction`), and projected with the calibration of the camera at that time. For a camera fixed to
         its host body, the orientation is composed from the given inertial-to-body-fixed rotation and the camera orientation w.r.t.
         its host body (given by :attr:`~Camera.quaternion`). For a camera whose orientation is given directly w.r.t. the inertial
         frame (such as a camera created from SUM or PSF data), the given rotation is not used.

         Parameters
         ----------
         inertial_observable_position : numpy.ndarray[numpy.float64[3, 1]]
             Cartesian position of the point to be observed relative to the camera, expressed in the inertial frame.

         rotation_from_inertial_to_body_fixed : numpy.ndarray[numpy.float64[4, 1]]
             Quaternion [w, x, y, z] rotating vectors from the inertial frame to the camera host body's body-fixed frame.

         time : float, default=nan
             Time at which the pixel coordinates are computed. Only required for a camera with several pictures, or whose
             orientation is given directly w.r.t. the inertial frame.

         Returns
         -------
         numpy.ndarray[numpy.float64[2, 1]]
             Pixel coordinates of the point.
        )doc" )
            .def(
                    "calculateObservableBodyFixedPosition",
                    []( const tsm::Camera& self, const Eigen::Vector3d& bodyFixedObservablePosition ) {
                        tudat::utilities::printDeprecationWarning(
                                "tudatpy.dynamics.environment.Camera.calculateObservableBodyFixedPosition",
                                "tudatpy.dynamics.environment.Camera.calculate_observable_body_fixed_position" );
                        return self.calculateObservableFromBodyFixed( bodyFixedObservablePosition );
                    },
                    py::arg( "body_fixed_observable_position" ),
                    R"doc(Deprecated. Use :meth:`~Camera.calculate_observable_body_fixed_position` instead.)doc" )
            .def(
                    "calculateObservableInertialPosition",
                    []( const tsm::Camera& self,
                        const Eigen::Vector3d& inertialObservablePosition,
                        const Eigen::Vector4d& rotationFromInertialToBodyFixed ) {
                        tudat::utilities::printDeprecationWarning(
                                "tudatpy.dynamics.environment.Camera.calculateObservableInertialPosition",
                                "tudatpy.dynamics.environment.Camera.calculate_observable_inertial_position" );
                        return self.calculateObservableFromInertial( inertialObservablePosition,
                                                                     Eigen::Quaterniond( rotationFromInertialToBodyFixed( 0 ),
                                                                                         rotationFromInertialToBodyFixed( 1 ),
                                                                                         rotationFromInertialToBodyFixed( 2 ),
                                                                                         rotationFromInertialToBodyFixed( 3 ) ) );
                    },
                    py::arg( "inertial_observable_position" ),
                    py::arg( "rotation_from_inertial_to_body_fixed" ),
                    R"doc(Deprecated. Use :meth:`~Camera.calculate_observable_inertial_position` instead.)doc" )
            .def_property_readonly(
                    "quaternion",
                    []( const tsm::Camera& self ) -> Eigen::Vector4d {
                        Eigen::Quaterniond q = self.getRotationFromBodyFixedToCameraFrame( );
                        return tudat::linear_algebra::convertQuaternionToVectorFormat( q );
                    },
                    R"doc(
            **read-only**

            Orientation of the camera. Returns a 4x1 numpy array [w, x, y, z].
            )doc" )
            .def_property( "pointing_correction",
                           py::overload_cast<>( &tsm::Camera::getPointingCorrection, py::const_ ),
                           &tsm::Camera::setPointingCorrection,
                           R"doc(

            Pointing corrections of this camera in radians, with three components per image, in time order. A camera
            without images has a single correction. This is the quantity estimated by the
            :func:`~tudatpy.dynamics.parameters_setup.camera_pointing_correction` parameter, where the mathematical model
            of the corrections is given. Defaults to zero.

            :type: numpy.ndarray[numpy.float64[m, 1]]
            )doc" )
            .def_property_readonly( "picture_ids", &tsm::Camera::getPictureIds, R"doc(

            **read-only**

            Identifier of each picture taken by the camera, in time order. Empty if the pictures have no identifier.

            :type: list[str]
            )doc" )
            .def_property_readonly( "picture_epochs", &tsm::Camera::getPictureEpochs, R"doc(

            **read-only**

            Epoch (TDB) of each picture taken by the camera, in time order. Empty for a camera without pictures.

            :type: numpy.ndarray[numpy.float64[m, 1]]
            )doc" )
            .def( "get_picture_index",
                  &tsm::Camera::getPictureIndex,
                  py::arg( "time" ),
                  R"doc(

         Function to get the picture closest in time to a given time.

         Parameters
         ----------
         time : float
             Time, for example the epoch of an observation made with this camera.

         Returns
         -------
         int
             Index of the closest picture in :attr:`~Camera.picture_ids` and :attr:`~Camera.picture_epochs` (0 for a
             camera without pictures).
        )doc" );
    /*
     **************   GROUND STATION FUNCTIONALITY
     *******************
     */

    py::class_< tgs::GroundStationState, std::shared_ptr< tgs::GroundStationState > >( m, "GroundStationState", R"doc(

         Object that performs computations of the current (body-fixed) position and frame conversions of the ground station.

         Object that performs computations of the current (body-fixed) position and frame conversions of the ground station. In the simplest situation,
         only a Cartesian position is provided, which is then assumed constant. If time variations (for instance due to tides or plate motion) are present,
         their impact on station position is computed in this object.

     )doc" )
            .def( "get_cartesian_state",
                  &tgs::GroundStationState::getCartesianStateInTime,
                  py::arg( "current_time" ),
                  py::arg( "target_frame_origin" ) = "" )
            .def( "get_cartesian_position",
                  &tgs::GroundStationState::getCartesianPositionInTime,
                  py::arg( "current_time" ),
                  py::arg( "target_frame_origin" ) = "",
                  R"doc(

         This function computes the position of the station as a function of time.

         This function computes the position of the station as a function of time, in a frame with body-fixed orientation.
         Some time-variations of the station position depend on the *origin* of the frame in which the computation is to be
         used. For instance, relativistic correction to the Earth-fixed position is different in a geocentric or barycentric frame.
         However, the output of this function is always given in the body-fixed, body-centered frame.

         Parameters
         ----------
         current_time : float
             Epoch in seconds since J2000 (TDB) at which the position is to be computed.

         target_frame_origin: str, default = ""
             Identifier for the frame origin w.r.t. which the computed position is to be used.

         Returns
         -------
         numpy.ndarray
             Cartesian position of the station at the current epoch, in a body-centered, body-fixed frame

     )doc" )
            .def_property_readonly( "cartesian_position_at_reference_epoch",
                                    &tgs::GroundStationState::getNominalCartesianPosition,
                                    R"doc(


         **read-only**

         Cartesian position of the ground station, at the reference epoch, in a body-fixed, body-centered frame.

         :type: numpy.ndarray[numpy.float64[3, 1]]

     )doc" )
            .def_property_readonly( "spherical_position_at_reference_epoch",
                                    &tgs::GroundStationState::getNominalSphericalPosition,
                                    R"doc(

         **read-only**

         Spherical position of the ground station (distance w.r.t. body center, latitude, longitude), at the reference epoch, in a body-fixed, body-centered frame.

         :type: numpy.ndarray[numpy.float64[3, 1]]

     )doc" )
            .def_property_readonly( "geodetic_position_at_reference_epoch",
                                    &tgs::GroundStationState::getNominalGeodeticPosition,
                                    R"doc(

         **read-only**

         Geodetic position of the ground station (altitude w.r.t. body shape model, geodetic latitude, longitude), at the reference epoch, in a body-fixed, body-centered frame.

         :type: numpy.ndarray[numpy.float64[3, 1]]

     )doc" )
            .def_property_readonly( "rotation_matrix_body_fixed_to_topocentric",
                                    &tgs::GroundStationState::getConstantRotationMatrixFromBodyFixedToTopocentricFrame,
                                    R"doc(

         **read-only**

         Rotation matrix from the body-fixed frame (of the station's central body) to the topocentric frame
         of the ground station. The body-fixed frame is defined by the rotation model of the body object (:attr:`~tudatpy.dynamics.environment.Body.rotation_model`).
         The axes of the topocentric frame are defined such that the x-axis is in East direction, the z-direction is upwards, perpendicular to the body's surface sphere
         (with properties defined by the central body's shape model :attr:`~tudatpy.dynamics.environment.Body.shape_model`). The y-axis completes the frame, and is in northern direction.
         For time-varying ground station positions, this function uses the station position at reference epoch for the computation of the axes.

         :type: numpy.ndarray[numpy.float64[3, 3]]


     )doc" );

    station_frequency_interpolator.doc( ) = "Object that computes the current transmitting frequency of a ground station.";

    py::enum_< tgs::FrequencyGapHandling >( m, "FrequencyGapHandling", R"doc(

         Enumeration of methods for handling gaps in transmitted frequency data.

      )doc" )
            .value( "extrapolate_at_gaps",
                    tgs::extrapolate_at_gaps,
                    R"doc(Extrapolate the transmitted frequency when the requested epoch lies in a ramp gap.)doc" )
            .value( "throw_exception_at_gaps",
                    tgs::throw_exception_at_gaps,
                    R"doc(Raise an exception when the requested epoch lies in a frequency ramp gap.)doc" )
            .value( "print_error_at_gaps",
                    tgs::print_error_at_gaps,
                    R"doc(Report each request in a frequency ramp gap while continuing frequency evaluation.)doc" )
            .value( "print_error_once_at_gaps",
                    tgs::print_error_once_at_gaps,
                    R"doc(Report a frequency ramp gap once while continuing frequency evaluation.)doc" )
            .export_values( );

    py::class_< tgs::ConstantFrequencyInterpolator,
                std::shared_ptr< tgs::ConstantFrequencyInterpolator >,
                tgs::StationFrequencyInterpolator >( m, "ConstantTransmittingFrequencyCalculator", R"doc(

         Object defining a constant transmitted frequency.

         :class:`~TransmittingFrequencyCalculator` derived class returning the same transmitted frequency at every epoch.

         Parameters
         ----------
         constant_frequency : float
             Transmitted frequency, in Hz.

      )doc" )
            .def( py::init< double >( ), py::arg( "frequency" ), R"doc(

         Create a transmitter with constant frequency in hertz.

         Parameters
         ----------
         frequency : float
             Transmitted frequency, in hertz.

      )doc" );

    py::class_< tgs::PiecewiseLinearFrequencyInterpolator,
                std::shared_ptr< tgs::PiecewiseLinearFrequencyInterpolator >,
                tgs::StationFrequencyInterpolator >( m,
                                                     "PiecewiseLinearFrequencyInterpolator",
                                                     R"doc(

                Object that computes the current transmitting frequency of a ground station, using a piecewise linear interpolation of the frequency over defined intervals.

                If multiple intervals are defined at the same time, the frequency of the interval with the latest start time is used. If no interval is defined at the current time, the frequency is computed using the strategy defined by ``gap_handling``.
                )doc" )
            .def( py::init< const std::vector< tudat::Time >&,
                            const std::vector< tudat::Time >&,
                            const std::vector< double >&,
                            const std::vector< double >&,
                            const tgs::FrequencyGapHandling >( ),
                  py::arg( "start_times" ),
                  py::arg( "end_times" ),
                  py::arg( "ramp_rates" ),
                  py::arg( "start_frequency" ),
                  py::arg( "gap_handling" ) = tgs::extrapolate_at_gaps,
                  R"doc(

                Initialize the piecewise linear frequency interpolator.

                Parameters
                ----------
                start_times : numpy.ndarray
                    Start times of the piecewise linear frequency intervals.
                end_times : numpy.ndarray
                    End times of the piecewise linear frequency intervals.
                ramp_rates : numpy.ndarray
                    Ramp rates of the piecewise linear frequency intervals, used to interpolate the frequency between the start and end times.
                start_frequency : float
                    Frequencies of the piecewise linear frequency interval at the start epoch.
                gap_handling : FrequencyGapHandling, default = FrequencyGapHandling.extrapolate_at_gaps
                    Strategy for handling frequency gaps.

                                    )doc" )
            .def_property_readonly( "start_times",
                                    &tgs::PiecewiseLinearFrequencyInterpolator::getStartTimes,
                                    R"doc(

                                    Start times of the piecewise linear frequency intervals.

                                    :type: numpy.ndarray

                                    )doc" )
            .def_property_readonly( "end_times",
                                    &tgs::PiecewiseLinearFrequencyInterpolator::getEndTimes,
                                    R"doc(

                                    End times of the piecewise linear frequency intervals.

                                    :type: numpy.ndarray

                                    )doc" )
            .def_property_readonly( "ramp_rates",
                                    &tgs::PiecewiseLinearFrequencyInterpolator::getRampRates,
                                    R"doc(

                                    Ramp rates of the piecewise linear frequency intervals, used to interpolate the frequency between the start and end times.

                                    :type: numpy.ndarray

                                    )doc" )
            .def_property_readonly( "start_frequencies",
                                    &tgs::PiecewiseLinearFrequencyInterpolator::getStartFrequencies,
                                    R"doc(

                                    Frequencies of the piecewise linear frequency interval at the start epoch.

                                    :type: numpy.ndarray

                                    )doc" )
            .def( "compute_current_frequency",
                  &tgs::PiecewiseLinearFrequencyInterpolator::computeCurrentFrequency< double, tudat::Time >,
                  py::arg( "lookup_time_original" ),
                  R"doc(

         Compute the transmitted frequency at the requested epoch.

         The frequency is evaluated using the constant term and frequency rate of the applicable ramp interval.
         Requests in gaps are handled according to the interpolator's :class:`~FrequencyGapHandling` setting.

         Parameters
         ----------
         lookup_time_original : tudatpy.astro.time_representation.Time
             Epoch at which the frequency is evaluated, in the time scale used to define the ramp intervals.

         Returns
         -------
         float
             Transmitted frequency, in Hz.

      )doc" )
            .def( "add_frequency_interpolator",
                  &tgs::PiecewiseLinearFrequencyInterpolator::addFrequencyInterpolator,
                  py::arg( "frequency_interpolator_to_add" ),
                  R"doc(

                     Function to add a frequency interpolator to the current interpolator. This will add the start times, end times, ramp rates and start frequencies of the provided interpolator to those of the current interpolator.

                     Parameters
                     ----------
                     frequency_interpolator_to_add : PiecewiseLinearFrequencyInterpolator
                         The frequency interpolator to add to the current interpolator.

                  )doc" );

    py::class_< tgs::MultiBandFrequencyInterpolator,
                std::shared_ptr< tgs::MultiBandFrequencyInterpolator >,
                tgs::StationFrequencyInterpolator >( m,
                                                     "MultiBandFrequencyInterpolator",
                                                     R"doc(

                Object that computes the transmitting frequency of a transmitter that transmits in multiple frequency bands simultaneously (e.g. a ground station with multi-band uplink), using a separate frequency calculator per band.

                When computing an observation, the calculator of the transmitter's frequency band (the first entry of the ``frequency_bands`` ancillary setting) is used. If the observation does not define its frequency bands, the frequency can only be computed if a single band is defined.
                )doc" )
            .def( py::init< const std::map< tba::FrequencyBands, std::shared_ptr< tgs::StationFrequencyInterpolator > >& >( ),
                  py::arg( "band_interpolators" ),
                  R"doc(

                Initialize the multi-band frequency interpolator.

                Parameters
                ----------
                band_interpolators : dict[FrequencyBands, TransmittingFrequencyCalculator]
                    Frequency calculator for each frequency band. At least one band must be provided.

                )doc" )
            .def( "add_band_interpolator",
                  &tgs::MultiBandFrequencyInterpolator::addBandInterpolator,
                  py::arg( "frequency_band" ),
                  py::arg( "band_interpolator" ),
                  R"doc(

                Add a frequency calculator for a given frequency band. If a calculator is already defined for the band, and both calculators are piecewise linear, their ramp tables are merged into the existing calculator; otherwise, an exception is raised. The calculator is stored as given (not copied).

                Parameters
                ----------
                frequency_band : FrequencyBands
                    Frequency band of the calculator to add.
                band_interpolator : TransmittingFrequencyCalculator
                    Frequency calculator to add.

                )doc" )
            .def( "get_band_interpolator",
                  &tgs::MultiBandFrequencyInterpolator::getBandInterpolator,
                  py::arg( "frequency_band" ),
                  R"doc(

                Retrieve the frequency calculator of a given frequency band.

                Parameters
                ----------
                frequency_band : FrequencyBands
                    Frequency band of the calculator to retrieve.

                Returns
                -------
                TransmittingFrequencyCalculator
                    Frequency calculator of the requested band.

                )doc" )
            .def( "has_band",
                  &tgs::MultiBandFrequencyInterpolator::hasBand,
                  py::arg( "frequency_band" ),
                  R"doc(

                Check whether a frequency calculator is defined for a given frequency band.

                Parameters
                ----------
                frequency_band : FrequencyBands
                    Frequency band to check.

                Returns
                -------
                bool
                    True if a frequency calculator is defined for the band, False otherwise.

                )doc" )
            .def_property_readonly( "available_bands",
                                    &tgs::MultiBandFrequencyInterpolator::getAvailableBands,
                                    R"doc(

                Frequency bands for which a frequency calculator is defined.

                :type: list[FrequencyBands]

                )doc" )
            .def_property_readonly(
                    "start_times",
                    []( const tgs::MultiBandFrequencyInterpolator& self ) {
                        return getSingleInterpolator( self, "start_times" )->getStartTimes( );
                    },
                    R"doc(Deprecated. Use :attr:`PiecewiseLinearFrequencyInterpolator.start_times` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" )
            .def_property_readonly(
                    "end_times",
                    []( const tgs::MultiBandFrequencyInterpolator& self ) {
                        return getSingleInterpolator( self, "end_times" )->getEndTimes( );
                    },
                    R"doc(Deprecated. Use :attr:`PiecewiseLinearFrequencyInterpolator.end_times` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" )
            .def_property_readonly(
                    "ramp_rates",
                    []( const tgs::MultiBandFrequencyInterpolator& self ) {
                        return getSingleInterpolator( self, "ramp_rates" )->getRampRates( );
                    },
                    R"doc(Deprecated. Use :attr:`PiecewiseLinearFrequencyInterpolator.ramp_rates` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" )
            .def_property_readonly(
                    "start_frequencies",
                    []( const tgs::MultiBandFrequencyInterpolator& self ) {
                        return getSingleInterpolator( self, "start_frequencies" )->getStartFrequencies( );
                    },
                    R"doc(Deprecated. Use :attr:`PiecewiseLinearFrequencyInterpolator.start_frequencies` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" )
            .def(
                    "compute_current_frequency",
                    []( const tgs::MultiBandFrequencyInterpolator& self, const tudat::Time& lookupTimeOriginal ) {
                        return getSingleInterpolator( self, "compute_current_frequency" )
                                ->computeCurrentFrequency< double, tudat::Time >( lookupTimeOriginal );
                    },
                    py::arg( "lookup_time_original" ),
                    R"doc(Deprecated. Use :meth:`PiecewiseLinearFrequencyInterpolator.compute_current_frequency` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" )
            .def(
                    "add_frequency_interpolator",
                    []( const tgs::MultiBandFrequencyInterpolator& self,
                        const std::shared_ptr< tgs::PiecewiseLinearFrequencyInterpolator >& frequencyInterpolatorToAdd ) {
                        getSingleInterpolator( self, "add_frequency_interpolator" )->addFrequencyInterpolator( frequencyInterpolatorToAdd );
                    },
                    py::arg( "frequency_interpolator_to_add" ),
                    R"doc(Deprecated. Use :meth:`PiecewiseLinearFrequencyInterpolator.add_frequency_interpolator` of :meth:`~MultiBandFrequencyInterpolator.get_band_interpolator`.)doc" );

    py::class_< tgs::PointingAnglesCalculator, std::shared_ptr< tgs::PointingAnglesCalculator > >( m, "PointingAnglesCalculator", R"doc(

         Calculator for ground station elevation and azimuth in a local East-North-Up frame.

         The topocentric x, y and z axes point East, North and Up, respectively, as defined by
         :attr:`~GroundStationState.rotation_matrix_body_fixed_to_topocentric`.
         The input inertial orientation is the base frame of the host body's rotation model
         (:attr:`~RotationalEphemeris.inertial_frame_name`), typically J2000 or ECLIPJ2000.
         The host body's rotation maps that orientation to its body-fixed frame before the topocentric transformation.

      )doc" )
            .def( "calculate_elevation_angle",
                  py::overload_cast< const Eigen::Vector3d&, const double >(
                          &tgs::PointingAnglesCalculator::calculateElevationAngleFromInertialVector ),
                  py::arg( "inertial_vector_to_target" ),
                  py::arg( "time" ),
                  R"doc(

         Calculate the elevation angle of a target object.

         Parameters
         ----------
         inertial_vector_to_target : numpy.ndarray
             Vector from ground station to target in inertial frame
         time : float
             Epoch in seconds since J2000 (TDB) at which to calculate the angle.

         Returns
         -------
         float
             Elevation angle in radians

         )doc" )
            .def( "calculate_azimuth_angle",
                  py::overload_cast< const Eigen::Vector3d&, const double >(
                          &tgs::PointingAnglesCalculator::calculateAzimuthAngleFromInertialVector ),
                  py::arg( "inertial_vector_to_target" ),
                  py::arg( "time" ),
                  R"doc(

         Calculate the azimuth angle of a target object.

         Parameters
         ----------
         inertial_vector_to_target : numpy.ndarray
             Vector from ground station to target in inertial frame
         time : float
             Epoch in seconds since J2000 (TDB) at which to calculate the angle.

         Returns
         -------
         float
             Azimuth angle in radians

         )doc" )
            .def( "convert_inertial_vector_to_topocentric",
                  &tgs::PointingAnglesCalculator::convertVectorFromInertialToTopocentricFrame,
                  py::arg( "inertial_vector" ),
                  py::arg( "time" ),
                  R"doc(

         Convert a vector from the host body's inertial orientation to the station East-North-Up frame.

         See :class:`~PointingAnglesCalculator` for both frame definitions and
         :attr:`~GroundStationState.rotation_matrix_body_fixed_to_topocentric` for the station axes.

         Parameters
         ----------
         inertial_vector : numpy.ndarray[numpy.float64[3, 1]]
             Vector in the base orientation of the host body's rotation model.
         time : float
             Transformation epoch, in seconds since J2000 (TDB).

         Returns
         -------
         numpy.ndarray[numpy.float64[3, 1]]
             Vector in the station East-North-Up frame, with its magnitude unchanged.

      )doc" );

    m.def( "is_target_visible_from_ground_station",
           &tgs::isTargetVisibleFromGroundStation,
           py::arg( "ground_station_position" ),
           py::arg( "target_position" ),
           py::arg( "time_tdb" ),
           py::arg( "minimum_elevation_angle" ),
           py::arg( "pointing_angles_calculator" ),
           R"doc(

         Determine whether a target is above a given elevation angle as seen from a ground station.

         Determines whether a target (e.g. a satellite, or the Sun) is above a given minimum elevation angle as seen from
         a ground station, given the already-known inertial positions of the station and the target. This is a generic
         visibility check that avoids retrieving states from a :class:`~SystemOfBodies`, which is useful when the calling
         code already has these states available (e.g. inside a loop that also uses them for other purposes).


         Parameters
         ----------
         ground_station_position : numpy.ndarray
             Inertial position of the ground station.
         target_position : numpy.ndarray
             Inertial position of the target.
         time_tdb : float
             Time (TDB seconds since J2000) at which the check is to be performed.
         minimum_elevation_angle : float
             Elevation angle [rad] at or above which the target is considered visible.
         pointing_angles_calculator : PointingAnglesCalculator
             Object used to compute the elevation angle at the ground station.

         Returns
         -------
         bool
             True if the target's elevation angle at the ground station is at or above ``minimum_elevation_angle``, false
             otherwise.

     )doc" );

    py::enum_< tudat::ground_stations::MeteoDataEntries >( m, "MeteoDataEntries", R"doc(

         Enumeration of meteorological quantities: temperature, pressure, water vapour pressure, relative humidity and dew point.

      )doc" )
            .value( "temperature_meteo_data", tudat::ground_stations::temperature_meteo_data, R"doc(Station air temperature.)doc" )
            .value( "pressure_meteo_data", tudat::ground_stations::pressure_meteo_data, R"doc(Station atmospheric pressure.)doc" )
            .value( "water_vapor_pressure_meteo_data",
                    tudat::ground_stations::water_vapor_pressure_meteo_data,
                    R"doc(Station water vapour partial pressure.)doc" )
            .value( "relative_humidity_meteo_data",
                    tudat::ground_stations::relative_humidity_meteo_data,
                    R"doc(Station relative humidity.)doc" )
            .value( "dew_point_meteo_data", tudat::ground_stations::dew_point_meteo_data, R"doc(Station dew point temperature.)doc" )
            .export_values( );

    py::class_< tudat::ground_stations::StationMeteoData, std::shared_ptr< tudat::ground_stations::StationMeteoData > >(
            m, "StationMeteoData", R"doc(

         Base class for providing meteorological data at a ground station.

         Object supplying meteorological quantities, such as temperature, pressure and humidity, as a function of time.
         These data can be assigned to a ground station for use in atmospheric tracking observation corrections.

      )doc" );

    py::class_< tudat::ground_stations::ContinuousInterpolatedMeteoData,
                std::shared_ptr< tudat::ground_stations::ContinuousInterpolatedMeteoData >,
                tudat::ground_stations::StationMeteoData >( m, "ContinuousInterpolatedMeteoData", R"doc(

         Meteorological data model based on continuous interpolation.

         :class:`~StationMeteoData` derived class obtaining the meteorological quantities from an interpolated vector.
         The entries of this vector are identified using :class:`~MeteoDataEntries`.

         Parameters
         ----------
         interpolator : tudatpy.math.interpolators.OneDimensionalInterpolatorVector
             Interpolator returning the vector of meteorological quantities at the requested epoch.
         vector_entries : dict[MeteoDataEntries, int]
             Dictionary mapping each meteorological quantity to its index in the interpolated vector.

      )doc" )
            .def( py::init< std::shared_ptr< tudat::interpolators::OneDimensionalInterpolator< double, Eigen::VectorXd > >,
                            std::map< tudat::ground_stations::MeteoDataEntries, int > >( ),
                  py::arg( "interpolator" ),
                  py::arg( "vector_entries" ),
                  R"doc(

         Create interpolated station meteorological data, mapping each weather quantity to an entry in the interpolated
         vector.

         Parameters
         ----------
         interpolator : OneDimensionalInterpolatorVector
             Interpolator supplying a vector of meteorological quantities as a function of epoch in seconds since J2000.
         vector_entries : dict[MeteoDataEntries, int]
             Mapping from each meteorological quantity to its entry in the interpolated vector.

      )doc" );

    py::class_< tgs::GroundStation, std::shared_ptr< tgs::GroundStation > >( m, "GroundStation", R"doc(

         Object used to define and store properties of a ground station.

         Object (typically stored inside a :class:`~Body` object) used to define and store properties of a ground station, typically used in modelling tracking observations to/from a ground station.

     )doc" )
            .def( "set_transmitting_frequency_calculator",
                  &tgs::GroundStation::setTransmittingFrequencyCalculator,
                  py::arg( "transmitting_frequency_calculator" ),
                  R"doc(

         Set the transmitting frequency calculator for the ground station.

         .. note::

            This will override any previously set transmitting frequency calculator. To check if a frequency calculator is set, use the :meth:`~GroundStation.has_frequency_calculator` method. To merge multiple piecewise linear frequency interpolators, use the :meth:`~PiecewiseLinearFrequencyInterpolator.add_frequency_interpolator` function.

         Parameters
         ----------
         transmitting_frequency_calculator : TransmittingFrequencyCalculator
             The transmitting frequency calculator to set.

     )doc" )
            .def(
                    "has_frequency_calculator",
                    []( tgs::GroundStation& groundStation, const std::optional< tba::FrequencyBands >& frequencyBand ) {
                        return frequencyBand.has_value( ) ? groundStation.hasFrequencyCalculator( frequencyBand.value( ) )
                                                          : groundStation.hasFrequencyCalculator( );
                    },
                    py::arg( "frequency_band" ) = std::nullopt,
                    R"doc(

         Check if the ground station has a frequency calculator.

         Parameters
         ----------
         frequency_band : FrequencyBands, optional
            If provided, check whether the ground station can compute its transmitting frequency in this band. A frequency
            calculator that is not band-specific is used for any band.

         Returns
         -------
         bool
            True if the ground station has a (suitable) frequency calculator, False otherwise.

     )doc" )
            .def( "add_transmitting_frequency_calculator",
                  &tgs::GroundStation::addTransmittingFrequencyCalculator,
                  py::arg( "transmitting_frequency_calculator" ),
                  py::arg( "frequency_band" ) = std::nullopt,
                  R"doc(

         Add a transmitting frequency calculator to the ground station, combining it with any existing calculator.

         If a frequency band is provided, the calculator is stored for that band in a
         :class:`~MultiBandFrequencyInterpolator` (which is created if needed), allowing the station to transmit in multiple
         bands simultaneously. Piecewise linear calculators for the same band are merged. If no band is provided, the
         calculator is set (if none exists) or merged with the existing piecewise linear calculator. Band-specific and
         band-independent calculators cannot be combined. If an exception is raised, the existing calculator is unchanged.

         The calculator is stored as given (not copied), and later additions are merged into the stored calculator in
         place. Objects that refer to it, including the calculator passed here, therefore reflect these additions.

         Parameters
         ----------
         transmitting_frequency_calculator : TransmittingFrequencyCalculator
             The transmitting frequency calculator to add.
         frequency_band : FrequencyBands, optional
             Frequency band in which the calculator applies.

     )doc" )
            .def( "get_transmitting_frequency_calculator",
                  py::overload_cast< tba::FrequencyBands >( &tgs::GroundStation::getTransmittingFrequencyCalculator ),
                  py::arg( "frequency_band" ),
                  R"doc(

         Retrieve the transmitting frequency calculator of the ground station for a given frequency band.

         A frequency calculator that is not band-specific is returned for any band.

         Parameters
         ----------
         frequency_band : FrequencyBands
             Frequency band for which the calculator is to be retrieved.

         Returns
         -------
         TransmittingFrequencyCalculator
             Transmitting frequency calculator for the requested band.

     )doc" )
            .def_property( "transmitting_frequency_calculator",
                           py::overload_cast<>( &tgs::GroundStation::getTransmittingFrequencyCalculator ),
                           &tgs::GroundStation::setTransmittingFrequencyCalculator,
                           R"doc(

         Object that provides the transmission frequency as a function of time for (radio) tracking stations. This attribute is typically set automatically when loading tracking data files (e.g. ODF, IFMS, TNF, etc.)

         :type: TransmittingFrequencyCalculator

     )doc" )
            .def_property_readonly( "temperature_function", &tgs::GroundStation::getTemperatureFunction, R"doc(

         Function that provides the local temperature at the ground station (typically use for media corrections) as a function of time

         :type: :type: callable[[float], float]

     )doc" )
            .def_property_readonly( "pressure_function", &tgs::GroundStation::getPressureFunction, R"doc(

         Function that provides the local pressure at the ground station (typically use for media corrections) as a function of time

         :type: :type: callable[[float], float]

     )doc" )
            .def_property_readonly( "relative_humidity_function",
                                    &tgs::GroundStation::getRelativeHumidityFunction,
                                    R"doc(

         Function that provides the local relative humidity at the ground station (typically use for media corrections) as a function of time

         :type: :type: callable[[float], float]

     )doc" )
            .def_property_readonly( "pointing_angles_calculator",
                                    &tgs::GroundStation::getPointingAnglesCalculator,
                                    R"doc(

         **read-only**

         Object that performs computations of the azimuth and elevation of an arbitrary target as observed by the ground station

         :type: PointingAnglesCalculator

     )doc" )
            .def_property_readonly( "station_state", &tgs::GroundStation::getNominalStationState, R"doc(

         **read-only**

         Object that performs computations of the current (body-fixed) position and frame conversions of the ground station.

         :type: GroundStationState

     )doc" )
            .def( "set_timing_system", &tgs::GroundStation::setTimingSystem, py::arg( "timing_system" ), R"doc(

         Assign a timing system to the ground station.

         Parameters
         ----------
         timing_system : TimingSystem
             Timing system defining the station clock errors.

      )doc" )

            .def( "set_station_meteo_data", &tudat::ground_stations::GroundStation::setMeteoData, py::arg( "meteo_data" ), R"doc(

         Assign a meteorological data model to the ground station.

         Parameters
         ----------
         meteo_data : StationMeteoData
             Model supplying the meteorological quantities used for atmospheric tracking observation corrections.

      )doc" );

    /*!
     **************   BODY OBJECTS AND ASSOCIATED FUNCTIONALITY
     *******************
     */

    py::class_< tss::Body, std::shared_ptr< tss::Body > >( m,
                                                           "Body",
                                                           R"doc(

         Object that stores the environment properties and current state of
         a single body.


         Object that stores the environment properties and current state
         of a single celestial body (natural or artificial). Each separate
         environment model (gravity field, ephemeris, etc.) is stored as a
         member object in this class. During each time step, the Body gets
         updated to the current time/propagated state, and the current
         properties, in as much as they are time-dependent, can be
         extracted from this object





      )doc" )
            //            .def_property(
            //                    "ephemeris_frame_to_base_frame",
            //                    &tss::Body::getEphemerisFrameToBaseFrame,
            //                    &tss::Body::setEphemerisFrameToBaseFrame )
            .def_property_readonly( "state", &tss::Body::getState, R"doc(

         **read-only**

         The translational state of the Body, as set during the current
         step of the numerical propagation. The translational state
         stored here is always in Cartesian elements, w.r.t. the global
         frame origin, with axes along the global frame orientation. If
         the body's translational state is numerically propagated, this
         property gets extracted from the propagated state vector. If it
         is not propagated, the state is extracted from this body's
         ephemeris. In both cases, any required state transformations
         are automatically applied. Note that this function  is *only*
         valid during the numerical propagation if any aspects of the
         dynamics or dependent variables require the body's state.


	         :type: numpy.ndarray
	      )doc" )
            .def_property_readonly( "custom_state", &tss::Body::getCustomState, R"doc(

         **read-only**

         The custom state of the Body, as set during the current step of the numerical propagation.
         This property is only valid during propagation, and only when exactly one custom state is
         propagated for this body.

         :type: numpy.ndarray
      )doc" )
            .def( "get_ionosphere_model", &tudat::simulation_setup::Body::getIonosphereModel, R"doc(

         Retrieve the ionosphere model assigned to this body.

         Returns
         -------
         IonosphereModel or None
             Ionosphere model associated with the body, or None if no model has been assigned.

      )doc" )

            .def_property_readonly( "position",
                                    &tss::Body::getPosition,
                                    R"doc(

         **read-only**

         The translational position of the Body, as set during the
         current step of the numerical propagation
         (see :py:attr:`~state`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "velocity",
                                    &tss::Body::getVelocity,
                                    R"doc(

         **read-only**

         The translational velocity of the Body, as set during the
         current step of the numerical propagation
         (see :py:attr:`~state`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "inertial_to_body_fixed_frame",
                                    &tss::Body::getCurrentRotationMatrixToLocalFrame,
                                    R"doc(

         **read-only**

         The rotation from inertial frame (with global frame
         orientation) to this Body's body-fixed frame. The rotation is
         always returned here as a rotation matrix.  If the body's
         rotational state is numerically propagated, this property gets
         extracted from the propagated state vector. If it is not
         propagated, the state is extracted from this body's rotational
         ephemeris.

         .. note:: This function is **only** valid during the
                   numerical propagation if any aspects of the dynamics
                   or dependent variables require the body's rotational
                   state.


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "body_fixed_to_inertial_frame",
                                    &tss::Body::getCurrentRotationMatrixToGlobalFrame,
                                    R"doc(

         **read-only**

         The rotation from this Body's body-fixed frame to inertial
         frame (see :py:attr:`~inertial_to_body_fixed_frame`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "inertial_to_body_fixed_frame_derivative",
                                    &tss::Body::getCurrentRotationMatrixDerivativeToLocalFrame,
                                    R"doc(

         **read-only**

         Time derivative of rotation matrix from inertial frame to this
         Body's body-fixed frame
         (see :py:attr:`~inertial_to_body_fixed_frame`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "body_fixed_to_inertial_frame_derivative",
                                    &tss::Body::getCurrentRotationMatrixDerivativeToGlobalFrame,
                                    R"doc(

         **read-only**

         Time derivative of rotation matrix from this Body's body-fixed
         frame to inertial frame
         (see :py:attr:`~inertial_to_body_fixed_frame`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "inertial_angular_velocity",
                                    &tss::Body::getCurrentAngularVelocityVectorInGlobalFrame,
                                    R"doc(

         **read-only**

         Angular velocity vector of the body, expressed in inertial
         frame (see :py:attr:`~inertial_to_body_fixed_frame`).


         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "body_fixed_angular_velocity",
                                    &tss::Body::getCurrentAngularVelocityVectorInLocalFrame,
                                    R"doc(

         **read-only**

         Angular velocity vector of the body, expressed in body-fixed
         frame (see :py:attr:`~inertial_to_body_fixed_frame`).


         :type: numpy.ndarray
      )doc" )
            .def_property( "mass", &tss::Body::getBodyMass, &tss::Body::setConstantBodyMass, R"doc(

         The current mass :math:`m` of the vehicle, as used in the calculation of
         non-conservative acceleration. This attribute is a shorthand for accessing the
         mass as computed/stored in the :attr:`Body.rigid_body_properties` attribute. For certain
         types of rigid-body properties, this attribute cannot be used to (re)set the current
         mass. If the body has no    :attr:`Body.rigid_body_properties`, and this function is used to
         set a mass, a new object is automatically created, with settings analogous to the
         the :func:`~tudatpy.dynamics.environment_setup.rigid_body.constant_rigid_body_properties` setting.

         Unlike the attributes containing the state, orientation, angular velocity
         of the Body, this attribute may be used to retrieve the state during the
         propagation *and* to define the mass of a vehicle.


         :type: float
      )doc" )
            .def_property( "inertia_tensor",
                           &tss::Body::getBodyInertiaTensor,
                           py::overload_cast< const Eigen::Matrix3d& >( &tss::Body::setBodyInertiaTensor ),
                           R"doc(

         The current inertia tensor :math:`\mathbf{I}` of the vehicle, as used in the calculation of
         (for instance) the response to torques. This attribute is a shorthand for accessing the
         inertia tensor as computed/stored in the :attr:`~Body.rigid_body_properties` attribute. For certain
         types of rigid-body properties, this attribute cannot be used to (re)set the current
         mass.

         Unlike the attributes containing the state, orientation, angular velocity
         of the Body, this attribute may be used to retrieve the state during the
         propagation *and* to define the mass of a vehicle.


         :type: numpy.ndarray
      )doc" )
            .def( "state_in_base_frame_from_ephemeris",
                  &tss::Body::getStateInBaseFrameFromEphemeris< STATE_SCALAR_TYPE, TIME_TYPE >,
                  py::arg( "time" ),
                  R"doc(

         This function returns the body's state, as computed from its ephemeris model (extracted from :attr:`~Body.ephemeris`) at the current time, and (if needed)
         translates this state to the global frame origin. For the case where the origin of the body's ephemeris (extracted from :attr:`~Ephemeris.frame_origin`) is equal to the
         global frame origin of the system of bodies it is in (extracted from :attr:`SystemOfBodies.global_frame_origin`), this function is equal to ``Body.ephemeris.cartesian_state( time )``.
         Where the global frame origin and ephemeris origin is not equal, other bodies' ephemerides are queried as needed to provide this body's state w.r.t. the global frame origin


         Parameters
         ----------
         time : astro.time_representation.Time
             Time object representing seconds since J2000 (TDB) at which the state is to be computed
         Returns
         -------
         numpy.ndarray
             Cartesian state (position and velocity) of the body w.r.t. the global frame origin at the requested time.





     )doc" )
            .def_property( "ephemeris", &tss::Body::getEphemeris, &tss::Body::setEphemeris, R"doc(

         Object defining the ephemeris model of this body, used to calculate its current state as a function of time.
         Depending on the selected type of model, the type of this attribute
         is of type :class:`~Ephemeris`, or a derived class thereof.


         :type: Ephemeris
      )doc" )
            .def_property( "atmosphere_model",
                           &tss::Body::getAtmosphereModel,
                           &tss::Body::setAtmosphereModel,
                           R"doc(

         Object defining the atmosphere model of this body, used to calculate density, temperature, etc. at a given
         state/time. Depending on the selected type of model, the type of this attribute
         is of type :class:`~AtmosphereModel`, or a derived class thereof.


         :type: AtmosphereModel
      )doc" )
            .def_property( "shape_model", &tss::Body::getShapeModel, &tss::Body::setShapeModel, R"doc(

         Object defining the a shape model of this body, used to define the exterior shape of the body, for instance for
         the calculation of vehicle's altitude. Depending on the selected type of model, the type of this attribute
         is of type BodyShapeModel, or a derived class thereof.


         :type: BodyShapeModel
      )doc" )
            .def_property( "gravity_field_model",
                           &tss::Body::getGravityFieldModel,
                           &tss::Body::setGravityFieldModel,
                           R"doc(

         Object defining the a gravity field model of this body, used to define the exterior gravitational potential, and
         its gradient(s). Depending on the selected type of model, the type of this attribute
         is of type GravityFieldModel, or a derived class thereof.


         :type: GravityFieldModel
      )doc" )
            .def_property( "aerodynamic_coefficient_interface",
                           &tss::Body::getAerodynamicCoefficientInterface,
                           &tss::Body::setAerodynamicCoefficientInterface,
                           R"doc(

         Object defining the aerodynamic coefficients of the body (force-only, or force and moment)
         as a function of any number of independent variables. Depending on the selected type of model, the type of this attribute
         is of type AerodynamicCoefficientInterface, or a derived class thereof.


         :type: AerodynamicCoefficientInterface
      )doc" )
            .def_property( "flight_conditions",
                           &tss::Body::getFlightConditions,
                           &tss::Body::setFlightConditions,
                           R"doc(

         Object used to calculated and store the current flight conditions of a vehicle (altitude, latitude, longitude,
         flight-path angle, etc.) w.r.t. a central body. In case the central body contains an atmosphere, this object
         also stores current local density, Mach number, etc. This object is typically used for aerodynamic accelerations,
         guidance models or other central-body-related custom models.


         :type: FlightConditions
      )doc" )
            .def_property( "rotation_model",
                           &tss::Body::getRotationalEphemeris,
                           &tss::Body::setRotationalEphemeris,
                           R"doc(

         Object defining the orientation of the body, used to calculate the rotation to/from a body-fixed
         frame (and its derivate). Depending on the selected type of model, the type of this attribute
         is of type RotationalEphemeris, or a derived class thereof.


         :type: RotationalEphemeris
      )doc" )
            .def_property( "system_models",
                           &tss::Body::getVehicleSystems,
                           &tss::Body::setVehicleSystems,
                           R"doc(

         Object used to store physical (hardware) properties of a vehicle, such as engines, control surfaces, etc. This
         object is typically created automatically whenever such a hardware model needs to be assigned to a vehicle.


         :type: VehicleSystems
      )doc" )
            .def_property( "rigid_body_properties",
                           &tss::Body::getMassProperties,
                           &tss::Body::setMassProperties,
                           R"doc(

        Object defining the mass, center of mass and inertia tensor of the body. This object is distinct from
        the gravity field of a body (defined by the :attr:`Body.gravity_field` object). A body endowed with this property does *not*
        automatically have a gravity field created for it. However, the whenever a body is endowed with a gravity field,
        a rigid body properties attribute is created to be consistent with this gravity field (e.g. for a spherical harmonic gravity field
        the mass, center of mass and inertia tensor are created from the gravitational parameter, degree-1 coefficients, and degree-2 coefficients plus mean moment of inertia, respectively).

        :type: RigidBodyProperties
     )doc" )
            .def_property( "radiation_pressure_target_models",
                           &tss::Body::getRadiationPressureTargetModels,
                           &tss::Body::setRadiationPressureTargetModels,
                           R"doc(

        List of radiation pressure target models that exist in the body. These objects define how incoming radiation interacts with the body to produce
        a force/torque. A single body may be endowed with multiple target models, which may be selected
        for an acceleration depending on the application. For instance, a body may have a cannonball target model and a panelled target model available,
        and use one for solar radiation pressure acceleration, and the other for planetary radiation pressure acceleration (see :func:`~tudatpy.dynamics.propagation_setup.acceleration.radiation_pressure`).
        This attribute is a list of :class:`~RadiationPressureTargetModel`, or a derived class thereof.


        :type: list[RadiationPressureTargetModel]

     )doc" )
            .def_property_readonly( "time_ephemeris",
                                    &tss::Body::getTimeScaleConverter,
                                    R"doc(

         Object defining the relativistic time conversion model of this body, used to convert between
         barycentric coordinate time, body-centered coordinate time and proper time.
         Depending on the selected model, the type of this attribute is
         :class:`~TimeEphemeris`, or a derived class thereof.
         If no converter has been defined for this body, this attribute is ``None``.


         :type: TimeEphemeris

      )doc" )
            .def_property( "radiation_pressure_source_model",
                           &tss::Body::getRadiationSourceModel,
                           &tss::Body::setRadiationSourceModel,
                           R"doc(

        Object that defines the radiation that a body emits, primarily for the calculation of radiation pressure acceleration.
        It computes the irradiance at a given target location.

        This attribute is a list of :class:`~RadiationSourceModel`, or a derived class thereof.


        :type: RadiationSourceModel

     )doc" )
            .def_property_readonly( "gravitational_parameter", &tss::Body::getGravitationalParameter, R"doc(
         **read-only**

         Attribute of convenience, equivalent to ``.gravity_field_model.gravitational_parameter``


         :type: float
      )doc" )
            .def( "get_ground_station",
                  &tss::Body::getGroundStation,
                  py::arg( "station_name" ),
                  R"doc(

         This function extracts a ground station object from the body.

         This function extracts a ground station object, for a station of a given name, from the body.
         If no station of this name exists, an exception is thrown


         Parameters
         ----------
         station_name : str
             Name of the ground station that is to be retrieved.

         Returns
         -------
         GroundStation
             Ground station object of the station of requested name





     )doc" )
            .def_property_readonly( "ground_station_list",
                                    &tss::Body::getGroundStationMap,
                                    R"doc(

         Dictionary of all ground stations that exist in the body, with dictionary key being the name of the station,
         and the ground station object the key of the dictionary.


         :type: dict[str,GroundStation]
      )doc" );

    py::class_< tss::SpaceTimeProperties, std::shared_ptr< tss::SpaceTimeProperties > >( m, "SpaceTimeProperties", R"doc(

         Space-time properties associated with a :class:`~SystemOfBodies`.
         This container stores the PPN parameter set, the equivalence-principle
         LPI-violation parameter, and the internally used base metric.

      )doc" )
            .def_property( "ppn_parameter_set",
                           &tss::SpaceTimeProperties::getPpnParameterSet,
                           &tss::SpaceTimeProperties::setPpnParameterSet,
                           R"doc(

         PPN parameter set used by models built from this environment.

         :type: PPNParameterSet
      )doc" )
            .def_property( "equivalence_principle_lpi_violation_parameter",
                           &tss::SpaceTimeProperties::getEquivalencePrincipleLpiViolationParameter,
                           &tss::SpaceTimeProperties::setEquivalencePrincipleLpiViolationParameter,
                           R"doc(

         Equivalence-principle local-position-invariance violation parameter.

         :type: float
      )doc" )
            .def_property_readonly(
                    "has_base_metric",
                    []( const tss::SpaceTimeProperties& properties ) { return ( properties.getBaseMetric( ) != nullptr ); },
                    R"doc(

         **read-only**

         Whether a base metric is currently defined in this space-time
         properties container.

         :type: bool
      )doc" );

    py::class_< tss::SystemOfBodies, std::shared_ptr< tss::SystemOfBodies > >( m, "SystemOfBodies", R"doc(

         Object that contains a set of Body objects and associated frame
         information.


         Object that contains a set of Body objects and associated frame
         information. This object stored the entire environment for a
         typical Tudat numerical simulation, and is fundamental for the
         overall Tudat architecture.





      )doc" )
            .def( "get",
                  &tss::SystemOfBodies::getBody,
                  py::arg( "body_name" ),
                  R"doc(

         This function extracts a single Body object from the SystemOfBodies.


         Parameters
         ----------
         body_name : str
             Name of the Body that is to be retrieved.

         Returns
         -------
         Body
             Body object of the requested name





     )doc" )
            .def(
                    "get_body",
                    []( const tss::SystemOfBodies& bodies, const std::string& bodyName ) {
                        tudat::utilities::printDeprecationWarning( "tudatpy.dynamics.environment.SystemOfBodies.get_body",
                                                                   "tudatpy.dynamics.environment.SystemOfBodies.get",
                                                                   "Deprecated as of v1.1." );
                        return bodies.getBody( bodyName );
                    },
                    py::arg( "body_name" ),
                    R"doc(Deprecated as of v1.1. Use :meth:`~SystemOfBodies.get` instead.)doc" )
            .def( "create_empty_body",
                  &tss::SystemOfBodies::createEmptyBody< STATE_SCALAR_TYPE, TIME_TYPE >,
                  py::arg( "body_name" ),
                  py::arg( "process_body" ) = 1,
                  R"doc(

         This function creates a new empty body.

         This function creates a new empty body, and adds it to the
         :py:class:`~SystemOfBodies`. Since the body is empty, it will
         not have any environment models defined. These must all be
         added manually by a user.


         Parameters
         ----------
         body_name : string
             Name of the Body that is to be added

         process_body : bool, default=True
             Variable that defines whether this new Body will have its
             global frame origin/orientation set to conform to rest of
             the environment.

             .. warning:: Only in very rare cases should
                          this variable be anything other than ``True``.
                          Users are recommended to keep this default value
                          intact.





         Examples
         --------

         This function is often used early on in the environment
         creation segment of a simulation, following the creation of
         a :py:class:`~SystemOfBodies` from the default settings
         for celestial bodies.

         .. code-block:: python
            :emphasize-lines: 18

            # Define string names for bodies to be created from default.
            bodies_to_create = ["Sun", "Earth", "Moon", "Mars", "Venus"]

            # Use "Earth"/"J2000" as global frame origin and orientation.
            global_frame_origin = "Earth"
            global_frame_orientation = "J2000"

            # Create default body settings, usually from `spice`.
            body_settings = environment_setup.get_default_body_settings(
                bodies_to_create,
                global_frame_origin,
                global_frame_orientation)

            # Create system of selected celestial bodies
            bodies = environment_setup.create_system_of_bodies(body_settings)

            # Create vehicle objects.
            bodies.create_empty_body("Delfi-C3")

     )doc" )
            .def( "does_body_exist",
                  &tss::SystemOfBodies::doesBodyExist,
                  py::arg( "body_name" ),
                  R"doc(

         Function to check if a body with a given name exists in the SystemOfBodies

         Parameters
         ----------
         body_name : string
             Name of the Body whose existence is to be checked

         Returns
         -------
         bool
             True if the body exists in this object, false if not




     )doc" )
            .def( "list_of_bodies",
                  &tss::SystemOfBodies::getListOfBodies,
                  R"doc(

         List of names of bodies that are stored in this SystemOfBodies
     )doc" )
            //            .def("get_body_dict",
            //            &tss::SystemOfBodies::getMap,
            //                 get_docstring("SystemOfBodies.get_body_dict").c_str())
            .def( "add_body",
                  &tss::SystemOfBodies::addBody< STATE_SCALAR_TYPE, TIME_TYPE >,
                  py::arg( "body_to_add" ),
                  py::arg( "body_name" ),
                  py::arg( "process_body" ) = 1,
                  R"doc(

         This function adds an existing body, which the user has
         separately created, to the :py:class:`~SystemOfBodies`.



         Parameters
         ----------
         body_to_add : Body
             Body object that is to be added.

         body_name : str
             Name of the Body that is to be added.

         process_body : bool, default=True
             Variable that defines whether this new Body will have its
             global frame origin/orientation set to conform to rest of
             the environment.

             .. warning:: Only in very rare cases should this variable be
                          anything other than ``True``. Users are
                          recommended to keep this default value intact.





     )doc" )
            .def( "remove_body",
                  &tss::SystemOfBodies::deleteBody,
                  py::arg( "body_name" ),
                  R"doc(

         This function removes an existing body from the
         :py:class:`~SystemOfBodies`.



         .. warning:: This function does *not* necessarily delete the
                      Body object, it only removes it from this object.
                      If any existing models in the simulation refer to
                      this Body, it will persist in memory.


         Parameters
         ----------
         body_name : str
             Name of the Body that is to be removed.





     )doc" )
            .def( "global_frame_orientation",
                  &tss::SystemOfBodies::getFrameOrientation,
                  R"doc(

         Common global frame orientation for all bodies in this SystemOfBodies, described in more detail `here <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/frames_in_environment.html#frame-orientation>`__.

     )doc" )
            .def( "global_frame_origin",
                  &tss::SystemOfBodies::getFrameOrigin,
                  R"doc(

         Common global frame origin for all bodies in this SystemOfBodies, described in more detail `here <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/frames_in_environment.html#global-origin>`__.

     )doc" )
            .def_property_readonly( "space_time_properties",
                                    &tss::SystemOfBodies::getSpaceTimeProperties,
                                    R"doc(

         Space-time properties container used by models created from this system of bodies.
         This is the canonical access point for PPN parameters and the
         equivalence-principle LPI-violation parameter.

         :type: SpaceTimeProperties

     )doc" );

    //            .def_property_readonly("number_of_bodies",
    //            &tss::SystemOfBodies::getNumberOfBodies,
    //                                   get_docstring("number_of_bodies").c_str()
    //                                   );

    /*!
     **************   SUPPORTING FUNCTIONS USED ENVIRONMENT MODELS
     *******************
     */

    m.def( "is_it_dark_at_ground_station",
           &tss::isItDarkAtGroundStation,
           py::arg( "ground_station_name" ),
           py::arg( "time_tdb" ),
           py::arg( "max_sun_elevation" ),
           py::arg( "bodies" ),
           py::arg( "central_body_name" ) = "Earth",
           R"doc(

         Determine whether the Sun is below a given elevation angle as seen from a ground station.

         Determines whether a ground station is in darkness at a given time, based on the elevation angle of the Sun as
         seen from that station. The station is considered dark if the Sun's elevation angle is below
         ``max_sun_elevation`` (e.g. 0 for the geometric horizon, or a negative value for a twilight bound).


         Parameters
         ----------
         ground_station_name : str
             Name of the ground station, which must be defined on the body identified by ``central_body_name``.
         time_tdb : float
             Time (TDB seconds since J2000) at which the check is to be performed.
         max_sun_elevation : float
             Sun elevation angle [rad] below which the ground station is considered to be in darkness.
         bodies : SystemOfBodies
             System of bodies, used to retrieve the ground station, and the ephemerides of the central body and the Sun.
         central_body_name : str, default="Earth"
             Name of the body on which the ground station is located.

         Returns
         -------
         bool
             True if the Sun's elevation angle at the ground station is below ``max_sun_elevation``, false otherwise.

     )doc" );
}

}  // namespace environment
}  // namespace dynamics
}  // namespace tudatpy
