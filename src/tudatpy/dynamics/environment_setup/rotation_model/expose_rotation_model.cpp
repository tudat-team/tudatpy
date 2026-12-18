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
#include "expose_rotation_model.h"
#include "tudat/simulation/environment_setup/createRotationModel.h"

#include <tudat/astro/reference_frames/referenceFrameTransformations.h>
#include <tudat/simulation/environment_setup/createRotationModel.h>

// #include <pybind11/chrono.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
// #include <pybind11/numpy.h>
#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace tss = tudat::simulation_setup;
namespace tba = tudat::basic_astrodynamics;

namespace tudatpy
{
namespace dynamics
{
namespace environment_setup
{
namespace rotation_model
{

void expose_rotation_model_setup( py::module& m )
{
    /////////////////////////////////////////////////////////////////////////////
    // createRotationalModel.h
    /////////////////////////////////////////////////////////////////////////////
    py::enum_< tss::RotationModelType >( m,
                                         "RotationModelType",
                                         R"doc(

         Enumeration of rotation model types.

         Enumeration of rotation model types supported by tudat.





      )doc" )
            .value( "simple_rotational_model", tss::RotationModelType::simple_rotation_model )
            .value( "spice_rotation_model",
                    tss::RotationModelType::spice_rotation_model,
                    R"doc(
      )doc" )
            .value( "gcrs_to_itrs_rotation_model",
                    tss::RotationModelType::gcrs_to_itrs_rotation_model,
                    R"doc(
      )doc" )
            .value( "synchronous_rotation_model",
                    tss::RotationModelType::synchronous_rotation_model,
                    R"doc(
      )doc" )
            .value( "planetary_rotation_model",
                    tss::RotationModelType::planetary_rotation_model,
                    R"doc(
      )doc" )
            .export_values( );

    py::enum_< tba::IAUConventions >( m,
                                      "IAUConventions",
                                      R"doc(

         Enumeration of IAU conventions for Earth rotation.

         Enumeration of IAU conventions for Earth rotation supported by tudat.





      )doc" )
            .value( "iau_2000_a",
                    tba::IAUConventions::iau_2000_a,
                    R"doc(
      )doc" )
            .value( "iau_2000_b",
                    tba::IAUConventions::iau_2000_b,
                    R"doc(
      )doc" )
            .value( "iau_2006",
                    tba::IAUConventions::iau_2006,
                    R"doc(
      )doc" )
            .export_values( );

    py::class_< tss::RotationModelSettings, std::shared_ptr< tss::RotationModelSettings > >( m, "RotationModelSettings", R"doc(

         Base class for providing settings for automatic rotation model creation.

         This class is a functional base class for settings of rotation models that require no information in addition to their type.
         Basic rotation model has constant orientation of the rotation axis (body-fixed z-axis) and constant rotation rate about this axis.
         Rotation models requiring additional information must be created using the functions which create the specific object derived from this base class.





      )doc" )
            //            .def(py::init<const
            //            tss::RotationModelType, const std::string
            //            &,
            //                 const std::string &>(),
            //                 py::arg("rotation_type"),
            //                 py::arg("base_frame"),
            //                 py::arg("target_frame"))
            .def_property_readonly( "rotation_type",
                                    &tss::RotationModelSettings::getRotationType,
                                    R"doc(

         **read-only**

         Type of rotation model that is to be created.

         :type: RotationModelType
      )doc" )
            .def_property( "base_frame",
                           &tss::RotationModelSettings::getOriginalFrame,
                           &tss::RotationModelSettings::resetOriginalFrame,
                           R"doc(

         Name of the base frame of rotation model.

         :type: str
      )doc" )
            .def_property_readonly( "target_frame",
                                    &tss::RotationModelSettings::getTargetFrame,
                                    R"doc(

         **read-only**

         Name of the target frame of rotation model.

         :type: str
      )doc" );

    py::class_< tss::SimpleRotationModelSettings, std::shared_ptr< tss::SimpleRotationModelSettings >, tss::RotationModelSettings >(
            m, "SimpleRotationModelSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple`,
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple_from_spice`.

      )doc" );

    py::class_< tss::PlanetaryRotationModelSettings, std::shared_ptr< tss::PlanetaryRotationModelSettings >, tss::RotationModelSettings >(
            m, "PlanetaryRotationModelSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy`,
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy_custom_angles`,
         :func:`~tudatpy.dynamics.environment_setup.rotation_model.mars_high_accuracy_full_custom`.

      )doc" );

    py::class_< tss::IauRotationModelSettings, std::shared_ptr< tss::IauRotationModelSettings >, tss::RotationModelSettings >(
            m, "IAURotationModelSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.environment_setup.rotation_model.iau_rotation_model`.

      )doc" );

    py::class_< tss::GcrsToItrsRotationModelSettings, std::shared_ptr< tss::GcrsToItrsRotationModelSettings >, tss::RotationModelSettings >(
            m, "GcrsToItrsRotationModelSettings", R"doc(

         Settings returned by :func:`~tudatpy.dynamics.environment_setup.rotation_model.gcrs_to_itrs`.

      )doc" )
            .def_property_readonly( "eop_file", &tss::GcrsToItrsRotationModelSettings::getEopFile, R"doc(

         **read-only**

         Path to the Earth orientation parameter file used by the GCRS to ITRS rotation model.

         :type: str

      )doc" );

    m.def( "simple",
           py::overload_cast< const std::string&, const std::string&, const Eigen::Matrix3d&, const double, const double >(
                   &tss::simpleRotationModelSettings ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "initial_orientation" ),
           py::arg( "initial_time" ),
           py::arg( "rotation_rate" ),
           R"doc(

 Function for creating simple rotation model settings.

 Function for settings object, defining a basic rotation model with constant orientation of the rotation axis and constant rotation rate about this axis.
 Rotation from original (inertial) to target (body-fixed) frame at some reference time ``initial_time`` (:math:`t_{0}`) is defined by the ``initial_orientation`` (:math:`\mathbf{R}^{(B/I)}(t_{0})`) rotation matrix.
 Rotation about the body-fixed z-axis is defined by the ``rotation_rate`` (:math:`\omega`) float variable (in rad/s). The rotation matrix is computed from:

 .. math::
    \mathbf{R}^{(B/I)}(t)=\mathbf{R}_{z}(\omega(t-t_{0}))(t_{0})\mathbf{R}^{(B/I)}(t_{0})

 where :math:`\mathbf{R}^{(B/I)}` denotes the rotation matrix from inertial to body-fixed frame, and :math:`\mathbf{R}_{z}` denotes a rotation matrix about the z-axis.

 The matrix :math:`\mathbf{R}^{(B/I)}(t_{0})` is sometimes parameterized by pole right ascension and declination (:math:`\alpha` and :math:`\delta`), as well as the meridian of date :math:`W_{0}` with

 .. math::
    \mathbf{R}^{(B/I)}(t_{0})=\mathbf{R}_{z}(W_{0})\mathbf{R}_{x}(\pi/2-\delta)\mathbf{R}_{z}(\pi/2+\alpha)


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 initial_orientation : numpy.ndarray[numpy.float64[3, 3]]
     Orientation of target frame in base frame at initial time.
 initial_time : float
     Initial time used as the reference epoch for the rotation matrices, in seconds since J2000 TDB.
 rotation_rate : float
     Constant rotation rate [rad/s] about rotational axis.
 Returns
 -------
 SimpleRotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.SimpleRotationModelSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for Earth,
 using a simple rotation model with constant orientation of the rotation axis (body-fixed z-axis), and constant rotation rate about this axis:

 .. code-block:: python

   # Set parameters describing the rotation between the two frames
   initial_orientation = np.array([[1, 0, 0], [0, -1, 0], [0, 0, 1]])
   initial_time = 12345 # [sec since J2000]
   rotation_rate = 2e-5 # [rad/s]
   original_frame = "J2000"
   target_frame = "Earth_Fixed_Simplified"
   # Create the rotation model settings and assign to body settings of "Earth"
   body_settings.get( "Earth" ).rotation_model_settings = environment_setup.rotation_model.simple(
       original_frame,
       target_frame,
       initial_orientation,
       initial_time,
       rotation_rate)


     )doc" );

    m.def( "simple_from_spice",
           &tss::simpleRotationModelFromSpiceSettings,
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "target_frame_spice" ),
           py::arg( "initial_time" ),
           R"doc(

 Function for creating simple rotation model settings using initial orientation and rotation rates from Spice.

 Function for settings object, defining a :func:`~tudatpy.dynamics.environment_setup.rotation_model.simple` rotation model with the added functionality that the initial orientation and rotation rate are extracted from Spice, as opposed to provided manually.
 Note that `only` the initial orientation and rotation rate ( at the time defined by ``initial_time`` ) are extracted from Spice - for
 the full Spice rotation model see :func:`~tudatpy.dynamics.environment_setup.rotation_model.spice`.
 Also note the distinction between the ``target_frame`` and ``target_frame_spice`` parameters.


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Target frame of rotation model - name of frame that Tudat assigns to the body-fixed frame
 target_frame_spice : str
     Spice reference of target frame - name of the frame in Spice for which the initial orientation and rotation rate are extracted.
 initial_time : float
     Initial time used as the reference epoch for the rotation matrices, in seconds since J2000 TDB.
 Returns
 -------
 SimpleRotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.SimpleRotationModelSettings` class



 Notes
 -----
 In order to create a :class:`~tudatpy.dynamics.environment_setup.rotation_model.SimpleRotationModelSettings` object which describes a synchronous rotation w.r.t. some ``central_body``,
 we require an ``ephemeris_settings`` attribute to the :class:`~tudatpy.dynamics.environment_setup.BodySettings` object of the ``central_body``.



 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for Earth,
 using a simple rotation model with constant orientation of the rotation axis (body-fixed z-axis), and constant rotation rate about this axis.
 The initial orientation and rotation rate are extracted from Spice at the time defined by ``initial_time``:

 .. code-block:: python

    # set parameters for time at which initial data is extracted from spice
    initial_time = 12345
    # set parameters for defining the rotation between frames
    original_frame = "J2000"
    target_frame = "IAU_Earth_Simplified"
    target_frame_spice = "IAU_Earth"
    # create rotation model settings and assign to body settings of "Earth"
    body_settings.get( "Earth" ).rotation_model_settings = environment_setup.rotation_model.simple_from_spice(
    original_frame, target_frame, target_frame_spice, initial_time)


     )doc" );

    m.def( "synchronous",
           &tss::synchronousRotationModelSettings,
           py::arg( "central_body_name" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           R"doc(

 Function for creating synchronous rotational ephemeris settings.

 Function for settings object, defining a synchronous rotation model where rotation of a body is defined from its relative orbit w.r.t. some central body. Specifically
 - the body-fixed x-axis is *always* pointing towards the central body
 - the body-fixed z-axis is *always* perpendicular to the orbital plane (along the direction of :math:`\mathbf{x}\times\mathbf{v}` )
 - the body-fixed y-axis completes the right-handed reference frame

 Such a model can be useful for, for instance, approximate rotation of tidally locked natural satellites or nadir-pointing spacecraft.

 Direct longitudinal libration can be added to the resulting
 :class:`~tudatpy.dynamics.environment.SynchronousRotationalEphemeris` by assigning a
 :class:`~tudatpy.dynamics.environment.DirectLongitudeLibrationCalculator` to its
 :attr:`~tudatpy.dynamics.environment.SynchronousRotationalEphemeris.libration_calculator` property.
 In this case, the angle relative to fully synchronous rotation is
 :math:`\theta=A(\mathbf{r}\cdot\mathbf{v})/\lVert\mathbf{r}\times\mathbf{v}\rVert`,
 where :math:`A` is the calculator's ``scaled_libration_amplitude``, and :math:`\mathbf{r}` and
 :math:`\mathbf{v}` are the body's position and velocity relative to its central body. The angle is in radians.

 .. note::

     A dedicated API documentation page deriving this mathematical libration model remains to be written.

 Parameters
 ----------
 central_body_name : str
     Name of the central body of synchronous rotation.
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Spice reference of target frame.
 Returns
 -------
 SynchronousRotationModelSettings
     Settings for a synchronous rotation model.

 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for the martian moon Phobos,
 We do so by assigning a synchronous rotation model to the rotation model settings of Phobos, using in this case ``"ECLIPJ2000"`` as the base frame,
 and ``"Phobos_Fixed"`` as the target frame.

 .. code-block:: python

    # define parameters describing the synchronous rotation model
    central_body_name = "Mars"
    original_frame = "ECLIPJ2000"
    target_frame = "Phobos_Fixed"
    # create rotation model settings for target frame and assign to body settings of "Phobos"
    body_settings.get( "Phobos" ).rotation_model_settings = environment_setup.rotation_model.synchronous(
    central_body_name, original_frame, target_frame)

     )doc" );

    m.def( "spice",
           &tss::spiceRotationModelSettings,
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "spice_frame_name" ) = "",
           R"doc(

 Function for creating rotation model settings from the Spice interface.

 Function for settings object, defining a rotation model directly (and entirely) from Spice interface.


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 spice_frame_name : str, default = ""
     Name of the spice reference frame name that will be used to compute the rotation to the target frame. For instance, if target_frame is set to "IAU_Earth", and ``spice_frame_name`` is set to "IAU_Mars", Tudat will extract the rotation to the IAU_Mars frame from Spice, and assign this rotation to the "IAU_Earth" frame in Tudat. By default, this input is left empty, which corresponds to it being equal to the ``target_frame``.
 Returns
 -------
 RotationModelSettings
     Instance of :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` class.





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for Earth,
 using full rotation model data from Spice:

 .. code-block:: python

    # define parameters describing the rotation between frames
    original_frame = "J2000"
    target_frame = "IAU_Earth"
    # create rotation model settings and assign to body settings of "Earth"
    body_settings.get( "Earth" ).rotation_model_settings = environment_setup.rotation_model.spice(
    original_frame, target_frame)


     )doc" );

    m.def( "gcrs_to_itrs",
           &tss::gcrsToItrsRotationModelSettings,
           py::arg( "precession_nutation_theory" ) = tba::iau_2006,
           py::arg( "base_frame" ) = "GCRS",
           py::arg_v( "cio_interpolation_settings",
                      std::shared_ptr< tudat::interpolators::InterpolatorGenerationSettings< double > >( ),
                      "None" ),
           py::arg_v( "tdb_to_tt_interpolation_settings",
                      std::shared_ptr< tudat::interpolators::InterpolatorGenerationSettings< double > >( ),
                      "None" ),
           py::arg_v( "short_term_eop_interpolation_settings",
                      std::shared_ptr< tudat::interpolators::InterpolatorGenerationSettings< double > >( ),
                      "None" ),
           py::arg_v( "precession_nutation_theory_override_for_rotation_derivative", std::optional< tba::IAUConventions >( ), "None" ),
           R"doc(

 Function for creating high-accuracy Earth rotation model settings.

 Function for settings object, defining high-accuracy Earth rotation model according to the IERS Conventions 2010 :cite:p:`Petit2010`.  The model
 computes the rotation from ITRS to GCRS (with rotation matrix :math:`\mathbf{R}^{(\text{GCRS}/\text{ITRS})}`) and its inverse from:

 .. math::
    \mathbf{R}^{(\text{GCRS}/\text{ITRS})} = \mathbf{R}^{(\text{GCRS}/\text{CIRS})}(X,Y,s)\mathbf{R}^{(\text{CIRS}/\text{TIRS})}(\theta_{E})\mathbf{R}^{(\text{TIRS}/\text{ITRS})}(x_{p}, y_{p}, s')

 using the intermediate frames TIRS (Terrestrial Intermediate Reference System) and CIRS (Celestial Intermediate Reference System) where (with equations referring to the IERS 2010 Conventions) :math:`\mathbf{R}^{(\text{GCRS}/\text{CIRS})}` implements Eq. (5.10), :math:`\mathbf{R}^{(\text{CIRS}/\text{TIRS})}` implements Eq. (5.5), and
 :math:`\mathbf{R}^{(\text{TIRS}/\text{ITRS})}` implements Eq. (5.3). The inputs to these rotation matrices are :

 * :math:`X`, :math:`Y`: Celestial pole position elements. Their nominal values :math:`X_{\text{IAU}}`, :math:`Y_{\text{IAU}}` are computed with the SOFA function ``iauXys00a``, ``iauXys00b`` or ``iauXys06a`` when selecting :class:`~tudatpy.dynamics.environment_setup.rotation_model.IAUConventions` ``iau_2000a``, ``iau_2000b`` or ``iau_2006`` as ``precession_nutation_theory`` input, respectively
 * :math:`s`: The CIO (Celestial Intermediate Origin), computed by the same SOFA function as :math:`X_{\text{IAU}}`, :math:`Y_{\text{IAU}}`
 * :math:`\theta_{E}`: Earth rotation angle (denoted as :math:`ERA` in IERS Conventions), computed from Eq. (5.15) (implemented in SOFA's ``iauEra00`` function):

   .. math::
      \theta_{E} = 2\pi\left(0.7790572732640 + 1.00273781191135448\,T_{u}\right), \qquad T_{u} = JD_{\text{UT1}} - 2451545.0

   with :math:`JD_{\text{UT1}}` the Julian date in UT1, and :math:`UT1 = UTC + \left(UT1 - UTC\right)` (see below for :math:`UT1 - UTC`)

 * :math:`x_{p}`, :math:`y_{p}`: Polar motion components
 * :math:`s'`: The TIO (Terrestrial Intermediate Origin), computed from Eq. (5.13) (implemented in SOFA's ``iauSp00`` function)

 From 01-01-1962 to the end of the IERS EOP C04 file (the eopc04_14_IAU2000.62-now.txt file in the tudat-resources directory), the daily values of the polar motion :math:`\left(x_{p}, y_{p}\right)_{\text{C04}}`, of :math:`\left(UT1 - UTC\right)_{\text{C04}}` and of the corrections :math:`\left(\Delta X, \Delta Y\right)_{\text{C04}}` from this file are linearly interpolated (for :math:`\left(UT1 - UTC\right)_{\text{C04}}`, correcting for discontinuities during days with leap seconds). After the end of the C04 file, they are held fixed at the last values in the file.

 In addition, the following short-period corrections from :cite:t:`Petit2010` are added:

 * :math:`\left(\Delta x_{p}, \Delta y_{p}\right)_{\text{IERS}}`: corrections for semi-diurnal variations due to libration for a non-rigid Earth as per Table 5.1a (with :math:`n=2`), and corrections for diurnal and semidiurnal variations due to ocean tides as per Tables 8.1a and 8.1b
 * :math:`\Delta\left(UT1 - UTC\right)_{\text{IERS}}`: corrections for semi-diurnal variations due to libration for a non-rigid Earth as per Table 5.1b, and corrections for diurnal and semidiurnal variations due to ocean tides as per Tables 8.2a and 8.2b

 For epochs :math:`t \geq` 01-01-1962, this gives:

 .. math::
    \left(x_{p}, y_{p}\right)_{t \geq 1962} = \left(x_{p}, y_{p}\right)_{\text{C04}} + \left(\Delta x_{p}, \Delta y_{p}\right)_{\text{IERS}}

 .. math::
    \left(X, Y\right)_{t \geq 1962} = \left(X, Y\right)_{\text{IAU}} + \left(\Delta X, \Delta Y\right)_{\text{C04}}

 .. math::
    \left(UT1 - UTC\right)_{t \geq 1962} = \left(UT1 - UTC\right)_{\text{C04}} + \Delta\left(UT1 - UTC\right)_{\text{IERS}}

 Before 01-01-1962, where the C04 file has no data, the following is used instead:

 * For :math:`x_{p}`, :math:`y_{p}`: the values :math:`\left(x_{p}, y_{p}\right)_{\text{C01}}` of the IERS EOP C01 series (the eopc01_polar_motion_1846-1961.txt file in the tudat-resources directory, sampled at 0.05 to 0.1 year) are linearly interpolated between 1846 and 1962. Before 1846, they are held fixed at the first values in the file
 * For UT1: we compute :math:`UT1 = TT - \Delta T`, with :math:`\Delta T = TT - UT1` from cubic spline interpolation of the historicalDeltaT.txt file in the tudat-resources directory, as a function of :math:`y = 2000 + (TT - J2000)/(365.25 \text{ days})`. We set the approximation UTC=UT1, and the short-period corrections :math:`\Delta\left(UT1 - UTC\right)_{\text{IERS}}` are not applied
 * For the corrections to :math:`X`, :math:`Y`: the values are held fixed at the first values in the C04 file

 The tabulated values of :math:`\Delta T` in the historicalDeltaT.txt file are (years in astronomical year numbering):

 * At 01-01-1962: taken from the C04 file, so that UT1 is continuous
 * Between 1956 and 1962: from the IERS EOP C01 series (:math:`32.184\text{ s} - (UT1-TAI)`, every 0.05 year)
 * Between 1948 and 1956: from the Astronomical Almanac (yearly)
 * Between -720 and 1948: from the spline of :cite:t:`Stephenson2016`, as updated by :cite:t:`Morrison2021` (yearly)
 * Between -13200 and -800: from the long-term parabola :math:`-320 + 32.5\,((y - 1825)/100)^2` s of :cite:t:`Stephenson2016` (every 100 years), offset by -358.5 s to be continuous with the spline at -720
 * Before -13200: the cubic spline is extrapolated, with a warning

 The file header and the script that generated it document the sources.

 For epochs :math:`t <` 01-01-1962, this gives:

 .. math::
    \left(x_{p}, y_{p}\right)_{t < 1962} = \left(x_{p}, y_{p}\right)_{\text{C01}} + \left(\Delta x_{p}, \Delta y_{p}\right)_{\text{IERS}}

 .. math::
    \left(X, Y\right)_{t < 1962} = \left(X, Y\right)_{\text{IAU}} + \left(\Delta X, \Delta Y\right)_{\text{C04}}\big|_{t = 1962}

 .. math::
    UT1_{t < 1962} = TT - \Delta T, \qquad \left(UT1 - UTC\right)_{t < 1962} = 0

 Note that for this model the original frame must be GCRS, J2000, EME2000 or ECLIPJ2000. GCRS and J2000 have the same (ICRF) axes, as in SPICE, where J2000 denotes the ICRF. For EME2000 (mean equator and equinox of J2000.0), the frame bias between GCRS and EME2000 is applied. The target frame (e.g. body-fixed frame) name is ITRS.

 By default, all of the above quantities are computed directly at each epoch. To reduce computation time, the three most expensive
 contributions can instead be pre-computed using the `*_interpolation_settings` arguments.

 Parameters
 ----------
 precession_nutation_theory : IAUConventions, default=iau_2006
     Setting theory for modelling Earth nutation.
 base_frame : str, default='GCRS'
     Base frame of rotation model
 cio_interpolation_settings : InterpolatorGenerationSettings, default = None
     Settings to interpolate the nominal celestial pole position :math:`X_{\text{IAU}}`, :math:`Y_{\text{IAU}}` and CIO locator :math:`s`. If ``None``, these are computed directly at each epoch.
 tdb_to_tt_interpolation_settings : InterpolatorGenerationSettings, default = None
     Settings to interpolate the difference TDB - TT. If ``None``,
     this is computed directly at each epoch.
 short_term_eop_interpolation_settings : InterpolatorGenerationSettings, default = None
     Settings to interpolate the short-period corrections :math:`\left(\Delta x_{p}, \Delta y_{p}\right)_{\text{IERS}}` and
     :math:`\Delta\left(UT1 - UTC\right)_{\text{IERS}}`. The same settings are used for both. If ``None``, these are computed
     directly at each epoch.
 precession_nutation_theory_override_for_rotation_derivative : IAUConventions, default = None
     Precession-nutation theory used only for the precession-nutation rates, which are used to compute the time derivative of the rotation matrix (which
     uses a central difference of the angles at :math:`t\pm 30` s). If ``None``, ``precession_nutation_theory`` is used. The setting is provided
     since the high-fidelity ``iau_2006`` option is computationally expensive and, although necessary for the precession-nutation angles,
     using a lower-fidelity model (such as ``iau_2000_b``) for precession-nutation angle rates is acceptable for most applications (inducing a station velocity error of up to only about 5e-7 m/s in our tests).

 Returns
 -------
 GcrsToItrsRotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.GcrsToItrsRotationModelSettings` class





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for Earth,
 using a high-accuracy Earth rotation model as defined by IERS Conventions 2010:


 .. code-block:: python

    # define parameters describing the rotation between frames
    precession_nutation_theory = environment_setup.rotation_model.IAUConventions.iau_2006
    original_frame = "J2000"
    # create rotation model settings and assign to body settings of "Earth"
    body_settings.get( "Earth" ).rotation_model_settings = environment_setup.rotation_model.gcrs_to_itrs(
    precession_nutation_theory, original_frame)


     )doc" );

    m.def( "aerodynamic_angle_based",
           &tss::aerodynamicAngleRotationSettings,
           py::arg( "central_body" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg_v( "angle_funcion", std::function< Eigen::Vector3d( const double ) >( ), "None" ),
           R"doc(

 Function for creating rotation model settings based on custom aerodynamic angles (attack, sideslip, bank).

 Function for creating rotation model settings based on custom aerodynamic angles:
 angle of attack :math:`\alpha`, sideslip angle :math:`\beta` and bank angle :math:`\sigma`. The use of this function is typical for
 simulating the dynamics of a (guided) re-entry vehicle. It calculates the rotation matrix from inertial frame to the body-fixed frame
 of the current body B (typically a vehicle) w.r.t. the body-fixed frame of a central body C (e.g., the body at which the re-entry is taking place.
 The full algorithm for :math:`R^{(I/B)}` is described by Mooij (1994), and is composed of:

 *  The rotation from inertial frame to the body fixed frame of body C, using the existing rotation model of body C
 *  The rotation from body-fixed frame of body C to the vehicle's vertical frame V. This rotation uses the current latitude and longitude angles.
 *  The rotation of the vehicle's vertical frame V to its trajectory frame T. This rotation uses the current heading and flight path angles.
 *  The rotation of the vehicle's trajectory frame T to its aerodynamic frame A. This rotation uses the current bank angle
 *  The rotation of the vehicle's aerodynamic frame A to its body-fixed frame. This rotation uses the current angle of attack and sideslip angles

 In the above algorithm, the latitude, longitude, heading and flight-path angles are computed from the vehicle's current translational state, in the body-fixed
 frame of body C. The angle of attack, sideslip angle and bank angle are to be defined by the user, through a single custom function that is passed to
 the ``angle_function`` argument of this functions


 Parameters
 ----------
 central_body : str
     Name of the central body C that is to be used.
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 angle_function : callable[[float], numpy.ndarray[numpy.float64[3, 1]]], default = None
     Custom function returning an array of three values as a function of time in seconds since J2000 TDB. The output *must* be ordered as :math:`[\alpha,\beta,\sigma]`. If this input is left empty, all three angles are fixed to 0.
 Returns
 -------
 AerodynamicAngleRotationSettings
     Settings for an aerodynamic-angle-based rotation model.






     )doc" );

    m.def( "zero_pitch_moment_aerodynamic_angle_based",
           &tss::pitchTrimRotationSettings,
           py::arg( "central_body" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg_v( "angle_funcion", std::function< Eigen::Vector2d( const double ) >( ), "None" ),
           R"doc(

 Function for creating rotation model settings based on an angle of attack calculated from pitch-trim, and custom aerodynamic angles sideslip, bank.

 Function for creating rotation model settings based on an angle of attack calculated from pitch-trim, and custom aerodynamic angles sideslip, bank. This function is
 largely identical to the :func:`~aerodynamic_angle_based`, with the difference that the angle of attack :math:`\alpha` is not provided as a custom value by the user, but is
 calculated from the body's aerodynamic moment coefficients, such that we have :math:`C_{m}=0`. This requires aerodynamic moment coefficients to be defined for the vehicle that
 depend on (among others) the body's angle of attack


 Parameters
 ----------
 central_body : str
     Name of the central body C that is to be used.
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 angle_funcion : callable[[float], numpy.ndarray[numpy.float64[2, 1]]], default = None
     Custom function returning an array of two values as a function of time in seconds since J2000 TDB. The output *must* be ordered as :math:`[\beta,\sigma]`. If this input is left empty, both angles are fixed to 0.
 Returns
 -------
 PitchTrimRotationSettings
     Settings for a zero-pitch-moment aerodynamic-angle-based rotation model.






     )doc" );

    m.def( "custom_inertial_direction_based",
           &tss::bodyFixedDirectionBasedRotationSettings,
           py::arg( "inertial_body_axis_direction" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg_v( "free_rotation_angle_function", std::function< double( const double ) >( ), "None" ),
           R"doc(

 Function for creating rotation model settings where the body-fixed x-axis is imposed to lie in a user-defined inertial direction

 Function for creating rotation model settings where the body-fixed x-axis is imposed to lie in a user-defined inertial direction :math:`\hat{\mathbf{T}}_{I}`. Specifically, it ensures
 that the rotation matrix from body-fixed to inertial frame is set up such that :math:`\hat{\mathbf{T}}_{I}=R^{(I/B)}\hat{\mathbf{i}}` (where :math:`\mathbf{i}` is the unit-vector in local x-direction).
 The complete rotation matrix requires an additional angle :math:`\phi` (rotation of the body about its body-fixed x-axis), which is set to 0 by default.

 The full rotation matrix is computed from a 3-2-1 Euler angle rotation
 :math:`R^{(I/B)}=R_{z}(\psi)R_{y}(\theta)R_{x}(\phi)`, with :math:`\psi` and :math:`\theta` computed from the suitable decomposition of :math:`\hat{\mathbf{T}}_{I}`.
 This function is typically used for simulating the (guided) dynamics of a spacecraft under thrust, where the thrust is provided in the x-direction of the body-fixed frame. By providing a suitable
 ``inertial_body_axis_direction``, this thrust can be defined to point in an arbitrary direction (typically defined by a guidance algorithm) in the inertial frame as a function of time.

 NOTE: the ``inertial_body_axis_direction`` is called with a ``NaN`` input at the start of each function evaluation of the full state derivative.
 This signals the start of a new evaluation and can be used to make custom models more efficient if multiple (related) custom functions are
 implemented in a single class `custom model user guide <https://docs.tudat.space/en/latest/user-guide/state-propagation/environment-setup/custom-models.html>`_.
 However, this does require that calling the ``inertial_body_axis_direction`` with NaN input does not result in an exception.

 Parameters
 ----------
 inertial_body_axis_direction : callable[[float], numpy.ndarray[numpy.float64[3, 1]]]
     Custom function defined by the user, which imposes the inertial orientation of the body-fixed x-axis, by providing :math:`\hat{\mathbf{T}}_{I}(t)`.
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 free_rotation_angle_function : callable[[float], float], default = None
     Custom function provided by the user, which returns a value for the free rotation angle :math:`\phi` about the body-fixed x-axis as a function of time. If this input is left empty, this angle is fixed to 0.
 Returns
 -------
 BodyFixedDirectionBasedRotationSettings
     Settings for a body-fixed-direction-based rotation model.






     )doc" );

    m.def( "orbital_state_direction_based",
           &tss::orbitalStateBasedRotationSettings,
           py::arg( "central_body" ),
           py::arg( "is_colinear_with_velocity" ),
           py::arg( "direction_is_opposite_to_vector" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ) = "",
           py::arg_v( "free_rotation_angle_function", std::function< double( const double ) >( ), "None" ),
           R"doc(

 Function for creating rotation model settings where the body-fixed x-axis is imposed to lie in the direction of a relative position or velocity vector.

 Function for creating rotation model settings where the body-fixed x-axis is imposed to lie in the direction of a relative position or velocity vector. This function is
 similar to the :func:`~custom_inertial_direction_based` function, with the exception that the :math:`\hat{\mathbf{T}}_{I}` vector is not defined by thee user, but is defined by the
 relative position vector :math:`\mathbf{r}_{C}` or velocity vector :math:`\mathbf{r}_{C}` of the vehicle w.r.t. some body C. The inputs to this function allow :math:`\hat{\mathbf{T}}_{I}` to
 be set to :math:`\pm\mathbf{r}_{C}` or :math:`\pm\mathbf{v}_{C}`, for any body C. It is typically used for simplified or preliminary thrust analyses.


 Parameters
 ----------
 central_body : str
     Name of central body w.r.t. which the position/velocity vector is to be computed
 is_colinear_with_velocity : bool
     Boolean defining whether :math:`\hat{\mathbf{T}}_{I}` is to be aligned with velocity (if true) or position (if false)
 direction_is_opposite_to_vector : bool
     Boolean defining whether :math:`\hat{\mathbf{T}}_{I}` is to be in the same direction as position/velocity (if false), or in the opposite direction (if true).
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 free_rotation_angle_function : callable[[float], float], default = None
     Custom function returning the free rotation angle :math:`\phi` about the body-fixed x-axis as a function of time in seconds since J2000 TDB. If this input is left empty, this angle is fixed to 0.
 Returns
 -------
 OrbitalStateBasedRotationSettings
     Settings for an orbital-state-direction-based rotation model.






     )doc" );

    m.def( "tabulated_rotation",
           &tss::tabulatedRotationModelSettings,
           py::arg( "rotational_state_history" ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "interpolator_settings" ) = nullptr,
           R"doc(

 Function for creating settings for a rotation model interpolated from a rotational state history.

 The rotational state at each epoch consists of the quaternion entries (see :func:`~tudatpy.astro.element_conversion.rotation_matrix_to_quaternion_entries` for conversion from rotation matrix) of the rotation from the body-fixed (target)
 frame to the base frame, followed by the angular velocity of the body [rad/s] in the body-fixed frame, as for a propagated rotational state.

 Parameters
 ----------
 rotational_state_history : dict[float, numpy.ndarray[numpy.float64[7, 1]]]
     Rotational states (quaternion entries and body-fixed angular velocity), per epoch [s since J2000].
 base_frame : str
     Name of the base frame of the rotation model.
 target_frame : str
     Name of the body-fixed (target) frame of the rotation model.
 interpolator_settings : InterpolatorSettings, default = None
     Settings of the interpolator of the rotational states (None: Lagrange interpolation of order 8).

 Returns
 -------
 RotationModelSettings
     Settings for the tabulated rotation model.

      )doc" );

    m.def( "constant_rotation_model",
           py::overload_cast< const std::string&, const std::string&, const Eigen::Matrix3d& >( &tss::constantRotationModelSettings ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "initial_orientation" ),
           R"doc(

 Function for creating simple rotation model settings for target-frames with constant orientation.

 Function for settings object, defining simple rotation model setting objects with constant rotation matrix.
 These model settings are for target frames which do not have a rotational rate in the base frame and are fully defined by their initial orientation.


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 initial_orientation : numpy.ndarray[numpy.float64[3, 3]]
     Rotation matrix from inertial to body-fixed (base to target) frame at initial time (constant throughout).
 Returns
 -------
 SimpleRotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.SimpleRotationModelSettings` class.





 Examples
 --------
 In this example, we create :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` for Earth,
 using a constant rotation matrix between Earth-fixed and inertial frame:

 .. code-block:: python

   # define parameters describing the constant orientation between frames
   original_frame = "ECLIPJ2000"
   target_frame = "Earth_fixed"
   constant_orientation = np.array([[1, 0, 0], [0, -1, 0], [0, 0, 1]])
   # create rotation model settings and assign to body settings of "Earth"
   body_settings.get( "Earth" ).rotation_model_settings = environment_setup.rotation_model.constant(
       original_frame,
       target_frame,
       constant_orientation )


     )doc" );

    m.def( "custom_rotation_model",
           &tss::customRotationModelSettings,
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "custom_rotation_matrix_function" ),
           py::arg( "finite_difference_time_step" ),
           py::arg( "orthonormalise_custom_function_return" ) = false,
           R"doc(

 Function for creating rotation model settings based on custom definition of rotation matrix.

 Function for creating rotation model settings based on custom definition of rotation matrix. The user provides a custom function that computes the rotation matrix
 from body-fixed to inertial frame as a function of time. This function can
 depend on any quantities of the user's choosing, for details on how to link the properties of the environment to this function, see `our user guide <https://docs.tudat.space/en/latest/_src_user_guide/state_propagation/environment_setup/custom_models.html>`_.
 Since this function only computes the rotation matrix directly, the rotation matrix time derivative (and consequently, the angular velocity) are computed numerically, using a second
 order finite-difference method. Note that this computation of time derivative will only take into account the explicit time-dependence of thh custom rotation matrix.

 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model.
 target_frame : str
     Name of the target frame of rotation model.
 custom_rotation_matrix_function: callable[[float], numpy.ndarray[numpy.float64[3, 3]]]
     Function computing the body-fixed-to-inertial rotation matrix as a function of time in seconds since J2000 TDB.
 finite_difference_time_step: float
     Step size to use when computing the rotation matrix derivative numerically
 orthonormalise_custom_function_return: bool, default = False
     Project the matrix returned by the custom function onto the nearest rotation matrix (:math:`\mathbf{U}\mathbf{V}^{T}`
     of its singular value decomposition) before it is used. The numerical derivative of the rotation matrix is computed
     as a finite difference of these projected matrices (the derivative itself is not an orthonormal matrix, and is not
     projected). Use this when the custom function is not exactly orthonormal, e.g. an element-wise interpolation of a
     tabulated attitude history of a fast-rotating body. An exception is thrown if the matrix returned by the custom
     function contains NaN or Inf entries.
 Returns
 -------
 CustomRotationModelSettings
     Settings for a custom rotation model.



     )doc" );

    // Add after the other model binding functions (like before the end of expose_rotation_model_setup function)
    m.def( "mars_high_accuracy",
           py::overload_cast< const std::string&, const std::string& >( &tss::getHighAccuracyMarsRotationModel ),
           py::arg( "base_frame" ) = "J2000",
           py::arg( "target_frame" ) = "Mars_Fixed",
           R"doc(

 Function for creating high-accuracy Mars rotation model settings.

 Function for settings object, defining a high-accuracy rotation model for Mars according to Konopliv et al. (2016).
 This model includes corrections for nutation, polar motion, and libration with the latest parameters.


 Parameters
 ----------
 base_frame : str, default="J2000"
     Name of the base frame of rotation model (typically "J2000" or "ECLIPJ2000").
 target_frame : str, default="Mars_Fixed"
     Name of the target (body-fixed) frame of rotation model.
 Returns
 -------
 RotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.PlanetaryRotationModelSettings` class.





 Examples
 --------
 In this example, we create rotation model settings for Mars using the high-accuracy model:

 .. code-block:: python

    # define parameters describing the rotation between frames
    base_frame = "J2000"
    target_frame = "Mars_Fixed"

    # create rotation model settings
    mars_rotation_settings = environment_setup.rotation_model.mars_high_accuracy(
        base_frame, target_frame)


     )doc" );

    m.def( "mars_high_accuracy_custom_angles",
           py::overload_cast< const std::string&, const std::string&, const double, const double, const double, const double >(
                   &tss::getHighAccuracyMarsRotationModel ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "angle_n" ),
           py::arg( "angle_j" ),
           py::arg( "angle_psi_at_epoch" ),
           py::arg( "angle_psi_rate_at_epoch" ),
           R"doc(

 Function for creating high-accuracy Mars rotation model settings with custom angles.

 Function for settings object, defining a high-accuracy rotation model for Mars with user-provided values
 for the basic angles (right ascension of pole, declination of pole, prime meridian angle and rate).


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model (typically "J2000" or "ECLIPJ2000").
 target_frame : str
     Name of the target (body-fixed) frame of rotation model.
 angle_n : float
     Right ascension of Mars' rotation axis (radians).
 angle_j : float
     Declination of Mars' rotation axis (radians).
 angle_psi_at_epoch : float
     Prime meridian angle at epoch (radians).
 angle_psi_rate_at_epoch : float
     Prime meridian rotation rate (radians/s).
 Returns
 -------
 RotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.PlanetaryRotationModelSettings` class.





 Examples
 --------
 In this example, we create rotation model settings for Mars using the high-accuracy model with custom basic angles:

 .. code-block:: python

    import numpy as np

    # define parameters
    base_frame = "J2000"
    target_frame = "Mars_Fixed_Custom"
    angle_n = np.radians(3.37919183)  # Right ascension in radians
    angle_j = np.radians(24.67682669)  # Declination in radians
    angle_psi_at_epoch = np.radians(81.9683988)  # Initial prime meridian angle
    angle_psi_rate_at_epoch = -7608.3 * np.pi/(180.0*1000.0*3600.0) / 31557600.0  # Rotation rate

    # create rotation model settings with custom angles
    mars_rotation_settings = environment_setup.rotation_model.mars_high_accuracy_custom_angles(
        base_frame, target_frame, angle_n, angle_j, angle_psi_at_epoch, angle_psi_rate_at_epoch)


     )doc" );

    m.def( "mars_high_accuracy_full_custom",
           py::overload_cast< const std::string&,
                              const std::string&,
                              const double,
                              const double,
                              const double,
                              const double,
                              const std::map< double, std::pair< double, double > >&,
                              const std::vector< std::map< double, std::pair< double, double > > >&,
                              const std::map< double, std::pair< double, double > >&,
                              const std::map< double, std::pair< double, double > >&,
                              const std::map< double, std::pair< double, double > >& >( &tss::getHighAccuracyMarsRotationModel ),
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "angle_n" ),
           py::arg( "angle_j" ),
           py::arg( "angle_psi_at_epoch" ),
           py::arg( "angle_psi_rate_at_epoch" ),
           py::arg( "nutation_correction_settings" ),
           py::arg( "mean_motion_time_dependent_phase_nutation_corrections" ),
           py::arg( "rotation_rate_corrections" ),
           py::arg( "x_polar_motion_coefficients" ),
           py::arg( "y_polar_motion_coefficients" ),
           R"doc(

 Function for creating fully customizable high-accuracy Mars rotation model settings.

 Function for settings object, defining a high-accuracy rotation model for Mars with user-provided values
 for all parameters, including basic angles and all correction coefficients for nutation, polar motion, and libration.


 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model (typically "J2000" or "ECLIPJ2000").
 target_frame : str
     Name of the target (body-fixed) frame of rotation model.
 angle_n : float
     Right ascension of Mars' rotation axis (radians).
 angle_j : float
     Declination of Mars' rotation axis (radians).
 angle_psi_at_epoch : float
     Prime meridian angle at epoch (radians).
 angle_psi_rate_at_epoch : float
     Prime meridian rotation rate (radians/s).
 nutation_correction_settings : dict[float, tuple[float, float]]
     Nutation correction coefficients, mapping from harmonic number to (cos coefficient, sin coefficient) pairs.
 mean_motion_time_dependent_phase_nutation_corrections : list[dict[float, tuple[float, float]]]
     Mean motion time-dependent phase nutation corrections.
 rotation_rate_corrections : dict[float, tuple[float, float]]
     Rotation rate correction coefficients, mapping from harmonic number to (cos coefficient, sin coefficient) pairs.
 x_polar_motion_coefficients : dict[float, tuple[float, float]]
     X-polar motion coefficients, mapping from harmonic number to (cos coefficient, sin coefficient) pairs.
 y_polar_motion_coefficients : dict[float, tuple[float, float]]
     Y-polar motion coefficients, mapping from harmonic number to (cos coefficient, sin coefficient) pairs.
 Returns
 -------
 RotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` derived :class:`~tudatpy.dynamics.environment_setup.rotation_model.PlanetaryRotationModelSettings` class.





 Examples
 --------
 In this example, we create rotation model settings for Mars using the high-accuracy model with fully custom parameters:

 .. code-block:: python

    import numpy as np
    from collections import defaultdict

    # Define basic parameters
    base_frame = "J2000"
    target_frame = "Mars_Fixed_Custom"
    angle_n = np.radians(3.37919183)
    angle_j = np.radians(24.67682669)
    angle_psi_at_epoch = np.radians(81.9683988)
    angle_psi_rate_at_epoch = -7608.3 * np.pi/(180.0*1000.0*3600.0) / 31557600.0

    # Define correction coefficients
    milliarcsec_to_rad = np.pi / (180.0 * 1000.0 * 3600.0)

    # Create nutation correction settings
    nutation_corrections = {
        0.0: (-1.4 * milliarcsec_to_rad, 0.0),
        1.0: (-0.4 * milliarcsec_to_rad, -632.6 * milliarcsec_to_rad),
        2.0: (0.0, -44.2 * milliarcsec_to_rad),
        3.0: (0.0, -4.0 * milliarcsec_to_rad)
    }

    # Create mean motion time-dependent phase nutation corrections
    mean_motion_corrections = [{
        1.0: (-49.1 * milliarcsec_to_rad, -104.5 * milliarcsec_to_rad),
        2.0: (515.7 * milliarcsec_to_rad, 1097.0 * milliarcsec_to_rad),
        3.0: (112.8 * milliarcsec_to_rad, 240.1 * milliarcsec_to_rad),
        4.0: (19.2 * milliarcsec_to_rad, 40.9 * milliarcsec_to_rad),
        5.0: (3.0 * milliarcsec_to_rad, 6.5 * milliarcsec_to_rad),
        6.0: (0.4 * milliarcsec_to_rad, 1.0 * milliarcsec_to_rad)
    }]

    # Create rotation rate corrections
    rotation_rate_corrections = {
        1.0: (481.0 * milliarcsec_to_rad, -331.0 * milliarcsec_to_rad),
        2.0: (-103.0 * milliarcsec_to_rad, -101.0 * milliarcsec_to_rad),
        3.0: (-35.0 * milliarcsec_to_rad, -4.0 * milliarcsec_to_rad),
        4.0: (-10.0 * milliarcsec_to_rad, -8.0 * milliarcsec_to_rad)
    }

    # Create polar motion coefficients
    x_polar_motion = {
        1.0: (2.8 * milliarcsec_to_rad * np.sin(np.radians(46.5)),
              2.8 * milliarcsec_to_rad * np.cos(np.radians(46.5))),
        2.0: (8.9 * milliarcsec_to_rad * np.sin(np.radians(-150.1)),
              8.9 * milliarcsec_to_rad * np.cos(np.radians(-150.1))),
        3.0: (0.0, 0.0),
        4.0: (0.0, 0.0),
        3.34: (0.0, 50.0 * milliarcsec_to_rad)
    }

    y_polar_motion = {
        1.0: (11.7 * milliarcsec_to_rad * np.sin(np.radians(118.7)),
              11.7 * milliarcsec_to_rad * np.cos(np.radians(118.7))),
        2.0: (3.9 * milliarcsec_to_rad * np.sin(np.radians(172.5)),
              3.9 * milliarcsec_to_rad * np.cos(np.radians(172.5))),
        3.0: (0.0, 0.0),
        4.0: (0.0, 0.0),
        3.34: (0.0, 50.0 * milliarcsec_to_rad)
    }

    # Create fully customized rotation model settings
    mars_rotation_settings = environment_setup.rotation_model.mars_high_accuracy_full_custom(
        base_frame, target_frame, angle_n, angle_j, angle_psi_at_epoch, angle_psi_rate_at_epoch,
        nutation_corrections, mean_motion_corrections, rotation_rate_corrections,
        x_polar_motion, y_polar_motion)


     )doc" );

    m.def( "iau_rotation_model",
           &tss::iauRotationModelSettings,
           py::arg( "base_frame" ),
           py::arg( "target_frame" ),
           py::arg( "nominal_meridian" ),
           py::arg( "nominal_pole" ),
           py::arg( "rotation_rate" ),
           py::arg( "pole_precession" ),
           py::arg( "merdian_periodic_terms" ),
           py::arg( "pole_periodic_terms" ),
           py::arg( "reference_epoch_j2000" ) = 0.0,
           py::arg( "angle_base_frame" ) = "",
           R"doc(

 Function for creating a body rotation model using the typical formulation used by the IAU

 Function for creating a body rotation model using the typical formulation used by the International
 Astronomical Union (IAU), such as those in :cite:p:`Archinal2018`. It uses the following formulation
 :math:`\mathbf{R}^{(B/I)}(t)` for the body-fixed to inertial rotation, defined by the rotation
 pole right ascension and declination (:math:`\alpha` and :math:`\delta`), and the prime meridian angle :math:`W`:

 .. math::
    \mathbf{R}^{(B/I)}(t)=\mathbf{R}_{z}(W(t))\mathbf{R}_{x}(\pi/2-\delta(t))\mathbf{R}_{z}(\pi/2+\alpha(t))

 Unlike the :func:`~simple` rotation model, which has a similar formulation, the rotation angles :math:`W`, :math:`\alpha` and :math:`\delta` are
 functions of time:

 .. math::
    W(t)=W_{0}+\dot{W}(t-t_{0})+\sum_{i}W_{i}\sin(\omega_{W_i}(t-t_{0})+\phi_{W_i})\\
    \alpha(t)=\alpha_{0}+\dot{\alpha}(t-t_{0})+\sum_{i}\alpha_{i}\sin(\omega_{N_i}t(t-t_{0})+\phi_{N_i})\\
    \delta(t)=\delta_{0}+\dot{\delta}(t-t_{0})+\sum_{i}\delta_{i}\cos(\omega_{N_i}t(t-t_{0})+\phi_{N_i})\\

 so that the angles are a combination of a linear term (rotation rate for :math:`W`; precession for :math:`\alpha` and :math:`\delta`)
 and a series of periodic terms (typically termed librations for :math:`W` and nutation for :math:`\alpha` and :math:`\delta`).

 Parameters
 ----------
 base_frame : str
     Name of the base frame of rotation model (typically "J2000" or "ECLIPJ2000").
 target_frame : str
     Name of the target (body-fixed) frame of rotation model.
 nominal_meridian : float
     Value of :math:`W_{0}`
 nominal_pole : numpy.ndarray[numpy.float64[2, 1]]
     Values of :math:`[\alpha_{0},\delta_{0}]`
 rotation_rate : float
     Value of :math:`\dot{W}`
 pole_precession : numpy.ndarray[numpy.float64[2, 1]]
     Values of :math:`[\dot{\alpha},\dot{\delta}]`
 merdian_periodic_terms : dict[float, tuple[float, float]]
     Libration terms in :math:`W` that are to be used. Dictionary key is value of :math:`\omega_{W_i}`. Value is a pair consisting of [:math:`W_{i}`, :math:`\phi_{W_{i}}`]
 pole_periodic_terms : dict[float, tuple[numpy.ndarray[numpy.float64[2, 1]], float]]
     Nutation terms for :math:`\alpha,\delta` that are to be used. Dictionary key is value of :math:`\omega_{N_{i}}`. Value is a pair consisting of [[:math:`\alpha_{i},\delta_{i}`], :math:`\phi_{N_{i}}`]
 angle_base_frame : str
     Optional argument to be used when the angles :math:`W,\alpha,\delta` do not define the rotation between ``target_frame`` and ``base_frame``, but between ``target_frame`` and ``angle_base_frame`` (this input).
     The additional required rotation between ``angle_base_frame`` and ``base_frame`` is then added to the computation of the rotation matrix (presently only J2000 and ECLIPJ2000 are supported for this input).

 Returns
 -------
 RotationModelSettings
     Instance of the :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings` class

 Examples
 --------

 In this example, we create (simplified) IAU rotation model settings for Jupiter, using the first-order terms from the default IAU model.
 Note that, if you intend to use the rotation model simply for transforming between the inertial and body-fixed frame, it is usually sufficient to use the :func:`~spice` rotation model.
 However, in the following example we set up the rotation model to be used for estimating the pole position (and optionally the pole rate), which is conveniently done using the IAU rotation model.
 Since we base our simulation on the ECLIPJ2000 frame, while literature typically reports values w.r.t. the J2000 frame, we also set the ``angle_base_frame`` to "J2000", which automatically adds the required rotation between J2000 and ECLIPJ2000 to the rotation model, while we supply the parameters in the J2000 frame.
 Note that, if the pole position is estimated later-on, the estimated parameters are defined w.r.t. the J2000 frame.

 .. code-block:: python

    import numpy as np
    from tudatpy.astro import frame_conversion, time_representation
    from tudatpy.data_input.environment_data import spice
    from tudatpy.dynamics import environment_setup

    spice.load_standard_kernels()
    global_frame_orientation = "ECLIPJ2000"

    ...

    rotation_base_frame = "J2000"
    frame_reference_epoch = time_representation.DateTime(2017, 1, 1, 12, 0, 0).to_epoch()

    # these angles are defined w.r.t. the J2000 frame
    ra, dec, W = frame_conversion.calculate_rotation_angles_from_matrix(
        spice.compute_rotation_matrix_between_frames(
            rotation_base_frame,
            "IAU_Jupiter",
            frame_reference_epoch,
        )
    )

    pm = spice.get_body_properties("JUPITER", "PM", 3)
    W_dot = np.deg2rad(pm[1]) / 86400.0

    # neglecting precession and nutation
    jupiter_rotation_model_settings = environment_setup.rotation_model.iau_rotation_model(
        base_frame=global_frame_orientation,
        target_frame="Jupiter_BF",
        nominal_meridian=W,
        nominal_pole=[ra, dec],
        rotation_rate=W_dot,
        pole_precession=[0, 0],
        merdian_periodic_terms={},
        pole_periodic_terms={},
        reference_epoch_j2000=frame_reference_epoch,
        angle_base_frame=rotation_base_frame,
    )



     )doc" );
}
}  // namespace rotation_model
}  // namespace environment_setup
}  // namespace dynamics
}  // namespace tudatpy
