#if TUDATPY_ENABLE_DETAILED_PYBIND11_ERRORS
#define PYBIND11_DETAILED_ERROR_MESSAGES
#endif

#include "expose_tracking_data.h"

#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "fdets/expose_fdets.h"
#include "generic_text_file/expose_generic_text_file.h"
#include "ifms/expose_ifms.h"
#include "odf/expose_odf.h"
#include "psf/expose_psf.h"
#include "slr/expose_slr.h"
#include "landmarks/expose_landmarks.h"
#include "scalarTypes.h"
#include "tudat/io/trackingData.h"
#include "tudat/io/trackingDataTime.h"
#include "tudat/io/trackingSupplementaryData.h"

namespace py = pybind11;
namespace tdat = tudat::data;
namespace tom = tudat::observation_models;

namespace tudatpy
{

namespace data_input
{

namespace tracking_data
{

void expose_tracking_data( py::module& m )
{
    m.def( "get_tracking_data_epoch_bounds",
           &tdat::getTrackingDataEpochBounds< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "tracking_data" ),
           py::arg( "output_time_scale" ) = tudat::basic_astrodynamics::tdb_scale,
           R"doc(
         Return the earliest and latest observation epochs of a list of tracking data objects.

         The epochs of each tracking data object are converted from its own time scale to ``output_time_scale``. These time
         scale conversions are performed at the geocenter, so that no system of bodies is required. Tracking data objects
         without observations are skipped.

         Parameters
         ----------
         tracking_data : list[TrackingData]
             Tracking data objects, of which at least one must contain observations.
         output_time_scale : tudatpy.astro.time_representation.TimeScales, default = tdb_scale
             Time scale of the returned epochs (TAI, TT, TDB, UTC or UT1).

         Returns
         -------
         tuple[tudatpy.astro.time_representation.Time, tudatpy.astro.time_representation.Time]
             Earliest and latest observation epoch, in seconds since J2000 in ``output_time_scale``.
      )doc" );

    py::class_< tdat::AngularObservationCorrectionSettings, std::shared_ptr< tdat::AngularObservationCorrectionSettings > >(
            m,
            "AngularObservationCorrectionSettings",
            R"doc(
         Class defining the corrections to angular position observations that are computed when converting tracking data to an
         observation dataset.

         Objects of this class are provided to :meth:`TrackingDataCorrectionSettings.set_observation_correction_settings`. The corrections are
         computed and applied by :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data` (if
         its ``apply_corrections`` input is ``True``), using the environment in the system of bodies, with the functions in
         :ref:`observation_corrections`. The observed body and the observer are taken from the link ends of the tracking data.
         The observations stored in the tracking data are not modified.
      )doc" )
            .def( py::init< const std::vector< std::string >&, const bool, const std::vector< unsigned int >& >( ),
                  py::arg( "light_deflection_bodies" ) = std::vector< std::string >( ),
                  py::arg( "photocenter_correction" ) = false,
                  py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
                  R"doc(
         Class constructor.

         Parameters
         ----------
         light_deflection_bodies : list[str], default = []
             Names of the bodies for which the gravitational light deflection is corrected (no light deflection correction if
             empty).
         photocenter_correction : bool, default = False
             Request a photocenter correction. The photocenter correction takes the target's size from its shape model,
             which must be a spherical or tri-axial ellipsoid shape model. A tri-axial ellipsoid also requires a rotation model,
             whose body-fixed axes are aligned with the semi-axes of the ellipsoid.
         observation_indices : list[int], default = []
             Indices of the observations that are corrected (empty for all observations).
      )doc" )
            .def_readonly( "light_deflection_bodies", &tdat::AngularObservationCorrectionSettings::lightDeflectionBodies_ )
            .def_readonly( "photocenter_correction", &tdat::AngularObservationCorrectionSettings::photocenterCorrection_ )
            .def_readonly( "observation_indices", &tdat::AngularObservationCorrectionSettings::observationIndices_ );

    py::class_< tom::ObservationWeightSettings, std::shared_ptr< tom::ObservationWeightSettings > >( m,
                                                                                                     "ObservationWeightSettings",
                                                                                                     R"doc(
         Base class for the weights of the observations in a single observation set, or in a :class:`TrackingData` object.

         Objects of this class are created with the functions in this module (e.g. :func:`set_block_weights`), and provided to
         :meth:`TrackingDataWeightSettings.set_observation_weight_settings` or to
         :meth:`~tudatpy.estimation.observations.ObservationDataset.add_observation_set_with_weights`. The weights may be
         defined as a single value for all observations, as one value per observation or per observation component, as a matrix
         per observation (including correlations between its components), or as a single matrix for all observations (including
         correlations between different observations). The values are checked when the settings are created.
      )doc" )
            .def_property_readonly( "observation_indices",
                                    &tom::ObservationWeightSettings::getObservationIndices,
                                    R"doc(
         **read-only**

         Indices of the observations for which the weights are given (empty for all observations).

         :type: list[int]
      )doc" );

    m.def( "constant_scalar_weights",
           &tom::constantScalarWeights,
           py::arg( "weight" ),
           py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
           R"doc(
         Function to create settings with the same weight for all components of all observations.

         Parameters
         ----------
         weight : float
             Weight of each observation component.
         observation_indices : list[int], default []
             Indices of the observations for which the weights are given (all observations if empty). Only for the weights of a
             :class:`TrackingData` object; the weights of an observation set in an observation dataset are always given for all
             observations.

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    m.def( "scalar_per_observation_weights",
           &tom::scalarPerObservationWeights,
           py::arg( "weights" ),
           py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
           R"doc(
         Function to create settings with one weight per observation, used for all components of that observation.

         Parameters
         ----------
         weights : list[float]
             Weight of each observation.
         observation_indices : list[int], default []
             Indices of the observations for which the weights are given (all observations if empty). Only for the weights of a
             :class:`TrackingData` object; the weights of an observation set in an observation dataset are always given for all
             observations.

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    m.def( "diagonal_per_observation_weights",
           &tom::diagonalPerObservationWeights,
           py::arg( "weights" ),
           py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
           R"doc(
         Function to create settings with a separate weight for each component of each observation.

         Parameters
         ----------
         weights : list[numpy.ndarray[numpy.float64[m, 1]]]
             Weight of each observation component, with one vector per observation.
         observation_indices : list[int], default []
             Indices of the observations for which the weights are given (all observations if empty). Only for the weights of a
             :class:`TrackingData` object; the weights of an observation set in an observation dataset are always given for all
             observations.

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    m.def( "constant_block_weights",
           &tom::constantBlockWeights,
           py::arg( "weight_block" ),
           py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
           R"doc(
         Function to create settings with the same weight matrix (including correlations between the observation
         components) for all observations.

         Parameters
         ----------
         weight_block : numpy.ndarray[numpy.float64[m, m]]
             Symmetric weight matrix, with one row and column per observation component.
         observation_indices : list[int], default []
             Indices of the observations for which the weights are given (all observations if empty). Only for the weights of a
             :class:`TrackingData` object; the weights of an observation set in an observation dataset are always given for all
             observations.

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    m.def( "block_per_observation_weights",
           &tom::blockPerObservationWeights,
           py::arg( "weight_blocks" ),
           py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
           R"doc(
         Function to create settings with a separate weight matrix (including correlations between the observation
         components) for each observation.

         Parameters
         ----------
         weight_blocks : list[numpy.ndarray[numpy.float64[m, m]]]
             Symmetric weight matrix of each observation, with one row and column per observation component.
         observation_indices : list[int], default []
             Indices of the observations for which the weights are given (all observations if empty). Only for the weights of a
             :class:`TrackingData` object; the weights of an observation set in an observation dataset are always given for all
             observations.

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    m.def( "set_block_weights",
           &tom::setBlockWeights,
           py::arg( "weight_matrix" ),
           R"doc(
         Function to create settings with a single weight matrix for all observations, including correlations between
         different observations. These weights are always given for all observations.

         Parameters
         ----------
         weight_matrix : numpy.ndarray[numpy.float64[n, n]]
             Symmetric weight matrix, with one row and column per component of each observation (ordered by observation,
             then by component).

         Returns
         -------
         ObservationWeightSettings
             Weight settings.
      )doc" );

    py::enum_< tdat::NamedWeightingMethod >(
            m, "NamedWeightingMethod", R"doc(Named methods to compute observation weights when creating an observation dataset.)doc" )
            .value( "no_named_weighting", tdat::NamedWeightingMethod::no_named_weighting, R"doc(No named weights (default).)doc" )
            .value( "vfcc17",
                    tdat::NamedWeightingMethod::vfcc17,
                    R"doc(Weights of :cite:p:`veres2017`, including the reduction for more than four observations in the same local
night, computed from the observatory, the epoch and the ``note2`` and ``catalog`` metadata of each observation.)doc" )
            .export_values( );

    py::enum_< tdat::ObservationBlockDefinition >(
            m, "ObservationBlockDefinition", R"doc(Definitions of blocks of observations for which the weights are reduced.)doc" )
            .value( "local_night",
                    tdat::ObservationBlockDefinition::local_night,
                    R"doc(Observations taken in the same local night (as defined for the VFCC17 weights), from the same station.)doc" )
            .export_values( );

    py::enum_< tdat::BlockDeweightingRule >(
            m, "BlockDeweightingRule", R"doc(Rules to reduce the weights of the observations in a block.)doc" )
            .value( "divide_by_number_of_observations",
                    tdat::BlockDeweightingRule::divide_by_number_of_observations,
                    R"doc(Weights divided by the number of observations :math:`N` in the block.)doc" )
            .export_values( );

    py::enum_< tdat::AdesWeightingMethod >(
            m, "AdesWeightingMethod", R"doc(Weights set by :func:`~tudatpy.data_input.tracking_data.ades.read_ades_data`.)doc" )
            .value( "no_weights", tdat::AdesWeightingMethod::no_weights, R"doc(No weights.)doc" )
            .value( "uncertainty_weights",
                    tdat::AdesWeightingMethod::uncertainty_weights,
                    R"doc(Weights from the uncertainties in the file.)doc" )
            .value( "vfcc17_weights",
                    tdat::AdesWeightingMethod::vfcc17_weights,
                    R"doc(Weights of :cite:p:`veres2017` for the observations that use the uncertainties reported by the observer
(the observations that use the residual fields keep the weights from the file).)doc" )
            .export_values( );

    py::enum_< tdat::MissingPreferredAdesFieldsHandling >(
            m,
            "MissingPreferredAdesFieldsHandling",
            R"doc(Handling of an ADES observation that has only the fields of the non-preferred kind (the uncertainties reported by
the observer, or the residual fields with the uncertainties and biases adopted by an orbit computing center).)doc" )
            .value( "use_other_fields_with_warning",
                    tdat::MissingPreferredAdesFieldsHandling::use_other_fields_with_warning,
                    R"doc(Use the fields of the other kind, with a warning.)doc" )
            .value( "treat_as_missing_uncertainty",
                    tdat::MissingPreferredAdesFieldsHandling::treat_as_missing_uncertainty,
                    R"doc(Use neither kind of fields, so that the observation has no uncertainties.)doc" )
            .value( "skip_observation",
                    tdat::MissingPreferredAdesFieldsHandling::skip_observation,
                    R"doc(Remove the observation, with a warning.)doc" )
            .value( "throw_exception_for_missing_fields",
                    tdat::MissingPreferredAdesFieldsHandling::throw_exception_for_missing_fields,
                    R"doc(Raise an exception.)doc" )
            .export_values( );

    py::enum_< tdat::MissingAdesUncertaintyHandling >(
            m,
            "MissingAdesUncertaintyHandling",
            R"doc(Weights of an ADES observation without usable uncertainties, for the ``uncertainty_weights`` weighting method.)doc" )
            .value( "use_vfcc17_weights_for_missing_uncertainty",
                    tdat::MissingAdesUncertaintyHandling::use_vfcc17_weights_for_missing_uncertainty,
                    R"doc(Weights of :cite:p:`veres2017`.)doc" )
            .value( "throw_exception_for_missing_uncertainty",
                    tdat::MissingAdesUncertaintyHandling::throw_exception_for_missing_uncertainty,
                    R"doc(Raise an exception.)doc" )
            .export_values( );

    py::class_< tdat::AdesUncertaintySettings, std::shared_ptr< tdat::AdesUncertaintySettings > >( m,
                                                                                                   "AdesUncertaintySettings",
                                                                                                   R"doc(
         Settings with which :func:`~tudatpy.data_input.tracking_data.ades.read_ades_data` uses the uncertainties in an ADES file.

         Each observation uses either the uncertainties reported by the observer (rmsRA, rmsDec, rmsCorr and rmsTime), or the
         residual fields with the uncertainties and biases adopted by an orbit computing center (sigRA, sigDec, sigCorr, sigTime,
         biasRA, biasDec and biasTime), depending on the ``use_residual_fields`` input of
         :func:`~tudatpy.data_input.tracking_data.ades.read_ades_data`. The observations that use the residual fields get the
         weights from sigRA, sigDec and sigCorr and the timing uncertainty sigTime as they are given in the file, unless
         ``weighting_method`` is ``no_weights``. The other settings apply to the observations that use the uncertainties
         reported by the observer. The settings are stored in :attr:`TrackingData.ades_uncertainty_settings`.
      )doc" )
            .def( py::init( []( const tdat::MissingPreferredAdesFieldsHandling missingPreferredFields,
                                const tdat::AdesWeightingMethod weightingMethod,
                                const double minimumUncertainty,
                                const tdat::MissingAdesUncertaintyHandling missingUncertainties,
                                const bool applyNightlyDeweighting,
                                const bool addTimeUncertainties ) {
                      return tdat::AdesUncertaintySettings{ missingPreferredFields, weightingMethod,         minimumUncertainty,
                                                            missingUncertainties,   applyNightlyDeweighting, addTimeUncertainties };
                  } ),
                  py::arg( "missing_preferred_fields" ) = tdat::use_other_fields_with_warning,
                  py::arg( "weighting_method" ) = tdat::uncertainty_weights,
                  py::arg( "minimum_uncertainty" ) = 0.0,
                  py::arg( "missing_uncertainties" ) = tdat::use_vfcc17_weights_for_missing_uncertainty,
                  py::arg( "apply_nightly_deweighting" ) = false,
                  py::arg( "add_time_uncertainties" ) = false,
                  R"doc(
         Class constructor.

         Parameters
         ----------
         missing_preferred_fields : MissingPreferredAdesFieldsHandling, default = use_other_fields_with_warning
             Handling of the observations that have only the fields of the non-preferred kind.
         weighting_method : AdesWeightingMethod, default = uncertainty_weights
             Weights of the observations.
         minimum_uncertainty : float, default = 0.0
             Minimum rmsRA and rmsDec (in arcseconds) for which the uncertainties of an observation are used. For an observation
             with a smaller value, rmsRA and rmsDec are removed, so that it is handled according to ``missing_uncertainties``.
             Not applied to stellar occultation observations. Only for the ``uncertainty_weights`` weighting method.
         missing_uncertainties : MissingAdesUncertaintyHandling, default = use_vfcc17_weights_for_missing_uncertainty
             Weights of the observations without usable rmsRA and rmsDec. Only for the ``uncertainty_weights`` weighting
             method.
         apply_nightly_deweighting : bool, default = False
             Whether the weights from rmsRA and rmsDec are divided by the number of observations of the same target, from the
             same observatory, in the same local night (see :meth:`TrackingDataWeightSettings.set_block_deweighting`). Only for
             the ``uncertainty_weights`` weighting method (the VFCC17 weights include their own reduction per local night).
         add_time_uncertainties : bool, default = False
             Whether the timing uncertainties rmsTime (in seconds) are added to the observation covariance (see
             :meth:`TrackingDataWeightSettings.set_time_uncertainties`). Not for the ``no_weights`` weighting method.
      )doc" )
            .def_readonly( "missing_preferred_fields", &tdat::AdesUncertaintySettings::missingPreferredFields_ )
            .def_readonly( "weighting_method", &tdat::AdesUncertaintySettings::weightingMethod_ )
            .def_readonly( "minimum_uncertainty", &tdat::AdesUncertaintySettings::minimumUncertainty_ )
            .def_readonly( "missing_uncertainties", &tdat::AdesUncertaintySettings::missingUncertainties_ )
            .def_readonly( "apply_nightly_deweighting", &tdat::AdesUncertaintySettings::applyNightlyDeweighting_ )
            .def_readonly( "add_time_uncertainties", &tdat::AdesUncertaintySettings::addTimeUncertainties_ );

    py::class_< tdat::TrackingDataWeightSettings, std::shared_ptr< tdat::TrackingDataWeightSettings > >( m,
                                                                                                         "TrackingDataWeightSettings",
                                                                                                         R"doc(
         Settings that define the weights of the observations in a :class:`TrackingData` object, retrieved with
         :attr:`TrackingData.weight_settings`.

         The weights are computed from these settings when the tracking data is converted to an observation dataset: the
         explicit weights (see :meth:`set_observation_weight_settings`), the named weights for the observations without
         explicit weights (see :meth:`set_named_weights`), the reduction of the weights per block of observations (see
         :meth:`set_block_deweighting`) and the contribution of the timing uncertainties (see
         :meth:`set_time_uncertainties`), in this order.
      )doc" )
            .def( "set_observation_weight_settings",
                  &tdat::TrackingDataWeightSettings::setObservationWeightSettings,
                  py::arg( "observation_weight_settings" ),
                  R"doc(
         Set the explicit weights of the observations, which are known before creating an observation dataset.

         The weights may be given for all observations, or (except for set-level weights) for the observations given by the
         ``observation_indices`` of the weight settings, in which case the other observations get weights from a named method (see
         :meth:`set_named_weights`). When converting to an observation dataset with
         :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data`, these weights are combined with
         the other weight settings (see :meth:`set_named_weights`, :meth:`set_block_deweighting` and
         :meth:`set_time_uncertainties`). Explicit weights that were set before (also with
         :meth:`TrackingData.set_observation_weights`) are replaced. For angular position observations, each observation must have
         a weight for both right ascension and declination, or for neither of the two.

         Parameters
         ----------
         observation_weight_settings : ObservationWeightSettings
             Weights of the observations (see e.g. :func:`block_per_observation_weights`).

         Returns
         -------
         None
      )doc" )
            .def( "get_observation_weight_settings",
                  &tdat::TrackingDataWeightSettings::getObservationWeightSettings,
                  R"doc(
         Return the explicit weights of the observations (see :meth:`set_observation_weight_settings`).

         Returns
         -------
         ObservationWeightSettings
             Explicit weights of the observations (``None`` if not set).
      )doc" )
            .def_property_readonly( "has_observation_weight_settings",
                                    &tdat::TrackingDataWeightSettings::hasObservationWeightSettings,
                                    R"doc(
         **read-only**

         Whether explicit weights are set for the observations (with :meth:`set_observation_weight_settings` or
         :meth:`TrackingData.set_observation_weights`).

         :type: bool
      )doc" )
            .def( "clear",
                  &tdat::TrackingDataWeightSettings::clear,
                  R"doc(
         Remove all weight settings of the observations, so that all weights are equal to 1 when converting to an observation
         dataset.

         Returns
         -------
         None
      )doc" )
            .def( "set_named_weights",
                  &tdat::TrackingDataWeightSettings::setNamedWeights,
                  py::arg( "method" ),
                  R"doc(
         Set weights computed with a named method, for all observations without explicit weights (angular position
         observations only).

         The weights are computed when converting to an observation dataset. If no explicit weights are set (see
         :meth:`set_observation_weight_settings`), the named method is used for all observations.

         Parameters
         ----------
         method : NamedWeightingMethod
             Method used to compute the weights.

         Returns
         -------
         None
      )doc" )
            .def( "set_block_deweighting",
                  &tdat::TrackingDataWeightSettings::setBlockDeweighting,
                  py::arg( "block_definition" ),
                  py::arg( "rule" ),
                  py::arg( "observation_indices" ) = std::vector< unsigned int >( ),
                  R"doc(
         Set a reduction of the weights of the observations that belong to the same block (e.g. the same local night).

         The reduction is applied when converting to an observation dataset, to the explicit and named weights, before the
         contribution of the timing uncertainties is added (see :meth:`set_time_uncertainties`).

         Parameters
         ----------
         block_definition : ObservationBlockDefinition
             Definition of the blocks of observations.
         rule : BlockDeweightingRule
             Rule to reduce the weights of the observations in a block.
         observation_indices : list[int], default []
             Indices of the observations of which the weights are reduced (all observations if empty). The number of
             observations in a block includes all observations.

         Returns
         -------
         None
      )doc" )
            .def( "set_time_uncertainties",
                  &tdat::TrackingDataWeightSettings::setTimeUncertainties,
                  py::arg( "time_uncertainties" ),
                  R"doc(
         Set the uncertainties of the observation epochs, one value per observation (currently for angular position observations only, other observables raise an error when
         converting to an observation dataset).

         When the tracking data is converted to an observation dataset, the contribution of the epoch uncertainty
         :math:`\sigma_{T}` is added to the covariance :math:`\mathbf{C}_{P}` of each observation (the inverse of its
         explicit and named weights, which must be defined), following :cite:p:`farnocchia2022`:

         .. math::
            \mathbf{C}=\mathbf{C}_{P}+\sigma_{T}^{2}\begin{pmatrix}\dot{\alpha}^{2} & \dot{\alpha}\dot{\delta}\\ \dot{\alpha}\dot{\delta} & \dot{\delta}^{2}\end{pmatrix}

         where :math:`\dot{\alpha}` and :math:`\dot{\delta}` are the rates of right ascension and declination (w.r.t.
         J2000), computed from the states of the observer and observed body in the environment. The inverse of
         :math:`\mathbf{C}` is used as the (non-diagonal) weight block of each observation. For set-level weights, which
         correlate different observations, these contributions are added to the covariance of the full set.

         Parameters
         ----------
         time_uncertainties : list[float]
             (1-sigma) uncertainties of the observation epochs, in seconds, one per observation.
      )doc" )
            .def_property_readonly( "time_uncertainties",
                                    &tdat::TrackingDataWeightSettings::getTimeUncertainties,
                                    R"doc(
         **read-only**

         (1-sigma) uncertainties of the observation epochs (in seconds), one per observation (empty if not set), see
         :meth:`set_time_uncertainties`.

         :type: list[float]
      )doc" );

    py::class_< tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE >,
                std::shared_ptr< tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE > > >( m,
                                                                                                "TrackingDataCorrectionSettings",
                                                                                                R"doc(
         Settings that define the corrections to the observations in a :class:`TrackingData` object, retrieved with
         :attr:`TrackingData.correction_settings`.

         The corrections are applied when the tracking data is converted to an observation dataset with
         ``apply_corrections=True``: the corrections given per observation (see
         :meth:`TrackingData.set_observation_corrections`), the corrections from the biases of the observation epochs (see
         :meth:`set_time_biases`) and the corrections computed from models of the environment (see
         :meth:`set_observation_correction_settings`).
      )doc" )
            .def( "set_observation_correction_settings",
                  &tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE >::setObservationCorrectionSettings,
                  py::arg( "settings" ),
                  R"doc(
         Set the corrections to the angular position observations that are computed when converting to an observation dataset.

         Only possible for two-component angular position observations with times defined at the receiver. See
         :class:`AngularObservationCorrectionSettings`.

         Parameters
         ----------
         settings : AngularObservationCorrectionSettings
             Settings defining the corrections.

         Returns
         -------
         None
      )doc" )
            .def_property_readonly( "observation_correction_settings",
                                    &tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE >::getObservationCorrectionSettings,
                                    R"doc(
         **read-only**

         Settings defining the corrections to the angular position observations (``None`` if not set).

         :type: AngularObservationCorrectionSettings
      )doc" )
            .def( "set_time_biases",
                  &tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE >::setTimeBiases,
                  py::arg( "time_biases" ),
                  R"doc(
         Set the biases of the observation epochs, one value per observation (currently for angular position observations only, other observables raise an error when
         converting to an observation dataset).

         An observation with epoch :math:`t` and time bias :math:`c` is taken to be the observable at :math:`t+c`. When
         the tracking data is converted to an observation
         dataset with ``apply_corrections=True``, each observation is corrected to epoch :math:`t` as
         :math:`(\alpha,\delta)\rightarrow(\alpha-c\dot{\alpha},\delta-c\dot{\delta})`, with the rates computed as for
         :meth:`set_time_uncertainties`.

         Parameters
         ----------
         time_biases : list[float]
             Biases of the observation epochs, in seconds, one per observation.
      )doc" )
            .def_property_readonly( "time_biases",
                                    &tdat::TrackingDataCorrectionSettings< STATE_SCALAR_TYPE >::getTimeBiases,
                                    R"doc(
         **read-only**

         Biases of the observation epochs (in seconds), one per observation (empty if not set), see
         :meth:`set_time_biases`.

         :type: list[float]
      )doc" );

    py::class_< tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >, std::shared_ptr< tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE > > >(
            m,
            "TrackingData",
            R"doc(Container for source-loaded tracking observations from files and external sources. These objects are converted to observation collections by :func:`~tudatpy.estimation.observations.create_observation_collection_from_tracking_data`.)doc" )
            .def( py::init< const std::string,
                            const tdat::PlainLinkDefinition&,
                            const std::vector< Eigen::Matrix< STATE_SCALAR_TYPE, Eigen::Dynamic, 1 > >&,
                            const std::vector< TIME_TYPE >,
                            const std::string,
                            const std::string >( ),
                  py::arg( "observable_type" ),
                  py::arg( "link_ends" ),
                  py::arg( "observations" ),
                  py::arg( "epochs" ),
                  py::arg( "reference_link_end" ),
                  py::arg( "time_scale" ) = "TDB",
                  R"doc(
         Create a container for source-loaded tracking observations. Note that this constructor is typically not called directly by users,
         but that an instance of this class is created by one of the functions in this module's submodules.

         Parameters
         ----------
         observable_type : str
             Observable type represented by this data set.
         link_ends : list
             Link-end definition associated with the observations.
         observations : list
             Observation vectors.
         epochs : list
             Observation epochs.
         reference_link_end : str
             Reference link end for the observation epochs.
         time_scale : str, default "TDB"
             Time scale of the observation epochs.
      )doc" )
            .def_property_readonly( "observable_type",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getObservableType,
                                    R"doc(
         **read-only**

         Observable type represented by this data set.

         :type: str
      )doc" )
            .def_property_readonly( "link_ends",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getLinkEnds,
                                    R"doc(
         **read-only**

         Link-end definition associated with the observations.

         :type: list
      )doc" )
            .def_property_readonly( "observations",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getObservations,
                                    R"doc(
         **read-only**

         Observation vectors.

         :type: list
      )doc" )
            .def_property_readonly( "epochs",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getObservationEpochs,
                                    R"doc(
         **read-only**

         Observation epochs.

         :type: list
      )doc" )
            .def_property_readonly( "reference_link_end",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getReferenceLinkEnd,
                                    R"doc(
         **read-only**

         Reference link end for the observation epochs.

         :type: str
      )doc" )
            .def_property_readonly( "time_scale",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getTimeScale,
                                    R"doc(
         **read-only**

         Time scale of the observation epochs.

         :type: str
      )doc" )
            .def( "add_string_ancillary_setting",
                  py::overload_cast< const std::string, const std::string >(
                          &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addAncillarySettings ),
                  py::arg( "ancillary_settings_type" ),
                  py::arg( "ancillary_settings_value" ),
                  R"doc(
         Add a string ancillary setting.

         Parameters
         ----------
         ancillary_settings_type : str
             Ancillary setting identifier.
         ancillary_settings_value : str
             Ancillary setting value.

         Returns
         -------
         None
      )doc" )
            .def( "add_string_vector_ancillary_setting",
                  py::overload_cast< const std::string, const std::vector< std::string > >(
                          &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addAncillarySettings ),
                  py::arg( "ancillary_settings_type" ),
                  py::arg( "ancillary_settings_value" ),
                  R"doc(
         Add a string-vector ancillary setting.

         Parameters
         ----------
         ancillary_settings_type : str
             Ancillary setting identifier.
         ancillary_settings_value : list[str]
             Ancillary setting values.

         Returns
         -------
         None
      )doc" )
            .def( "add_double_ancillary_setting",
                  py::overload_cast< const std::string, const double >(
                          &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addAncillarySettings ),
                  py::arg( "ancillary_settings_type" ),
                  py::arg( "ancillary_settings_value" ),
                  R"doc(
         Add a floating-point ancillary setting.

         Ancillary settings present in supported tracking-data files are loaded automatically by the readers.
         This function is intended only to override or extend those settings manually, which is not part of
         the typical data-loading workflow. See :ref:`ancillary_settings` for how ancillary settings are used
         by observation models.

         Parameters
         ----------
         ancillary_settings_type : str
             Ancillary setting identifier.
         ancillary_settings_value : float
             Ancillary setting value.

         Returns
         -------
         None
      )doc" )
            .def( "add_double_vector_ancillary_setting",
                  py::overload_cast< const std::string, const std::vector< double > >(
                          &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addAncillarySettings ),
                  py::arg( "ancillary_settings_type" ),
                  py::arg( "ancillary_settings_value" ),
                  R"doc(
         Add a floating-point-vector ancillary setting.

         Ancillary settings present in supported tracking-data files are loaded automatically by the readers.
         This function is intended only to override or extend those settings manually, which is not part of
         the typical data-loading workflow. See :ref:`ancillary_settings` for how ancillary settings are used
         by observation models.

         Parameters
         ----------
         ancillary_settings_type : str
             Ancillary setting identifier.
         ancillary_settings_value : list[float]
             Ancillary setting values.

         Returns
         -------
         None
      )doc" )
            .def( "get_ancillary_settings_string_vector",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getAncillarySettingsStringVector,
                  R"doc(
         Return all string-vector ancillary settings, keyed by setting identifier.

         Returns
         -------
         dict[str, list[str]]
             Ancillary setting identifiers and their values.
      )doc" )
            .def( "get_ancillary_settings_double",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getAncillarySettingsDouble,
                  R"doc(
         Return all floating-point ancillary settings, keyed by setting identifier.

         Returns
         -------
         dict[str, float]
             Ancillary setting identifiers and their values.
      )doc" )
            .def( "get_ancillary_settings_double_vector",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getAncillarySettingsDoubleVector,
                  R"doc(
         Return all floating-point-vector ancillary settings, keyed by setting identifier.

         Returns
         -------
         dict[str, list[float]]
             Ancillary setting identifiers and their values.
      )doc" )
            .def_property_readonly( "weight_settings",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getWeightSettings,
                                    R"doc(
         **read-only**

         Settings that define the weights of the observations. The weights are set and retrieved through these settings (see
         :class:`TrackingDataWeightSettings`), and are computed from them when converting to an observation dataset.

         :type: TrackingDataWeightSettings
      )doc" )
            .def_property_readonly( "correction_settings",
                                    &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getCorrectionSettings,
                                    R"doc(
         **read-only**

         Settings that define the corrections to the observations. The corrections are set and retrieved through these settings
         (see :class:`TrackingDataCorrectionSettings`), and are applied when converting to an observation dataset with
         ``apply_corrections=True``.

         :type: TrackingDataCorrectionSettings
      )doc" )
            .def( "set_doppler_compression",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::setDopplerCompression,
                  py::arg( "count_time" ),
                  py::arg( "minimum_number_of_observations" ) = 10,
                  py::arg( "max_arc_gap" ) = 300.0,
                  R"doc(
         Compress the observations to a longer count time when they are converted to an observation dataset.

         The compression is the one of
         :func:`~tudatpy.estimation.observations.create_count_time_compressed_doppler_dataset`, applied after the
         corrections to the observations (if any). It is only available for the observable type
         ``"DsnNWayAveragedDoppler"``. No weights can be set on tracking data that is to be compressed: set the weights in
         the observation dataset.

         Parameters
         ----------
         count_time : float
             Count time (in seconds) of the compressed observations, which must be an integer multiple of the count time of
             the observations.
         minimum_number_of_observations : int, default = 10
             Minimum number of observations in an arc; shorter arcs are discarded.
         max_arc_gap : float, default = 300.0
             Maximum time (in seconds) between consecutive observations in an arc.
      )doc" )
            .def_property( "ades_uncertainty_settings",
                           &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getAdesUncertaintySettings,
                           &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::setAdesUncertaintySettings,
                           R"doc(
         Settings with which :func:`~tudatpy.data_input.tracking_data.ades.read_ades_data` used the uncertainties in the ADES
         file (``None`` if these are not optical data read from an ADES file). Set by the reader.

         :type: AdesUncertaintySettings | None
      )doc" )
            .def(
                    "set_observation_weights",
                    []( tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self,
                        const std::vector< Eigen::VectorXd >& observationWeights ) {
                        self.getWeightSettings( )->setObservationWeights( observationWeights );
                    },
                    py::arg( "observation_weights" ),
                    R"doc(
         Set per-observation weights.

         Parameters
         ----------
         observation_weights : list
             Observation weights.

         Returns
         -------
         None
      )doc" )
            .def(
                    "reset_single_observation_weight",
                    []( tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self,
                        const unsigned int index,
                        const Eigen::VectorXd& observationWeight ) {
                        self.getWeightSettings( )->setSingleObservationWeight( index, observationWeight );
                    },
                    py::arg( "index" ),
                    py::arg( "observation_weight" ),
                    R"doc(
         Reset one observation weight.

         Parameters
         ----------
         index : int
             Observation index.
         observation_weight : float
             Replacement observation weight.

         Returns
         -------
         None
      )doc" )
            .def(
                    "get_observation_weights",
                    []( const tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self ) {
                        return self.getWeightSettings( )->getObservationWeights( );
                    },
                    R"doc(
         Return per-observation weights.

         Returns
         -------
         list
             Observation weights.
      )doc" )
            .def(
                    "get_concatenated_observation_weights",
                    []( const tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self ) {
                        return self.getWeightSettings( )->getObservationWeightsVector( );
                    },
                    R"doc(
         Return concatenated observation weights.

         Returns
         -------
         list[float]
             Concatenated observation weights.
      )doc" )
            .def(
                    "set_observation_corrections",
                    []( tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self,
                        const std::vector< Eigen::Matrix< STATE_SCALAR_TYPE, Eigen::Dynamic, 1 > >& observationCorrections ) {
                        self.getCorrectionSettings( )->setObservationCorrections( observationCorrections );
                    },
                    py::arg( "observation_corrections" ),
                    R"doc(
         Set per-observation corrections.

         Parameters
         ----------
         observation_corrections : list
             Observation correction vectors.

         Returns
         -------
         None
      )doc" )
            .def(
                    "reset_single_observation_correction",
                    []( tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self,
                        const unsigned int index,
                        const Eigen::Matrix< STATE_SCALAR_TYPE, Eigen::Dynamic, 1 >& observationCorrection ) {
                        self.getCorrectionSettings( )->setSingleObservationCorrection( index, observationCorrection );
                    },
                    py::arg( "index" ),
                    py::arg( "observation_correction" ),
                    R"doc(
         Reset one observation correction.

         Parameters
         ----------
         index : int
             Observation index.
         observation_correction : numpy.ndarray
             Replacement observation correction vector.

         Returns
         -------
         None
      )doc" )
            .def(
                    "get_observation_corrections",
                    []( const tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >& self ) {
                        return self.getCorrectionSettings( )->getObservationCorrections( );
                    },
                    R"doc(
         Return per-observation corrections.

         Returns
         -------
         list
             Observation correction vectors.
      )doc" )
            .def( "add_observation_metadata",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addObservationMetadata,
                  py::arg( "key" ),
                  py::arg( "values" ),
                  "Attach one string per observation. Values remain aligned when observations are removed; "
                  "they are not interpreted as simulation ancillary settings." )
            .def( "add_numerical_observation_metadata",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::addNumericalObservationMetadata,
                  py::arg( "key" ),
                  py::arg( "values" ),
                  R"doc(
         Attach one numerical value per observation under a user-defined name.

         The values remain associated with the correct observations when observations are removed from this object, and are
         transferred to the observation dataset by
         :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data` (see
         :meth:`~tudatpy.estimation.observations.ObservationDataset.get_numerical_observation_metadata`). They are not used by
         the observation models. Values that were stored under the same name are replaced.

         Parameters
         ----------
         key : str
             Name under which the values are stored.
         values : list[float]
             Value for each observation (one per observation, regardless of the number of observation components).

         Returns
         -------
         None
      )doc" )
            .def( "get_numerical_observation_metadata",
                  py::overload_cast< const std::string& >(
                          &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getNumericalObservationMetadata, py::const_ ),
                  py::arg( "key" ),
                  py::return_value_policy::copy,
                  R"doc(
         Return the numerical values stored under a given name (see :meth:`add_numerical_observation_metadata`).

         Parameters
         ----------
         key : str
             Name under which the values are stored.

         Returns
         -------
         list[float]
             Value for each observation. An ``IndexError`` is raised if no values are stored under ``key``.
      )doc" )
            .def_property_readonly(
                    "numerical_observation_metadata",
                    py::overload_cast<>( &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::getNumericalObservationMetadata, py::const_ ),
                    py::return_value_policy::copy,
                    R"doc(
         **read-only**

         All numerical values stored with :meth:`add_numerical_observation_metadata`, with the name as key and the list
         of values (one per observation) as value.

         :type: dict[str, list[float]]
      )doc" )
            .def( "remove_single_observation_entry",
                  &tdat::TrackingData< STATE_SCALAR_TYPE, TIME_TYPE >::removeSingleObservationEntry,
                  py::arg( "index" ),
                  R"doc(
         Remove one observation entry.

         If the observation weights correlate the removed observation with other observations, the rows and columns of
         the removed observation are deleted from the weight matrix; the weights of the remaining observations are not
         recomputed from their covariance.

         Parameters
         ----------
         index : int
             Observation index to remove.

         Returns
         -------
         None
      )doc" );

    py::class_< tdat::FrequencySupplementaryData, std::shared_ptr< tdat::FrequencySupplementaryData > >(
            m, "FrequencySupplementaryData", R"doc(
         Base class for frequency supplementary data.

         Derived classes store station transmission-frequency information. When
         applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         this data is used to set frequency histories on the associated
         :class:`~tudatpy.dynamics.environment.GroundStation`, or on the
         associated body's vehicle systems if no reference point is specified.
         Ground-station creation is described in :ref:`ground_station` and by
         :class:`~tudatpy.dynamics.environment_setup.ground_station.GroundStationSettings`;
         vehicle-system setup is described in :ref:`vehicle_systems`.

         If a frequency band is set (e.g. ``"X-band"``), the frequency history is applied to that band only, which
         allows a transmitter to transmit in multiple bands simultaneously (see
         :class:`~tudatpy.dynamics.environment.MultiBandFrequencyInterpolator`). Frequency data with and without
         frequency band cannot be combined for the same transmitter.
      )doc" )
            .def_property( "frequency_band",
                           &tdat::FrequencySupplementaryData::getFrequencyBand,
                           &tdat::FrequencySupplementaryData::setFrequencyBand,
                           R"doc(
         Frequency band in which the frequency history is transmitted (``"S-band"``, ``"X-band"``, ``"Ka-band"`` or
         ``"Ku-band"``), or an empty string if the frequency history is not band-specific. The band is converted to a
         :class:`~tudatpy.dynamics.environment.FrequencyBands` value when the data are
         applied to the bodies.

         :type: str
      )doc" );

    py::class_< tdat::RampedFrequencySupplementaryData::FrequencyRamp >( m, "FrequencyRamp", R"doc(
         Container for one ground-station transmission-frequency ramp.

         Frequency ramps are stored in
         :class:`RampedFrequencySupplementaryData` and are applied to the
         associated :class:`~tudatpy.dynamics.environment.GroundStation`, or to
         the associated body's vehicle systems if no reference point is
         specified. See :ref:`ground_station` and :ref:`vehicle_systems` for
         the corresponding environment models.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const tudat::Time, const tudat::Time, const double, const double >( ),
                  py::arg( "start_time" ),
                  py::arg( "end_time" ),
                  py::arg( "start_frequency" ),
                  py::arg( "frequency_rate" ),
                  R"doc(
         Create one frequency ramp.

         Parameters
         ----------
         start_time : tudatpy.astro.time_representation.Time | float
             Ramp start time.
         end_time : tudatpy.astro.time_representation.Time | float
             Ramp end time.
         start_frequency : float
             Transmitted frequency at the ramp start time.
         frequency_rate : float
             Rate of change of the transmitted frequency during the ramp.
      )doc" )
            .def_readwrite( "start_time", &tdat::RampedFrequencySupplementaryData::FrequencyRamp::startTime_, R"doc(
         **read-only**

         Ramp start time, preserving extended epoch precision. Float inputs are accepted.

         :type: tudatpy.astro.time_representation.Time
      )doc" )
            .def_readwrite( "end_time", &tdat::RampedFrequencySupplementaryData::FrequencyRamp::endTime_, R"doc(
         **read-only**

         Ramp end time, preserving extended epoch precision. Float inputs are accepted.

         :type: tudatpy.astro.time_representation.Time
      )doc" )
            .def_readwrite( "start_frequency", &tdat::RampedFrequencySupplementaryData::FrequencyRamp::startFrequency_, R"doc(
         **read-only**

         Ramp start frequency.

         :type: float
      )doc" )
            .def_readwrite( "frequency_rate", &tdat::RampedFrequencySupplementaryData::FrequencyRamp::frequencyRate_, R"doc(
         **read-only**

         Ramp frequency rate.

         :type: float
      )doc" );

    py::class_< tdat::RampedFrequencySupplementaryData,
                std::shared_ptr< tdat::RampedFrequencySupplementaryData >,
                tdat::FrequencySupplementaryData >( m, "RampedFrequencySupplementaryData", R"doc(
         Container for ramped-frequency supplementary tracking data.

         This class stores piecewise-linear transmission-frequency ramps. When
         applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         the ramps are set on the associated
         :class:`~tudatpy.dynamics.environment.GroundStation`, or on the
         associated body's vehicle systems if no reference point is specified.
         See :ref:`ground_station`, :ref:`vehicle_systems`, and
         :class:`~tudatpy.dynamics.environment_setup.ground_station.GroundStationSettings`
         for the environment model to which this data is attached.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const std::vector< tdat::RampedFrequencySupplementaryData::FrequencyRamp >&, const std::string& >( ),
                  py::arg( "frequency_ramps" ),
                  py::arg( "frequency_band" ) = "",
                  R"doc(
         Create a ramped-frequency container from a list of ramps.

         Parameters
         ----------
         frequency_ramps : list[FrequencyRamp]
             Frequency ramps of the transmitter.
         frequency_band : str, default=""
             Frequency band in which the ramps are transmitted (``"S-band"``, ``"X-band"``, ``"Ka-band"`` or
             ``"Ku-band"``), or an empty string if the ramps are not band-specific. See
             :attr:`FrequencySupplementaryData.frequency_band`.
      )doc" )
            .def_property_readonly( "frequency_ramps",
                                    &tdat::RampedFrequencySupplementaryData::getFrequencyRamps,
                                    py::return_value_policy::copy,
                                    R"doc(
         **read-only**

         Independent copies of the frequency-ramp records. Appending ramps to
         the container does not invalidate previously retrieved records, and
         editing a retrieved record does not change the container.

         :type: list[FrequencyRamp]
      )doc" )
            .def( "add_frequency_ramp",
                  &tdat::RampedFrequencySupplementaryData::addFrequencyRamp,
                  py::arg( "start_time" ),
                  py::arg( "end_time" ),
                  py::arg( "start_frequency" ),
                  py::arg( "frequency_rate" ),
                  R"doc(
         Add one frequency ramp.

         Parameters
         ----------
         start_time : tudatpy.astro.time_representation.Time | float
             Ramp start time.
         end_time : tudatpy.astro.time_representation.Time | float
             Ramp end time.
         start_frequency : float
             Ramp start frequency.
         frequency_rate : float
             Ramp frequency rate.

         Returns
         -------
         None
      )doc" );

    py::class_< tdat::PiecewiseConstantFrequencySupplementaryData,
                std::shared_ptr< tdat::PiecewiseConstantFrequencySupplementaryData >,
                tdat::FrequencySupplementaryData >( m, "PiecewiseConstantFrequencySupplementaryData", R"doc(
         Container for piecewise-constant frequency supplementary data.

         This class stores a transmission-frequency history that is constant
         between tabulated epochs. When applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         the history is set on the associated
         :class:`~tudatpy.dynamics.environment.GroundStation`, or on the
         associated body's vehicle systems if no reference point is specified.
         Each entry takes effect at its epoch and is installed as a ramp with
         zero rate. The existing ramp calculator holds the first and last
         frequencies outside the tabulated epochs. Later entries replace earlier
         entries at the same epoch when histories or existing ramp tables are merged.
         See :ref:`ground_station`, :ref:`vehicle_systems`, and
         :class:`~tudatpy.dynamics.environment_setup.ground_station.GroundStationSettings`
         for the environment model to which this data is attached.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const std::map< double, double >&, const std::string& >( ),
                  py::arg( "frequency_history" ),
                  py::arg( "frequency_band" ) = "" )
            .def_property_readonly( "frequency_history",
                                    &tdat::PiecewiseConstantFrequencySupplementaryData::getFrequencyHistory,
                                    R"doc(
         **read-only**

         Frequency history indexed by time.

         :type: dict[float, float]
      )doc" )
            .def( "set_frequency",
                  &tdat::PiecewiseConstantFrequencySupplementaryData::setFrequency,
                  py::arg( "time" ),
                  py::arg( "frequency" ),
                  R"doc(
         Set one piecewise-constant frequency entry.

         Parameters
         ----------
         time : float
             Time at which the frequency applies.
         frequency : float
             Frequency value.

         Returns
         -------
         None
      )doc" );

    py::class_< tdat::InstrumentSupplementaryData, std::shared_ptr< tdat::InstrumentSupplementaryData > >(
            m, "InstrumentSupplementaryData", R"doc(
         Base class for instrument supplementary data.

         Derived classes store instrument information that is converted to
         environment-system models when applied to the bodies. For camera data,
         this creates camera settings for the associated body; see
         :class:`~tudatpy.dynamics.environment_setup.vehicle_systems.CameraSettings`
         and :func:`~tudatpy.dynamics.environment_setup.vehicle_systems.pinhole_camera`.
      )doc" )
            .def_property_readonly( "instrument_supplementary_data_type",
                                    &tdat::InstrumentSupplementaryData::getInstrumentSupplementaryDataKind,
                                    R"doc(
         **read-only**

         Type of instrument supplementary data.

         :type: str
      )doc" );

    py::class_< tdat::CameraCalibration >( m, "CameraCalibration", R"doc(
         Calibration of a camera, at a given time (see
         :meth:`CameraInstrumentSupplementaryData.get_calibration`).
      )doc" )
            .def_readonly( "focal_length", &tdat::CameraCalibration::focalLength_, R"doc(Camera focal length.)doc" )
            .def_readonly( "principal_point", &tdat::CameraCalibration::principalPoint_, R"doc(Camera principal point.)doc" )
            .def_readonly( "field_of_view_bounds", &tdat::CameraCalibration::fieldOfViewBounds_, R"doc(Field-of-view bounds.)doc" )
            .def_readonly( "k_matrix", &tdat::CameraCalibration::kMatrix_, R"doc(Camera K matrix.)doc" );

    py::class_< tdat::CameraInstrumentSupplementaryData,
                std::shared_ptr< tdat::CameraInstrumentSupplementaryData >,
                tdat::InstrumentSupplementaryData >( m, "CameraInstrumentSupplementaryData", R"doc(
         Container for camera instrument supplementary data.

         This class stores camera calibration, mounting and optional orientation
         history. When applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         it is converted to camera data for the associated body. See
         :class:`~tudatpy.dynamics.environment_setup.vehicle_systems.CameraSettings`
         and :func:`~tudatpy.dynamics.environment_setup.vehicle_systems.pinhole_camera`
         for the corresponding environment setup interface.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const std::string&,
                            const double,
                            const Eigen::Vector2d&,
                            const Eigen::Vector4d&,
                            const Eigen::Matrix< double, 2, 3 >&,
                            const Eigen::Matrix< double, 6, 1 >&,
                            const Eigen::Vector3d&,
                            const std::map< double, Eigen::Quaterniond >& >( ),
                  py::arg( "camera_id" ),
                  py::arg( "focal_length" ),
                  py::arg( "principal_point" ),
                  py::arg( "field_of_view_bounds" ),
                  py::arg( "k_matrix" ),
                  py::arg( "distortion_coefficients" ),
                  py::arg( "mounting_offsets" ),
                  py::arg( "rotation_from_inertial_to_camera_frame_history" ) = std::map< double, Eigen::Quaterniond >( ) )
            .def_property_readonly( "camera_id", &tdat::CameraInstrumentSupplementaryData::getCameraId, R"doc(
         **read-only**

         Camera identifier.

         :type: str
      )doc" )
            .def( "get_calibration",
                  &tdat::CameraInstrumentSupplementaryData::getCalibration,
                  py::arg( "time" ) = TUDAT_NAN,
                  R"doc(
         Function to get the calibration of the camera at a given time.

         Returns the constant calibration of the camera, or, for a camera
         whose calibration changes between pictures (such as one created
         from SUM files), that of the picture closest in time.

         Parameters
         ----------
         time : float, default=nan
             Time, in UTC seconds since J2000 (the time scale of
             :attr:`rotation_from_inertial_to_camera_frame_history`). Only
             required when the calibration changes between pictures.

         Returns
         -------
         CameraCalibration
             Calibration of the camera at the given time.
      )doc" )
            .def_property_readonly( "distortion_coefficients",
                                    &tdat::CameraInstrumentSupplementaryData::getDistortionCoefficients,
                                    R"doc(
         **read-only**

         Camera distortion coefficients.

         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "mounting_offsets", &tdat::CameraInstrumentSupplementaryData::getMountingOffsets, R"doc(
         **read-only**

         Camera mounting offsets.

         :type: numpy.ndarray
      )doc" )
            .def_property_readonly( "rotation_from_inertial_to_camera_frame_history",
                                    &tdat::CameraInstrumentSupplementaryData::getRotationFromInertialToCameraFrameHistory,
                                    R"doc(
         **read-only**

         Camera-frame rotation history indexed by picture time, in UTC seconds
         since J2000 (as in the source files; the cameras created from this
         data use TDB instead). The rotations start from the inertial frame,
         or from the body-fixed frame of :attr:`pointing_reference_body_name`
         when that is set.

         :type: dict[float, object]
      )doc" )
            .def_property( "pointing_reference_body_name",
                           &tdat::CameraInstrumentSupplementaryData::getPointingReferenceBodyName,
                           &tdat::CameraInstrumentSupplementaryData::setPointingReferenceBodyName,
                           R"doc(
         Body whose body-fixed frame the camera rotation history starts from.
         An empty string means the inertial frame.

         :type: str
      )doc" )
            .def_property( "body_fixed_position",
                           &tdat::CameraInstrumentSupplementaryData::getBodyFixedPosition,
                           &tdat::CameraInstrumentSupplementaryData::setBodyFixedPosition,
                           R"doc(
         Position of the camera in the body-fixed frame of the body that
         carries it [m]. It is used when the camera is created from this
         supplementary data. Defaults to zero.

         :type: numpy.ndarray[numpy.float64[3, 1]]
      )doc" )
            .def_property( "pointing_uncertainty_history",
                           &tdat::CameraInstrumentSupplementaryData::getPointingUncertaintyHistory,
                           &tdat::CameraInstrumentSupplementaryData::setPointingUncertaintyHistory,
                           R"doc(
         A-priori uncertainty of the camera pointing about the three camera
         axes [rad], indexed by the picture times of the rotation history (in
         UTC seconds since J2000). Empty when the source gives no value.

         :type: dict[float, numpy.ndarray[numpy.float64[3, 1]]]
      )doc" );

    py::class_< tdat::ReferencePointSupplementaryData, std::shared_ptr< tdat::ReferencePointSupplementaryData > >(
            m, "ReferencePointSupplementaryData", R"doc(
         Container for the position of a reference point fixed to a body, such
         as a ground station or a surface landmark.

         When applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         a ground station with this position is created on the associated body,
         named after the reference point. If the ground station already exists,
         its position must match.
      )doc" )
            .def( py::init< const Eigen::Vector3d& >( ), py::arg( "body_fixed_position" ) )
            .def_property_readonly( "body_fixed_position",
                                    &tdat::ReferencePointSupplementaryData::getBodyFixedPosition,
                                    R"doc(
         **read-only**

         Cartesian position of the reference point in the body-fixed frame [m].

         :type: numpy.ndarray[numpy.float64[3, 1]]
      )doc" );

    py::class_< tdat::TranslationalStateSupplementaryData >( m, "TranslationalStateSupplementaryData", R"doc(
         Container for translational-state supplementary data.

         This class stores a tabulated Cartesian state history. When applied with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         the data is converted to a tabulated ephemeris for the associated
         body. Translational-state supplementary data is not applied to a
         reference point. See
         :class:`~tudatpy.dynamics.environment_setup.ephemeris.TabulatedEphemerisSettings`
         and :func:`~tudatpy.dynamics.environment_setup.ephemeris.tabulated`
         for the corresponding environment setup interface.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const std::map< double, Eigen::Vector6d >&,
                            const std::string&,
                            const bool,
                            const std::string&,
                            const std::string& >( ),
                  py::arg( "state_history" ),
                  py::arg( "frame_origin" ),
                  py::arg( "is_velocity_defined" ),
                  py::arg( "time_scale" ) = "TDB",
                  py::arg( "frame_orientation" ) = "J2000",
                  R"doc(
         Create translational-state supplementary data from a tabulated state history.

         Parameters
         ----------
         state_history : dict[float, numpy.ndarray]
             Cartesian states (position and velocity) per epoch.
         frame_origin : str
             Origin of the frame in which the states are expressed.
         is_velocity_defined : bool
             Whether the velocity entries are valid. If False, velocities are
             computed from positions by finite differences when the data are applied.
         time_scale : str, default "TDB"
             Time scale of the epochs ("TDB" or "UTC").
         frame_orientation : str, default "J2000"
             Orientation of the frame in which the states are expressed.
      )doc" )
            .def_property_readonly( "state_history",
                                    &tdat::TranslationalStateSupplementaryData::getStateHistory,
                                    R"doc(
         **read-only**

         Translational state history indexed by time.

         :type: dict[float, numpy.ndarray]
      )doc" )
            .def_property_readonly( "frame_origin",
                                    &tdat::TranslationalStateSupplementaryData::getFrameOrigin,
                                    R"doc(
         **read-only**

         Origin of the translational-state frame.

         :type: str
      )doc" )
            .def_property_readonly( "frame_orientation",
                                    &tdat::TranslationalStateSupplementaryData::getFrameOrientation,
                                    R"doc(
         **read-only**

         Orientation of the translational-state frame.

         :type: str
      )doc" )
            .def_property_readonly( "is_velocity_defined",
                                    &tdat::TranslationalStateSupplementaryData::isVelocityDefined,
                                    R"doc(
         **read-only**

         Boolean that defines whether velocity entries are defined, if not they are computed through finite differences when this object is processed to update the environment.

         :type: bool
      )doc" )
            .def_property_readonly( "time_scale",
                                    &tdat::TranslationalStateSupplementaryData::getTimeScale,
                                    R"doc(
         **read-only**

         Time scale of the tabulated state-history epochs.

         :type: str
      )doc" );

    py::class_< tdat::RotationalStateSupplementaryData >( m, "RotationalStateSupplementaryData", R"doc(
         Container for rotational-state supplementary data.

         This class stores a tabulated rotational state history. When applied
         with
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`,
         the data is converted to a rotational ephemeris for the associated
         body. Rotational-state supplementary data is not applied to a
         reference point. See
         :class:`~tudatpy.dynamics.environment_setup.rotation_model.RotationModelSettings`
         and :func:`~tudatpy.dynamics.environment_setup.rotation_model.custom_rotation_model`
         for the corresponding environment setup interface.
      )doc" )
            .def( py::init<>( ) )
            .def_property_readonly( "rotational_state_history",
                                    &tdat::RotationalStateSupplementaryData::getRotationalStateHistory,
                                    R"doc(
         **read-only**

         Rotational state history indexed by time (as quaternion and body-fixed angular velocity).

         :type: dict[float, numpy.ndarray]
      )doc" )
            .def_property_readonly( "base_frame_orientation",
                                    &tdat::RotationalStateSupplementaryData::getBaseFrameOrientation,
                                    R"doc(
         **read-only**

         Base frame of the rotational state.

         :type: str
      )doc" )
            .def_property_readonly( "is_angular_velocity_defined",
                                    &tdat::RotationalStateSupplementaryData::isAngularVelocityDefined,
                                    R"doc(
         **read-only**

         Whether angular-velocity entries are defined (if not, they are currently also not computed when processing this object to update the environment).

         :type: bool
      )doc" );

    py::class_< tdat::TrackingSupplementaryData, std::shared_ptr< tdat::TrackingSupplementaryData > >( m,
                                                                                                       "TrackingSupplementaryData",
                                                                                                       R"doc(
         Container for tracking supplementary data.

         These objects store auxiliary information loaded from tracking data
         files and are applied to a system of bodies by
         :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`.

         Parameters
         ----------
         body_name : str
             Name of the body to which the data apply.
         reference_point_name : str
             Name of the reference point on the body, or an empty string for
             body-level data.
      )doc" )
            .def( py::init<>( ) )
            .def( py::init< const std::string&, const std::string& >( ), py::arg( "body_name" ), py::arg( "reference_point_name" ) )
            .def_property( "body_name",
                           &tdat::TrackingSupplementaryData::getBodyName,
                           &tdat::TrackingSupplementaryData::setBodyName,
                           R"doc(
         **read-only**

         Body name.

         :type: str
      )doc" )
            .def_property( "reference_point_name",
                           &tdat::TrackingSupplementaryData::getReferencePointName,
                           &tdat::TrackingSupplementaryData::setReferencePointName,
                           R"doc(
         **read-only**

         Reference point name.

         :type: str
      )doc" )
            .def_property( "is_passive_radar_reflector",
                           &tdat::TrackingSupplementaryData::isPassiveRadarReflector,
                           &tdat::TrackingSupplementaryData::setIsPassiveRadarReflector,
                           R"doc(
         Whether the named body is a passive radar reflector. Applying this
         supplementary data sets its turnaround ratio to one for every
         frequency-band pair.

         :type: bool
      )doc" )
            .def_property( "translational_state_supplementary_data",
                           &tdat::TrackingSupplementaryData::getTranslationalStateSupplementaryData,
                           &tdat::TrackingSupplementaryData::setTranslationalStateSupplementaryData,
                           R"doc(
         **read-only**

         Translational-state supplementary data.

         :type: TranslationalStateSupplementaryData
      )doc" )
            .def_property( "rotational_state_supplementary_data",
                           &tdat::TrackingSupplementaryData::getRotationalStateSupplementaryData,
                           &tdat::TrackingSupplementaryData::setRotationalStateSupplementaryData,
                           R"doc(
         **read-only**

         Rotational-state supplementary data.

         :type: RotationalStateSupplementaryData
      )doc" )
            .def_property( "frequency_supplementary_data",
                           &tdat::TrackingSupplementaryData::getFrequencySupplementaryData,
                           &tdat::TrackingSupplementaryData::setFrequencySupplementaryData,
                           R"doc(
         **read-only**

         Frequency supplementary data objects.

         :type: list[FrequencySupplementaryData]
      )doc" )
            .def_property( "instrument_supplementary_data",
                           &tdat::TrackingSupplementaryData::getInstrumentSupplementaryData,
                           &tdat::TrackingSupplementaryData::setInstrumentSupplementaryData,
                           R"doc(
         **read-only**

         Instrument supplementary data objects.

         :type: list[InstrumentSupplementaryData]
      )doc" )
            .def_property( "reference_point_supplementary_data",
                           &tdat::TrackingSupplementaryData::getReferencePointSupplementaryData,
                           &tdat::TrackingSupplementaryData::setReferencePointSupplementaryData,
                           R"doc(
         Body-fixed position of the reference point, or None if not provided.

         :type: ReferencePointSupplementaryData | None
      )doc" )
            .def( "set_frequency_supplementary_data",
                  &tdat::TrackingSupplementaryData::setFrequencySupplementaryData,
                  py::arg( "frequency_supplementary_data" ),
                  R"doc(
         Set frequency supplementary data.

         Parameters
         ----------
         frequency_supplementary_data : list[FrequencySupplementaryData]
             Frequency supplementary data objects.

         Returns
         -------
         None
      )doc" );

    auto genericTextFile = m.def_submodule( "generic_text_file" );
    generic_text_file::expose_generic_text_file( genericTextFile );

    auto odfModule = m.def_submodule( "odf" );
    odf::expose_odf( odfModule );

    auto ifmsModule = m.def_submodule( "ifms" );
    ifms::expose_ifms( ifmsModule );

    auto fdetsModule = m.def_submodule( "fdets" );
    fdets::expose_fdets( fdetsModule );

    auto psfModule = m.def_submodule( "psf" );
    psf::expose_psf( psfModule );

    auto slrModule = m.def_submodule( "slr" );
    slr::expose_slr( slrModule );

    auto landmarksModule = m.def_submodule( "landmarks" );
    landmarks::expose_landmarks( landmarksModule );
}

}  // namespace tracking_data

}  // namespace data_input

}  // namespace tudatpy
