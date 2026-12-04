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
#include "expose_estimation_analysis.h"

#include <pybind11/chrono.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudat/basics/deprecationWarnings.h"
#include "tudat/astro/propagators/propagateCovariance.h"
#include "tudat/astro/orbit_determination/podInputOutputTypes.h"
#include "tudat/simulation/estimation_setup/orbitDeterminationManager.h"
#include "tudat/simulation/estimation_setup/createInverseAprioriCovariance.h"

#include <tudat/io/serialization/pybind_helpers.h>
#include <tudat/io/serialization/registrations_estimation.h>

namespace py = pybind11;
namespace tss = tudat::simulation_setup;
namespace tep = tudat::estimatable_parameters;
namespace tom = tudat::observation_models;
namespace tp = tudat::propagators;
namespace trf = tudat::reference_frames;

namespace tudat
{

namespace propagators
{

std::map< double, Eigen::MatrixXd > propagateCovarianceRsw(
        const Eigen::MatrixXd initialCovariance,
        const std::shared_ptr< tss::OrbitDeterminationManager< STATE_SCALAR_TYPE, TIME_TYPE > > orbitDeterminationManager,
        const std::vector< double > evaluationTimes )
{
    std::cerr << "The propagation of covariances converted to RSW frame is deprecated as of v1.0 due to insufficient flexibility and lack "
                 "of use cases"
              << std::endl;

    const auto stateTransitionInterface = orbitDeterminationManager->getStateTransitionAndSensitivityMatrixInterface( );
    if( stateTransitionInterface->getStateTransitionMatrixSize( ) == 0 )
    {
        throw std::runtime_error(
                "Error when propagating covariance to the RSW frame: a propagated state is required; "
                "observation-only estimation is not supported." );
    }

    std::map< double, Eigen::MatrixXd > propagatedCovariance;
    tp::propagateCovariance( propagatedCovariance, initialCovariance, stateTransitionInterface, evaluationTimes );

    tss::SystemOfBodies bodies = orbitDeterminationManager->getBodies( );

    std::shared_ptr< tep::EstimatableParameterSet< STATE_SCALAR_TYPE > > parameterSet =
            orbitDeterminationManager->getParametersToEstimate( );

    std::map< int, std::shared_ptr< tep::EstimatableParameter< Eigen::Matrix< STATE_SCALAR_TYPE, Eigen::Dynamic, 1 > > > > initialStates =
            parameterSet->getInitialStateParameters( );
    std::map< std::pair< std::string, std::string >, std::vector< int > > transformationList;
    for( auto it : initialStates )
    {
        if( std::dynamic_pointer_cast< tep::InitialTranslationalStateParameter< STATE_SCALAR_TYPE > >( it.second ) )
        {
            std::shared_ptr< tep::InitialTranslationalStateParameter< STATE_SCALAR_TYPE > > currentInitialState =
                    std::dynamic_pointer_cast< tep::InitialTranslationalStateParameter< STATE_SCALAR_TYPE > >( it.second );
            transformationList[ std::make_pair( currentInitialState->getParameterName( ).second.first,
                                                currentInitialState->getCentralBody( ) ) ]
                    .push_back( it.first );
        }
        else if( std::dynamic_pointer_cast< tep::ArcWiseInitialTranslationalStateParameter< STATE_SCALAR_TYPE > >( it.second ) )
        {
            throw std::runtime_error(
                    "Error, multi-arc not yet supported in automatic "
                    "covariance conversion" );
        }
    }

    Eigen::Matrix3d currentInertialToRswPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix6d currentInertialToRswState = Eigen::Matrix6d::Zero( );
    Eigen::MatrixXd currentFullInertialToRswState = Eigen::MatrixXd::Zero( 6, 6 );

    std::map< double, Eigen::MatrixXd > propagatedRswCovariance;
    for( auto it : propagatedCovariance )
    {
        double currentTime = static_cast< double >( it.first );
        Eigen::MatrixXd currentCovariance = it.second;
        currentFullInertialToRswState.setZero( );

        for( auto it_body : transformationList )
        {
            Eigen::Vector6d relativeState = bodies.getBody( it_body.first.first )->getStateInBaseFrameFromEphemeris( currentTime ) -
                    bodies.getBody( it_body.first.second )->getStateInBaseFrameFromEphemeris( currentTime );
            currentInertialToRswPosition = trf::getInertialToRswSatelliteCenteredFrameRotationMatrix( relativeState );
            currentInertialToRswState.block( 0, 0, 3, 3 ) = currentInertialToRswPosition;
            currentInertialToRswState.block( 3, 3, 3, 3 ) = currentInertialToRswPosition;
            for( unsigned int j = 0; j < it_body.second.size( ); j++ )
            {
                int currentStartIndex = it_body.second.at( j );
                currentFullInertialToRswState.block( currentStartIndex, currentStartIndex, 6, 6 ) = currentInertialToRswState;
            }
        }
        propagatedRswCovariance[ currentTime ] =
                currentFullInertialToRswState * currentCovariance * currentFullInertialToRswState.transpose( );
    }
    return propagatedRswCovariance;
}

std::map< double, Eigen::VectorXd > propagateFormalErrorsRsw(
        const Eigen::MatrixXd initialCovariance,
        const std::shared_ptr< tss::OrbitDeterminationManager< STATE_SCALAR_TYPE, TIME_TYPE > > orbitDeterminationManager,
        const std::vector< double > evaluationTimes )
{
    std::map< double, Eigen::MatrixXd > propagatedCovariance;
    std::map< double, Eigen::VectorXd > propagatedFormalErrors;

    propagatedCovariance = propagateCovarianceRsw( initialCovariance, orbitDeterminationManager, evaluationTimes );
    tp::convertCovarianceHistoryToFormalErrorHistory( propagatedFormalErrors, propagatedCovariance );

    return propagatedFormalErrors;
}

}  // namespace propagators

}  // namespace tudat

namespace tudatpy
{
namespace estimation
{
namespace estimation_analysis
{

void expose_estimation_analysis( py::module& m )
{
    // ************** Modules ***************

    // TO BE MODIFIED ACCORDINGLY - this was for the observable_models_setup module
    // auto biases = m.def_submodule( "biases" );
    // biases::expose_biases( biases );

    py::class_< tss::EstimationConvergenceChecker, std::shared_ptr< tss::EstimationConvergenceChecker > >( m,
                                                                                                           "EstimationConvergenceChecker",
                                                                                                           R"doc(

         Class defining the convergence criteria for an estimation.

         Class defining the convergence criteria for an estimation.
         The user typically creates instances of this class via the :func:`~tudatpy.estimation.estimation_analysis.estimation_convergence_checker` function.





      )doc" );

    m.def( "estimation_convergence_checker",
           &tss::estimationConvergenceChecker,
           py::arg( "maximum_iterations" ) = 5,
           py::arg( "minimum_residual_change" ) = 0.0,
           py::arg( "minimum_residual" ) = 1.0E-20,
           py::arg( "number_of_iterations_without_improvement" ) = 2,
           R"doc(

 Function for creating an :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker` object.

 Function for creating an :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker` object, which is required for defining the convergence criteria of an estimation.


 Parameters
 ----------
 maximum_iterations : int, default = 5
     Maximum number of allowed iterations for estimation.
 minimum_residual_change : float, default = 0.0
     Minimum required change in residual between two iterations.
 minimum_residual : float, default = 1.0e-20
     Minimum value of observation residual below which estimation is converged.
 number_of_iterations_without_improvement : int, default = 2
     Number of iterations without reduction of residual.
 Returns
 -------
 :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker`
     Instance of the :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker` class, defining the convergence criteria for an estimation.






     )doc" );

    m.def( "get_camera_pointing_inverse_apriori_covariance_entries",
           &tss::getCameraPointingInverseAprioriCovarianceEntries,
           py::arg( "supplementary_data" ),
           R"doc(

 Function to get pointing a-priori entries for cameras.

 Each camera in ``supplementary_data`` with a pointing uncertainty gives one entry for its
 ``camera_pointing_correction`` parameter. The entry holds the inverse variance of each pointing correction
 component, for every picture in time order. For SUM/LMK data, the uncertainty is the SUM ``SIGMA_PTG`` value.

 The result can be passed to :func:`create_covariance_from_diagonal_entries` to build an inverse a-priori
 covariance. Use ``require_all_entries_to_match=False`` there if not all cameras are estimated.

 Parameters
 ----------
 supplementary_data : list[:class:`~tudatpy.data_input.tracking_data.TrackingSupplementaryData`]
     Tracking supplementary data, for example as returned by
     :func:`~tudatpy.data_input.tracking_data.landmarks.read_sum_lmk_data`.

 Returns
 -------
 list[tuple[tuple[EstimatableParameterTypes, tuple[str, str]], numpy.ndarray]]
     One ``(parameter_identifier, inverse_variances)`` entry per camera with a pointing uncertainty.

     )doc" );

    m.def( "get_reference_point_position_inverse_apriori_covariance_entries",
           &tss::getReferencePointPositionInverseAprioriCovarianceEntries,
           py::arg( "supplementary_data" ),
           R"doc(

 Function to get position a-priori entries for reference points, such as ground stations or landmarks.

 Each reference point in ``supplementary_data`` with a position uncertainty gives one entry for its
 ``ground_station_position`` parameter. The entry holds the inverse variance of each body-fixed position
 component. For SUM/LMK data, the uncertainty is the LMK ``SIGMA_LMK`` value.

 The result can be passed to :func:`create_covariance_from_diagonal_entries` to build an inverse a-priori
 covariance. Use ``require_all_entries_to_match=False`` there if not all reference points are estimated.

 Parameters
 ----------
 supplementary_data : list[:class:`~tudatpy.data_input.tracking_data.TrackingSupplementaryData`]
     Tracking supplementary data, for example as returned by
     :func:`~tudatpy.data_input.tracking_data.landmarks.read_sum_lmk_data`.

 Returns
 -------
 list[tuple[tuple[EstimatableParameterTypes, tuple[str, str]], numpy.ndarray]]
     One ``(parameter_identifier, inverse_variances)`` entry per reference point with a position uncertainty.

     )doc" );

    m.def( "get_reference_point_position_apriori_covariance_entries",
           &tss::getReferencePointPositionAprioriCovarianceEntries,
           py::arg( "supplementary_data" ),
           R"doc(

 Function to get position variance entries for reference points, such as ground stations or landmarks.

 Same as :func:`get_reference_point_position_inverse_apriori_covariance_entries`, but each entry holds the
 variance of each body-fixed position component instead of its inverse. For SUM/LMK data, the variance is
 the square of the LMK ``SIGMA_LMK`` value.

 Parameters
 ----------
 supplementary_data : list[:class:`~tudatpy.data_input.tracking_data.TrackingSupplementaryData`]
     Tracking supplementary data, for example as returned by
     :func:`~tudatpy.data_input.tracking_data.landmarks.read_sum_lmk_data`.

 Returns
 -------
 list[tuple[tuple[EstimatableParameterTypes, tuple[str, str]], numpy.ndarray]]
     One ``(parameter_identifier, variances)`` entry per reference point with a position uncertainty.

     )doc" );

    m.def( "create_reference_point_consider_covariance",
           &tss::createReferencePointConsiderCovariance< STATE_SCALAR_TYPE >,
           py::arg( "supplementary_data" ),
           py::arg( "parameter_set" ),
           py::arg( "consider_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
           py::arg( "require_uncertainty_for_all_reference_points" ) = true,
           R"doc(

 Function to create the consider covariance for reference points (e.g. landmarks) that are held fixed.

 Use this to keep landmark positions fixed in an estimation, while still including their uncertainty in the
 covariance of the estimated parameters. Add the landmarks as consider parameters (``consider_parameters_names`` in
 :func:`~tudatpy.dynamics.parameters_setup.create_parameter_set`) and pass the result as the consider covariance of
 the estimation or covariance analysis input.

 Each ``ground_station_position`` consider parameter with a position uncertainty in ``supplementary_data`` gets its
 position variance (for SUM/LMK data, ``SIGMA_LMK`` squared) on the diagonal. Other consider parameters keep their
 values from ``consider_covariance``.

 Parameters
 ----------
 supplementary_data : list[:class:`~tudatpy.data_input.tracking_data.TrackingSupplementaryData`]
     Tracking supplementary data holding the position uncertainties.
 parameter_set : :class:`~tudatpy.dynamics.parameters.EstimatableParameterSet`
     Parameter set that holds the consider parameters.
 consider_covariance : numpy.ndarray[numpy.float64[m, m]], default = empty
     Consider covariance to add to. If empty, the function starts from a zero matrix.
 require_uncertainty_for_all_reference_points : bool, default = True
     If True, a runtime error is raised when a ``ground_station_position`` consider parameter has no position
     uncertainty in ``supplementary_data``. If False, such a parameter keeps its values from ``consider_covariance``;
     if these are zero (for instance when ``consider_covariance`` is empty), it does not contribute to the consider
     covariance. Set to False to combine, for instance, ground stations with variances in ``consider_covariance`` and
     landmarks with SUM/LMK uncertainties.

 Returns
 -------
 numpy.ndarray[numpy.float64[m, m]]
     Covariance of the consider parameters, in the order of the consider parameter set.

     )doc" );

    m.def( "create_covariance_from_diagonal_entries",
           &tss::createCovarianceFromDiagonalEntries< STATE_SCALAR_TYPE >,
           py::arg( "parameter_set" ),
           py::arg( "covariance_diagonal_entries_per_parameter" ),
           py::arg( "require_all_entries_to_match" ) = true,
           R"doc(

 Function to create a covariance-like matrix from per-parameter diagonal-entry vectors.

 Function that creates a full covariance-like matrix for the estimated parameters in ``parameter_set``.
 The matrix is initialized as all zeros and only diagonal entries for specified parameters are set.
 This function is representation-agnostic and can be used for covariance matrices, inverse covariance matrices,
 consider covariance matrices, or any parameter-aligned diagonal matrix.

 The ``covariance_diagonal_entries_per_parameter`` input is a list where each entry is:

 * a tuple ``(parameter_identifier, covariance_diagonal_entries_vector)``

 with:

 * ``parameter_identifier`` = ``(EstimatableParameterTypes, (body_name, secondary_name))``
 * ``covariance_diagonal_entries_vector`` = 1D vector of diagonal values.
   The vector is interpreted per matched parameter block:
   - length 1: the scalar is broadcast to all components of the matched parameter block
   - length = parameter block size: each vector element is used for the corresponding block component

 If both strings in ``parameter_identifier`` are empty, parameter matching is performed by enum only.
 In case of multiple matching parameters, the same a priori constraint is applied to each match.

 For each matched parameter block, the values from ``covariance_diagonal_entries_vector`` are written directly to
 the corresponding diagonal entries of the output matrix.
 Consider parameters in ``parameter_set`` are skipped; to build a consider covariance, pass
 ``parameter_set.consider_parameters`` as ``parameter_set``.

 Parameters
 ----------
 parameter_set : :class:`~tudatpy.dynamics.parameters.EstimatableParameterSet`
     Consolidated set of estimated parameters.
 covariance_diagonal_entries_per_parameter : list[tuple[tuple[EstimatableParameterTypes, tuple[str, str]], numpy.ndarray]]
     List of ``(parameter_identifier, covariance_diagonal_entries_vector)`` entries.
 require_all_entries_to_match : bool, default = True
     If True, each ``parameter_identifier`` must match at least one estimated parameter block, otherwise a runtime
     error is raised.
     If False, non-matching identifiers are ignored.

 Returns
 -------
 numpy.ndarray[numpy.float64[m, m]]
     Covariance-like matrix with specified diagonal entries.

     )doc" );

    m.def( "add_covariance_diagonal_entries",
           &tss::addCovarianceDiagonalEntries< STATE_SCALAR_TYPE >,
           py::arg( "covariance_matrix" ),
           py::arg( "parameter_set" ),
           py::arg( "covariance_diagonal_entries_per_parameter" ),
           py::arg( "require_all_entries_to_match" ) = true,
           R"doc(

 Function to add or update diagonal entries in a covariance-like matrix.

 Function that takes an existing covariance-like matrix and sets diagonal entries from the provided
 per-parameter diagonal-entry vectors. Existing matrix entries are preserved, except for constrained diagonal entries which
 are overwritten.
 This function is representation-agnostic and can be used for covariance matrices, inverse covariance matrices,
 consider covariance matrices, or any parameter-aligned diagonal matrix.

 If ``covariance_matrix`` is provided as a 0x0 matrix, a zero matrix with the estimated parameter dimension
 is created before applying entries.
 Consider parameters in ``parameter_set`` are skipped; to build a consider covariance, pass
 ``parameter_set.consider_parameters`` as ``parameter_set``.

 The format and interpretation of ``covariance_diagonal_entries_per_parameter`` is identical to
 :func:`~tudatpy.estimation.estimation_analysis.create_covariance_from_diagonal_entries`.

 Parameters
 ----------
 covariance_matrix : numpy.ndarray[numpy.float64[m, m]]
     Existing covariance-like matrix (or a 0x0 matrix).
 parameter_set : :class:`~tudatpy.dynamics.parameters.EstimatableParameterSet`
     Consolidated set of estimated parameters.
 covariance_diagonal_entries_per_parameter : list[tuple[tuple[EstimatableParameterTypes, tuple[str, str]], numpy.ndarray]]
     List of ``(parameter_identifier, covariance_diagonal_entries_vector)`` entries.
 require_all_entries_to_match : bool, default = True
     If True, each ``parameter_identifier`` must match at least one estimated parameter block, otherwise a runtime
     error is raised.
     If False, non-matching identifiers are ignored.

 Returns
 -------
 numpy.ndarray[numpy.float64[m, m]]
     Updated covariance-like matrix.

     )doc" );

    py::class_< tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >,
                std::shared_ptr< tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE > > >( m,
                                                                                                   "CovarianceAnalysisInput",
                                                                                                   R"doc(

         Class for defining all inputs to a covariance analysis.


      )doc" )
            .def( py::init< const std::shared_ptr< tom::ObservationCollection< STATE_SCALAR_TYPE, TIME_TYPE > >&,
                            const Eigen::MatrixXd,
                            const Eigen::MatrixXd >( ),
                  py::arg( "observations_and_times" ),
                  py::arg( "inverse_apriori_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg( "consider_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  R"doc(

         Class constructor.

         Constructor through which the user can create instances of this class. Note that the weight are all initiated as 1.0, and the default settings of ``define_covariance_settings`` are used.


         Parameters
         ----------
         observations_and_times : ObservationCollection
             Total data structure of observations and associated times/link ends/type/etc.
         inverse_apriori_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             A priori covariance matrix (unnormalized) of estimated parameters. This should be either a size 0x0 matrix (no a priori information), or a square matrix with the same size as the number of parameters that are considered
         Returns
         -------
         :class:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisInput`
             Instance of the :class:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisInput` class, defining the data and other settings to be used for the covariance analysis.





     )doc" )
            .def( py::init< const std::shared_ptr< tom::ObservationDataset< STATE_SCALAR_TYPE, TIME_TYPE > >&,
                            const Eigen::MatrixXd,
                            const Eigen::MatrixXd >( ),
                  py::arg( "observation_dataset" ),
                  py::arg( "inverse_apriori_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg( "consider_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  R"doc(

         Class constructor, using an :class:`~tudatpy.estimation.observations.ObservationDataset`.

         Constructor through which the user can create instances of this class, from the observations in an
         :class:`~tudatpy.estimation.observations.ObservationDataset`. The observation weights are taken from the dataset, and
         the default settings of ``define_covariance_settings`` are used.


         Parameters
         ----------
         observation_dataset : tudatpy.estimation.observations.ObservationDataset
             Observations (with their times, link ends, weights, etc.) to be used in the covariance analysis. Rejected
             observations are not used.
         inverse_apriori_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             Inverse of the a priori covariance matrix (unnormalized) of the estimated parameters. This should be either a size
             0x0 matrix (no a priori information), or a square matrix with the same size as the number of estimated parameters.
         consider_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             A-priori covariance matrix of the considered parameters. This should be either a size 0x0 matrix (no consider
             parameters), or a square matrix with the same size as the number of consider parameters.
         Returns
         -------
         :class:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisInput`
             Instance of the :class:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisInput` class, defining the data and other settings to be used for the covariance analysis.
     )doc" )
            .def(
                    "set_constant_weight",
                    []( tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >& input, const double weight ) {
                        tudat::utilities::printDeprecationWarning(
                                "tudatpy.estimation.estimation_analysis.CovarianceAnalysisInput.set_constant_weight",
                                "tudatpy.estimation.observations.ObservationDataset.set_constant_single_observation_scalar_weight",
                                "Deprecated as of v1.1." );
                        if( input.getObservationCollection( ) != nullptr )
                        {
                            input.getObservationCollection( )->setConstantWeight( weight );
                        }
                        else
                        {
                            input.getObservationDataset( )->setConstantSingleObservationScalarWeight(
                                    tom::ObservationSelectionCondition< STATE_SCALAR_TYPE, TIME_TYPE >::all( ), weight );
                        }
                    },
                    py::arg( "weight" ),
                    R"doc(Deprecated as of v1.1. Set the weights of the observation dataset with :meth:`~tudatpy.estimation.observations.ObservationDataset.set_constant_single_observation_scalar_weight` instead (or of the deprecated :class:`~tudatpy.estimation.observations.ObservationCollection` with its ``set_constant_weight``). This function sets the weights in the observations given to this input object.)doc" )
            .def( "define_covariance_settings",
                  &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::defineCovarianceSettings,
                  py::arg( "reintegrate_equations_on_first_iteration" ) = true,
                  py::arg( "reintegrate_variational_equations" ) = true,
                  py::arg( "save_design_matrix" ) = true,
                  py::arg( "print_output_to_terminal" ) = true,
                  py::arg( "limit_condition_number_for_warning" ) = 1.0E8,
                  R"doc(

         Function to define specific settings for covariance analysis process

         Function to define specific settings for covariance analysis process


         Parameters
         ----------
         reintegrate_equations : bool, default = True
             Boolean denoting whether the dynamics and variational equations are to be reintegrated
             or if existing values are to be used to perform first iteration.

         reintegrate_variational_equations : bool, default = True
             Boolean denoting whether the variational equations are to be reintegrated during estimation
             (if this is set to False, and ``reintegrate_equations`` to true, only the dynamics are re-integrated)

         save_design_matrix : bool, default = True
             Boolean denoting whether to save the partials matrix (also called design matrix) :math:`\mathbf{H}` in the output. Setting this to false makes the
             :math:`\mathbf{H}` matrix unavailable to the user, with the advantage of lower RAM usage.

         print_output_to_terminal : bool, default = True
             Boolean denoting whether to print covariance-analysis-specific output to the terminal when running the estimation.

         Returns
         -------
         None
             Function modifies the object in-place.





     )doc" )
            .def_property_readonly( "weight_matrix_diagonal",
                                    &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getWeightsMatrixDiagonals,
                                    R"doc(

         **read-only**

         Complete diagonal of the weights matrix that is to be used. For input created from an
         :class:`~tudatpy.estimation.observations.ObservationDataset`, this includes the rejected observations, in the order
         of the rows of :attr:`~tudatpy.estimation.estimation_analysis.EstimationOutput.residual_history`.

         :type: numpy.ndarray[numpy.float64[n, 1]]
      )doc" )
            .def_property_readonly(
                    "inverse_apriori_covariance",
                    py::overload_cast<>( &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getInverseOfAprioriCovariance ),
                    R"doc(

         **read-only**

         Inverse a-priori covariance matrix of the estimated parameters.

         :type: numpy.ndarray[numpy.float64[n, n]]
      )doc" )
            .def_property_readonly( "consider_covariance",
                                    &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getConsiderCovariance,
                                    R"doc(

         **read-only**

         A-priori covariance matrix of the considered parameters.

         :type: numpy.ndarray[numpy.float64[n, n]]
      )doc" )
            .def_property_readonly( "observation_dataset",
                                    &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getObservationDataset,
                                    R"doc(

         **read-only**

         Observation dataset used by this object. If this object was created from a (deprecated)
         :class:`~tudatpy.estimation.observations.ObservationCollection`, this is a new dataset converted from that
         collection, so that changes to it do not affect the analysis.

         :type: tudatpy.estimation.observations.ObservationDataset
      )doc" )
            .def( "set_inter_arc_continuity_constraints",
                  &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::setInterArcContinuityConstraints,
                  py::arg( "constraints" ),
                  R"doc(

         Attach soft inter-arc translational state continuity priors.

         The inputs map directly to the discrepancy, weight, cost, and normal-equation model documented by
         :class:`InterArcStateContinuityConstraintSettings`. Constraints are currently supported only for pure
         multi-arc translational estimators. Pass an empty list to disable the feature.

         Parameters
         ----------
         constraints : list[InterArcStateContinuityConstraintSettings]
             Settings defining all constrained bodies, arc pairs, connection epochs, weights, and scaling factors.

         Returns
         -------
         None
             Modifies this input object in place.
      )doc" )
            .def_property_readonly( "inter_arc_continuity_constraints",
                                    &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityConstraints,
                                    R"doc(

         **read-only**

         List of currently attached soft inter-arc continuity-prior settings.

         :type: list[InterArcStateContinuityConstraintSettings]
      )doc" )
            .def_property( "use_sparse_design_matrix",
                           &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::getUseSparseDesignMatrix,
                           &tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE >::setUseSparseDesignMatrix,
                           R"doc(

         Boolean defining whether the design matrix is computed and stored as a sparse matrix, and the least-squares
         solution is computed with sparse linear algebra. Recommended for problems in which most partials are zero, such
         as multi-arc estimation. Default is False.

         :type: bool
      )doc" );

    py::class_< tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >,
                std::shared_ptr< tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE > >,
                tss::CovarianceAnalysisInput< STATE_SCALAR_TYPE, TIME_TYPE > >( m,
                                                                                "EstimationInput",
                                                                                R"doc(

         Class for defining all inputs to the estimation.

         This class contains the observations, a-priori information, convergence settings, optional consider
         parameter information, and optional soft inter-arc continuity constraints used by
         :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`.




      )doc" )
            .def( py::init< const std::shared_ptr< tom::ObservationCollection< STATE_SCALAR_TYPE, TIME_TYPE > >&,
                            const Eigen::MatrixXd,
                            std::shared_ptr< tss::EstimationConvergenceChecker >,
                            const Eigen::MatrixXd,
                            const Eigen::VectorXd,
                            const bool,
                            const bool,
                            const bool >( ),
                  py::arg( "observations_and_times" ),
                  py::arg( "inverse_apriori_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg_v( "convergence_checker",
                             tss::estimationConvergenceChecker( ),
                             "tudatpy.estimation.estimation_analysis.estimation_convergence_checker()" ),
                  py::arg( "consider_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg( "consider_parameters_deviations" ) = Eigen::VectorXd::Zero( 0 ),
                  py::arg( "apply_final_parameter_correction" ) = true,
                  py::arg( "apply_apriori_parameter_deviation" ) = false,
                  py::arg( "reset_parameters_to_best_iteration" ) = false,
                  R"doc(

         Class constructor.

         Constructor through which the user can create instances of this class.


         Parameters
         ----------
         observations_and_times : ObservationCollection
             Total data structure of observations and associated times/link ends/type/etc.
         inverse_apriori_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             A priori covariance matrix (unnormalized) of estimated parameters. This should be either a size 0x0 matrix (no a priori information), or a square matrix with the same size as the number of parameters that are considered
         convergence_checker : :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker`, default = :func:`~tudatpy.estimation.estimation_analysis.estimation_convergence_checker`
             Object defining when the estimation is converged.
         consider_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             A-priori covariance matrix of the considered parameters. This should be either a size 0x0 matrix (no consider parameters), or a square matrix with the same size as the number of consider parameters.
         consider_parameters_deviations : numpy.ndarray[numpy.float64[n]], default = [ ]
             Deviations of the consider parameters from their nominal values. This should be either a size 0 vector (no consider-parameter deviations), or a vector with the same size as the number of consider parameters.
         apply_final_parameter_correction : bool, default = True
             Whether to apply the final estimated parameter correction to the simulation models after convergence. Only used to set
             the simulation models if ``reset_parameters_to_best_iteration`` is ``False``.
         apply_apriori_parameter_deviation : bool, default = False
             Whether to apply the a priori constraint to the total parameter deviation from the parameter vector at the start
             of the estimation. The default preserves the legacy behavior, in which the inverse a priori covariance regularizes
             each differential correction independently.
         reset_parameters_to_best_iteration : bool, default = False
             Whether to set the estimated parameters (in the ``parameters_to_estimate``) to those of the best iteration of the
             estimation after the estimation is finished. If ``False``, they are set to those of the last iteration (see
             :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`). Setting this to ``False`` is deprecated:
             the default will change to ``True``, after which this input will be removed.
         Returns
         -------
         :class:`~tudatpy.estimation.estimation_analysis.EstimationInput`
             Instance of the :class:`~tudatpy.estimation.estimation_analysis.EstimationInput` class, defining the data and other settings to be used for the estimation.





     )doc" )
            .def( py::init< const std::shared_ptr< tom::ObservationDataset< STATE_SCALAR_TYPE, TIME_TYPE > >&,
                            const Eigen::MatrixXd,
                            std::shared_ptr< tss::EstimationConvergenceChecker >,
                            const Eigen::MatrixXd,
                            const Eigen::VectorXd,
                            const bool,
                            const bool,
                            const bool,
                            const std::shared_ptr< tss::OutlierRejectionSettings > >( ),
                  py::arg( "observation_dataset" ),
                  py::arg( "inverse_apriori_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg_v( "convergence_checker",
                             tss::estimationConvergenceChecker( ),
                             "tudatpy.estimation.estimation_analysis.estimation_convergence_checker()" ),
                  py::arg( "consider_covariance" ) = Eigen::MatrixXd::Zero( 0, 0 ),
                  py::arg( "consider_parameters_deviations" ) = Eigen::VectorXd::Zero( 0 ),
                  py::arg( "apply_final_parameter_correction" ) = true,
                  py::arg( "apply_apriori_parameter_deviation" ) = false,
                  py::arg( "reset_parameters_to_best_iteration" ) = false,
                  py::arg( "outlier_rejection_settings" ) = nullptr,
                  R"doc(

         Class constructor, using an :class:`~tudatpy.estimation.observations.ObservationDataset`.

         Constructor through which the user can create instances of this class, from the observations in an
         :class:`~tudatpy.estimation.observations.ObservationDataset`. The observation weights are taken from the dataset.


         Parameters
         ----------
         observation_dataset : tudatpy.estimation.observations.ObservationDataset
             Observations (with their times, link ends, weights, etc.) to be used in the estimation. Rejected observations are
             not used. Observations rejected by the outlier rejection (see ``outlier_rejection_settings``) are marked as
             rejected in this dataset; a later estimation treats them as rejected by the user and cannot recover them
             (restore them first with, e.g., ``dataset.restore_observations(observation_query.rejection_reason ==
             "carpino_outlier_rejection")``). After the estimation, the dataset contains the residuals of the best iteration (as
             :attr:`~tudatpy.estimation.estimation_analysis.EstimationOutput.final_residuals`), while the environment
             corresponds to the last iteration (see :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`).
         inverse_apriori_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             Inverse of the a priori covariance matrix (unnormalized) of the estimated parameters. This should be either a size
             0x0 matrix (no a priori information), or a square matrix with the same size as the number of estimated parameters.
         convergence_checker : :class:`~tudatpy.estimation.estimation_analysis.EstimationConvergenceChecker`, default = :func:`~tudatpy.estimation.estimation_analysis.estimation_convergence_checker`
             Object defining when the estimation is converged.
         consider_covariance : numpy.ndarray[numpy.float64[m, n]], default = [ ]
             A-priori covariance matrix of the considered parameters. This should be either a size 0x0 matrix (no consider parameters), or a square matrix with the same size as the number of consider parameters.
         consider_parameters_deviations : numpy.ndarray[numpy.float64[n]], default = [ ]
             Deviations of the consider parameters from their nominal values. This should be either a size 0 vector (no consider-parameter deviations), or a vector with the same size as the number of consider parameters.
         apply_final_parameter_correction : bool, default = True
             Whether to apply the final estimated parameter correction to the simulation models after convergence. Only used to set
             the simulation models if ``reset_parameters_to_best_iteration`` is ``False``.
         apply_apriori_parameter_deviation : bool, default = False
             Whether to apply the a priori constraint to the total parameter deviation from the parameter vector at the start
             of the estimation. The default preserves the legacy behavior, in which the inverse a priori covariance regularizes
             each differential correction independently.
         reset_parameters_to_best_iteration : bool, default = False
             Whether to set the estimated parameters (in the ``parameters_to_estimate``) to those of the best iteration of the
             estimation after the estimation is finished. If ``False``, they are set to those of the last iteration (see
             :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`). Setting this to ``False`` is deprecated:
             the default will change to ``True``, after which this input will be removed.
         outlier_rejection_settings : :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings`, default = None
             Settings for the algorithm that rejects (and recovers) outlying observations during the estimation. No
             outlier rejection is performed when this input is left empty. After the estimation, the observations that
             are rejected in the ``observation_dataset`` are those that were not used in the best iteration, to which the
             estimation output belongs. Since the number of observations that is used can differ per iteration, the best
             iteration is selected using the cost function per used observation when outlier rejection is applied. If the
             rejected observations still change between the last iterations, the best iteration may be one in which valid
             observations were rejected (since this lowers its cost): check
             :attr:`~tudatpy.estimation.estimation_analysis.EstimationOutput.active_flags_per_iteration`, and use more
             iterations if needed.

         Returns
         -------
         :class:`~tudatpy.estimation.estimation_analysis.EstimationInput`
             Instance of the :class:`~tudatpy.estimation.estimation_analysis.EstimationInput` class, defining the data and other settings to be used for the estimation.
     )doc" )
            .def_property( "outlier_rejection_settings",
                           &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::getOutlierRejectionSettings,
                           &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::setOutlierRejectionSettings,
                           R"doc(

         Settings for the algorithm that rejects (and recovers) outlying observations during the estimation, which is
         applied once per iteration of the estimation. No outlier rejection is performed when this attribute is empty
         (which is the default). Observations that are rejected during the estimation are marked as rejected in the
         :class:`~tudatpy.estimation.observations.ObservationDataset` that was provided to this object.

         :type: :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings`
      )doc" )
            .def_readwrite( "iteration_callback",
                            &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::iterationCallback_,
                            R"doc(

         Function called in each iteration of the estimation, after the normal equations are solved, as
         ``f(iteration, residuals, inverse_covariance)``: the iteration number (from 0), the residuals of this iteration (of the observations used in this iteration, ordered as in
         :attr:`~tudatpy.estimation.estimation_analysis.EstimationOutput.final_residuals`) and the unnormalized inverse covariance
         matrix of this iteration (as in
         :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.inverse_covariance`).
         It can be used to monitor a long estimation while it runs. The observation dataset must not be modified in the
         callback (e.g. by rejecting observations or changing weights); its residuals are only updated after the callback
         (for the best iteration). The observation set of each residual is given by
         ``dataset.get_set_ids(observation_query.active, ordering="estimation")``. Default is ``None`` (no callback).

         :type: Callable[[int, numpy.ndarray, numpy.ndarray], None]
      )doc" )
            .def( "define_estimation_settings",
                  &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::defineEstimationSettings,
                  py::arg( "reintegrate_equations_on_first_iteration" ) = true,
                  py::arg( "reintegrate_variational_equations" ) = true,
                  py::arg( "save_design_matrix" ) = true,
                  py::arg( "print_output_to_terminal" ) = true,
                  py::arg( "save_residuals_and_parameters_per_iteration" ) = true,
                  py::arg( "save_state_history_per_iteration" ) = false,
                  py::arg( "limit_condition_number_for_warning" ) = 1.0E8,
                  py::arg( "condition_number_warning_each_iteration" ) = true,
                  py::arg( "save_variational_results_per_iteration" ) = true,
                  R"doc(

         Function to define specific settings for the estimation process

         Function to define specific settings for covariance analysis process


         Parameters
         ----------
         reintegrate_equations_on_first_iteration : bool, default = True
             Boolean denoting whether the dynamics and variational equations are to be reintegrated
             or if existing values are to be used to perform first iteration.

         reintegrate_variational_equations : bool, default = True
             Boolean denoting whether the variational equations are to be reintegrated during estimation
             (if this is set to False, and ``reintegrate_equations_on_first_iteration`` to true, only the dynamics are re-integrated)

         save_design_matrix : bool, default = True
             Boolean denoting whether to save the partials matrix (also called design matrix) :math:`\mathbf{H}` in the output. Setting this to false makes the
             :math:`\mathbf{H}` matrix unavailable to the user, with the advantage of lower RAM usage.

         print_output_to_terminal : bool, default = True
             Boolean denoting whether to print covariance-analysis-specific output to the terminal when running the estimation.

         save_residuals_and_parameters_per_iteration : bool, default = True
             Boolean denoting whether the residuals and parameters from the each iteration are to be saved.

         save_state_history_per_iteration : bool, default = False
             Boolean denoting whether the state history and dependent variables are to be saved on each iteration.

         save_variational_results_per_iteration : bool, default = True
             Boolean denoting whether the state transition and sensitivity matrices are to be saved on each iteration.
             Only used if ``save_state_history_per_iteration`` is True.

         Returns
         -------
         None
             Function modifies the object in-place.





     )doc" )
            .def( "set_inter_arc_continuity_constraints",
                  &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::setInterArcContinuityConstraints,
                  py::arg( "constraints" ),
                  R"doc(

         Attach soft inter-arc translational state continuity constraints to the estimation input.

         The inputs map directly to the discrepancy, weight, cost, and normal-equation model documented by
         :class:`InterArcStateContinuityConstraintSettings`. A settings object may constrain one or more bodies.
         Pass an empty list to disable the feature.

         Parameters
         ----------
         constraints : list[InterArcStateContinuityConstraintSettings]
             Settings defining all constrained bodies, arc pairs, connection epochs, weights, and scaling factors.

         Returns
         -------
         None
             Modifies this input object in place.
      )doc" )
            .def_property_readonly( "inter_arc_continuity_constraints",
                                    &tss::EstimationInput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityConstraints,
                                    R"doc(

         **read-only**

         List of currently attached inter-arc continuity constraint settings.

         :type: list[InterArcStateContinuityConstraintSettings]
      )doc" );

    m.attr( "PodInput" ) = m.attr( "EstimationInput" );

    py::class_< tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >,
                std::shared_ptr< tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE > > >( m,
                                                                                                    "CovarianceAnalysisOutput",
                                                                                                    R"doc(

         Class collecting all outputs from the covariance analysis process (which takes a :class:`~CovarianceAnalysisInput` as input)

         This object is typically created by the :attr:`~tudatpy.estimation.estimation_analysis.Estimator.compute_covariance` or
         :attr:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation` function of the :class:`~tudatpy.estimation.estimation_analysis.Estimator` class.
         The primary inputs used to create this object are (see `user guide <https://docs.tudat.space/en/latest/user-guide/state-estimation/estimation-settings.html#covariance-analysis-settings>`__ for underlying models)

         * The partials matrix :math:`\mathbf{H}=\frac{\partial\mathbf{h}}{\partial\mathbf{p}}` of the observations w.r.t. the estimated parameters
         * The inverse covariance matrix :math:`\mathbf{P}^{-1}` of the estimated parameters (without influence of consider parameters). The inverse covariance is provided as input for situations where the inverse is unstable
         * The consider partials matrix :math:`\mathbf{H}_{c}=\frac{\partial\mathbf{h}}{\partial\mathbf{p}_{c}}` of the observations w.r.t. the consider parameters (if any)
         * The contribution :math:`\Delta \mathbf{P}_{c}` of the consider parameters to the estimated parameter covariance
         * Optional soft inter-arc continuity-prior diagnostics, when such priors are attached to the input

         In the computation of the covariance  (see TODO), the columns of the :math:`H` matrices are normalized to reduce numerical instability
         that can result from the partials w.r.t. different parameters being of a very different order of magnitude. The normalization is achieved
         by computing a vector :math:`\mathbf{N}` (of the same size as the parameter vector :math:`\mathbf{p}`, such that for each column of the matrix :math:`\mathbf{H}`, we have:

         .. math::

             \max_{i}\left| \frac{H_{ij}}{N_{j}}\right|=1

         That is, the entries of :math:`\mathbf{N}` are chosen such that they normalize the corresponding column of :math:`\mathbf{H}` to be
         in the range :math:`[-1,1]`. We denote the normalized quantities with a tilde, so that:

         .. math::

             \tilde{H}_{ij}=\frac{H_{ij}}{N{j}}\\
             \tilde{P}_{ij}=P_{ij}N_{i}N_{j}

         When wanting to recreate the internal workings of the analysis, use the normalized quantities,
         when interested in the actual covariances, sensitivities, etc of the observations/parameters, use the unnormalized quantities.

      )doc" )
            .def_property_readonly( "inverse_covariance",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedInverseCovarianceMatrix,
                                    R"doc(

         **read-only**

         (Unnormalized) inverse estimation covariance matrix :math:`\mathbf{P}^{-1}`. Note: if the any consider parameters are included in the analysis,
         this attribute does not include their contribution. The contribution of the consider parameters to the covariance can be retrieved
         from the :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.consider_covariance_contribution` attribute

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )
            .def_property_readonly( "covariance",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedCovarianceMatrix,
                                    R"doc(

         **read-only**

         (Unnormalized) estimation covariance matrix :math:`\mathbf{P}`. Note: if the any consider parameters are included in the analysis,
         this attribute does not include their contribution. The contribution of the consider parameters to the covariance can be retrieved
         from the :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.consider_covariance_contribution` attribute

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )
            .def_property_readonly( "inverse_normalized_covariance",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedInverseCovarianceMatrix,
                                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.inverse_covariance`

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )
            .def_property_readonly( "normalized_covariance",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedCovarianceMatrix,
                                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.covariance`

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )
            .def_property_readonly( "formal_errors",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getFormalErrorVector,
                                    R"doc(

         **read-only**

         Formal error vector :math:`\boldsymbol{\sigma}` of the estimation result (e.g. square root of diagonal entries of covariance :math:`\mathbf{P}`)

         :type: numpy.ndarray[numpy.float64[m, 1]]s
      )doc" )
            .def_property_readonly( "correlations",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getCorrelationMatrix,
                                    R"doc(

         **read-only**

         Correlation matrix of the estimation result. Entry :math:`i,j` is equal to :math:`P_{i,j}/(\sigma_{i}\sigma_{j})`

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )

            .def_property_readonly( "consider_covariance",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getConsiderCovariance,
                                    R"doc(

         **read-only**

         Covariance :math:`\mathbf{C}` of consider parameters used in calculations

         :type: numpy.ndarray[numpy.float64[m, m]]
      )doc" )

            .def_property_readonly( "design_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedDesignMatrix,
                                    R"doc(

         **read-only**

         Matrix of partial derivatives :math:`\mathbf{H}=\frac{\partial\mathbf{h}}{\partial\mathbf{p}}`.

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )
            .def_property_readonly( "normalized_design_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedDesignMatrix,
                                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.design_matrix`

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )
            .def_property_readonly( "weighted_design_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedWeightedDesignMatrix,
                                    R"doc(

         **read-only**

         Matrix of weighted partial derivatives, equal to :math:`\mathbf{W}^{1/2}{\mathbf{H}}`

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )
            .def_property_readonly( "weighted_normalized_design_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedWeightedDesignMatrix,
                                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.weighted_design_matrix`

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )
            .def_property_readonly( "has_full_weight_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::hasFullWeightMatrix,
                                    R"doc(

         **read-only**

         Boolean denoting whether the weight matrix used in the estimation or covariance analysis contains off-diagonal entries
         (correlations between observations).

         :type: bool
      )doc" )
            .def_property_readonly( "weight_matrix",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getWeightsMatrix,
                                    R"doc(

         **read-only**

         Complete weight matrix used for the estimation or covariance analysis, with rows and columns in the same order as the
         rows of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.weighted_design_matrix`.

         :type: scipy.sparse.csc_matrix
      )doc" )
            .def_property_readonly( "consider_covariance_contribution",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getConsiderCovarianceContribution,
                                    R"doc(

         **read-only**

         Contribution of the consider parameters to the estimated parameter covariance matrix, equal to :math:`(\mathbf{P} \mathbf{H}^{T} \mathbf{W}) (\mathbf{H}_c \mathbf{C} \mathbf{H}^{T}_c) (\mathbf{P} \mathbf{H}^{T} \mathbf{W})^{T}`

         :type: numpy.ndarray[numpy.float64[m, n]]
      )doc" )
            .def_property_readonly(
                    "covariance_with_consider_parameters",
                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedCovarianceWithConsiderParameters,
                    R"doc(

         **read-only**

         Covariance matrix of the estimated parameters that includes the contribution of the consider parameters,
         equal to the sum of the :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.covariance` matrix and the :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.consider_covariance_contribution` matrix.

         :type: numpy.ndarray[numpy.float64[m, n]]
      )doc" )
            .def_property_readonly(
                    "normalized_covariance_with_consider_parameters",
                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedCovarianceWithConsiderParameters,
                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.covariance_with_consider_parameters`

         :type: numpy.ndarray[numpy.float64[m, n]]
      )doc" )
            .def_property_readonly(
                    "design_matrix_consider_parameters",
                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getUnnormalizedDesignMatrixConsiderParameters,
                    R"doc(

         **read-only**

         Matrix of partial derivatives of observations w.r.t. consider parameters :math:`\mathbf{H}_c=\frac{\partial\mathbf{h}}{\partial\mathbf{c}}`.

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )
            .def_property_readonly(
                    "normalized_design_matrix_consider_parameters",
                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getNormalizedDesignMatrixConsiderParameters,
                    R"doc(

         **read-only**

         Normalized version of :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.design_matrix_consider_parameters`

         :type: numpy.ndarray[numpy.float64[m, n]] or scipy.sparse.csc_matrix (if the design matrix is stored sparse)
      )doc" )

            .def_readonly( "normalization_terms",
                           &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::designMatrixTransformationDiagonal_,
                           R"doc(

         **read-only**

         Vector of estimated parameter normalization terms :math:`\math{N}`

         :type: numpy.ndarray[numpy.float64[m, 1]]
      )doc" )
            .def_property_readonly( "consider_normalization_terms",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getConsiderNormalizationFactors,
                                    R"doc(

         **read-only**

         Vector of consider parameter normalization terms :math:`\mathbf{N}_{c}`

         :type: numpy.ndarray[numpy.float64[m, 1]]
      )doc" )
            .def_property_readonly( "inter_arc_continuity_cost",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityCost,
                                    R"doc(

         **read-only**

         Soft inter-arc continuity cost :math:`J_d` at the covariance-analysis linearization point. See
         :class:`InterArcStateContinuityConstraintSettings` for its definition and input mapping. This value is
         zero when no inter-arc continuity constraints were attached.

         :type: float
      )doc" )
            .def_property_readonly( "inter_arc_continuity_discrepancies",
                                    &tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityDiscrepancies,
                                    R"doc(

         **read-only**

         State discrepancy vectors :math:`\mathbf{d}_{bk}` used to assemble the continuity terms in covariance
         analysis. See :class:`InterArcStateContinuityConstraintSettings` for their definition and ordering inputs.

         :type: list[numpy.ndarray[numpy.float64[6, 1]]]
      )doc" ) TUDATPY_DEF_BINARY_IO( tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE > )
                    TUDATPY_DEF_PICKLE( tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE > )
                            TUDATPY_DEF_EQ_NE( tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE > );

    py::class_< tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >,
                std::shared_ptr< tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE > >,
                tss::CovarianceAnalysisOutput< STATE_SCALAR_TYPE, TIME_TYPE > >( m,
                                                                                 "EstimationOutput",
                                                                                 R"doc(

         Class collecting all outputs from the iterative estimation process.





      )doc" )
            .def_property_readonly( "residual_history",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getResidualHistoryMatrix,
                                    R"doc(

         **read-only**

         Residual vectors, concatenated per iteration into a matrix; the :math:`i^{th}` column has the residuals from the :math:`i^{th}` iteration. The rows include the rejected observations (see :attr:`active_flags_per_iteration`); the observation id of each row is given by :attr:`residual_history_observation_ids`.

         :type: numpy.ndarray[numpy.float64[m, n]]
      )doc" )
            .def_property_readonly( "active_flags_per_iteration",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getActiveFlagsPerIterationMatrix,
                                    R"doc(

         **read-only**

         Matrix of booleans denoting, for each entry of :attr:`residual_history`, whether the observation was used in the corresponding iteration (``False`` if it was rejected). This matrix has the same size and ordering as :attr:`residual_history`, of which the observation ids of the rows are given by :attr:`residual_history_observation_ids`.

         :type: numpy.ndarray[numpy.bool_[m, n]]
      )doc" )
            .def_property_readonly( "residual_times",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getResidualTimes,
                                    R"doc(

         **read-only**

         Observation times corresponding to the entries of :attr:`final_residuals`, in the same order as :attr:`~tudatpy.estimation.observations.ObservationCollection.concatenated_times` of the observation collection used in the estimation (or the ``"estimation"`` order of the :class:`~tudatpy.estimation.observations.ObservationDataset`). If no observations are rejected, these also correspond to the rows of :attr:`residual_history`.

         :type: list[float]
      )doc" )
            .def_property_readonly( "residual_history_observation_ids",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getResidualHistoryObservationIds,
                                    R"doc(

         **read-only**

         Id of the observation in the :class:`~tudatpy.estimation.observations.ObservationDataset` (see
         :meth:`~tudatpy.estimation.observations.ObservationDataset.get_observation_ids`) to which each row of
         :attr:`residual_history` and :attr:`active_flags_per_iteration` belongs (an observation with several components,
         such as an angular position, has one row per component).

         :type: list[int]
      )doc" )
            .def_property_readonly( "parameter_history",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getParameterHistoryMatrix,
                                    R"doc(

         **read-only**

         Parameter vectors, concatenated per iteration into a matrix. Column 0 contains pre-estimation values. The :math:`(i+1)^{th}` column has the residuals from the :math:`i^{th}` iteration.

         :type: numpy.ndarray[numpy.float64[m, n]]
      )doc" )
            .def_property_readonly( "simulation_results_per_iteration",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getSimulationResults,
                                    R"doc(

         **read-only**

         List of complete numerical propagation results, with the :math:`i^{th}` entry of thee list thee results of the :math:`i^{th}` propagation

         :type: list[SimulationResults]
      )doc" )
            .def_readonly( "final_residuals",
                           &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::residuals_,
                           R"doc(

         **read-only**

         Vector of post-fit observation residuals of the best iteration (see :attr:`best_iteration`), in the ``"estimation"`` order of the observations used in that iteration (see :meth:`~tudatpy.estimation.observations.ObservationDataset.observation_vector_data`). Rejected observations are not included.

         :type: numpy.ndarray[numpy.float64[m, 1]]
      )doc" )
            .def_readonly( "final_parameters",
                           &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::parameterEstimate_,
                           R"doc(

         **read-only**

         Parameter estimate from the selected best iteration of the estimation.

         :type: numpy.ndarray[numpy.float64[m, 1]]

      )doc" )
            .def_readonly( "exception_during_inversion",
                           &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::exceptionDuringInversion_,
                           R"doc(

         **read-only**

         Whether an exception occurred while solving the estimation normal equations.

         :type: bool

      )doc" )
            .def_readonly( "exception_during_propagation",
                           &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::exceptionDuringPropagation_,
                           R"doc(

         **read-only**

         Whether an exception occurred while propagating the dynamics or variational equations.

         :type: bool

      )doc" )
            .def_readonly( "best_iteration",
                           &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::bestIteration_,
                           R"doc(

         **read-only**

         Zero-based index of the estimation iteration selected as the best result.

         :type: int

      )doc" )
            .def_property_readonly( "inter_arc_continuity_cost_history",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityCostHistory,
                                    R"doc(

         **read-only**

         Per-iteration continuity cost :math:`J_d`. See :class:`InterArcStateContinuityConstraintSettings` for the
         mathematical definition. Empty if no continuity constraints were attached to the input.

         :type: list[float]
      )doc" )
            .def_property_readonly( "inter_arc_continuity_discrepancy_history",
                                    &tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE >::getInterArcContinuityDiscrepancyHistory,
                                    R"doc(

         **read-only**

         Per-iteration list of state discrepancies at every constrained boundary, computed as the right-arc state
         minus the left-arc state at the connection epoch. Outer index is iteration, inner index is pair in the
         order produced by the attached settings. For the current translational-state continuity settings, each
         discrepancy has six entries.

         :type: list[list[numpy.ndarray[numpy.float64[6, 1]]]]
      )doc" ) TUDATPY_DEF_BINARY_IO( tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE > )
                    TUDATPY_DEF_PICKLE( tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE > )
                            TUDATPY_DEF_EQ_NE( tss::EstimationOutput< STATE_SCALAR_TYPE, TIME_TYPE > );

    m.attr( "PodOutput" ) = m.attr( "EstimationOutput" );

    // PROPAGATE COVARIANCE

    m.def( "propagate_covariance",
           py::overload_cast< const Eigen::MatrixXd,
                              const std::shared_ptr< tp::CombinedStateTransitionAndSensitivityMatrixInterface >,
                              const std::vector< double > >( &tp::propagateCovariance ),
           py::arg( "initial_covariance" ),
           py::arg( "state_transition_interface" ),
           py::arg( "output_times" ),
           R"doc(

 Function to propagate system covariance through time.

 Function to propagate the covariance of a given system through time. The covariance of the states and parameters at the reference epoch
 :math:`\mathbf{P}(t_{0})` is to be provided as input by the user. The definition of the parameters provided in the entries of this covariance must
 be consistent with those in the associated ``state_transition_interface`` input. Splitting the covariance into dynamical parameters
 (initial states :math:`\mathbf{x_{0}}=\mathbf{x}_{0}`) and static parameters :math:\mathbf{p}`, we can write:

 .. math::
    \mathbf{P}(t_{0}) &= \begin{pmatrix} \mathbf{P}_{x0,x0} & \mathbf{P}_{x0,p} \\ \mathbf{P}_{p,x0} & \mathbf{P}_{p,p} \end{pmatrix}\\
    \boldsymbol{\Psi(t,t_{0})} &= \begin{pmatrix} \boldsymbol{\Phi}(t,t_{0}) & \mathbf{S}(t) \\ \mathbf{0} & \mathbf{1} \end{pmatrix}

 with :math:`\boldsymbol{\Phi}(t,t_{0})` and :math:`\mathbf{S}(t)` the state transition and sensitivity matrices. The covariance is then propagated
 to any time :math:`t` using:

 .. math::
   \mathbf{P}(t) &= \boldsymbol{\Psi(t,t_{0})} \mathbf{P}(t_{0}) \boldsymbol{\Psi(t,t_{0})}^{T}
                 &= \begin{pmatrix} \mathbf{P}_{x,x} & \mathbf{P}_{x,p} \\ \mathbf{P}_{p,x} & \mathbf{P}_{p,p} \end{pmatrix}

 To automatically link the covariance computed by an :class:`~tudatpy.estimation.estimation_analysis.Estimator` object, use the
 :func:`~tudatpy.estimation.estimation_analysis.propagate_covariance_from_analysis_objects` function

 Parameters
 ----------
 initial_covariance : numpy.ndarray[numpy.float64[n, n]]
     System covariance matrix (symmetric and positive semi-definite) at initial time.
     Dimensions have to be consistent with estimatable parameters in the system (specified by ``state_transition_interface``)

 state_transition_interface : :class:`~tudatpy.dynamics.simulator.CombinedStateTransitionAndSensitivityMatrixInterface`
     Interface to the variational equations of the system dynamics, handling the propagation of the covariance matrix through time (typically retrieved from :attr:`~tudatpy.estimation.estimation_analysis.Estimator.state_transition_interface`).

 output_times : list[float]
     Times at which the propagated covariance matrix shall be reported.
     Note that this argument has no impact on the integration time-steps of the variational equations,
     which happens before the call to this function, with results stored in the ``state_transition_interface`` input.
     Output times which do not coincide with integration time steps are calculated via interpolation.

 Returns
 -------
 dict[float, numpy.ndarray[numpy.float64[n, n]]]
     Dictionary reporting the propagated covariances at each output time.


     )doc" );

    m.def( "propagate_covariance_from_analysis_objects",
           &tss::propagateCovarianceFromObjects< STATE_SCALAR_TYPE, TIME_TYPE >,
           py::arg( "analysis_output" ),
           py::arg( "state_transition_interface" ),
           py::arg( "output_times" ),
           R"doc(

 Function to propagate system covariance through time.

 Function to propagate the covariance of a given system through time. Functionality is similar as :func:`~tudatpy.estimation.estimation_analysis.propagate_covariance`
 with the difference that the initial covariance is automatically extracted from the ``analysis_output`` input.

 This function also automatically deals with the presence of any consider parameters :math:`\mathbf{p}_{c}`. If these are present (with covariance :math:`\mathbf{C}`,  taken from :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.consider_covariance`)
 the system propagates the matrix :math:`\bar{\mathbf{P}}` constructed from the consider-parameter-free matrix :math:`\mathbf{P}`  (taken from :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.covariance`) as:

 .. math::
    \bar{\mathbf{P}}(t_{0}) &= \begin{pmatrix} \mathbf{P} + \Delta\mathbf{P}_{c} & \mathbf{0}  \\ \mathbf{0} & \mathbf{C} \end{pmatrix}

 where :math:`\Delta\mathbf{P}_{c}` (taken from :attr:`~tudatpy.estimation.estimation_analysis.CovarianceAnalysisOutput.consider_covariance_contribution`) is the contribution of the consider parameters to the estimated parameter covariance at :math:`t_{0}`

 Parameters
 ----------
 analysis_output : CovarianceAnalysisOutput
     Object storing all results of a covariance analysis (using :meth:`~tudatpy.estimation.estimation_analysis.Estimator.compute_covariance`) or estimation (using :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`)

 state_transition_interface : :class:`~tudatpy.dynamics.simulator.CombinedStateTransitionAndSensitivityMatrixInterface`
     Interface to the variational equations of the system dynamics, handling the propagation of the covariance matrix through time (typically retrieved from :attr:`~tudatpy.estimation.estimation_analysis.Estimator.state_transition_interface`).

 output_times : list[float]
     Times at which the propagated covariance matrix shall be reported.
     Note that this argument has no impact on the integration time-steps of the covariance propagation,
     which always adheres to the integrator settings that the `state_transition_interface` links to.
     Output times which do not coincide with integration time steps are calculated via interpolation.

 Returns
 -------
 dict[float, numpy.ndarray[numpy.float64[m, n]]]
     Dictionary reporting the propagated covariances at each output time.


     )doc" );

    m.def( "propagate_formal_errors",
           py::overload_cast< const Eigen::MatrixXd,
                              const std::shared_ptr< tp::CombinedStateTransitionAndSensitivityMatrixInterface >,
                              const std::vector< double > >( &tp::propagateFormalErrors ),
           py::arg( "initial_covariance" ),
           py::arg( "state_transition_interface" ),
           py::arg( "output_times" ),
           R"doc(

 Function to propagate system formal errors through time.

 Identical to :func:`~tudatpy.estimation.estimation_analysis.propagate_covariance`, but returning only the formal errors :math:\sigma_{i}` (from diagonal of covariance :math:`P_{ii}=\sigma_{i}^{2}`)

 Parameters
 ----------
 initial_covariance : numpy.ndarray[numpy.float64[m, n]]
     System covariance matrix (symmetric and positive semi-definite) at initial time.
     Dimensions have to be consistent with estimatable parameters in the system (specified by `state_transition_interface`)

 state_transition_interface : :class:`~tudatpy.dynamics.simulator.CombinedStateTransitionAndSensitivityMatrixInterface`
    Interface to the variational equations of the system dynamics, handling the propagation of the covariance matrix through time (typically retrieved from :attr:`~tudatpy.estimation.estimation_analysis.Estimator.state_transition_interface`).

 output_times : list[float]
    Times at which the propagated covariance matrix shall be reported.
    Note that this argument has no impact on the integration time-steps of the variational equations,
    which happens before the call to this function, with results stored in the ``state_transition_interface`` input.
    Output times which do not coincide with integration time steps are calculated via interpolation.

 Returns
 -------
 dict[float, numpy.ndarray[numpy.float64[m, 1]]]
     Dictionary reporting the propagated formal errors at each output time.






     )doc" );
}

}  // namespace estimation_analysis
}  // namespace estimation
}  // namespace tudatpy
