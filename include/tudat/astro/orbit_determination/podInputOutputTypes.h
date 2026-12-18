/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_PODINPUTOUTPUTTYPES_H
#define TUDAT_PODINPUTOUTPUTTYPES_H

#include <cstdint>
#include <functional>
#include <map>
#include <vector>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>

#include <Eigen/Core>
#include <Eigen/LU>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include <cereal/cereal.hpp>
#include <cereal/access.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/vector.hpp>

#include "tudat/basics/timeType.h"
#include "tudat/math/basic/leastSquaresTraits.h"
#include "tudat/astro/observation_models/linkTypeDefs.h"
#include "tudat/astro/observation_models/observableTypes.h"
#include "tudat/simulation/estimation_setup/interArcStateContinuityConstraintSettings.h"
#include "tudat/simulation/estimation_setup/observationCollectionConversion.h"
#include "tudat/simulation/estimation_setup/outlierRejectionSettings.h"
#include "tudat/simulation/propagation_setup/propagationResults.h"

namespace tudat
{

namespace propagators
{
template< typename StateScalarType, typename TimeType >
class SimulationResults;
}

namespace simulation_setup
{

using linear_algebra::Dense;
using linear_algebra::MatrixTraits;
using linear_algebra::Sparse;

template< typename ObservationScalarType = double, typename TimeType = double >
class CovarianceAnalysisInput
{
public:
    CovarianceAnalysisInput(
            const std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > >& observationCollection,
            const Eigen::MatrixXd inverseOfAprioriCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const Eigen::MatrixXd considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ) ):
        observationCollection_( observationCollection ), inverseOfAprioriCovariance_( inverseOfAprioriCovariance ),
        considerCovariance_( considerCovariance ), limitConditionNumberForWarning_( 1.0E8 ), reintegrateEquationsOnFirstIteration_( true ),
        reintegrateVariationalEquations_( true ), saveDesignMatrix_( true ), printOutput_( true ), useSparseDesignMatrix_( false )
    {
        //        weightsMatrixDiagonals_ = observationCollection->getConcatenatedWeights( );

        considerParametersIncluded_ = false;
        if( considerCovariance.size( ) > 0 )
        {
            considerParametersIncluded_ = true;
        }
    }

    //! Create covariance input backed directly by an observation dataset.
    CovarianceAnalysisInput(
            const std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > >& observationDataset,
            const Eigen::MatrixXd inverseOfAprioriCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const Eigen::MatrixXd considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ) ):
        CovarianceAnalysisInput( std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > >( ),
                                 inverseOfAprioriCovariance,
                                 considerCovariance )
    {
        if( observationDataset == nullptr )
        {
            throw std::runtime_error( "Error when creating covariance/estimation input, observation dataset is null." );
        }
        observationDataset_ = observationDataset;
    }

    virtual ~CovarianceAnalysisInput( ) {}

    //! Function to return the total data structure of observations and associated times/link ends/type (by reference)
    /*!
     * Function to return the total data structure of observations and associated times/link ends/type (by reference)
     * \return Total data structure of observations and associated times/link ends/type (by reference)
     */
    std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > > getObservationCollection( )
    {
        return observationCollection_;
    }

    //! Return the observation dataset; for input created from a (deprecated) observation collection, a new dataset converted from it.
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > getObservationDataset( )
    {
        if( observationDataset_ != nullptr )
        {
            return observationDataset_;
        }
        if( observationCollection_ == nullptr )
        {
            throw std::runtime_error( "Cannot access observations: no observation source was supplied." );
        }
        return observation_models::createObservationDataset< ObservationScalarType, TimeType >( observationCollection_ );
    }

    //! Write residuals computed on a dataset obtained from getObservationDataset back into the (deprecated) observation collection, if any.
    void synchronizeLegacyResiduals( const observation_models::ObservationDataset< ObservationScalarType, TimeType >& observationDataset )
    {
        if( observationCollection_ != nullptr )
        {
            observation_models::writeObservationDatasetToCollection( observationDataset, observationCollection_ );
        }
    }

    //! A priori covariance matrix (unnormalized) of estimated parameters
    //! Function to return the a priori covariance matrix (unnormalized) of estimated parameters
    /*!
     * Function to return the a priori covariance matrix (unnormalized) of estimated parameters
     * \return A priori covariance matrix (unnormalized) of estimated parameters
     */
    Eigen::MatrixXd getInverseOfAprioriCovariance( )
    {
        return inverseOfAprioriCovariance_;
    }

    Eigen::MatrixXd getInverseOfAprioriCovariance( const int numberOfParameters )
    {
        if( inverseOfAprioriCovariance_.rows( ) == 0 )
        {
            return Eigen::MatrixXd::Zero( numberOfParameters, numberOfParameters );
        }
        else if( inverseOfAprioriCovariance_.rows( ) != numberOfParameters || inverseOfAprioriCovariance_.cols( ) != numberOfParameters )
        {
            throw std::runtime_error( "Error when retrieving inverse a priori covariance; size is incompatible" );
        }
        else
        {
            return inverseOfAprioriCovariance_;
        }
    }

    //! Covariance matrix for consider parameters
    //! Function to return the covariance matrix for consider parameters
    /*!
     * Function to return the covariance matrix for consider parameters
     * \return Consider parameters covariance
     */
    Eigen::MatrixXd getConsiderCovariance( )
    {
        return considerCovariance_;
    }

    void setConsiderCovariance( const Eigen::MatrixXd& considerCovariance )
    {
        considerCovariance_ = considerCovariance;
    }

    double getLimitConditionNumberForWarning( )
    {
        return limitConditionNumberForWarning_;
    }

    void setLimitConditionNumberForWarning( const double limitConditionNumberForWarning )
    {
        limitConditionNumberForWarning_ = limitConditionNumberForWarning;
    }

    //! Function to return the weight matrix diagonals, sorted by link ends and observable type (by reference)
    /*!
     * Function to return the weight matrix diagonals, sorted by link ends and observable type (by reference)
     * \return Weight matrix diagonals, sorted by link ends and observable type (by reference)
     */
    Eigen::VectorXd getWeightsMatrixDiagonals( )
    {
        return observationDataset_ ? observationDataset_->createObservationVectorData( true ).getWeightVector( )
                                   : observationCollection_->getConcatenatedWeights( );
    }

    //! Function to return the boolean denoting whether the dynamics and variational equations are reintegrated on first iteration
    /*!
     * Function to return the boolean denoting whether the dynamics and variational equations are to be reintegrated on first
     * iteration
     * \return Boolean denoting whether the dynamics and variational equations are to be reintegrated on first iteration
     */
    bool getReintegrateEquationsOnFirstIteration( )
    {
        return reintegrateEquationsOnFirstIteration_;
    }

    //! Function to return the boolean denoting whether the variational equations are to be reintegrated during estimation
    /*!
     * Function to return the boolean denoting whether the variational equations are to be reintegrated during estimation
     * \return Boolean denoting whether the variational equations are to be reintegrated during estimation
     */
    bool getReintegrateVariationalEquations( )
    {
        return reintegrateVariationalEquations_;
    }

    //! Function to return the boolean denoting whether to print output to th terminal when running the estimation.
    /*!
     * Function to return the boolean denoting whether to print output to th terminal when running the estimation.
     * \return Boolean denoting whether to print output to th terminal when running the estimation.
     */
    bool getSaveDesignMatrix( )
    {
        return saveDesignMatrix_;
    }

    //! Function to return the boolean denoting whether to print output to th terminal when running the estimation.
    /*!
     * Function to return the boolean denoting whether to print output to th terminal when running the estimation.
     * \return Boolean denoting whether to print output to th terminal when running the estimation.
     */
    bool getPrintOutput( )
    {
        return printOutput_;
    }

    void defineCovarianceSettings( const bool reintegrateEquationsOnFirstIteration = 1,
                                   const bool reintegrateVariationalEquations = 1,
                                   const bool saveDesignMatrix = 1,
                                   const bool printOutput = 1,
                                   const double limitConditionNumberForWarning = 1.0E8 )
    {
        this->reintegrateEquationsOnFirstIteration_ = reintegrateEquationsOnFirstIteration;
        this->reintegrateVariationalEquations_ = reintegrateVariationalEquations;
        this->saveDesignMatrix_ = saveDesignMatrix;
        this->printOutput_ = printOutput;
        this->limitConditionNumberForWarning_ = limitConditionNumberForWarning;
    }

    bool areConsiderParametersIncluded( ) const
    {
        return considerParametersIncluded_;
    }

    bool getUseSparseDesignMatrix( ) const
    {
        return useSparseDesignMatrix_;
    }

    void setUseSparseDesignMatrix( const bool useSparseDesignMatrix )
    {
        useSparseDesignMatrix_ = useSparseDesignMatrix;
    }

    //! Configure soft inter-arc translational state continuity priors.
    /*!
     * Configure soft inter-arc translational state continuity priors for covariance analysis and estimation.
     * These priors add a normal-equation contribution of the form D_norm^T W_d D_norm (and, for estimation only,
     * -D_norm^T W_d d to the right-hand side), where D_norm is the right-minus-left STM/sensitivity block after
     * applying the estimator's column normalization. The feature currently supports pure multi-arc translational
     * estimations only; hybrid-arc estimations are rejected when the prior is assembled.
     * \param constraints Continuity-prior settings. Passing an empty vector disables the feature.
     */
    void setInterArcContinuityConstraints( const std::vector< std::shared_ptr< InterArcStateContinuityConstraintSettings > >& constraints )
    {
        interArcContinuityConstraints_ = constraints;
    }

    //! Get the configured soft inter-arc continuity priors.
    const std::vector< std::shared_ptr< InterArcStateContinuityConstraintSettings > >& getInterArcContinuityConstraints( ) const
    {
        return interArcContinuityConstraints_;
    }

protected:
    //! Total data structure of observations and associated times/link ends/type
    std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > > observationCollection_;

    //! Observation dataset (null if a deprecated observation collection is used).
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset_;

    //! A priori covariance matrix (unnormalized) of estimated parameters
    Eigen::MatrixXd inverseOfAprioriCovariance_;

    //! Covariance matrix for consider parameters
    Eigen::MatrixXd considerCovariance_;

    double limitConditionNumberForWarning_;

    //    //! Weight matrix diagonals, sorted by link ends and observable type
    //    Eigen::VectorXd weightsMatrixDiagonals_;

    //!  Boolean denoting whether the dynamics and variational equations are to be reintegrated on first iteration
    bool reintegrateEquationsOnFirstIteration_;

    //! Boolean denoting whether the variational equations are to be reintegrated during estimation
    bool reintegrateVariationalEquations_;

    //! Boolean denoting whether to print output to th terminal when running the estimation.
    bool saveDesignMatrix_;

    //! Boolean denoting whether to print output to th terminal when running the estimation.
    bool printOutput_;

    //! Boolean denoting whether consider parameters are included in the covariance analysis
    bool considerParametersIncluded_;

    //! Boolean denoting whether to use a sparse design matrix
    bool useSparseDesignMatrix_;

    //! Soft inter-arc translational state continuity priors. Empty by default (feature off).
    std::vector< std::shared_ptr< InterArcStateContinuityConstraintSettings > > interArcContinuityConstraints_;
};

//! Class that is used during the orbit determination/parameter estimation to determine whether the estimation is converged.
class EstimationConvergenceChecker
{
public:
    //! Constructor
    /*!
     * Constructor, sets a number of values for stopping conditions. The estimation stops if one of these is met.
     * \param maximumNumberOfIterations Maximum number of allowed iterations for estimation
     * \param minimumResidualChange Minimum required change in residual between two iterations
     * \param minimumResidual Minimum value of observation residual below which estimation is converged
     * \param numberOfIterationsWithoutImprovement Number of iterations without reduction of residual
     */
    EstimationConvergenceChecker( const unsigned int maximumNumberOfIterations = 5,
                                  const double minimumResidualChange = 0.0,
                                  const double minimumResidual = 1.0E-20,
                                  const int numberOfIterationsWithoutImprovement = 2 ):
        maximumNumberOfIterations_( maximumNumberOfIterations ), minimumResidualChange_( minimumResidualChange ),
        minimumResidual_( minimumResidual ), numberOfIterationsWithoutImprovement_( numberOfIterationsWithoutImprovement )
    {}

    //! Function to determine whether the estimation is deemed to be converged
    /*!
     * Function to determine whether the estimation is deemed to be converged (i.e. if it should terminate)
     * \param numberOfIterations Number of iterations of estimation procedure that have been completed
     * \param rmsResidualHistory Rms residuals at current and all previous iterations
     * \return True if estimation is to be terminated
     */
    bool isEstimationConverged( const int numberOfIterations, const std::vector< double > rmsResidualHistory )
    {
        bool isConverged = 0;
        if( numberOfIterations >= maximumNumberOfIterations_ )
        {
            std::cout << "Maximum number of iterations reached" << std::endl;
            isConverged = 1;
        }
        if( rmsResidualHistory[ rmsResidualHistory.size( ) - 1 ] < minimumResidual_ )
        {
            std::cout << "Required residual level achieved" << std::endl;
            isConverged = 1;
        }
        if( ( std::distance( rmsResidualHistory.begin( ), std::max_element( rmsResidualHistory.begin( ), rmsResidualHistory.end( ) ) ) -
              rmsResidualHistory.size( ) ) < numberOfIterationsWithoutImprovement_ )
        {
            std::cout << "Too many iterations without parameter improvement" << std::endl;
            isConverged = 1;
        }
        if( rmsResidualHistory.size( ) > 1 )
        {
            if( std::fabs( rmsResidualHistory.at( rmsResidualHistory.size( ) - 1 ) -
                           rmsResidualHistory.at( rmsResidualHistory.size( ) - 2 ) ) < minimumResidualChange_ )
            {
                isConverged = 1;
            }
        }
        return isConverged;
    }

protected:
    //! Maximum number of allowed iterations for estimation
    int maximumNumberOfIterations_;

    //! Minimum required change in residual between two iterations
    double minimumResidualChange_;

    //! Minimum value of observation residual below which estimation is converged
    double minimumResidual_;

    //!  Number of iterations without reduction of residual
    unsigned int numberOfIterationsWithoutImprovement_;
};

//! Data structure used to provide input to orbit determination procedure
template< typename ObservationScalarType = double, typename TimeType = double >
class EstimationInput : public CovarianceAnalysisInput< ObservationScalarType, TimeType >
{
public:
    //! Constructor
    /*!
     * Constructor
     * \param observationCollection Total data structure of observations and associated times/link ends/type
     * \param inverseOfAprioriCovariance A priori covariance matrix (unnormalized) of estimated parameters. None (matrix of
     * size 0) by default
     * \param applyAprioriParameterDeviation Whether to apply the a priori constraint to the total parameter deviation from
     * the parameter vector at the start of the estimation. If false, the legacy correction-only regularization is used.
     * \param resetParametersToBestIteration Whether to set the estimated parameters to those of the best iteration after the
     * estimation. If false (deprecated), they are those of the last iteration.
     */
    EstimationInput(
            const std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > >& observationCollection,
            const Eigen::MatrixXd inverseOfAprioriCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const std::shared_ptr< EstimationConvergenceChecker > convergenceChecker = std::make_shared< EstimationConvergenceChecker >( ),
            const Eigen::MatrixXd considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const Eigen::VectorXd considerParametersDeviations = Eigen::VectorXd::Zero( 0 ),
            const bool applyFinalParameterCorrection = true,
            const bool applyAprioriParameterDeviation = false,
            const bool resetParametersToBestIteration = false ):
        CovarianceAnalysisInput< ObservationScalarType, TimeType >( observationCollection, inverseOfAprioriCovariance, considerCovariance ),
        saveResidualsAndParametersFromEachIteration_( true ), saveStateHistoryForEachIteration_( false ),
        saveVariationalResultsForEachIteration_( true ), convergenceChecker_( convergenceChecker ),
        considerParametersDeviations_( considerParametersDeviations ), conditionNumberWarningEachIteration_( true ),
        applyFinalParameterCorrection_( applyFinalParameterCorrection ), applyAprioriParameterDeviation_( applyAprioriParameterDeviation ),
        resetParametersToBestIteration_( resetParametersToBestIteration )

    {
        if( this->areConsiderParametersIncluded( ) )
        {
            if( considerParametersDeviations_.size( ) > 0 )
            {
                if( considerCovariance.rows( ) != considerParametersDeviations_.size( ) )
                {
                    throw std::runtime_error(
                            "Error when defining consider covariance and consider parameters deviations, sizes are inconsistent." );
                }
                std::cerr << "Warning, considerParametersDeviations are provided as input. These should contain (statistical) deviations "
                             "with respect to the *nominal*"
                             "consider parameters values, and not their absolute values."
                          << "\n\n";
            }
        }
        else
        {
            if( considerParametersDeviations_.size( ) > 0 )
            {
                throw std::runtime_error( "Error, non-zero consider parameters deviations, but no consider covariance provided." );
            }
        }
    }

    //! Create estimation input backed directly by an observation dataset.
    EstimationInput(
            const std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > >& observationDataset,
            const Eigen::MatrixXd inverseOfAprioriCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const std::shared_ptr< EstimationConvergenceChecker > convergenceChecker = std::make_shared< EstimationConvergenceChecker >( ),
            const Eigen::MatrixXd considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
            const Eigen::VectorXd considerParametersDeviations = Eigen::VectorXd::Zero( 0 ),
            const bool applyFinalParameterCorrection = true,
            const bool applyAprioriParameterDeviation = false,
            const bool resetParametersToBestIteration = false,
            const std::shared_ptr< OutlierRejectionSettings< ObservationScalarType, TimeType > > outlierRejectionSettings = nullptr ):
        EstimationInput( std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > >( ),
                         inverseOfAprioriCovariance,
                         convergenceChecker,
                         considerCovariance,
                         considerParametersDeviations,
                         applyFinalParameterCorrection,
                         applyAprioriParameterDeviation,
                         resetParametersToBestIteration )
    {
        if( observationDataset == nullptr )
        {
            throw std::runtime_error( "Error when creating covariance/estimation input, observation dataset is null." );
        }
        this->observationDataset_ = observationDataset;
        setOutlierRejectionSettings( outlierRejectionSettings );
    }

    //! Destructor
    virtual ~EstimationInput( ) {}

    //! Function to define specific settings for estimation process
    /*!
     *  Function to define specific settings for estimation process
     *  \param reintegrateEquationsOnFirstIteration Boolean denoting whether the dynamics and variational equations are to
     *  be reintegrated on first iteration, or if existing values are to be used to perform first iteration.
     *  \param reintegrateVariationalEquations Boolean denoting whether the variational equations are to be reintegrated during
     *  estimation
     *  \param saveDesignMatrix Boolean denoting whether to save the partials matrix in the output
     *  \param printOutput Boolean denoting whether to print output to th terminal when running the estimation.
     *  \param saveResidualsAndParametersFromEachIteration Boolean denoting whether the residuals and parameters from the each
     *  iteration are to be saved
     *  \param saveStateHistoryForEachIteration Boolean denoting whether the state history is to be saved on each iteration
     *  \param saveVariationalResultsForEachIteration Boolean denoting whether the state transition and sensitivity
     *  matrices are to be saved on each iteration (only used if saveStateHistoryForEachIteration is true)
     */
    void defineEstimationSettings( const bool reintegrateEquationsOnFirstIteration = 1,
                                   const bool reintegrateVariationalEquations = 1,
                                   const bool saveDesignMatrix = 1,
                                   const bool printOutput = 1,
                                   const bool saveResidualsAndParametersFromEachIteration = 1,
                                   const bool saveStateHistoryForEachIteration = 0,
                                   const double limitConditionNumberForWarning = 1.0E8,
                                   const bool conditionNumberWarningEachIteration = true,
                                   const bool saveVariationalResultsForEachIteration = 1 )
    {
        this->reintegrateEquationsOnFirstIteration_ = reintegrateEquationsOnFirstIteration;
        this->reintegrateVariationalEquations_ = reintegrateVariationalEquations;
        this->saveDesignMatrix_ = saveDesignMatrix;
        this->printOutput_ = printOutput;
        this->saveResidualsAndParametersFromEachIteration_ = saveResidualsAndParametersFromEachIteration;
        this->saveStateHistoryForEachIteration_ = saveStateHistoryForEachIteration;
        this->saveVariationalResultsForEachIteration_ = saveVariationalResultsForEachIteration;
        this->limitConditionNumberForWarning_ = limitConditionNumberForWarning;
        this->conditionNumberWarningEachIteration_ = conditionNumberWarningEachIteration;
    }

    //! Function to return the boolean denoting whether the residuals and parameters from the each iteration are to be saved
    /*!
     * Function to return the boolean denoting whether the residuals and parameters from the each iteration are to be saved
     * \return Boolean denoting whether the residuals and parameters from the each iteration are to be saved
     */
    bool getSaveResidualsAndParametersFromEachIteration( )
    {
        return saveResidualsAndParametersFromEachIteration_;
    }

    std::shared_ptr< EstimationConvergenceChecker > getConvergenceChecker( )
    {
        return convergenceChecker_;
    }

    void setConvergenceChecker( const std::shared_ptr< EstimationConvergenceChecker > convergenceChecker )
    {
        convergenceChecker_ = convergenceChecker;
    }

    //! Function to return the boolean denoting whether the state history is to be saved on each iteration.
    /*!
     * Function to return the boolean denoting whether the state history is to be saved on each iteration.
     * \return Boolean denoting whether the state history is to be saved on each iteration.
     */
    bool getSaveStateHistoryForEachIteration( )
    {
        return saveStateHistoryForEachIteration_;
    }

    //! Function to return the settings for the outlier rejection during the estimation (null if no outlier rejection is used)
    std::shared_ptr< OutlierRejectionSettings< ObservationScalarType, TimeType > > getOutlierRejectionSettings( )
    {
        return outlierRejectionSettings_;
    }

    //! Function to set the settings for the outlier rejection during the estimation (null to use no outlier rejection)
    void setOutlierRejectionSettings(
            const std::shared_ptr< OutlierRejectionSettings< ObservationScalarType, TimeType > > outlierRejectionSettings )
    {
        if( outlierRejectionSettings != nullptr && this->observationCollection_ != nullptr )
        {
            throw std::runtime_error(
                    "Error when setting outlier rejection settings, outlier rejection is not supported for estimation input created from "
                    "an ObservationCollection; use an ObservationDataset instead." );
        }
        outlierRejectionSettings_ = outlierRejectionSettings;
    }

    //! Function to return the boolean denoting whether the state transition and sensitivity matrices are to be saved on each iteration
    bool getSaveVariationalResultsForEachIteration( )
    {
        return saveVariationalResultsForEachIteration_;
    }

    //! Return whether the a priori constraint is applied to the total deviation from the initial parameter vector.
    bool getApplyAprioriParameterDeviation( ) const
    {
        return applyAprioriParameterDeviation_;
    }

    //! Function called in each iteration, after the normal equations are solved, with the iteration number, the residuals and
    //! the unnormalized inverse covariance; empty if not used.
    std::function< void( const int, const Eigen::VectorXd&, const Eigen::MatrixXd& ) > iterationCallback_;

    //! Boolean denoting whether the residuals and parameters from the each iteration are to be saved
    bool saveResidualsAndParametersFromEachIteration_;

    //! Boolean denoting whether the state history is to be saved on each iteration.
    bool saveStateHistoryForEachIteration_;

    //! Boolean denoting whether the state transition and sensitivity matrices are to be saved on each iteration.
    bool saveVariationalResultsForEachIteration_;

    std::shared_ptr< EstimationConvergenceChecker > convergenceChecker_;

    //! Vector of consider parameters deviations
    Eigen::VectorXd considerParametersDeviations_;

    bool conditionNumberWarningEachIteration_;

    bool applyFinalParameterCorrection_;

    //! Settings defining the outlier rejection algorithm used during the estimation; null if no outlier rejection is used
    std::shared_ptr< OutlierRejectionSettings< ObservationScalarType, TimeType > > outlierRejectionSettings_;

    //! Whether to use the total parameter deviation for the iterative a priori constraint.
    bool applyAprioriParameterDeviation_;

    //! Whether to set the estimated parameters to those of the best (rather than the last) iteration after the estimation.
    bool resetParametersToBestIteration_;
};

inline std::shared_ptr< EstimationConvergenceChecker > estimationConvergenceChecker( const unsigned int maximumNumberOfIterations = 5,
                                                                                     const double minimumResidualChange = 0.0,
                                                                                     const double minimumResidual = 1.0E-20,
                                                                                     const int numberOfIterationsWithoutImprovement = 2 )
{
    return std::make_shared< EstimationConvergenceChecker >(
            maximumNumberOfIterations, minimumResidualChange, minimumResidual, numberOfIterationsWithoutImprovement );
}

void scaleDesignMatrixWithWeights( Eigen::MatrixXd& designMatrix, const Eigen::VectorXd& weightsDiagonal );

Eigen::MatrixXd normaliseUnnormaliseCovarianceMatrix( const Eigen::MatrixXd& covarianceMatrix,
                                                      const Eigen::VectorXd& normalisationFactors,
                                                      const bool normalise );

Eigen::MatrixXd normaliseUnnormaliseInverseCovarianceMatrix( Eigen::MatrixXd& inverseCovarianceMatrix,
                                                             Eigen::VectorXd& normalisationFactors,
                                                             const bool normalise );

using DenseOrSparseOrNoMatrix = std::variant< std::monostate, Eigen::MatrixXd, Eigen::SparseMatrix< double > >;

//! Dense or sparse matrix
using DenseOrSparseMatrix = std::variant< Eigen::MatrixXd, Eigen::SparseMatrix< double > >;

//! Function to get the number of columns of an optionally saved (dense or sparse) matrix; zero if it is absent
inline int getNumberOfColumns( const DenseOrSparseOrNoMatrix& matrix )
{
    if( std::holds_alternative< Eigen::MatrixXd >( matrix ) )
    {
        return static_cast< int >( std::get< Eigen::MatrixXd >( matrix ).cols( ) );
    }
    else if( std::holds_alternative< Eigen::SparseMatrix< double > >( matrix ) )
    {
        return static_cast< int >( std::get< Eigen::SparseMatrix< double > >( matrix ).cols( ) );
    }
    else
    {
        return 0;
    }
}

//! Function to compare two optionally saved (dense or sparse) matrices for exact equality of storage type and values
/*!
 * Sparse matrices are compared by value, independent of explicitly stored zeros, with the same semantics as the comparison
 * of dense matrices (NaN entries compare unequal).
 */
inline bool areOptionalMatricesEqual( const DenseOrSparseOrNoMatrix& first, const DenseOrSparseOrNoMatrix& second )
{
    if( first.index( ) != second.index( ) )
    {
        return false;
    }
    else if( std::holds_alternative< Eigen::MatrixXd >( first ) )
    {
        const Eigen::MatrixXd& firstMatrix = std::get< Eigen::MatrixXd >( first );
        const Eigen::MatrixXd& secondMatrix = std::get< Eigen::MatrixXd >( second );
        return firstMatrix.rows( ) == secondMatrix.rows( ) && firstMatrix.cols( ) == secondMatrix.cols( ) && firstMatrix == secondMatrix;
    }
    else if( std::holds_alternative< Eigen::SparseMatrix< double > >( first ) )
    {
        Eigen::SparseMatrix< double > firstMatrix = std::get< Eigen::SparseMatrix< double > >( first );
        Eigen::SparseMatrix< double > secondMatrix = std::get< Eigen::SparseMatrix< double > >( second );
        if( firstMatrix.rows( ) != secondMatrix.rows( ) || firstMatrix.cols( ) != secondMatrix.cols( ) )
        {
            return false;
        }

        // Remove explicitly stored zeros (keeping NaN entries), after which equal matrices have identical compressed storage
        auto isNotZero = []( const Eigen::Index&, const Eigen::Index&, const double& value ) { return value != 0.0; };
        firstMatrix.prune( isNotZero );
        secondMatrix.prune( isNotZero );
        firstMatrix.makeCompressed( );
        secondMatrix.makeCompressed( );
        if( firstMatrix.nonZeros( ) != secondMatrix.nonZeros( ) )
        {
            return false;
        }
        for( Eigen::Index k = 0; k <= firstMatrix.outerSize( ); k++ )
        {
            if( firstMatrix.outerIndexPtr( )[ k ] != secondMatrix.outerIndexPtr( )[ k ] )
            {
                return false;
            }
        }
        for( Eigen::Index k = 0; k < firstMatrix.nonZeros( ); k++ )
        {
            if( firstMatrix.innerIndexPtr( )[ k ] != secondMatrix.innerIndexPtr( )[ k ] ||
                !( firstMatrix.valuePtr( )[ k ] == secondMatrix.valuePtr( )[ k ] ) )
            {
                return false;
            }
        }
        return true;
    }
    else
    {
        // Both absent
        return true;
    }
}

template< typename ObservationScalarType = double, typename TimeType = double >
struct CovarianceAnalysisOutput {
    virtual ~CovarianceAnalysisOutput( ) = default;

    CovarianceAnalysisOutput( const DenseOrSparseOrNoMatrix& normalizedDesignMatrix,
                              const Eigen::VectorXd& weightsMatrixDiagonal,
                              const Eigen::VectorXd& designMatrixTransformationDiagonal,
                              const Eigen::MatrixXd& inverseNormalizedCovarianceMatrix,
                              const DenseOrSparseOrNoMatrix& normalizedDesignMatrixConsiderParameters = DenseOrSparseOrNoMatrix( ),
                              const Eigen::VectorXd& considerNormalizationFactors = Eigen::VectorXd::Zero( 0 ),
                              const Eigen::MatrixXd& considerCovarianceContribution = Eigen::MatrixXd::Zero( 0, 0 ),
                              const Eigen::MatrixXd& considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
                              const bool exceptionDuringPropagation = false,
                              const double interArcContinuityCost = 0.0,
                              const std::vector< Eigen::VectorXd >& interArcContinuityDiscrepancies = std::vector< Eigen::VectorXd >( ),
                              const Eigen::SparseMatrix< double >& weightsMatrix = Eigen::SparseMatrix< double >( ) ):
        normalizedDesignMatrix_( normalizedDesignMatrix ), weightsMatrixDiagonal_( weightsMatrixDiagonal ), weightsMatrix_( weightsMatrix ),
        designMatrixTransformationDiagonal_( designMatrixTransformationDiagonal ),
        inverseNormalizedCovarianceMatrix_( inverseNormalizedCovarianceMatrix ),
        normalizedDesignMatrixConsiderParameters_( normalizedDesignMatrixConsiderParameters ),
        considerNormalizationFactors_( considerNormalizationFactors ), considerCovariance_( considerCovariance ),
        interArcContinuityCost_( interArcContinuityCost ), interArcContinuityDiscrepancies_( interArcContinuityDiscrepancies ),
        exceptionDuringPropagation_( exceptionDuringPropagation )
    {
        // There were some extensive checks here to see if the design matrix was non-empty.
        // The idea was to use the empty matrix `MatrixXd(0, 0)` as a place-holder for
        // no design matrix being saved. Where we use `std::optional` or `std::variant`
        // instead, we have an explicit representation for the absence of a saved
        // design matrix, and the current check should suffice.
        if( normalizedDesignMatrix_.index( ) == 0 )
        {
            designMatrixSaved_ = false;
        }
        else
        {
            designMatrixSaved_ = true;
        }
        considerParametersIncluded_ = false;
        if( getNumberOfColumns( normalizedDesignMatrixConsiderParameters ) > 0 && considerNormalizationFactors.size( ) > 0 &&
            considerCovarianceContribution.size( ) > 0 )
        {
            considerParametersIncluded_ = true;
        }

        // Compute normalized covariance matrix
        normalizedCovarianceMatrix_ = inverseNormalizedCovarianceMatrix_.inverse( );

        // Compute unnormalised inverse covariance matrix
        inverseUnnormalizedCovarianceMatrix_ = normaliseUnnormaliseInverseCovarianceMatrix(
                inverseNormalizedCovarianceMatrix_, designMatrixTransformationDiagonal_, false );

        // Compute unnormalised covariance matrix
        unnormalizedCovarianceMatrix_ =
                normaliseUnnormaliseCovarianceMatrix( normalizedCovarianceMatrix_, designMatrixTransformationDiagonal_, false );

        normalizedCovarianceWithConsiderParameters_ = normalizedCovarianceMatrix_;
        unnormalizedCovarianceWithConsiderParameters_ = unnormalizedCovarianceMatrix_;
        considerCovarianceContribution_ =
                Eigen::MatrixXd::Zero( unnormalizedCovarianceMatrix_.rows( ), unnormalizedCovarianceMatrix_.cols( ) );
        if( considerParametersIncluded_ )
        {
            // Add contribution consider parameters to unnormalised covariance
            normalizedCovarianceWithConsiderParameters_ += considerCovarianceContribution;

            // Compute unnormalised covariance with consider parameters
            unnormalizedCovarianceWithConsiderParameters_ = normaliseUnnormaliseCovarianceMatrix(
                    normalizedCovarianceWithConsiderParameters_, designMatrixTransformationDiagonal_, false );

            // Save unnormalised contribution to covariance from consider parameters
            considerCovarianceContribution_ =
                    normaliseUnnormaliseCovarianceMatrix( considerCovarianceContribution, designMatrixTransformationDiagonal_, false );
        }
    }

    //! Return whether this output stores a full sparse observation weight matrix.
    bool hasFullWeightMatrix( ) const
    {
        return weightsMatrix_.rows( ) > 0;
    }

    //! Return the full weight matrix, materializing diagonal-only weights when needed.
    Eigen::SparseMatrix< double > getWeightsMatrix( ) const
    {
        return hasFullWeightMatrix( ) ? weightsMatrix_ : Eigen::SparseMatrix< double >( weightsMatrixDiagonal_.asDiagonal( ) );
    }

    //! Premultiply a (dense or sparse) design matrix by the square root of the weights (upper Cholesky factor for a full weight
    //! matrix).
    template< typename MatrixType >
    MatrixType applySquareRootOfWeights( MatrixType designMatrix ) const
    {
        if( !hasFullWeightMatrix( ) )
        {
            if constexpr( std::is_same_v< MatrixType, Eigen::MatrixXd > )
            {
                scaleDesignMatrixWithWeights( designMatrix, weightsMatrixDiagonal_ );
                return designMatrix;
            }
            else
            {
                return MatrixType( weightsMatrixDiagonal_.cwiseSqrt( ).asDiagonal( ) * designMatrix );
            }
        }
        if( weightsMatrix_.rows( ) != designMatrix.rows( ) || weightsMatrix_.cols( ) != designMatrix.rows( ) )
        {
            throw std::runtime_error( "Error when retrieving weighted design matrix, full weight matrix size is inconsistent." );
        }

        const Eigen::SimplicialLLT< Eigen::SparseMatrix< double >, Eigen::Lower, Eigen::NaturalOrdering< int > > factor( weightsMatrix_ );
        if( factor.info( ) != Eigen::Success )
        {
            throw std::runtime_error( "Error when retrieving weighted design matrix, full weight matrix is not positive definite." );
        }
        const Eigen::SparseMatrix< double > upperFactor = factor.matrixU( );
        return MatrixType( upperFactor * designMatrix );
    }

    Eigen::VectorXd getNormalizationTerms( )
    {
        return designMatrixTransformationDiagonal_;
    }

    Eigen::MatrixXd getNormalizedInverseCovarianceMatrix( )
    {
        return inverseNormalizedCovarianceMatrix_;
    }

    //! Function to retrieve the unnormalized inverse estimation covariance matrix
    /*!
     * Function to retrieve the unnormalized inverse estimation covariance matrix
     * \return Isnverse estimation covariance matrix
     */
    Eigen::MatrixXd getUnnormalizedInverseCovarianceMatrix( )
    {
        return inverseUnnormalizedCovarianceMatrix_;
    }

    Eigen::MatrixXd getNormalizedCovarianceMatrix( )
    {
        return normalizedCovarianceMatrix_;
    }

    //! Function to retrieve the unnormalized estimation covariance matrix
    /*!
     * Function to retrieve the unnormalized estimation covariance matrix
     * \return estimation covariance matrix
     */
    Eigen::MatrixXd getUnnormalizedCovarianceMatrix( )
    {
        return unnormalizedCovarianceMatrix_;
    }

    //! Function to retrieve the matrix of normalized partial derivatives in the requested storage
    /*!
     * Function to retrieve the matrix of normalized partial derivatives, converted to the storage class `S`
     * (`Dense` or `Sparse`) if it was saved in the other one.
     * \return Matrix of normalized partial derivatives
     */
    template< typename S >
    typename MatrixTraits< double, S >::matrix_type getNormalizedDesignMatrixGeneric( ) const
    {
        using traits = MatrixTraits< double, S >;
        if( designMatrixSaved_ && std::holds_alternative< Eigen::MatrixXd >( normalizedDesignMatrix_ ) )
        {
            return traits::from_dense( std::get< Eigen::MatrixXd >( normalizedDesignMatrix_ ) );
        }
        else if( designMatrixSaved_ && std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) )
        {
            return traits::from_sparse( std::get< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) );
        }
        else
        {
            return returnNoDesignMatrixAvailableGeneric< S >( );
        }
    }

    template< typename S >
    typename MatrixTraits< double, S >::matrix_type getUnnormalizedDesignMatrixGeneric( ) const
    {
        if( designMatrixSaved_ )
        {
            return getNormalizedDesignMatrixGeneric< S >( ) * designMatrixTransformationDiagonal_.asDiagonal( );
        }
        else
        {
            return returnNoDesignMatrixAvailableGeneric< S >( );
        }
    }

    //! Function to retrieve the matrix of unnormalized partial derivatives
    /*!
     * Function to retrieve the matrix of unnormalized partial derivatives (typically detnoed as H)
     * \return Matrix of unnormalized partial derivatives, sparse if it was saved as a sparse matrix, dense otherwise
     */
    DenseOrSparseMatrix getUnnormalizedDesignMatrix( ) const
    {
        if( std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) )
        {
            return getUnnormalizedDesignMatrixGeneric< Sparse >( );
        }
        else
        {
            return getUnnormalizedDesignMatrixGeneric< Dense >( );
        }
    }

    DenseOrSparseMatrix getNormalizedDesignMatrix( ) const
    {
        if( std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) )
        {
            return getNormalizedDesignMatrixGeneric< Sparse >( );
        }
        else
        {
            return getNormalizedDesignMatrixGeneric< Dense >( );
        }
    }

    DenseOrSparseMatrix getNormalizedWeightedDesignMatrix( ) const
    {
        if( designMatrixSaved_ && std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) )
        {
            return applySquareRootOfWeights( getNormalizedDesignMatrixGeneric< Sparse >( ) );
        }
        else if( designMatrixSaved_ )
        {
            return applySquareRootOfWeights( getNormalizedDesignMatrixGeneric< Dense >( ) );
        }
        else
        {
            return returnNoDesignMatrixAvailable( );
        }
    }

    Eigen::MatrixXd getConsiderCovarianceContribution( )
    {
        return considerCovarianceContribution_;
    }

    Eigen::MatrixXd getNormalizedCovarianceWithConsiderParameters( )
    {
        return normalizedCovarianceWithConsiderParameters_;
    }

    Eigen::MatrixXd getUnnormalizedCovarianceWithConsiderParameters( )
    {
        return unnormalizedCovarianceWithConsiderParameters_;
    }

    //! Function to retrieve the normalized partials w.r.t. consider parameters, sparse if saved as a sparse matrix, dense otherwise
    DenseOrSparseMatrix getNormalizedDesignMatrixConsiderParameters( )
    {
        if( designMatrixSaved_ && std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrixConsiderParameters_ ) )
        {
            return std::get< Eigen::SparseMatrix< double > >( normalizedDesignMatrixConsiderParameters_ );
        }
        else if( designMatrixSaved_ && std::holds_alternative< Eigen::MatrixXd >( normalizedDesignMatrixConsiderParameters_ ) )
        {
            return std::get< Eigen::MatrixXd >( normalizedDesignMatrixConsiderParameters_ );
        }
        else
        {
            return returnNoDesignMatrixAvailable( );
        }
    }

    Eigen::VectorXd getConsiderNormalizationFactors( )
    {
        return considerNormalizationFactors_;
    }

    DenseOrSparseMatrix getUnnormalizedWeightedDesignMatrix( )
    {
        if( designMatrixSaved_ && std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrix_ ) )
        {
            return applySquareRootOfWeights( getUnnormalizedDesignMatrixGeneric< Sparse >( ) );
        }
        else if( designMatrixSaved_ )
        {
            return applySquareRootOfWeights( getUnnormalizedDesignMatrixGeneric< Dense >( ) );
        }
        else
        {
            return returnNoDesignMatrixAvailable( );
        }
    }

    //! Function to retrieve the unnormalized formal error vector of the estimation result.
    /*!
     * Function to retrieve the unnormalized formal error vector of the estimation result.
     * \return Formal error vector of the estimation result.
     */
    Eigen::VectorXd getFormalErrorVector( )
    {
        return ( getUnnormalizedCovarianceMatrix( ).diagonal( ) ).cwiseSqrt( );
    }

    //! Function to retrieve the correlation matrix of the estimation result.
    /*!
     * Function to retrieve the correlation matrix of the estimation result.
     * \return Correlation matrix of the estimation result.
     */
    Eigen::MatrixXd getCorrelationMatrix( )
    {
        return getUnnormalizedCovarianceMatrix( ).cwiseQuotient( getFormalErrorVector( ) * getFormalErrorVector( ).transpose( ) );
    }

    Eigen::MatrixXd getConsiderCovariance( )
    {
        return considerCovariance_;
    }

    double getInterArcContinuityCost( ) const
    {
        return interArcContinuityCost_;
    }

    const std::vector< Eigen::VectorXd >& getInterArcContinuityDiscrepancies( ) const
    {
        return interArcContinuityDiscrepancies_;
    }

    //! Function to retrieve the unnormalized partials w.r.t. consider parameters, sparse if saved as a sparse matrix, dense otherwise
    DenseOrSparseMatrix getUnnormalizedDesignMatrixConsiderParameters( )
    {
        if( designMatrixSaved_ && std::holds_alternative< Eigen::SparseMatrix< double > >( normalizedDesignMatrixConsiderParameters_ ) )
        {
            return Eigen::SparseMatrix< double >( std::get< Eigen::SparseMatrix< double > >( normalizedDesignMatrixConsiderParameters_ ) *
                                                  considerNormalizationFactors_.asDiagonal( ) );
        }
        else if( designMatrixSaved_ && std::holds_alternative< Eigen::MatrixXd >( normalizedDesignMatrixConsiderParameters_ ) )
        {
            return Eigen::MatrixXd( std::get< Eigen::MatrixXd >( normalizedDesignMatrixConsiderParameters_ ) *
                                    considerNormalizationFactors_.asDiagonal( ) );
        }
        else
        {
            return returnNoDesignMatrixAvailable( );
        }
    }

    template< typename S >
    typename MatrixTraits< double, S >::matrix_type returnNoDesignMatrixAvailableGeneric( ) const
    {
        using matrix_t = typename MatrixTraits< double, S >::matrix_type;
        std::cerr << "Warning, returning empty matrix when retrieving design matrix, design matrix is not saved. Returning empty 0x0 "
                     "matrix. Toggle the option to save it using the CovarianceAnalysisInput.define_covariance_settings function"
                  << std::endl;
        return matrix_t( 0, 0 );
    }

    Eigen::MatrixXd returnNoDesignMatrixAvailable( ) const
    {
        return returnNoDesignMatrixAvailableGeneric< Dense >( );
    }

    //! Matrix of observation partials (normalixed) used in estimation (may be empty if so requested)
    DenseOrSparseOrNoMatrix normalizedDesignMatrix_;

    //! Diagonal of weights matrix used in the estimation
    Eigen::VectorXd weightsMatrixDiagonal_;

    //! Full sparse weights matrix used in the estimation when off-diagonal weights are present.
    Eigen::SparseMatrix< double > weightsMatrix_;

    //! Vector of values by which the columns of the unnormalized information matrix were divided to normalize its entries.
    Eigen::VectorXd designMatrixTransformationDiagonal_;

    //! Inverse of postfit normalized covariance matrix
    Eigen::MatrixXd inverseNormalizedCovarianceMatrix_;

    //! Inverse of postfit unnormalized covariance matrix
    Eigen::MatrixXd inverseUnnormalizedCovarianceMatrix_;

    //! Postfit normalized covariance matrix
    Eigen::MatrixXd normalizedCovarianceMatrix_;

    //! Postfit unnormalized covariance matrix
    Eigen::MatrixXd unnormalizedCovarianceMatrix_;

    //! Postfit covariance contribution from consider parameters
    Eigen::MatrixXd considerCovarianceContribution_;

    //! Postfit normalised covariance matrix with consider parameters
    Eigen::MatrixXd normalizedCovarianceWithConsiderParameters_;

    //! Postfit unnormalised covariance matrix with consider parameters
    Eigen::MatrixXd unnormalizedCovarianceWithConsiderParameters_;

    //! Matrix of observation partials w.r.t. consider parameters (normalized)
    DenseOrSparseOrNoMatrix normalizedDesignMatrixConsiderParameters_;

    //! Vector of values by which the columns of the unnormalized consider design matrix were divided to normalize its entries.
    Eigen::VectorXd considerNormalizationFactors_;

    Eigen::MatrixXd considerCovariance_;

    //! Boolean denoting whether the design matrix was saved
    bool designMatrixSaved_;

    //! Total soft inter-arc continuity-prior cost at the covariance-analysis linearization point.
    double interArcContinuityCost_;

    //! Per-pair inter-arc state discrepancies used to assemble the covariance-analysis continuity prior.
    std::vector< Eigen::VectorXd > interArcContinuityDiscrepancies_;

    //! Boolean denoting whether an exception was caught during (re)propagation of equations of motion (and variational equations)
    bool exceptionDuringPropagation_;

    //! Boolean denoting whether consider parameters are included
    bool considerParametersIncluded_;

public:
    //! Default constructor for deserialization only — not for general use
    CovarianceAnalysisOutput( ):
        designMatrixSaved_( false ), interArcContinuityCost_( 0.0 ), exceptionDuringPropagation_( false ),
        considerParametersIncluded_( false )
    {}

    // Used for serialization testing
    bool operator==( const CovarianceAnalysisOutput& rhs ) const
    {
        return equals( rhs );
    }

    bool operator!=( const CovarianceAnalysisOutput& rhs ) const
    {
        return !equals( rhs );
    }

    //! Save covariance analysis output to a binary file
    TUDAT_DEFINE_BINARY_IO( CovarianceAnalysisOutput< ObservationScalarType, TimeType > )

protected:
    bool equals( const CovarianceAnalysisOutput& rhs ) const
    {
        return ( designMatrixSaved_ == rhs.designMatrixSaved_ ) && ( exceptionDuringPropagation_ == rhs.exceptionDuringPropagation_ ) &&
                ( considerParametersIncluded_ == rhs.considerParametersIncluded_ ) &&
                areOptionalMatricesEqual( normalizedDesignMatrix_, rhs.normalizedDesignMatrix_ ) &&
                ( weightsMatrixDiagonal_ == rhs.weightsMatrixDiagonal_ ) && ( weightsMatrix_.rows( ) == rhs.weightsMatrix_.rows( ) ) &&
                ( weightsMatrix_.cols( ) == rhs.weightsMatrix_.cols( ) ) && weightsMatrix_.isApprox( rhs.weightsMatrix_, 0.0 ) &&
                ( designMatrixTransformationDiagonal_ == rhs.designMatrixTransformationDiagonal_ ) &&
                ( inverseNormalizedCovarianceMatrix_ == rhs.inverseNormalizedCovarianceMatrix_ ) &&
                ( inverseUnnormalizedCovarianceMatrix_ == rhs.inverseUnnormalizedCovarianceMatrix_ ) &&
                ( normalizedCovarianceMatrix_ == rhs.normalizedCovarianceMatrix_ ) &&
                ( unnormalizedCovarianceMatrix_ == rhs.unnormalizedCovarianceMatrix_ ) &&
                ( considerCovarianceContribution_ == rhs.considerCovarianceContribution_ ) &&
                ( normalizedCovarianceWithConsiderParameters_ == rhs.normalizedCovarianceWithConsiderParameters_ ) &&
                ( unnormalizedCovarianceWithConsiderParameters_ == rhs.unnormalizedCovarianceWithConsiderParameters_ ) &&
                areOptionalMatricesEqual( normalizedDesignMatrixConsiderParameters_, rhs.normalizedDesignMatrixConsiderParameters_ ) &&
                ( considerNormalizationFactors_ == rhs.considerNormalizationFactors_ ) &&
                ( considerCovariance_ == rhs.considerCovariance_ ) && ( interArcContinuityCost_ == rhs.interArcContinuityCost_ ) &&
                ( interArcContinuityDiscrepancies_ == rhs.interArcContinuityDiscrepancies_ );
    }

private:
    friend class cereal::access;

    // A design matrix is stored as its storage type (0: not saved, 1: dense, 2: sparse), followed by the matrix if it was saved.
    template< class Archive >
    static void saveDesignMatrix( Archive& ar, const std::string& name, const DenseOrSparseOrNoMatrix& matrix )
    {
        std::uint32_t storage = static_cast< std::uint32_t >( matrix.index( ) );
        ar( cereal::make_nvp( name + "Storage", storage ) );
        if( const Eigen::MatrixXd* denseMatrix = std::get_if< Eigen::MatrixXd >( &matrix ) )
        {
            ar( cereal::make_nvp( name + "_", *denseMatrix ) );
        }
        else if( const Eigen::SparseMatrix< double >* sparseMatrix = std::get_if< Eigen::SparseMatrix< double > >( &matrix ) )
        {
            ar( cereal::make_nvp( name + "_", *sparseMatrix ) );
        }
    }

    template< class Archive >
    static void loadDesignMatrix( Archive& ar, const std::string& name, DenseOrSparseOrNoMatrix& matrix )
    {
        std::uint32_t storage;
        ar( cereal::make_nvp( name + "Storage", storage ) );
        if( storage == 0 )
        {
            matrix = std::monostate( );
        }
        else if( storage == 1 )
        {
            Eigen::MatrixXd denseMatrix;
            ar( cereal::make_nvp( name + "_", denseMatrix ) );
            matrix = std::move( denseMatrix );
        }
        else if( storage == 2 )
        {
            Eigen::SparseMatrix< double > sparseMatrix;
            ar( cereal::make_nvp( name + "_", sparseMatrix ) );
            matrix = std::move( sparseMatrix );
        }
        else
        {
            throw std::runtime_error( "Cannot deserialize CovarianceAnalysisOutput: unknown design matrix storage type " +
                                      std::to_string( storage ) + "." );
        }
    }

    template< class Archive >
    void save( Archive& ar, const std::uint32_t version ) const
    {
        static_cast< void >( version );
        saveDesignMatrix( ar, "normalizedDesignMatrix", normalizedDesignMatrix_ );
        ar( CEREAL_NVP( weightsMatrixDiagonal_ ) );
        ar( CEREAL_NVP( weightsMatrix_ ) );
        ar( CEREAL_NVP( designMatrixTransformationDiagonal_ ) );
        ar( CEREAL_NVP( inverseNormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( inverseUnnormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( normalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( unnormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( considerCovarianceContribution_ ) );
        ar( CEREAL_NVP( normalizedCovarianceWithConsiderParameters_ ) );
        ar( CEREAL_NVP( unnormalizedCovarianceWithConsiderParameters_ ) );
        saveDesignMatrix( ar, "normalizedDesignMatrixConsiderParameters", normalizedDesignMatrixConsiderParameters_ );
        ar( CEREAL_NVP( considerNormalizationFactors_ ) );
        ar( CEREAL_NVP( considerCovariance_ ) );
        ar( CEREAL_NVP( designMatrixSaved_ ) );
        ar( CEREAL_NVP( interArcContinuityCost_ ) );
        ar( CEREAL_NVP( interArcContinuityDiscrepancies_ ) );
        ar( CEREAL_NVP( exceptionDuringPropagation_ ) );
        ar( CEREAL_NVP( considerParametersIncluded_ ) );
    }

    template< class Archive >
    void load( Archive& ar, const std::uint32_t version )
    {
        if( version > 1 )
        {
            throw std::runtime_error( "Unsupported covariance output archive version." );
        }
        loadDesignMatrix( ar, "normalizedDesignMatrix", normalizedDesignMatrix_ );
        ar( CEREAL_NVP( weightsMatrixDiagonal_ ) );
        if( version >= 1 )
        {
            ar( CEREAL_NVP( weightsMatrix_ ) );
        }
        else
        {
            // The base-branch format stored only diagonal weights.
            weightsMatrix_.resize( 0, 0 );
        }
        ar( CEREAL_NVP( designMatrixTransformationDiagonal_ ) );
        ar( CEREAL_NVP( inverseNormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( inverseUnnormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( normalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( unnormalizedCovarianceMatrix_ ) );
        ar( CEREAL_NVP( considerCovarianceContribution_ ) );
        ar( CEREAL_NVP( normalizedCovarianceWithConsiderParameters_ ) );
        ar( CEREAL_NVP( unnormalizedCovarianceWithConsiderParameters_ ) );
        loadDesignMatrix( ar, "normalizedDesignMatrixConsiderParameters", normalizedDesignMatrixConsiderParameters_ );
        ar( CEREAL_NVP( considerNormalizationFactors_ ) );
        ar( CEREAL_NVP( considerCovariance_ ) );
        ar( CEREAL_NVP( designMatrixSaved_ ) );
        ar( CEREAL_NVP( interArcContinuityCost_ ) );
        ar( CEREAL_NVP( interArcContinuityDiscrepancies_ ) );
        ar( CEREAL_NVP( exceptionDuringPropagation_ ) );
        ar( CEREAL_NVP( considerParametersIncluded_ ) );
    }
};

//! Data structure through which the output of the orbit determination is communicated
template< typename ObservationScalarType = double, typename TimeType = double >
struct EstimationOutput : public CovarianceAnalysisOutput< ObservationScalarType, TimeType > {
    using ActiveFlagsVector = Eigen::Matrix< bool, Eigen::Dynamic, 1 >;

    //! Constructor
    /*!
     * Constructor
     * \param parameterEstimate Vector of estimated parameter values.
     * \param residuals Vector of postfit observation residuals
     * \param normalizedDesignMatrix Matrix of observation partials (normalixed) used in estimation
     * (may be empty if so requested)
     * \param weightsMatrixDiagonal Diagonal of weights matrix used in the estimation
     * \param designMatrixTransformationDiagonal Vector of values by which the columns of the unnormalized information
     * matrix were divided to normalize its entries.
     * \param inverseNormalizedCovarianceMatrix Inverse of postfit normalized covariance matrix
     * \param residualStandardDeviation Standard deviation of postfit residuals vector
     * \param residualHistory Vector of residuals per iteration, including inactive observations
     * \param parameterHistory Vector of parameter vectors per iteration (entry 1 is pre-estimation values)
     * \param exceptionDuringInversion Boolean denoting whether an exception was caught during inversion of normal equations
     * \param exceptionDuringPropagation Boolean denoting whether an exception was caught during (re)propagation of equations of
     * motion (and variational equations).
     * \param activeFlagsPerIteration Vector of active-observation flags per iteration, in the same scalar-row order as
     * residualHistory. A true entry denotes a residual that was included in the corresponding estimation iteration.
     * \param interArcContinuityCost Soft inter-arc continuity-prior cost at the selected best iteration.
     * \param interArcContinuityDiscrepancies Inter-arc continuity-prior state discrepancies at the selected best iteration.
     */
    EstimationOutput( const Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >& parameterEstimate,
                      const Eigen::VectorXd& residuals,
                      const DenseOrSparseOrNoMatrix& normalizedDesignMatrix,
                      const Eigen::VectorXd& weightsMatrixDiagonal,
                      const Eigen::VectorXd& designMatrixTransformationDiagonal,
                      const Eigen::MatrixXd& inverseNormalizedCovarianceMatrix,
                      const double residualStandardDeviation,
                      const int bestIteration,
                      const std::vector< Eigen::VectorXd >& residualHistory = std::vector< Eigen::VectorXd >( ),
                      const std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >& parameterHistory =
                              std::vector< Eigen::VectorXd >( ),
                      const DenseOrSparseOrNoMatrix& normalizedDesignMatrixConsiderParameters = DenseOrSparseOrNoMatrix( ),
                      const Eigen::VectorXd& considerNormalizationFactors = Eigen::VectorXd::Zero( 0 ),
                      const Eigen::MatrixXd& covarianceConsiderContribution = Eigen::MatrixXd::Zero( 0, 0 ),
                      const Eigen::MatrixXd& considerCovariance = Eigen::MatrixXd::Zero( 0, 0 ),
                      const bool exceptionDuringInversion = false,
                      const bool exceptionDuringPropagation = false,
                      const double interArcContinuityCost = 0.0,
                      const std::vector< Eigen::VectorXd >& interArcContinuityDiscrepancies = std::vector< Eigen::VectorXd >( ),
                      const std::vector< ActiveFlagsVector >& activeFlagsPerIteration = std::vector< ActiveFlagsVector >( ),
                      const Eigen::SparseMatrix< double >& weightsMatrix = Eigen::SparseMatrix< double >( ) ):
        CovarianceAnalysisOutput< ObservationScalarType, TimeType >( normalizedDesignMatrix,
                                                                     weightsMatrixDiagonal,
                                                                     designMatrixTransformationDiagonal,
                                                                     inverseNormalizedCovarianceMatrix,
                                                                     normalizedDesignMatrixConsiderParameters,
                                                                     considerNormalizationFactors,
                                                                     covarianceConsiderContribution,
                                                                     considerCovariance,
                                                                     exceptionDuringPropagation,
                                                                     interArcContinuityCost,
                                                                     interArcContinuityDiscrepancies,
                                                                     weightsMatrix ),
        parameterEstimate_( parameterEstimate ), residuals_( residuals ), bestIteration_( bestIteration ),
        residualStandardDeviation_( residualStandardDeviation ), residualHistory_( residualHistory ), parameterHistory_( parameterHistory ),
        activeFlagsPerIteration_( activeFlagsPerIteration ), exceptionDuringInversion_( exceptionDuringInversion ),
        numberOfParameters_( getNumberOfColumns( normalizedDesignMatrix ) )
    {}

    //! Function to get residual vectors per iteration concatenated into a matrix
    /*!
     * Function to get residual vectors per iteration concatenated into a matrix (one column per iteration).
     * \return Residual vectors per iteration concatenated into a matrix
     */
    Eigen::MatrixXd getResidualHistoryMatrix( )
    {
        if( residualHistory_.size( ) > 0 )
        {
            Eigen::MatrixXd residualHistoryMatrix = Eigen::MatrixXd( residualHistory_.at( 0 ).rows( ), residualHistory_.size( ) );
            for( unsigned int i = 0; i < residualHistory_.size( ); i++ )
            {
                residualHistoryMatrix.block( 0, i, residualHistory_.at( 0 ).rows( ), 1 ) = residualHistory_.at( i );
            }
            return residualHistoryMatrix;
        }
        else
        {
            std::cerr << "Warning, requesting residual history, but history not saved." << std::endl;
            return Eigen::MatrixXd::Zero( 0, 0 );
        }
    }

    //! Function to get active-observation flags per iteration concatenated into a matrix
    /*!
     * Function to get active-observation flags per iteration concatenated into a matrix (one column per iteration).
     * The matrix has the same dimensions and scalar-row order as the residual history matrix.
     * \return Active-observation flags per iteration concatenated into a matrix
     */
    Eigen::Matrix< bool, Eigen::Dynamic, Eigen::Dynamic > getActiveFlagsPerIterationMatrix( )
    {
        if( activeFlagsPerIteration_.size( ) > 0 )
        {
            Eigen::Matrix< bool, Eigen::Dynamic, Eigen::Dynamic > activeFlagsMatrix( activeFlagsPerIteration_.at( 0 ).rows( ),
                                                                                     activeFlagsPerIteration_.size( ) );
            for( unsigned int i = 0; i < activeFlagsPerIteration_.size( ); i++ )
            {
                activeFlagsMatrix.block( 0, i, activeFlagsPerIteration_.at( 0 ).rows( ), 1 ) = activeFlagsPerIteration_.at( i );
            }
            return activeFlagsMatrix;
        }
        else
        {
            std::cerr << "Warning, requesting active flags per iteration, but history not saved." << std::endl;
            return Eigen::Matrix< bool, Eigen::Dynamic, Eigen::Dynamic >::Zero( 0, 0 );
        }
    }

    //! Function to get parameter vectors per iteration concatenated into a matrix
    /*!
     * Function to get parameter vectors per iteration concatenated into a matrix (one column per iteration). Column 0 contains
     * pre-estimation values
     * \return Parameter vectors per iteration concatenated into a matrix
     */
    Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, Eigen::Dynamic > getParameterHistoryMatrix( )
    {
        if( parameterHistory_.size( ) > 0 )
        {
            Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, Eigen::Dynamic > parameterHistoryMatrix =
                    Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, Eigen::Dynamic >( parameterHistory_.at( 0 ).rows( ),
                                                                                            parameterHistory_.size( ) );
            for( unsigned int i = 0; i < parameterHistory_.size( ); i++ )
            {
                parameterHistoryMatrix.block( 0, i, parameterHistory_.at( 0 ).rows( ), 1 ) = parameterHistory_.at( i );
            }
            return parameterHistoryMatrix;
        }
        else
        {
            std::cerr << "Warning, requesting parameter history, but history not saved." << std::endl;
            return Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, Eigen::Dynamic >::Zero( 0, 0 );
        }
    }

    //    std::vector< std::vector< std::map< TimeType, Eigen::VectorXd > > > getDependentVariableHistory( )
    //    {
    //        if( dependentVariableHistoryPerIteration_.size( ) == 0 )
    //        {
    //            throw std::runtime_error( "Error when retrieving dependent variable histories from estimation, no dependent variable
    //            histories set." );
    //        }
    //        return dependentVariableHistoryPerIteration_;
    //    }

    //    std::vector< std::vector< std::map< TimeType, Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > > > getDynamicsHistory(
    //    )
    //    {
    //        if( dynamicsHistoryPerIteration_.size( ) == 0 )
    //        {
    //            throw std::runtime_error( "Error when retrieving dynamics histories from estimation, no dynamics results set." );
    //        }
    //        return dynamicsHistoryPerIteration_;
    //    }

    //    std::vector< std::map< TimeType, Eigen::VectorXd > > getFinalDependentVariableHistory( )
    //    {
    //        if( dependentVariableHistoryPerIteration_.size( ) == 0 )
    //        {
    //            throw std::runtime_error( "Error when retrieving final dependent variable histories from estimation, no dependent variable
    //            histories set." );
    //        }
    //        return dependentVariableHistoryPerIteration_.at( dependentVariableHistoryPerIteration_.size( ) - 1 );
    //    }

    //    std::vector< std::map< TimeType, Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > > getFinalDynamicsHistory( )
    //    {
    //        if( dynamicsHistoryPerIteration_.size( ) == 0 )
    //        {
    //            throw std::runtime_error( "Error when retrieving final dynamics histories from estimation, no dynamics results set." );
    //        }
    //        return dynamicsHistoryPerIteration_.at( dynamicsHistoryPerIteration_.size( ) - 1 );
    //    }

    void setSimulationResults( std::vector< std::shared_ptr< propagators::SimulationResults< ObservationScalarType, TimeType > > >
                                       simulationResultsPerIteration )
    {
        simulationResultsPerIteration_ = simulationResultsPerIteration;
    }

    std::vector< std::shared_ptr< propagators::SimulationResults< ObservationScalarType, TimeType > > > getSimulationResults( )
    {
        return simulationResultsPerIteration_;
    }

    void setInterArcContinuityCostHistory( const std::vector< double >& history )
    {
        interArcContinuityCostHistory_ = history;
    }

    const std::vector< double >& getInterArcContinuityCostHistory( ) const
    {
        return interArcContinuityCostHistory_;
    }

    void setInterArcContinuityDiscrepancyHistory( const std::vector< std::vector< Eigen::VectorXd > >& history )
    {
        interArcContinuityDiscrepancyHistory_ = history;
    }

    const std::vector< std::vector< Eigen::VectorXd > >& getInterArcContinuityDiscrepancyHistory( ) const
    {
        return interArcContinuityDiscrepancyHistory_;
    }

    void setResidualTimes( const std::vector< double >& residualTimes )
    {
        residualTimes_ = residualTimes;
    }

    const std::vector< double >& getResidualTimes( ) const
    {
        return residualTimes_;
    }

    void setResidualHistoryObservationIds( const std::vector< unsigned int >& residualHistoryObservationIds )
    {
        residualHistoryObservationIds_ = residualHistoryObservationIds;
    }

    //! Return the id of the observation (in the observation dataset) to which each entry of the residual history belongs.
    const std::vector< unsigned int >& getResidualHistoryObservationIds( ) const
    {
        return residualHistoryObservationIds_;
    }

    std::shared_ptr< propagators::SimulationResults< ObservationScalarType, TimeType > > getBestIterationSimulationResults( )
    {
        return simulationResultsPerIteration_.at( bestIteration_ );
    }

    //! Vector of estimated parameter values.
    Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > parameterEstimate_;

    //! Vector of postfit observation residuals
    Eigen::VectorXd residuals_;

    int bestIteration_;

    //! Standard deviation of postfit residuals vector
    double residualStandardDeviation_;

    //! Vector of residuals per iteration, including inactive observations
    std::vector< Eigen::VectorXd > residualHistory_;

    //! Observation times corresponding to the entries of the residual vectors
    std::vector< double > residualTimes_;

    //! Observation ids corresponding to the entries of the residual history vectors
    std::vector< unsigned int > residualHistoryObservationIds_;

    //! Vector of parameter vectors per iteration (entry 0 is pre-estimation values)
    std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > parameterHistory_;

    //! Active-observation flags per iteration, in the same scalar-row order as residualHistory_
    std::vector< ActiveFlagsVector > activeFlagsPerIteration_;

    //! Boolean denoting whether an exception was caught during inversion of normal equations
    bool exceptionDuringInversion_;

    int numberOfParameters_;

    std::vector< std::shared_ptr< propagators::SimulationResults< ObservationScalarType, TimeType > > > simulationResultsPerIteration_;

    //! Total inter-arc continuity-prior cost contribution per iteration (sum across all configured pairs). Empty if
    //! no inter-arc continuity priors were attached. Populated via setInterArcContinuityCostHistory rather
    //! than through the constructor (the ctor already takes 14+ positional args; extending it would be unwieldy
    //! for an opt-in feature).
    std::vector< double > interArcContinuityCostHistory_;

    //! Per-iteration list of per-pair state discrepancies at every constrained boundary. Outer index is iteration,
    //! inner index is pair index in the assembly order.
    //! Populated via setInterArcContinuityDiscrepancyHistory; see comment above for rationale.
    std::vector< std::vector< Eigen::VectorXd > > interArcContinuityDiscrepancyHistory_;

    //    //! List of numerical solutions of dynamics (per iteration, per arc)
    //    std::vector< std::vector< std::map< TimeType, Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > > >
    //    dynamicsHistoryPerIteration_;

    //    //! List of numerical solutions of dependent variables (per iteration, per arc)
    //    std::vector< std::vector< std::map< TimeType, Eigen::VectorXd > > > dependentVariableHistoryPerIteration_;

public:
    //! Default constructor for deserialization only — not for general use
    EstimationOutput( ):
        CovarianceAnalysisOutput< ObservationScalarType, TimeType >( ), bestIteration_( 0 ), residualStandardDeviation_( 0.0 ),
        exceptionDuringInversion_( false ), numberOfParameters_( 0 )
    {}

    //! Save estimation output to a binary file
    TUDAT_DEFINE_BINARY_IO( EstimationOutput< ObservationScalarType, TimeType > )

    bool operator==( const EstimationOutput& rhs ) const
    {
        return equals( rhs );
    }

    bool operator!=( const EstimationOutput& rhs ) const
    {
        return !equals( rhs );
    }

protected:
    bool equals( const EstimationOutput& rhs ) const
    {
        // for (auto result: simulationResultsPerIteration_) { @todo: finish checking all results for each iteraiton
        //     if
        // }
        return CovarianceAnalysisOutput< ObservationScalarType, TimeType >::equals( rhs ) &&
                ( parameterEstimate_ == rhs.parameterEstimate_ ) && ( residuals_ == rhs.residuals_ ) &&
                ( bestIteration_ == rhs.bestIteration_ ) && ( residualStandardDeviation_ == rhs.residualStandardDeviation_ ) &&
                ( residualHistory_ == rhs.residualHistory_ ) && ( parameterHistory_ == rhs.parameterHistory_ ) &&
                ( activeFlagsPerIteration_ == rhs.activeFlagsPerIteration_ ) &&
                ( residualHistoryObservationIds_ == rhs.residualHistoryObservationIds_ ) &&
                ( exceptionDuringInversion_ == rhs.exceptionDuringInversion_ ) && ( numberOfParameters_ == rhs.numberOfParameters_ ) &&
                ( interArcContinuityCostHistory_ == rhs.interArcContinuityCostHistory_ ) &&
                ( interArcContinuityDiscrepancyHistory_ == rhs.interArcContinuityDiscrepancyHistory_ );
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar, const std::uint32_t version ) const
    {
        static_cast< void >( version );
        ar( cereal::base_class< CovarianceAnalysisOutput< ObservationScalarType, TimeType > >( this ) );
        ar( CEREAL_NVP( parameterEstimate_ ) );
        ar( CEREAL_NVP( residuals_ ) );
        ar( CEREAL_NVP( bestIteration_ ) );
        ar( CEREAL_NVP( residualStandardDeviation_ ) );
        ar( CEREAL_NVP( residualHistory_ ) );
        ar( CEREAL_NVP( parameterHistory_ ) );
        ar( CEREAL_NVP( exceptionDuringInversion_ ) );
        ar( CEREAL_NVP( numberOfParameters_ ) );
        ar( CEREAL_NVP( simulationResultsPerIteration_ ) );
        ar( CEREAL_NVP( interArcContinuityCostHistory_ ) );
        ar( CEREAL_NVP( interArcContinuityDiscrepancyHistory_ ) );
        ar( CEREAL_NVP( activeFlagsPerIteration_ ) );
        ar( CEREAL_NVP( residualHistoryObservationIds_ ) );
    }

    template< class Archive >
    void load( Archive& ar, const std::uint32_t version )
    {
        if( version > 1 )
        {
            throw std::runtime_error( "Unsupported estimation output archive version." );
        }
        ar( cereal::base_class< CovarianceAnalysisOutput< ObservationScalarType, TimeType > >( this ) );
        ar( CEREAL_NVP( parameterEstimate_ ) );
        ar( CEREAL_NVP( residuals_ ) );
        ar( CEREAL_NVP( bestIteration_ ) );
        ar( CEREAL_NVP( residualStandardDeviation_ ) );
        ar( CEREAL_NVP( residualHistory_ ) );
        ar( CEREAL_NVP( parameterHistory_ ) );
        ar( CEREAL_NVP( exceptionDuringInversion_ ) );
        ar( CEREAL_NVP( numberOfParameters_ ) );
        ar( CEREAL_NVP( simulationResultsPerIteration_ ) );
        ar( CEREAL_NVP( interArcContinuityCostHistory_ ) );
        ar( CEREAL_NVP( interArcContinuityDiscrepancyHistory_ ) );
        activeFlagsPerIteration_.clear( );
        residualHistoryObservationIds_.clear( );
        if( version >= 1 )
        {
            ar( CEREAL_NVP( activeFlagsPerIteration_ ) );
            ar( CEREAL_NVP( residualHistoryObservationIds_ ) );
        }
    }
};

#if TUDAT_BUILD_TESTS_WITH_EXPLICIT_INSTANTIATIONS
extern template struct CovarianceAnalysisOutput< double, double >;
extern template struct EstimationOutput< double, double >;
#endif

// Type aliases for CEREAL_REGISTER_TYPE registration
using CovarianceAnalysisOutputDD = CovarianceAnalysisOutput< double, double >;
using EstimationOutputDD = EstimationOutput< double, double >;

// Type aliases for <double, Time> instantiations (used in Python bindings)
using CovarianceAnalysisOutputDT = CovarianceAnalysisOutput< double, Time >;
using EstimationOutputDT = EstimationOutput< double, Time >;

}  // namespace simulation_setup

}  // namespace tudat

// The existing version-zero layout predates sparse observation weights. Apply
// the new version to every scalar/time specialization, including base subobjects
// serialized as part of EstimationOutput.
namespace cereal
{
namespace detail
{
//! Cereal version marker for covariance outputs containing sparse weights.
template< typename ObservationScalarType, typename TimeType >
struct Version< tudat::simulation_setup::CovarianceAnalysisOutput< ObservationScalarType, TimeType > > {
    static constexpr std::uint32_t version = 1;
};

//! Version one also saves which observations were used in each estimation iteration.
template< typename ObservationScalarType, typename TimeType >
struct Version< tudat::simulation_setup::EstimationOutput< ObservationScalarType, TimeType > > {
    static constexpr std::uint32_t version = 1;
};
}  // namespace detail
}  // namespace cereal

#endif  // TUDAT_PODINPUTOUTPUTTYPES_H
