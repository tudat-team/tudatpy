/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */
#ifndef TUDAT_VARIATIONALEQUATIONS_H
#define TUDAT_VARIATIONALEQUATIONS_H

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include <memory>

#include "tudat/math/basic/linearAlgebra.h"

#include "tudat/astro/basic_astro/accelerationModel.h"

#include "tudat/astro/propagators/nBodyStateDerivative.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/estimatableParameterSet.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/initialTranslationalState.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/initialRotationalState.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/initialMassState.h"
#include "tudat/astro/orbit_determination/acceleration_partials/accelerationPartial.h"

namespace tudat
{

namespace propagators
{

//! Function to determine which entries of a parameter can influence the dynamics in a given propagation time interval
/*!
 * Function to determine which entries of a parameter can influence the dynamics in a given propagation time interval,
 * based on the time intervals of influence of the parameter entries (see
 * EstimatableParameter::getTimeIntervalsOfInfluencePerEntry). An entry that is active in the interval [t_s, t_e) is
 * considered to influence the dynamics if t_s <= t_max and t_e > t_min. Note that an entry that becomes active at the final
 * time of the propagation does influence the propagated state at that time (through the final integrator stage).
 * \param parameter Parameter for which the active entries are to be determined
 * \param propagationTimeInterval Minimum and maximum time of the propagation. If either is NaN, all entries are active.
 * \return Boolean for each parameter entry, denoting whether it can influence the dynamics in the propagation interval
 */
template< typename ParameterValueType >
std::vector< bool > getParameterEntriesActiveInTimeInterval(
        const std::shared_ptr< estimatable_parameters::EstimatableParameter< ParameterValueType > > parameter,
        const std::pair< double, double >& propagationTimeInterval )
{
    std::vector< bool > isEntryActive( parameter->getParameterSize( ), true );

    std::vector< std::pair< double, double > > timeIntervals = parameter->getTimeIntervalsOfInfluencePerEntry( );
    if( timeIntervals.size( ) > 0 && !std::isnan( propagationTimeInterval.first ) && !std::isnan( propagationTimeInterval.second ) )
    {
        if( timeIntervals.size( ) != isEntryActive.size( ) )
        {
            throw std::runtime_error( "Error when determining active parameter entries for " + parameter->getParameterDescription( ) +
                                      ", number of time intervals is inconsistent with parameter size." );
        }

        for( unsigned int i = 0; i < timeIntervals.size( ); i++ )
        {
            isEntryActive[ i ] = ( timeIntervals.at( i ).first <= propagationTimeInterval.second ) &&
                    ( timeIntervals.at( i ).second > propagationTimeInterval.first );
        }
    }
    return isEntryActive;
}

//! Function to add the sensitivity matrix columns of a parameter that can be non-zero in a propagation arc
/*!
 * Function to add the sensitivity matrix columns of a parameter that can be non-zero in a propagation arc. This is the case
 * if any of the state derivative partials depends on the parameter, and the parameter entry is active in the propagation
 * time interval (see getParameterEntriesActiveInTimeInterval). To check the dependency, the parameter partial update
 * function is set in each state derivative partial (see StateDerivativePartial::setParameterPartialUpdateFunction), as is
 * also done when setting up the variational equations (repeated calls have no effect).
 * \param stateDerivativePartials List of state derivative partials of the propagation arc, per propagated state type
 * \param parameter Parameter for which the columns are to be added
 * \param parameterStartColumn Sensitivity matrix column of the first entry of the parameter
 * \param propagationTimeInterval Minimum and maximum time of the propagation arc. If either is NaN, the time-dependence of
 * the parameter influence is not used.
 * \param nonZeroColumns Sensitivity matrix columns that can be non-zero, to which the columns of the parameter are added
 */
template< typename ParameterValueType >
void addNonZeroSensitivityMatrixColumns(
        const std::map< IntegratedStateType, orbit_determination::StateDerivativePartialsMap >& stateDerivativePartials,
        const std::shared_ptr< estimatable_parameters::EstimatableParameter< ParameterValueType > > parameter,
        const int parameterStartColumn,
        const std::pair< double, double >& propagationTimeInterval,
        std::vector< int >& nonZeroColumns )
{
    bool isDependent = false;
    for( auto stateTypeIterator : stateDerivativePartials )
    {
        for( unsigned int i = 0; i < stateTypeIterator.second.size( ); i++ )
        {
            for( unsigned int j = 0; j < stateTypeIterator.second.at( i ).size( ); j++ )
            {
                if( stateTypeIterator.second.at( i ).at( j )->setParameterPartialUpdateFunction( parameter ) > 0 )
                {
                    isDependent = true;
                }
            }
        }
    }

    if( isDependent )
    {
        std::vector< bool > isEntryActive = getParameterEntriesActiveInTimeInterval( parameter, propagationTimeInterval );
        for( unsigned int i = 0; i < isEntryActive.size( ); i++ )
        {
            if( isEntryActive.at( i ) )
            {
                nonZeroColumns.push_back( parameterStartColumn + i );
            }
        }
    }
}

//! Function to determine which sensitivity matrix columns can be non-zero in a propagation arc
/*!
 * Function to determine which sensitivity matrix columns can be non-zero in a propagation arc, by checking each double and
 * vector parameter with the addNonZeroSensitivityMatrixColumns function.
 * \param stateDerivativePartials List of state derivative partials of the propagation arc, per propagated state type
 * \param parametersToEstimate Set of estimated parameters for the propagation arc
 * \param propagationTimeInterval Minimum and maximum time of the propagation arc. If either is NaN, the time-dependence of
 * the parameter influence is not used.
 * \return Indices of the sensitivity matrix columns (where column 0 is the first parameter after the initial states) that
 * can be non-zero, in ascending order
 */
template< typename ParameterType >
std::vector< int > getNonZeroSensitivityMatrixColumns(
        const std::map< IntegratedStateType, orbit_determination::StateDerivativePartialsMap >& stateDerivativePartials,
        const std::shared_ptr< estimatable_parameters::EstimatableParameterSet< ParameterType > > parametersToEstimate,
        const std::pair< double, double >& propagationTimeInterval )
{
    int initialStateSize = parametersToEstimate->getInitialDynamicalStateParameterSize( );
    std::vector< int > nonZeroColumns;
    for( auto parameterIterator : parametersToEstimate->getDoubleParameters( ) )
    {
        addNonZeroSensitivityMatrixColumns( stateDerivativePartials,
                                            parameterIterator.second,
                                            parameterIterator.first - initialStateSize,
                                            propagationTimeInterval,
                                            nonZeroColumns );
    }
    for( auto parameterIterator : parametersToEstimate->getVectorParameters( ) )
    {
        addNonZeroSensitivityMatrixColumns( stateDerivativePartials,
                                            parameterIterator.second,
                                            parameterIterator.first - initialStateSize,
                                            propagationTimeInterval,
                                            nonZeroColumns );
    }

    // Sort columns, since double parameters are not necessarily stored before vector parameters (e.g. consider parameters)
    std::sort( nonZeroColumns.begin( ), nonZeroColumns.end( ) );
    return nonZeroColumns;
}

//! Class from which the variational equations can be evaluated.
/*!
 *  Class from which the variational equations can be evaluated. The time derivative of the state transition  and
 *  sensitivity matrices are computed from a set of state derivative partials objects, at the current time and state.
 *  This class performs all required bookkeeping to update, evaluate and combine these state derivative partials into
 *  the variational equations. The VariationalEquationsSolver object is used to manage and execute the full numerical
 *  integration of these variational equations and equations of motion.
 */
class VariationalEquations
{
public:
    //! Constructor of variation equations class.
    /*!
     * Constructor of variation equations class. Since the vehicle state must be integrated along with
     * the variational equations, an object calculating the state derivative is required.
     * \param stateDerivativePartialList List partials of state derivative models from which the variational equations
     * are set up. The key is the type of dynamics for which partials are taken, the values are StateDerivativePartialsMap
     * (see StateDerivativePartialsMap definition for details)
     * \param parametersToEstimate Object containing all parameters that are to be estimated and their current settings and
     * values.
     * \param stateTypeStartIndices Start index (value) in vector of propagated state for each type of state (key)
     * \param currentArcIndex Index of current arc (-1 if not multi-arc)
     * \param arcIndicesPerBody Arc index for each propagated body (empty if not multi-arc)
     * \param ephemerisOrigins Ephemeris origin (value) of each body with an ephemeris (key). Bodies that are not estimated, but
     * have an ephemeris defined (directly or indirectly) w.r.t. a body with estimated translational state, have their state
     * shifted by a change in the state of this estimated body. Their state partials are added to the partials w.r.t. the
     * estimated body (for instance a planet and moons with ephemerides w.r.t. a propagated planetary system barycenter).
     * \param propagationTimeInterval Minimum and maximum time of the propagation (NaN if not known before propagation). Used
     * to omit sensitivity matrix columns that are zero in the propagation arc, if requested by parametersToEstimate (see
     * EstimatableParameterSet::setReduceSensitivityMatrixColumns)
     */
    template< typename ParameterType >
    VariationalEquations(
            const std::map< IntegratedStateType, orbit_determination::StateDerivativePartialsMap > stateDerivativePartialList,
            const std::shared_ptr< estimatable_parameters::EstimatableParameterSet< ParameterType > > parametersToEstimate,
            const std::map< IntegratedStateType, int >& stateTypeStartIndices,
            const int currentArcIndex = -1,
            const std::map< std::string, int > arcIndicesPerBody = std::map< std::string, int >( ),
            const std::map< std::string, std::string >& ephemerisOrigins = std::map< std::string, std::string >( ),
            const std::pair< double, double > propagationTimeInterval = std::make_pair( std::numeric_limits< double >::quiet_NaN( ),
                                                                                        std::numeric_limits< double >::quiet_NaN( ) ) ):
        stateDerivativePartialList_( stateDerivativePartialList ), stateTypeStartIndices_( stateTypeStartIndices ),
        reduceSensitivityMatrixColumns_( parametersToEstimate->getReduceSensitivityMatrixColumns( ) ),
        propagationTimeInterval_( propagationTimeInterval )
    {
        dynamicalStatesToEstimate_ =
                estimatable_parameters::getListOfInitialDynamicalStateParametersEstimate< ParameterType >( parametersToEstimate );
        setEphemerisDependentBodies( ephemerisOrigins );

        // Get size of dynamical state to estimate
        numberOfParameterValues_ = estimatable_parameters::getSingleArcParameterSetSize( parametersToEstimate );
        totalDynamicalStateSize_ = 0;
        for( std::map< IntegratedStateType, orbit_determination::StateDerivativePartialsMap >::iterator partialTypeIterator =
                     stateDerivativePartialList_.begin( );
             partialTypeIterator != stateDerivativePartialList_.end( );
             partialTypeIterator++ )
        {
            if( dynamicalStatesToEstimate_.count( partialTypeIterator->first ) == 0 )
            {
                std::string errorMessage = "Error when making variational equations object, found no state to estimate of type " +
                        std::to_string( partialTypeIterator->first );
                throw std::runtime_error( errorMessage );
            }
            else if( dynamicalStatesToEstimate_.at( partialTypeIterator->first ).size( ) != partialTypeIterator->second.size( ) )
            {
                std::cout << dynamicalStatesToEstimate_.at( partialTypeIterator->first ).size( ) << " "
                          << partialTypeIterator->second.size( ) << " " << partialTypeIterator->first << std::endl;
                throw std::runtime_error( "Error when making variational equations object, input partial list size is inconsistent" );
            }

            totalDynamicalStateSize_ += getSingleIntegrationSize( partialTypeIterator->first ) * partialTypeIterator->second.size( );
        }

        // Initialize matrix of state partials.
        variationalMatrix_ = Eigen::MatrixXd::Zero( totalDynamicalStateSize_, totalDynamicalStateSize_ );

        // Set parameter partial functions.
        setStatePartialFunctionList( );
        if( arcIndicesPerBody.size( ) != 0 )
        {
            setTranslationalStatePartialFrameScalingFunctions( parametersToEstimate, currentArcIndex, arcIndicesPerBody );
        }
        else
        {
            setTranslationalStatePartialFrameScalingFunctions( parametersToEstimate, currentArcIndex );
        }
        setRotationalStatePartialScalingFunctions( parametersToEstimate );

        // Set propagated sensitivity matrix columns: all columns, or (if requested) only those that can be non-zero in the propagation
        // interval
        if( reduceSensitivityMatrixColumns_ )
        {
            if( numberOfParameterValues_ - totalDynamicalStateSize_ != parametersToEstimate->getNonDynamicalStateParameterSize( ) )
            {
                throw std::runtime_error( "Error when reducing sensitivity matrix columns, parameter sizes are inconsistent." );
            }
            reducedSensitivityMatrixColumns_ =
                    getNonZeroSensitivityMatrixColumns( stateDerivativePartialList_, parametersToEstimate, propagationTimeInterval );
            numberOfParameterValues_ = totalDynamicalStateSize_ + reducedSensitivityMatrixColumns_.size( );
        }
        else
        {
            reducedSensitivityMatrixColumns_.resize( numberOfParameterValues_ - totalDynamicalStateSize_ );
            std::iota( reducedSensitivityMatrixColumns_.begin( ), reducedSensitivityMatrixColumns_.end( ), 0 );
        }

        // Initialize matrix of parameter partials (for propagated sensitivity matrix columns only).
        variationalParameterMatrix_ =
                Eigen::MatrixXd::Zero( totalDynamicalStateSize_, numberOfParameterValues_ - totalDynamicalStateSize_ );
        setParameterPartialFunctionList( parametersToEstimate );
    }

    //! Calculates matrix containing partial derivatives of state derivatives w.r.t. body state.
    /*!
     *  Calculates matrix containing partial derivatives of state derivatives w.r.t. body state, i.e.
     *  first matrix in right hand side of Eq. (7.45) in (Montenbruck & Gill, 2000).
     *  \return Matrix containing partial derivatives of state derivative w.r.t. body state
     */
    void setBodyStatePartialMatrix( );

    //! Function to compute the contribution of the derivatives w.r.t. current states in the variational equations
    /*!
     *  Function to compute the contribution of the derivatives w.r.t. current states in the variational equations,
     *  e.g. first term in Eq. (7.45) in (Montenbruck & Gill, 2000).
     *  \param stateTransitionAndSensitivityMatrices Current combined state transition and sensitivity matric
     *  \param currentMatrixDerivative Matrix block which is to return (by reference) the given contribution to the
     *  variational equations.
     */
    template< typename StateScalarType >
    void getBodyInitialStatePartialMatrix(
            const Eigen::Ref< const Eigen::Matrix< StateScalarType, Eigen::Dynamic, Eigen::Dynamic > >&
                    stateTransitionAndSensitivityMatrices,
            Eigen::Block< Eigen::Matrix< StateScalarType, Eigen::Dynamic, Eigen::Dynamic > > currentMatrixDerivative )
    {
        setBodyStatePartialMatrix( );

        // Add partials of body positions and velocities (the state derivative and state are different objects, so the product is
        // evaluated directly into the state derivative).
        currentMatrixDerivative.block( 0, 0, totalDynamicalStateSize_, numberOfParameterValues_ ).noalias( ) =
                variationalMatrix_.template cast< StateScalarType >( ) * stateTransitionAndSensitivityMatrices;
    }

    //! Calculates matrix containing partial derivatives of state derivatives w.r.t. parameters.
    /*!
     *  Calculates matrix containing partial derivatives of state derivatives  w.r.t. parameters, i.e.
     *  second matrix in rhs of Eq. (7.45) in (Montenbruck & Gill, 2000).
     *  \param currentMatrixDerivative Matrix block containing partial derivatives of accelerarion w.r.t. parameters
     *  (returned by reference).
     */
    template< typename StateScalarType >
    void getParameterPartialMatrix(
            Eigen::Block< Eigen::Matrix< StateScalarType, Eigen::Dynamic, Eigen::Dynamic > > currentMatrixDerivative )
    {
        // Initialize matrix to zeros
        variationalParameterMatrix_.setZero( );

        // Iterate over all bodies undergoing accelerations for which initial condition is to be estimated.
        for( std::map< IntegratedStateType,
                       std::vector< std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > > > >::
                     iterator typeIterator = parameterPartialList_.begin( );
             typeIterator != parameterPartialList_.end( );
             typeIterator++ )
        {
            int startIndex = stateTypeStartIndices_.at( typeIterator->first );
            int currentStateSize = getSingleIntegrationSize( typeIterator->first );
            int entriesToSkipPerEntry = currentStateSize - getGeneralizedAccelerationSize( typeIterator->first );

            // Iterate over all bodies being estimated.
            for( unsigned int i = 0; i < typeIterator->second.size( ); i++ )
            {
                // Iterate over all parameter partial functions determined by setParameterPartialFunctionList( )
                for( functionIterator = typeIterator->second[ i ].begin( ); functionIterator != typeIterator->second[ i ].end( );
                     functionIterator++ )
                {
                    functionIterator->second( variationalParameterMatrix_.block( startIndex + entriesToSkipPerEntry + currentStateSize * i,
                                                                                 functionIterator->first.first - totalDynamicalStateSize_,
                                                                                 currentStateSize - entriesToSkipPerEntry,
                                                                                 functionIterator->first.second ) );
                }
            }
        }

        for( unsigned int i = 0; i < inertiaTensorsForMultiplication_.size( ); i++ )
        {
            variationalParameterMatrix_.block(
                    inertiaTensorsForMultiplication_.at( i ).first, 0, 3, numberOfParameterValues_ - totalDynamicalStateSize_ ) =
                    ( inertiaTensorsForMultiplication_.at( i ).second( ).inverse( ) ) *
                    variationalParameterMatrix_
                            .block( inertiaTensorsForMultiplication_.at( i ).first,
                                    0,
                                    3,
                                    numberOfParameterValues_ - totalDynamicalStateSize_ )
                            .eval( );
        }

        currentMatrixDerivative.block(
                0, totalDynamicalStateSize_, totalDynamicalStateSize_, numberOfParameterValues_ - totalDynamicalStateSize_ ) +=
                variationalParameterMatrix_.template cast< StateScalarType >( );
    }

    //! Evaluates the complete variational equations.
    /*!
     *  Evaluates the complete variational equations at a given time and state transition matrix, sensitivity matrix and
     *  state (accessed indirectly). This function evaluates the complete Eq. (7.45) from (Montenbruck & Gill, 2000).
     *  \param time Current time
     *  \param stateTransitionAndSensitivityMatrices Combined state transition and sensitivity matrix.
     *  \param currentMatrixDerivative Variation equations result (returned by reference).
     */
    template< typename StateScalarType >
    void evaluateVariationalEquations(
            const double time,
            const Eigen::Ref< const Eigen::Matrix< StateScalarType, Eigen::Dynamic, Eigen::Dynamic > >&
                    stateTransitionAndSensitivityMatrices,
            Eigen::Block< Eigen::Matrix< StateScalarType, Eigen::Dynamic, Eigen::Dynamic > > currentMatrixDerivative )
    {
        // Compute and add state partials.
        getBodyInitialStatePartialMatrix< StateScalarType >( stateTransitionAndSensitivityMatrices, currentMatrixDerivative );

        if( numberOfParameterValues_ > totalDynamicalStateSize_ )
        {
            // Add partials of parameters.
            getParameterPartialMatrix< StateScalarType >( currentMatrixDerivative );
        }
        //        currentMatrixDerivative.block( 0, 6, 6, 7 ).setZero( );
        //        currentMatrixDerivative.block( 6, 0, 7, 6 ).setZero( );
    }

    //! Function to clear reference/cached values of state derivative partials.
    /*!
     * Function to clear reference/cached values of state derivative partials, to ensure that they are all recalculated.
     */
    void clearPartials( );

    //! This function updates all state derivative models to the current time and state.
    /*!
     *  This function updates all state derivative models to the current time and state.
     *  \param currentTime Time to  which the system is to be updated.
     *  \param currentStatesPerTypeInConventionalRepresentation Current states, in conventional representation
     *  (e.g. transformed from specific propagator) sorted per state type.
     */
    template< typename StateScalarType >
    void updatePartials( const double currentTime,
                         const std::unordered_map< IntegratedStateType, Eigen::Matrix< StateScalarType, Eigen::Dynamic, 1 > >&
                                 currentStatesPerTypeInConventionalRepresentation )
    {
        for( auto stateIterator = currentStatesPerTypeInConventionalRepresentation.begin( );
             stateIterator != currentStatesPerTypeInConventionalRepresentation.end( );
             stateIterator++ )
        {
            currentStatesPerTypeInConventionalRepresentation_[ stateIterator->first ] = stateIterator->second.template cast< double >( );
        }

        // Update all acceleration partials to current state and time. Information is passed indirectly from here, through
        // (function) pointers set in acceleration partial classes
        for( stateDerivativeTypeIterator_ = stateDerivativePartialList_.begin( );
             stateDerivativeTypeIterator_ != stateDerivativePartialList_.end( );
             stateDerivativeTypeIterator_++ )
        {
            for( unsigned int i = 0; i < stateDerivativeTypeIterator_->second.size( ); i++ )
            {
                for( unsigned int j = 0; j < stateDerivativeTypeIterator_->second.at( i ).size( ); j++ )
                {
                    stateDerivativeTypeIterator_->second.at( i ).at( j )->update( currentTime );
                }
            }
        }

        for( stateDerivativeTypeIterator_ = stateDerivativePartialList_.begin( );
             stateDerivativeTypeIterator_ != stateDerivativePartialList_.end( );
             stateDerivativeTypeIterator_++ )
        {
            for( unsigned int i = 0; i < stateDerivativeTypeIterator_->second.size( ); i++ )
            {
                for( unsigned int j = 0; j < stateDerivativeTypeIterator_->second.at( i ).size( ); j++ )
                {
                    stateDerivativeTypeIterator_->second.at( i ).at( j )->updateParameterPartials( );
                }
            }
        }
    }

    //! Returns the number of parameter values.
    /*!
     *  Returns the number of parameter values (i.e. number of columns in propagated state transition and sensitivity matrix).
     *  If sensitivity matrix columns are omitted (see EstimatableParameterSet::setReduceSensitivityMatrixColumns), only the
     *  propagated columns are counted.
     *  \return Number of parameter values.
     */
    int getNumberOfParameterValues( )
    {
        return numberOfParameterValues_;
    }

    std::vector< std::pair< int, int > > getStatePartialAdditionIndices( )
    {
        return statePartialAdditionIndices_;
    }

    const std::map< propagators::IntegratedStateType, orbit_determination::StateDerivativePartialsMap >& getStateDerivativePartialList( )
            const
    {
        return stateDerivativePartialList_;
    }

    //! Function to retrieve the indices in the full sensitivity matrix of the propagated sensitivity matrix columns
    /*!
     * Function to retrieve the indices in the full sensitivity matrix of the propagated sensitivity matrix columns (all
     * columns if sensitivity matrix columns are not reduced).
     * \return Index in the full sensitivity matrix of each propagated sensitivity matrix column
     */
    std::vector< int > getReducedSensitivityMatrixColumns( )
    {
        return reducedSensitivityMatrixColumns_;
    }

    //! Function to check that the propagated sensitivity matrix columns are valid for the current propagation time interval
    /*!
     * Function to check that the propagated sensitivity matrix columns are valid for the current propagation time interval. If the
     * columns were selected using the propagation time interval at creation of this object, an error is thrown if the current
     * interval is not inside that interval (or is not known), since omitted columns could then be non-zero.
     * \param currentPropagationTimeInterval Minimum and maximum time of the upcoming propagation
     */
    void checkPropagationTimeInterval( const std::pair< double, double >& currentPropagationTimeInterval ) const
    {
        if( reduceSensitivityMatrixColumns_ && !std::isnan( propagationTimeInterval_.first ) &&
            !( currentPropagationTimeInterval.first >= propagationTimeInterval_.first &&
               currentPropagationTimeInterval.second <= propagationTimeInterval_.second ) )
        {
            throw std::runtime_error(
                    "Error when propagating variational equations with reduced sensitivity matrix columns, propagation "
                    "time interval [" +
                    std::to_string( currentPropagationTimeInterval.first ) + ", " +
                    std::to_string( currentPropagationTimeInterval.second ) + "] is not inside interval [" +
                    std::to_string( propagationTimeInterval_.first ) + ", " + std::to_string( propagationTimeInterval_.second ) +
                    "] used to select the columns when the variational equations solver was created." );
        }
    }

protected:
private:
    //! Function to retrieve the propagated sensitivity matrix columns of a parameter (if reduceSensitivityMatrixColumns_)
    /*!
     *  Function to retrieve the propagated sensitivity matrix columns of a parameter (if reduceSensitivityMatrixColumns_)
     *  \param parameterStartColumn Start column of the parameter in the full sensitivity matrix
     *  \param parameterSize Size of the parameter
     *  \param parameterColumns Entries of the parameter for which the sensitivity matrix column is propagated (returned by
     *  reference)
     *  \return Column of the first propagated parameter entry in the propagated sensitivity matrix
     */
    int getPropagatedParameterColumns( const int parameterStartColumn, const int parameterSize, std::vector< int >& parameterColumns )
    {
        std::vector< int >::const_iterator firstColumn = std::lower_bound(
                reducedSensitivityMatrixColumns_.cbegin( ), reducedSensitivityMatrixColumns_.cend( ), parameterStartColumn );
        parameterColumns.clear( );
        for( std::vector< int >::const_iterator columnIterator = firstColumn;
             columnIterator != reducedSensitivityMatrixColumns_.cend( ) && *columnIterator < parameterStartColumn + parameterSize;
             columnIterator++ )
        {
            parameterColumns.push_back( *columnIterator - parameterStartColumn );
        }
        return static_cast< int >( std::distance( reducedSensitivityMatrixColumns_.cbegin( ), firstColumn ) );
    }

    //! Function (called by constructor) to set up the statePartialList_ member from the state derivative partials
    /*!
     * Function (called by constructor) to set up the functions to evaluate the partial derivatives of the state derivatives
     * w.r.t. a current state (stored in the statePartialList_ member) from the state derivative partials.
     */
    void setStatePartialFunctionList( );

    //! Function to add parameter partial functions for single state derivative model, and set of parameter objects.
    /*!
     *  Function to add parameter partial functions for single state derivative model, and set of parameter objects.
     *  Partial derivative functions that are not-empty are added to the functionListOfBody input (returned by reference).
     *  A list of parameters of a single type (double or vector) are handled a single function call.
     *  \param parameterList Map of parameters for which partial functions are to checked and created. Map keys are
     *  start entry of parameter in total parameter vector.
     *  \param partialObject State derivative partial object from which partial functions are to be retrieved.
     *  \param functionListOfBody Multimap of partial derivative functions to which entries are to be added by this function.
     *  Map key is start index and size of given parameter in sensitivity matrix. Map value is partial function.
     *  \param totalParameterVectorIndicesToSubtract Number of entries by which to shift start index in sensitivity
     *  matrix from entry in parameter vector (used for multi-arc estimation).
     */
    template< typename CurrentParameterType >
    void addParameterPartialToList(
            const std::map< int, std::shared_ptr< estimatable_parameters::EstimatableParameter< CurrentParameterType > > >& parameterList,
            const std::shared_ptr< orbit_determination::StateDerivativePartial > partialObject,
            std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > >& functionListOfBody,
            const int totalParameterVectorIndicesToSubtract = 0 )
    {
        using namespace acceleration_partials;

        // Iterate over all parameters.
        for( typename std::map< int,
                                std::shared_ptr< estimatable_parameters::EstimatableParameter< CurrentParameterType > > >::const_iterator
                     parameterIterator = parameterList.begin( );
             parameterIterator != parameterList.end( );
             parameterIterator++ )
        {
            // Add current parameter to list of partials to be computed for current acceleration (if dependency exists)
            int functionToEvaluate = partialObject->setParameterPartialUpdateFunction( parameterIterator->second );

            // If function is non-nullptr, add to list
            if( functionToEvaluate != 0 )
            {
                // Make pair of indices for generating parameter partial matrix:
                // first is start column in matrix, second is number of entries (1 for double parameter)
                std::pair< int, int > indexPair =
                        std::make_pair( parameterIterator->first - totalParameterVectorIndicesToSubtract, functionToEvaluate );
                std::function< void( Eigen::Block< Eigen::MatrixXd > ) > partialFunction =
                        std::bind( static_cast< void ( orbit_determination::StateDerivativePartial::* )(
                                           const std::shared_ptr< estimatable_parameters::EstimatableParameter< CurrentParameterType > >,
                                           Eigen::Block< Eigen::MatrixXd > ) >(
                                           &orbit_determination::StateDerivativePartial::getCurrentParameterPartial ),
                                   partialObject,
                                   parameterIterator->second,
                                   std::placeholders::_1 );

                // If sensitivity matrix is reduced, only add the partial for the propagated entries of the current parameter
                if( reduceSensitivityMatrixColumns_ )
                {
                    std::vector< int > parameterColumns;
                    int propagatedStartColumn = getPropagatedParameterColumns(
                            indexPair.first - totalDynamicalStateSize_, functionToEvaluate, parameterColumns );
                    if( parameterColumns.size( ) == 0 )
                    {
                        continue;
                    }

                    indexPair = std::make_pair( totalDynamicalStateSize_ + propagatedStartColumn,
                                                static_cast< int >( parameterColumns.size( ) ) );
                    if( indexPair.second != functionToEvaluate )
                    {
                        if constexpr( std::is_same_v< CurrentParameterType, Eigen::VectorXd > )
                        {
                            partialFunction = std::bind( &orbit_determination::StateDerivativePartial::getCurrentParameterPartialColumns,
                                                         partialObject,
                                                         parameterIterator->second,
                                                         parameterColumns,
                                                         std::placeholders::_1 );
                        }
                        else
                        {
                            throw std::runtime_error( "Error, cannot propagate subset of sensitivity matrix columns of double parameter " +
                                                      parameterIterator->second->getParameterDescription( ) );
                        }
                    }
                }

                // Add to list.
                functionListOfBody.insert( std::pair< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > >(
                        indexPair, partialFunction ) );
            }
        }
    }

    //! This function creates the list of partial derivatives of the state w.r.t. parameter values.
    /*!
     *  This function creates the list of partial derivatives of the state w.r.t. parameter values.
     *  The function is called once by the constructor and the resulting functions are set as member variables.
     *  This prevents having to check whether an acceleration model depends on every parameter during every time step.
     *  \param parametersToEstimate Object containing all parameters that are to be estimated and their current settings and
     *  values.
     */
    template< typename ParameterType >
    void setParameterPartialFunctionList(
            const std::shared_ptr< estimatable_parameters::EstimatableParameterSet< ParameterType > > parametersToEstimate )
    {
        // Get double parameters.
        std::map< int, std::shared_ptr< estimatable_parameters::EstimatableParameter< double > > > doubleParametersToEstimate =
                parametersToEstimate->getDoubleParameters( );

        // Get vector parameters.
        std::map< int, std::shared_ptr< estimatable_parameters::EstimatableParameter< Eigen::VectorXd > > > vectorParametersToEstimate =
                parametersToEstimate->getVectorParameters( );

        int totalParameterVectorIndicesToSubtract = parametersToEstimate->getInitialDynamicalStateParameterSize( ) -
                estimatable_parameters::getSingleArcInitialDynamicalStateParameterSetSize( parametersToEstimate );

        for( std::map< propagators::IntegratedStateType, orbit_determination::StateDerivativePartialsMap >::iterator
                     stateDerivativeTypeIterator = stateDerivativePartialList_.begin( );
             stateDerivativeTypeIterator != stateDerivativePartialList_.end( );
             stateDerivativeTypeIterator++ )
        {
            // Initialize vector of lists to correct size.
            parameterPartialList_[ stateDerivativeTypeIterator->first ].resize( stateDerivativeTypeIterator->second.size( ) );

            // Iterate over all bodies of which initial position is being estimated.
            for( unsigned int i = 0; i < stateDerivativeTypeIterator->second.size( ); i++ )
            {
                // Initialize list of parameter partial functions for single body.
                std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > > functionListOfBody;

                // Iterate over all accelerations due to this body on current body.
                for( unsigned int j = 0; j < stateDerivativeTypeIterator->second.at( i ).size( ); j++ )
                {
                    addParameterPartialToList< double >( doubleParametersToEstimate,
                                                         stateDerivativeTypeIterator->second.at( i ).at( j ),
                                                         functionListOfBody,
                                                         totalParameterVectorIndicesToSubtract );
                    addParameterPartialToList< Eigen::VectorXd >( vectorParametersToEstimate,
                                                                  stateDerivativeTypeIterator->second.at( i ).at( j ),
                                                                  functionListOfBody,
                                                                  totalParameterVectorIndicesToSubtract );
                }

                // Add generated parameter partial list of current body.
                parameterPartialList_[ stateDerivativeTypeIterator->first ][ i ] = functionListOfBody;
            }
        }
    }

    //! Function called by constructor to handle estimation of hierarchical translational dynamics
    /*!
     *  Function called by constructor to handle estimation of hierarchical translational dynamics, i.e. where
     *  the state of body A is estimated w.r.t. body B, and body B is itself estimated w.r.t. to some third body (or inertial
     *  point) C.
     *  \param parametersToEstimate Total list of parameters to estimate.
     *  \param currentArcIndex Index of current arc (-1 if not multi-arc)
     */
    template< typename ParameterType >
    void setTranslationalStatePartialFrameScalingFunctions(
            const std::shared_ptr< estimatable_parameters::EstimatableParameterSet< ParameterType > > parametersToEstimate,
            const int currentArcIndex = -1,
            const std::map< std::string, int > arcIndicesPerBody = std::map< std::string, int >( ) )
    {
        std::vector< std::shared_ptr< estimatable_parameters::EstimatableParameter< Eigen::Matrix< ParameterType, Eigen::Dynamic, 1 > > > >
                initialDynamicalParameters = parametersToEstimate->getEstimatedInitialStateParameters( );

        std::vector< std::string > propagatedBodies;
        std::vector< std::string > centralBodies;

        // Retrieve propagated bodies and central bodies of estimation.
        for( unsigned int i = 0; i < initialDynamicalParameters.size( ); i++ )
        {
            if( initialDynamicalParameters.at( i )->getParameterName( ).first == estimatable_parameters::initial_body_state )
            {
                propagatedBodies.push_back( initialDynamicalParameters.at( i )->getParameterName( ).second.first );
                centralBodies.push_back(
                        std::dynamic_pointer_cast< estimatable_parameters::InitialTranslationalStateParameter< ParameterType > >(
                                initialDynamicalParameters.at( i ) )
                                ->getCentralBody( ) );
            }
            else if( initialDynamicalParameters.at( i )->getParameterName( ).first == estimatable_parameters::arc_wise_initial_body_state )
            {
                if( currentArcIndex < 0 )
                {
                    throw std::runtime_error(
                            "Error in setTranslationalStatePartialFrameScalingFunctions, could not find current arc index " );
                }
                propagatedBodies.push_back( initialDynamicalParameters.at( i )->getParameterName( ).second.first );

                if( arcIndicesPerBody.size( ) != 0 )
                {
                    int currentIndexPerBody = arcIndicesPerBody.at( initialDynamicalParameters.at( i )->getParameterName( ).second.first );
                    centralBodies.push_back(
                            std::dynamic_pointer_cast< estimatable_parameters::ArcWiseInitialTranslationalStateParameter< ParameterType > >(
                                    initialDynamicalParameters.at( i ) )
                                    ->getCentralBodies( )
                                    .at( 0 /*currentIndexPerBody*/ ) );
                }
                else
                {
                    centralBodies.push_back(
                            std::dynamic_pointer_cast< estimatable_parameters::ArcWiseInitialTranslationalStateParameter< ParameterType > >(
                                    initialDynamicalParameters.at( i ) )
                                    ->getCentralBodies( )
                                    .at( 0 /*currentArcIndex*/ ) );
                }
            }
        }

        // Central bodies with an ephemeris w.r.t. an estimated body are replaced by this estimated body
        for( unsigned int i = 0; i < centralBodies.size( ); i++ )
        {
            if( ephemerisDependentBodies_.count( centralBodies.at( i ) ) > 0 )
            {
                centralBodies[ i ] = ephemerisDependentBodies_.at( centralBodies.at( i ) );
            }
        }

        if( propagatedBodies.size( ) > 0 )
        {
            // Get order in which ephemerides were to be updated.
            std::vector< std::string > updateOrder = determineEphemerisUpdateorder( propagatedBodies, centralBodies, centralBodies );

            // Iterate over central bodies and propagated bodies and check for dependencies
            for( int i = updateOrder.size( ) - 1; i >= 0; i-- )
            {
                int currentBodyIndex = std::distance(
                        propagatedBodies.begin( ), std::find( propagatedBodies.begin( ), propagatedBodies.end( ), updateOrder.at( i ) ) );
                for( unsigned int j = 0; j < propagatedBodies.size( ); j++ )
                {
                    if( centralBodies.at( currentBodyIndex ) == propagatedBodies.at( j ) )
                    {
                        statePartialAdditionIndices_.push_back( std::make_pair(
                                stateTypeStartIndices_[ propagators::translational_state ] +
                                        currentBodyIndex * propagators::getSingleIntegrationSize( propagators::translational_state ),
                                stateTypeStartIndices_[ propagators::translational_state ] +
                                        j * propagators::getSingleIntegrationSize( propagators::translational_state ) ) );
                    }
                }
            }
        }
    }

    //! Function to set the bodies with an ephemeris defined w.r.t. a body with an estimated translational state
    /*!
     *  Function to set the bodies with an ephemeris defined (directly or indirectly) w.r.t. a body with an estimated translational
     *  state (ephemerisDependentBodies_ member). Bodies with an estimated translational state themselves are not included.
     *  \param ephemerisOrigins Ephemeris origin (value) of each body with an ephemeris (key).
     */
    void setEphemerisDependentBodies( const std::map< std::string, std::string >& ephemerisOrigins );

    //! Function that sets the pre-multipliers for angular acceleration partial derivatives
    /*!
     *  Function that sets the pre-multipliers for angular acceleration partial derivatives
     *  \param parametersToEstimate Total list of parameters to estimate.
     */
    template< typename ParameterType >
    void setRotationalStatePartialScalingFunctions(
            const std::shared_ptr< estimatable_parameters::EstimatableParameterSet< ParameterType > > parametersToEstimate )
    {
        std::vector< std::shared_ptr< estimatable_parameters::EstimatableParameter< Eigen::Matrix< ParameterType, Eigen::Dynamic, 1 > > > >
                initialDynamicalParameters = parametersToEstimate->getEstimatedInitialStateParameters( );

        int rotationalBodyCounter = 0;
        for( unsigned int i = 0; i < initialDynamicalParameters.size( ); i++ )
        {
            if( initialDynamicalParameters.at( i )->getParameterName( ).first == estimatable_parameters::initial_rotational_body_state )
            {
                inertiaTensorsForMultiplication_.push_back( std::make_pair(
                        stateTypeStartIndices_[ propagators::rotational_state ] + rotationalBodyCounter * 7 + 4,
                        std::dynamic_pointer_cast< estimatable_parameters::InitialRotationalStateParameter< ParameterType > >(
                                initialDynamicalParameters.at( i ) )
                                ->getBodyInertiaTensorFunction( ) ) );
                rotationalBodyCounter++;
            }
        }
    }

    //! Map with list of StateDerivativePartialsMaps, with state type as key.
    /*!
     *  List partials of state derivative models from which the variational equations
     *  are set up. The key is the type of dynamics for which partials are taken, the values are StateDerivativePartialsMap
     *  (see StateDerivativePartialsMap definition for details)
     */
    std::map< propagators::IntegratedStateType, orbit_determination::StateDerivativePartialsMap > stateDerivativePartialList_;

    //! Map of start entry in sensitivity matrix of each type of estimated dynamics.
    std::map< IntegratedStateType, int > stateTypeStartIndices_;

    //! List of all functions returning current partial derivative w.r.t. a current dynamical state
    /*!
     *  List of all functions returning current partial derivative w.r.t. a current dynamical state (map key). The
     *  vector entries correspond to the entries in the outer vector of StateDerivativePartialsMaps in
     *  stateDerivativePartialList_. The multimaps inside the vector provide the functions (as values) adding the
     *  partials to a given matrix block and the start column and number of columns in matrix partial (as keys).
     */
    std::map< IntegratedStateType,
              std::vector< std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > > > >
            statePartialList_;

    //! Pre-defined iterator for efficiency.
    std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > >::iterator statePartialIterator_;

    //! Vector of pair providing indices of column blocks of variational equations to add to other column blocks
    /*!
     * Vector of pair providing indices of column blocks of variational equations to add to other column blocks,
     * which is needed by the hierarchical estimation fo dynamics. The second pair entry is the start of the column
     * block (of size 3) to where it should be copied. The first entry denotes from where it should be copied.
     * \sa setTranslationalStatePartialFrameScalingFunctions
     */
    std::vector< std::pair< int, int > > statePartialAdditionIndices_;

    //! Bodies (key) that are not estimated, but have an ephemeris defined (directly or indirectly) w.r.t. a body with an
    //! estimated translational state (value)
    std::map< std::string, std::string > ephemerisDependentBodies_;

    //! Functions returning inertia tensors of bodies, to be used for rotational variational equations
    std::vector< std::pair< int, std::function< Eigen::Matrix3d( ) > > > inertiaTensorsForMultiplication_;

    //! List of all functions returning current partial derivative w.r.t. a parameter
    /*!
     *  List of all functions returning current partial derivative w.r.t. a parameter.
     *  Map key denotes associated dynamics type w.r.t which partial is taken. The
     *  vector entries correspond to the entries in the outer vector of StateDerivativePartialsMaps in
     *  stateDerivativePartialList_. The multimaps inside the vector provide the functions (as values) adding the
     *  partials to a given matrix block and the start column and number of columns in matrix partial (as keys).
     */
    std::map< IntegratedStateType,
              std::vector< std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > > > >
            parameterPartialList_;

    //! Pre-declared iterator over all parameter partial functions.
    std::multimap< std::pair< int, int >, std::function< void( Eigen::Block< Eigen::MatrixXd > ) > >::iterator functionIterator;

    //! Pre-declared iterator over all state types
    std::map< propagators::IntegratedStateType, orbit_determination::StateDerivativePartialsMap >::iterator stateDerivativeTypeIterator_;

    //! List of identifiers for points/bodies for which initial dynamical state is to be estimated.
    std::map< propagators::IntegratedStateType, std::vector< std::pair< std::string, std::string > > > dynamicalStatesToEstimate_;

    //! Number of parameter values in estimation (i.e. number of columns in sensitivity matrix)
    int numberOfParameterValues_;

    //! Total size of (single-arc) state vector of dynamics that is to be estimated.
    int totalDynamicalStateSize_;

    //! Boolean denoting whether sensitivity matrix columns that are zero in the propagation arc are omitted
    bool reduceSensitivityMatrixColumns_;

    //! Minimum and maximum time of the propagation at creation of this object (NaN if not known)
    std::pair< double, double > propagationTimeInterval_;

    //! Index in the full sensitivity matrix of each propagated sensitivity matrix column
    std::vector< int > reducedSensitivityMatrixColumns_;

    //! Total matrix of partial derivatives of state derivatives w.r.t. current states.
    Eigen::MatrixXd variationalMatrix_;

    //! Total matrix of partial derivatives of state derivatives w.r.t. parameter vectors.
    Eigen::MatrixXd variationalParameterMatrix_;

    //! Current states, in conventional representation (e.g. transformed from specific propagator) sorted per state type.
    std::unordered_map< IntegratedStateType, Eigen::VectorXd > currentStatesPerTypeInConventionalRepresentation_;
};

}  // namespace propagators

}  // namespace tudat

#endif  // TUDAT_VARIATIONALEQUATIONS_H
