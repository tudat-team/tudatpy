/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_SIMULATEOBSERVATIONS_H
#define TUDAT_SIMULATEOBSERVATIONS_H

#include <memory>

#include <deque>
#include <functional>
#include <cmath>

#include "tudat/astro/observation_models/observationSimulator.h"
#include "tudat/simulation/estimation_setup/observationCollection.h"
#include "tudat/simulation/estimation_setup/observationDataset.h"
#include "tudat/basics/utilities.h"
#include "tudat/math/basic/linearAlgebra.h"
#include "tudat/math/statistics/randomVariableGenerator.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/estimation_setup/createObservationModelSettings.h"
#include "tudat/simulation/estimation_setup/createObservationViability.h"
#include "tudat/simulation/estimation_setup/observationOutputSettings.h"
#include "tudat/simulation/estimation_setup/observationOutput.h"
#include "tudat/simulation/estimation_setup/observationSimulationSettings.h"
#include "tudat/simulation/estimation_setup/wrapObservationResiduals.h"

namespace tudat
{

namespace simulation_setup
{

template< int ObservationSize = 1, typename ObservationScalarType = double, typename TimeType = double >
void addNoiseAndDependentVariableToObservation(
        Eigen::Matrix< ObservationScalarType, ObservationSize, 1 >& calculatedObservation,
        const TimeType& observationTime,
        Eigen::VectorXd& dependentVariables,
        const std::vector< Eigen::Vector6d >& vectorOfStates,
        const std::vector< double >& vectorOfTimes,
        const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings,
        const observation_models::ObservableType observableType,
        const std::function< Eigen::VectorXd( const double ) > noiseFunction = nullptr,
        const std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator = nullptr,
        const bool scaleAngularPositionNoise = false )
{
    if( dependentVariableCalculator != nullptr )
    {
        dependentVariables = dependentVariableCalculator->calculateDependentVariables(
                vectorOfTimes, vectorOfStates, calculatedObservation.template cast< double >( ), ancillarySettings );
    }

    // Add noise if needed.
    if( noiseFunction != nullptr )
    {
        if( scaleAngularPositionNoise && ( observableType != observation_models::angular_position || ObservationSize != 2 ) )
        {
            throw std::runtime_error( "Error, declination scaling of noise is only supported for angular position observations." );
        }
        Eigen::VectorXd noiseToAdd = noiseFunction( observationTime );
        if( noiseToAdd.rows( ) != ObservationSize )
        {
            throw std::runtime_error(
                    "Error wen simulating observation noise, size of noise (" + std::to_string( noiseToAdd.rows( ) ) +
                    ") and size of observable (" + std::to_string( ObservationSize ) +
                    ") are not compatible for observable type: " + observation_models::getObservableName( observableType ) );
        }
        else
        {
            if( scaleAngularPositionNoise )
            {
                noiseToAdd( 0 ) /= std::cos( static_cast< double >( calculatedObservation( 1 ) ) );
            }
            calculatedObservation += noiseToAdd.template cast< ObservationScalarType >( );
        }
    }
}

//! Function to simulate an observable, checking whether it is viable according to settings passed to this function
/*!
 *  Function to simulate an observable, checking whether it is viable according to settings passed to this function
 *  (if viability calculators are passed to this function).
 *  \param observationTime Time at which observable is to be computed
 *  \param observationModel Model used to compute observable
 *  \param referenceLinkEnd Model Reference link end for observable
 *  \param linkViabilityCalculators List of observation viability calculators, which are used to reject simulated
 *  observation if they dont fulfill a given (set of) conditions, e.g. minimum elevation angle (default none).
 *  \return Observation at given time.
 */
template< int ObservationSize = 1, typename ObservationScalarType = double, typename TimeType = double >
std::tuple< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >, bool, Eigen::VectorXd > simulateObservationWithCheck(
        const TimeType& observationTime,
        const std::shared_ptr< observation_models::ObservationModel< ObservationSize, ObservationScalarType, TimeType > > observationModel,
        const observation_models::LinkEndType referenceLinkEnd,
        const std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > linkViabilityCalculators =
                std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > >( ),
        const std::function< Eigen::VectorXd( const double ) > noiseFunction = nullptr,
        const std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator = nullptr,
        const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
        const bool scaleAngularPositionNoise = false )
{
    if( scaleAngularPositionNoise && noiseFunction != nullptr && observationModel->getResidualWrappingSettings( ).normalizeRightAscension )
    {
        throw std::runtime_error( "Error, declination scaling of noise cannot be used with normalized angular position observations." );
    }

    // Simulate observable, and retrieve link end times and states
    std::vector< Eigen::Vector6d > vectorOfStates;
    std::vector< double > vectorOfTimes;
    Eigen::Matrix< ObservationScalarType, ObservationSize, 1 > calculatedObservation = observationModel->computeObservationsWithLinkEndData(
            observationTime, referenceLinkEnd, vectorOfTimes, vectorOfStates, ancillarySettings );
    Eigen::VectorXd dependentVariables = Eigen::VectorXd::Zero( 0 );

    // Check if observation is feasible
    bool observationFeasible = isObservationViable(
            vectorOfStates, vectorOfTimes, linkViabilityCalculators, calculatedObservation.template cast< double >( ) );

    if( observationFeasible )
    {
        addNoiseAndDependentVariableToObservation< ObservationSize, ObservationScalarType, TimeType >(
                calculatedObservation,
                observationTime,
                dependentVariables,
                vectorOfStates,
                vectorOfTimes,
                ancillarySettings,
                observationModel->getObservableType( ),
                noiseFunction,
                dependentVariableCalculator,
                scaleAngularPositionNoise );
    }

    // Return simulated observable and viability
    return std::make_tuple( calculatedObservation, observationFeasible, dependentVariables );
}

//! Function to simulate observables, checking whether they are viable according to settings passed to this function
/*!
 *  Function to simulate observables, checking whether they are viable according to settings passed to this function
 *  (if viability calculators are passed to this function).
 *  \param observationTimes Times at which observables are to be computed
 *  \param observationModel Model used to compute observables
 *  \param referenceLinkEnd Model Reference link end for observables
 *  \param linkViabilityCalculators List of observation viability calculators, which are used to reject simulated
 *  observation if they dont fulfill a given (set of) conditions, e.g. minimum elevation angle (default none).
 *  \return Observations at given time (concatenated in an Eigen vector) and associated times.
 */
template< int ObservationSize = 1, typename ObservationScalarType = double, typename TimeType = double >
std::tuple< std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >,
            std::vector< TimeType >,
            std::vector< Eigen::VectorXd > >
simulateObservationsWithCheck(
        const std::vector< TimeType >& observationTimes,
        const std::shared_ptr< observation_models::ObservationModel< ObservationSize, ObservationScalarType, TimeType > > observationModel,
        const observation_models::LinkEndType referenceLinkEnd,
        const std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > linkViabilityCalculators =
                std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > >( ),
        const std::function< Eigen::VectorXd( const double ) > noiseFunction = nullptr,
        const std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator = nullptr,
        const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
        const bool scaleAngularPositionNoise = false )
{
    std::multimap< TimeType, std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >, Eigen::VectorXd > > observations;
    std::tuple< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >, bool, Eigen::VectorXd > simulatedObservation;

    for( unsigned int i = 0; i < observationTimes.size( ); i++ )
    {
        simulatedObservation =
                simulateObservationWithCheck< ObservationSize, ObservationScalarType, TimeType >( observationTimes.at( i ),
                                                                                                  observationModel,
                                                                                                  referenceLinkEnd,
                                                                                                  linkViabilityCalculators,
                                                                                                  noiseFunction,
                                                                                                  dependentVariableCalculator,
                                                                                                  ancillarySettings,
                                                                                                  scaleAngularPositionNoise );

        // Check if receiving station can view transmitting station.
        if( std::get< 1 >( simulatedObservation ) )
        {
            // If viable, add observable, time and dependent variables to (time-sorted) simulated data.
            observations.insert(
                    std::make_pair( observationTimes[ i ],
                                    std::make_pair( std::get< 0 >( simulatedObservation ), std::get< 2 >( simulatedObservation ) ) ) );
        }
    }

    // Return simulated observations, times and dependent variables, all sorted by time.
    std::tuple< std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >,
                std::vector< TimeType >,
                std::vector< Eigen::VectorXd > >
            simulatedObservations;
    for( const auto& observation : observations )
    {
        std::get< 0 >( simulatedObservations ).push_back( observation.second.first );
        std::get< 1 >( simulatedObservations ).push_back( observation.first );
        std::get< 2 >( simulatedObservations ).push_back( observation.second.second );
    }
    return simulatedObservations;
}

//! Function to simulate observables, checking whether they are viable according to settings passed to this function
/*!
 *  Function to simulate observables, checking whether they are viable according to settings passed to this function
 *  (if viability calculators are passed to this function).
 *  \param observationTimes Times at which observables are to be computed
 *  \param observationModel Model used to compute observables
 *  \param referenceLinkEnd Model Reference link end for observables
 *  \param linkViabilityCalculators List of observation viability calculators, which are used to reject simulated
 *  observation if they dont fulfill a given (set of) conditions, e.g. minimum elevation angle (default none).
 *  \return Observations at given times (concatenated in an Eigen vector), with associated times and reference link end.
 */
template< int ObservationSize = 1, typename ObservationScalarType = double, typename TimeType = double >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > >
simulateObservationsWithCheckAndLinkEndIdOutput(
        const std::vector< TimeType >& observationTimes,
        const std::shared_ptr< observation_models::ObservationModel< ObservationSize, ObservationScalarType, TimeType > > observationModel,
        const observation_models::LinkEndType referenceLinkEnd,
        const std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > linkViabilityCalculators =
                std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > >( ),
        const std::function< Eigen::VectorXd( const double ) > noiseFunction = nullptr,
        const std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator = nullptr,
        const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
        const bool scaleAngularPositionNoise = false )
{
    std::tuple< std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >,
                std::vector< TimeType >,
                std::vector< Eigen::VectorXd > >
            simulatedObservations =
                    simulateObservationsWithCheck< ObservationSize, ObservationScalarType, TimeType >( observationTimes,
                                                                                                       observationModel,
                                                                                                       referenceLinkEnd,
                                                                                                       linkViabilityCalculators,
                                                                                                       noiseFunction,
                                                                                                       dependentVariableCalculator,
                                                                                                       ancillarySettings,
                                                                                                       scaleAngularPositionNoise );
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset =
            std::make_shared< observation_models::ObservationDataset< ObservationScalarType, TimeType > >( );
    observationDataset->addObservationSet(
            observationModel->getObservableType( ),
            observationModel->getLinkEnds( ),
            std::get< 0 >( simulatedObservations ),
            std::get< 1 >( simulatedObservations ),
            referenceLinkEnd,
            std::get< 2 >( simulatedObservations ),
            ( dependentVariableCalculator == nullptr ) ? nullptr : dependentVariableCalculator->getDependentVariableBookkeeping( ),
            ancillarySettings,
            std::vector< Eigen::Matrix< double, Eigen::Dynamic, 1 > >( ),
            std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >( ),
            true );
    return observationDataset;
}

template< typename ObservationScalarType = double, typename TimeType = double, int ObservationSize = 1 >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > simulatePerArcSingleObservationSet(
        const std::shared_ptr< PerArcObservationSimulationSettings< TimeType > > observationsToSimulate,
        const std::shared_ptr< observation_models::ObservationModel< ObservationSize, ObservationScalarType, TimeType > > observationModel,
        const SystemOfBodies& bodies )
{
    using namespace observation_models;

    if( observationsToSimulate->getScaleAngularPositionNoise( ) && observationsToSimulate->getObservationNoiseFunction( ) != nullptr &&
        observationModel->getResidualWrappingSettings( ).normalizeRightAscension )
    {
        throw std::runtime_error( "Error, declination scaling of noise cannot be used with normalized angular position observations." );
    }

    // Create viability settings for arc-defining constraint
    std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > arcDefiningViabilityCalculators =
            observation_models::createObservationViabilityCalculators( bodies,
                                                                       observationsToSimulate->getLinkEnds( ).linkEnds_,
                                                                       observationsToSimulate->getObservableType( ),
                                                                       { observationsToSimulate->arcDefiningConstraint_ } );

    std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator =
            std::make_shared< ObservationDependentVariableCalculator >(
                    observationsToSimulate->getObservationDependentVariableBookkeeping( ),
                    bodies,
                    observationModel != nullptr
                            ? observationModel->getLegLightTimeCalculators( )
                            : std::map< std::pair< observation_models::LinkEndType, observation_models::LinkEndType >,
                                        std::vector< std::shared_ptr< observation_models::LightTimeCalculatorBase > > >( ) );

    // Define list of arc data
    typedef std::tuple< Eigen::Matrix< ObservationScalarType, ObservationSize, 1 >, std::vector< Eigen::Vector6d >, std::vector< double > >
            SingleObservationData;
    typedef std::map< TimeType, SingleObservationData > SingleArcObservationData;
    std::vector< SingleArcObservationData > simulatedObservations;

    // Declare per-observable variables
    Eigen::Matrix< ObservationScalarType, ObservationSize, 1 > currentObservation;
    std::vector< Eigen::Vector6d > vectorOfStates;
    std::vector< double > vectorOfTimes;
    bool observationFeasible;

    // Declare list of arc observations
    SingleArcObservationData currentObservationArc;

    // Initialize observation simulation
    LinkEndType referenceLinkEnd = observationsToSimulate->getReferenceLinkEndType( );
    TimeType currentObservationTime = observationsToSimulate->startTime_;
    std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings =
            observationsToSimulate->getAncillarySettings( );

    while( currentObservationTime < observationsToSimulate->endTime_ )
    {
        bool addTimeInterval = true;

        // Simulate observation
        currentObservation = observationModel->computeObservationsWithLinkEndData(
                currentObservationTime, referenceLinkEnd, vectorOfTimes, vectorOfStates, ancillarySettings );

        // If observation is feasible, add to arc. If not, check if current arc is to be terminated.
        observationFeasible = isObservationViable(
                vectorOfStates, vectorOfTimes, arcDefiningViabilityCalculators, currentObservation.template cast< double >( ) );
        if( observationFeasible )
        {
            bool isMaximumArcDurationExceeded = false;
            if( currentObservationArc.size( ) > 0 )
            {
                TimeType arcInitialTime = currentObservationArc.begin( )->first;
                if( ( ( currentObservationTime - arcInitialTime ) > observationsToSimulate->maximumArcDuration_ ) &&
                    ( observationsToSimulate->maximumArcDuration_ == observationsToSimulate->maximumArcDuration_ ) )
                {
                    isMaximumArcDurationExceeded = true;
                }
            }

            if( !isMaximumArcDurationExceeded )
            {
                currentObservationArc[ currentObservationTime ] = std::make_tuple( currentObservation, vectorOfStates, vectorOfTimes );
                if( observationsToSimulate->minimumTimeBetweenArcs_ == observationsToSimulate->minimumTimeBetweenArcs_ )
                {
                    currentObservationTime += observationsToSimulate->minimumTimeBetweenArcs_;
                    addTimeInterval = false;
                }
            }
        }
        else if( currentObservationArc.size( ) > 0 )
        {
            TimeType arcInitialTime = currentObservationArc.begin( )->first;
            TimeType arcFinalTime = currentObservationArc.rbegin( )->first;

            if( ( arcFinalTime - arcInitialTime ) > observationsToSimulate->minimumArcDuration_ ||
                !( observationsToSimulate->minimumArcDuration_ == observationsToSimulate->minimumArcDuration_ ) )
            {
                simulatedObservations.push_back( currentObservationArc );
            }

            currentObservationArc.clear( );
        }

        if( addTimeInterval )
        {
            currentObservationTime += observationsToSimulate->intervalBetweenObservations_;
        }
    }

    std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > additionalViabilityCalculators =
            observation_models::createObservationViabilityCalculators( bodies,
                                                                       observationsToSimulate->getLinkEnds( ).linkEnds_,
                                                                       observationsToSimulate->getObservableType( ),
                                                                       observationsToSimulate->additionalViabilitySettingsList_ );

    std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > observations;
    std::vector< TimeType > observationTimes;
    std::vector< Eigen::VectorXd > observationsDependentVariables;

    Eigen::VectorXd currentDependentVariable;
    for( unsigned int i = 0; i < simulatedObservations.size( ); i++ )
    {
        for( auto it : simulatedObservations.at( i ) )
        {
            SingleObservationData singleObservation = it.second;
            currentObservation = std::get< 0 >( singleObservation );
            vectorOfStates = std::get< 1 >( singleObservation );
            vectorOfTimes = std::get< 2 >( singleObservation );
            currentDependentVariable = Eigen::VectorXd::Zero( 0 );

            observationFeasible = isObservationViable(
                    vectorOfStates, vectorOfTimes, additionalViabilityCalculators, currentObservation.template cast< double >( ) );
            if( observationFeasible )
            {
                addNoiseAndDependentVariableToObservation< ObservationSize, ObservationScalarType, TimeType >(
                        currentObservation,
                        it.first,
                        currentDependentVariable,
                        vectorOfStates,
                        vectorOfTimes,
                        ancillarySettings,
                        observationModel->getObservableType( ),
                        observationsToSimulate->getObservationNoiseFunction( ),
                        dependentVariableCalculator,
                        observationsToSimulate->getScaleAngularPositionNoise( ) );
                observations.push_back( currentObservation );
                observationTimes.push_back( it.first );
                observationsDependentVariables.push_back( currentDependentVariable );
            }
        }
    }

    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset =
            std::make_shared< observation_models::ObservationDataset< ObservationScalarType, TimeType > >( );
    observationDataset->addObservationSet( observationModel->getObservableType( ),
                                           observationModel->getLinkEnds( ),
                                           observations,
                                           observationTimes,
                                           referenceLinkEnd,
                                           observationsDependentVariables,
                                           observationsToSimulate->getObservationDependentVariableBookkeeping( ),
                                           ancillarySettings,
                                           std::vector< Eigen::Matrix< double, Eigen::Dynamic, 1 > >( ),
                                           std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >( ),
                                           true );
    return observationDataset;
}

//! Function to compute observations at times defined by settings object using a given observation model
/*!
 *  Function to compute observations at times defined by settings object using a given observation model
 *  \param observationsToSimulate Object that computes/defines settings for observation times/reference link end
 *  \param observationModel Observation model that is to be used to compute observations
 *  \param currentObservationViabilityCalculators List of observation viability calculators, which are used to reject simulated
 *  observation if they dont fulfill a given (set of) conditions, e.g. minimum elevation angle (default none).
 *  \return Pair of observable values and observation time (with associated reference link end)
 */
template< typename ObservationScalarType = double, typename TimeType = double, int ObservationSize = 1 >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > simulateSingleObservationSet(
        const std::shared_ptr< ObservationSimulationSettings< TimeType > > observationsToSimulate,
        const std::shared_ptr< observation_models::ObservationModel< ObservationSize, ObservationScalarType, TimeType > > observationModel,
        const SystemOfBodies& bodies )
{
    // Delcare return type.
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > simulatedObservations;
    //! Function to create an list of obervation viability conditions for a single set of link ends

    std::function< Eigen::VectorXd( const double ) > noiseFunction = observationsToSimulate->getObservationNoiseFunction( );

    // Simulate observations from tabulated times.
    if( std::dynamic_pointer_cast< TabulatedObservationSimulationSettings< TimeType > >( observationsToSimulate ) != nullptr )
    {
        std::shared_ptr< TabulatedObservationSimulationSettings< TimeType > > tabulatedObservationSettings =
                std::dynamic_pointer_cast< TabulatedObservationSimulationSettings< TimeType > >( observationsToSimulate );

        std::vector< std::shared_ptr< observation_models::ObservationViabilityCalculator > > currentObservationViabilityCalculators =
                observation_models::createObservationViabilityCalculators( bodies,
                                                                           observationsToSimulate->getLinkEnds( ).linkEnds_,
                                                                           observationsToSimulate->getObservableType( ),
                                                                           observationsToSimulate->getViabilitySettingsList( ) );

        std::shared_ptr< ObservationDependentVariableCalculator > dependentVariableCalculator =
                std::make_shared< ObservationDependentVariableCalculator >(
                        tabulatedObservationSettings->getObservationDependentVariableBookkeeping( ),
                        bodies,
                        observationModel != nullptr
                                ? observationModel->getLegLightTimeCalculators( )
                                : std::map< std::pair< observation_models::LinkEndType, observation_models::LinkEndType >,
                                            std::vector< std::shared_ptr< observation_models::LightTimeCalculatorBase > > >( ) );

        // Simulate observations at requested pre-defined time.
        simulatedObservations = simulateObservationsWithCheckAndLinkEndIdOutput< ObservationSize, ObservationScalarType, TimeType >(
                tabulatedObservationSettings->simulationTimes_,
                observationModel,
                observationsToSimulate->getReferenceLinkEndType( ),
                currentObservationViabilityCalculators,
                noiseFunction,
                dependentVariableCalculator,
                tabulatedObservationSettings->getAncillarySettings( ),
                tabulatedObservationSettings->getScaleAngularPositionNoise( ) );
    }
    else if( std::dynamic_pointer_cast< PerArcObservationSimulationSettings< TimeType > >( observationsToSimulate ) != nullptr )
    {
        std::shared_ptr< PerArcObservationSimulationSettings< TimeType > > perArcObservationSettings =
                std::dynamic_pointer_cast< PerArcObservationSimulationSettings< TimeType > >( observationsToSimulate );

        simulatedObservations = simulatePerArcSingleObservationSet( perArcObservationSettings, observationModel, bodies );
    }

    return simulatedObservations;
}

//! Function to simulate observations for single observable and single set of link ends.
/*!
 *  Function to simulate observations for single observable and single set of link ends. From the observation time settings and
 *  the observation simulator, the required observations are simulated and returned.
 *  \param observationsToSimulate Object that computes/defines settings for observation times/reference link end
 *  \param observationSimulator Observation simulator for observable for which observations are to be calculated.
 *  \param linkEnds Link end set for which observations are to be calculated.
 *  \return Pair of first: vector of observations; second: vector of times at which observations are taken
 *  (reference to link end defined in observationsToSimulate).
 */
template< typename ObservationScalarType = double, typename TimeType = double, int ObservationSize = 1 >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > simulateSingleObservationSet(
        const std::shared_ptr< ObservationSimulationSettings< TimeType > > observationsToSimulate,
        const std::shared_ptr< observation_models::ObservationSimulator< ObservationSize, ObservationScalarType, TimeType > >
                observationSimulator,
        const SystemOfBodies& bodies )
{
    if( observationSimulator == nullptr )
    {
        throw std::runtime_error( "Error when simulating single observation set, Observation simulator is nullptr" );
    }

    return simulateSingleObservationSet< ObservationScalarType, TimeType, ObservationSize >(
            observationsToSimulate, observationSimulator->getObservationModel( observationsToSimulate->getLinkEnds( ).linkEnds_ ), bodies );
}

//! Function to simulate observations from set of observables and link and sets
/*!
 *  Function to simulate observations from set of observables, link ends and observation time settings
 *  Iterates over all observables and link ends and simulates observations.
 *  \param observationsToSimulate List of observation time settings per link end set per observable type.
 *  \param observationSimulators List of Observation simulators per link end set per observable type.
 *  \param viabilityCalculatorList List (per observable type and per link ends) of observation viability calculators, which
 *  are used to reject simulated observation if they dont fulfill a given (set of) conditions, e.g. minimum elevation angle
 *  (default none).
 *  \return Simulated observatoon values and associated times for requested observable types and link end sets.
 */
template< typename ObservationScalarType = double, typename TimeType = double >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > simulateObservationDataset(
        const std::vector< std::shared_ptr< ObservationSimulationSettings< TimeType > > >& observationsToSimulate,
        const std::vector< std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > > >&
                observationSimulators,
        const SystemOfBodies bodies )
{
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset =
            std::make_shared< observation_models::ObservationDataset< ObservationScalarType, TimeType > >( );

    // Iterate over all observables.
    for( unsigned int i = 0; i < observationsToSimulate.size( ); i++ )
    {
        observation_models::ObservableType observableType = observationsToSimulate.at( i )->getObservableType( );
        observation_models::LinkEnds linkEnds = observationsToSimulate.at( i )->getLinkEnds( ).linkEnds_;

        // Empty tabulated groups carry metadata only. Keep their set positions
        // without requiring a model, bodies or dependent-variable evaluation.
        const auto tabulatedSettings =
                std::dynamic_pointer_cast< TabulatedObservationSimulationSettings< TimeType > >( observationsToSimulate.at( i ) );
        if( tabulatedSettings && tabulatedSettings->simulationTimes_.empty( ) )
        {
            observationDataset->addObservationSet( observableType,
                                                   tabulatedSettings->getLinkEnds( ),
                                                   {},
                                                   {},
                                                   tabulatedSettings->getReferenceLinkEndType( ),
                                                   {},
                                                   tabulatedSettings->getObservationDependentVariableBookkeeping( ),
                                                   tabulatedSettings->getAncillarySettings( ) );
            continue;
        }

        int observationSize = observation_models::getObservableSize( observableType );

        switch( observationSize )
        {
            case 1: {
                std::shared_ptr< observation_models::ObservationSimulator< 1, ObservationScalarType, TimeType > >
                        derivedObservationSimulator =
                                observation_models::getObservationSimulatorOfType< 1 >( observationSimulators, observableType );

                if( derivedObservationSimulator == nullptr )
                {
                    throw std::runtime_error( "Error when simulating observation: dynamic cast to size 1 is nullptr" );
                }

                // Simulate observations for current observable and link ends set.
                observationDataset->addObservationSetFromDataset(
                        *simulateSingleObservationSet< ObservationScalarType, TimeType, 1 >(
                                observationsToSimulate.at( i ), derivedObservationSimulator, bodies ),
                        0 );
                break;
            }
            case 2: {
                std::shared_ptr< observation_models::ObservationSimulator< 2, ObservationScalarType, TimeType > >
                        derivedObservationSimulator =
                                observation_models::getObservationSimulatorOfType< 2 >( observationSimulators, observableType );

                if( derivedObservationSimulator == nullptr )
                {
                    throw std::runtime_error( "Error when simulating observation: dynamic cast to size 2 is nullptr" );
                }

                // Simulate observations for current observable and link ends set.
                observationDataset->addObservationSetFromDataset(
                        *simulateSingleObservationSet< ObservationScalarType, TimeType, 2 >(
                                observationsToSimulate.at( i ), derivedObservationSimulator, bodies ),
                        0 );
                break;
            }
            case 3: {
                std::shared_ptr< observation_models::ObservationSimulator< 3, ObservationScalarType, TimeType > >
                        derivedObservationSimulator =
                                observation_models::getObservationSimulatorOfType< 3 >( observationSimulators, observableType );

                if( derivedObservationSimulator == nullptr )
                {
                    throw std::runtime_error( "Error when simulating observation: dynamic cast to size 3 is nullptr" );
                }

                // Simulate observations for current observable and link ends set.
                observationDataset->addObservationSetFromDataset(
                        *simulateSingleObservationSet< ObservationScalarType, TimeType, 3 >(
                                observationsToSimulate.at( i ), derivedObservationSimulator, bodies ),
                        0 );

                break;
            }
            default:
                throw std::runtime_error( "Error, simulation of observations not yet implemented for size " +
                                          std::to_string( observationSize ) );
        }
    }
    return observationDataset;
}

template< typename ObservationScalarType = double, typename TimeType = double >
std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > setExistingObservationDataset(
        const std::map< observation_models::ObservableType,
                        std::pair< observation_models::LinkEnds,
                                   std::pair< std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >,
                                              std::vector< TimeType > > > > observationsInput,
        const observation_models::LinkEndType referenceLinkEnd,
        const std::map< observation_models::ObservableType, std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > >
                ancillarySettings = std::map< observation_models::ObservableType,
                                              std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > >( ) )
{
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset =
            std::make_shared< observation_models::ObservationDataset< ObservationScalarType, TimeType > >( );

    // Iterate over all observables.
    for( auto itr : observationsInput )
    {
        observation_models::ObservableType observableType = itr.first;
        observation_models::LinkEnds linkEnds = itr.second.first;
        int observationSize = observation_models::getObservableSize( observableType );

        std::pair< std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >, std::vector< TimeType > >
                observationsTimesAndValues = itr.second.second;

        if( observationsTimesAndValues.first.size( ) != observationsTimesAndValues.second.size( ) )
        {
            throw std::runtime_error(
                    "Error when setting observation collection from existing observations, size of observation times and observation "
                    "values is inconsistent." );
        }

        std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > currentAncillarySettings = nullptr;
        if( ancillarySettings.count( observableType ) )
        {
            currentAncillarySettings = ancillarySettings.at( observableType );
        }

        observationDataset->addObservationSet( observableType,
                                               linkEnds,
                                               observationsTimesAndValues.first,
                                               observationsTimesAndValues.second,
                                               referenceLinkEnd,
                                               std::vector< Eigen::VectorXd >( ),
                                               nullptr,
                                               currentAncillarySettings,
                                               std::vector< Eigen::Matrix< double, Eigen::Dynamic, 1 > >( ),
                                               std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > >( ),
                                               true );
    }

    return observationDataset;
}

Eigen::VectorXd getIdenticallyAndIndependentlyDistributedNoise( const std::function< double( const double ) > noiseFunction,
                                                                const int observationSize,
                                                                const double evaluationTime );

//! Function to remove link id from the simulated observations
/*!
 * /param simulatedObservations The simulated observation
 * /return Simulated observations without link end id
 */
template< typename ObservationScalarType = double, typename TimeType = double >
std::map< observation_models::ObservableType,
          std::map< observation_models::LinkEnds,
                    std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >, std::vector< TimeType > > > >
removeLinkIdFromSimulatedObservations(
        std::map< observation_models::ObservableType,
                  std::map< observation_models::LinkEnds,
                            std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >,
                                       std::pair< std::vector< TimeType >, observation_models::LinkEndType > > > > simulatedObservations )
{
    std::map< observation_models::ObservableType,
              std::map< observation_models::LinkEnds,
                        std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >, std::vector< TimeType > > > >
            observationsWithoutLinkEndId;

    for( typename std::map< observation_models::ObservableType,
                            std::map< observation_models::LinkEnds,
                                      std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >,
                                                 std::pair< std::vector< TimeType >, observation_models::LinkEndType > > > >::const_iterator
                 observationIterator = simulatedObservations.begin( );
         observationIterator != simulatedObservations.end( );
         observationIterator++ )
    {
        for( typename std::map< observation_models::LinkEnds,
                                std::pair< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 >,
                                           std::pair< std::vector< TimeType >, observation_models::LinkEndType > > >::const_iterator
                     linkIterator = observationIterator->second.begin( );
             linkIterator != observationIterator->second.end( );
             linkIterator++ )
        {
            observationsWithoutLinkEndId[ observationIterator->first ][ linkIterator->first ] =
                    std::make_pair( linkIterator->second.first, linkIterator->second.second.first );
        }
    }
    return observationsWithoutLinkEndId;
}

/*!
 * Creates observation simulation settings to be used when simulating observations consistent with an observed observation
 * dataset.
 *
 * @param observedObservationDataset Dataset of observed observations (i.e. from ODF file)
 * @return Observation simulation settings for simulated observations.
 */
template< typename ObservationScalarType = double, typename TimeType = double >
std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > >
getObservationSimulationSettingsFromObservationDataset(
        const std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observedObservationDataset,
        const SystemOfBodies& bodies )
{
    std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > > observationSimulationSettings;

    for( unsigned int setId = 0; setId < observedObservationDataset->getNumberOfObservationSets( ); ++setId )
    {
        const observation_models::ObservationSetMetadata< ObservationScalarType, TimeType >& metadata =
                observedObservationDataset->getObservationSetMetadata( setId );
        const std::shared_ptr< simulation_setup::TabulatedObservationSimulationSettings< TimeType > > singleSetSimulationSettings =
                std::make_shared< simulation_setup::TabulatedObservationSimulationSettings< TimeType > >(
                        metadata.observableType_,
                        observedObservationDataset->getLinkDefinition( metadata.linkDefinitionId_ ).linkEnds_,
                        observedObservationDataset->getObservationTimesForSet( setId ),
                        metadata.referenceLinkEnd_,
                        std::vector< std::shared_ptr< observation_models::ObservationViabilitySettings > >( ),
                        nullptr,
                        observedObservationDataset->getAncillarySettings( metadata.ancillarySettingsId_ ) );

        const std::shared_ptr< ObservationDependentVariableBookkeeping > dependentVariableBookkeeping =
                observedObservationDataset->getDependentVariableBookkeeping( metadata.dependentVariableLayoutId_ );
        if( dependentVariableBookkeeping != nullptr )
        {
            // Deferred dependent variables (light-time correction components) get their size when they are computed
            std::vector< std::shared_ptr< ObservationDependentVariableSettings > > dependentVariablesList =
                    dependentVariableBookkeeping->getDependentVariableSettings( );
            const std::vector< std::shared_ptr< ObservationDependentVariableSettings > >& deferredSettings =
                    dependentVariableBookkeeping->getDeferredSettings( );
            dependentVariablesList.insert( dependentVariablesList.end( ), deferredSettings.begin( ), deferredSettings.end( ) );
            if( dependentVariablesList.size( ) > 0 )
            {
                singleSetSimulationSettings->getObservationDependentVariableBookkeeping( )->addDependentVariables( dependentVariablesList );
            }
        }

        observationSimulationSettings.push_back( singleSetSimulationSettings );
    }

    return observationSimulationSettings;
}

//! Function that simulates observations from a given observation dataset, and computes the residuals and relevant observation dependent variables.
//! The derived residuals and dependent variables are then appended to the observed observation dataset.
template< typename ObservationScalarType = double, typename TimeType = double >
void computeResidualsAndDependentVariables(
        std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset,
        const std::vector< std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > > >&
                observationSimulators,
        const SystemOfBodies& bodies )
{
    // Retrieve observation simulation settings from observed observation collection and simulate observations
    std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > > observationSimulationSettings =
            getObservationSimulationSettingsFromObservationDataset< ObservationScalarType, TimeType >( observationDataset, bodies );
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > computedObservationDataset =
            simulateObservationDataset( observationSimulationSettings, observationSimulators, bodies );

    std::map< observation_models::ObservableType,
              std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > > >
            observationSimulatorMap;
    for( const std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > >& observationSimulator :
         observationSimulators )
    {
        observationSimulatorMap[ observationSimulator->getObservableType( ) ] = observationSimulator;
    }

    if( observationDataset->getNumberOfObservationSets( ) != computedObservationDataset->getNumberOfObservationSets( ) )
    {
        throw std::runtime_error( "Error when computing observation residuals, simulated and observed set counts differ." );
    }

    for( unsigned int setId = 0; setId < observationDataset->getNumberOfObservationSets( ); ++setId )
    {
        // Empty sets (e.g. left by create_new_and_keep) have no residuals, and need no observation simulator
        if( observationDataset->getNumberOfObservationsForSet( setId ) == 0 )
        {
            continue;
        }
        const observation_models::ObservationSetMetadata< ObservationScalarType, TimeType >& observedMetadata =
                observationDataset->getObservationSetMetadata( setId );
        const observation_models::ObservationSetMetadata< ObservationScalarType, TimeType >& computedMetadata =
                computedObservationDataset->getObservationSetMetadata( setId );
        if( observedMetadata.observableType_ != computedMetadata.observableType_ ||
            observedMetadata.referenceLinkEnd_ != computedMetadata.referenceLinkEnd_ ||
            observedMetadata.observableSize_ != computedMetadata.observableSize_ ||
            !( observationDataset->getLinkDefinition( observedMetadata.linkDefinitionId_ ) ==
               computedObservationDataset->getLinkDefinition( computedMetadata.linkDefinitionId_ ) ) )
        {
            throw std::runtime_error( "Error when computing observation residuals, simulated and observed set metadata differ." );
        }

        const std::vector< TimeType > observedTimes = observationDataset->getObservationTimesForSet( setId );
        const std::vector< TimeType > computedTimes = computedObservationDataset->getObservationTimesForSet( setId );
        if( observedTimes.size( ) != computedTimes.size( ) )
        {
            throw std::runtime_error( "Error when computing observation residuals, simulated and observed row counts differ." );
        }

        std::map< TimeType, std::deque< std::size_t > > computedIndicesByTime;
        for( std::size_t i = 0; i < computedTimes.size( ); ++i )
        {
            computedIndicesByTime[ computedTimes.at( i ) ].push_back( i );
        }

        const std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > observedValues =
                observationDataset->getObservationsForSet( setId );
        const std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > computedValues =
                computedObservationDataset->getObservationsForSet( setId );
        const std::vector< Eigen::VectorXd > computedDependentVariables = computedObservationDataset->getDependentVariablesForSet( setId );
        std::vector< Eigen::Matrix< ObservationScalarType, Eigen::Dynamic, 1 > > residuals( observedTimes.size( ) );
        std::vector< Eigen::VectorXd > reorderedDependentVariables;
        if( !computedDependentVariables.empty( ) )
        {
            if( computedDependentVariables.size( ) != computedTimes.size( ) )
            {
                throw std::runtime_error(
                        "Error when computing observation residuals, simulated dependent-variable row count is inconsistent." );
            }
            reorderedDependentVariables.resize( observedTimes.size( ) );
        }

        for( std::size_t i = 0; i < observedTimes.size( ); ++i )
        {
            auto computedIndexIterator = computedIndicesByTime.find( observedTimes.at( i ) );
            if( computedIndexIterator == computedIndicesByTime.end( ) || computedIndexIterator->second.empty( ) )
            {
                throw std::runtime_error( "Error when computing observation residuals, no simulated row has the observed epoch." );
            }
            const std::size_t computedIndex = computedIndexIterator->second.front( );
            computedIndexIterator->second.pop_front( );
            residuals.at( i ) = observedValues.at( i ) - computedValues.at( computedIndex );
            if( !reorderedDependentVariables.empty( ) )
            {
                reorderedDependentVariables.at( i ) = computedDependentVariables.at( computedIndex );
            }
        }

        if( observation_models::isResidualWrappingRequired( observedMetadata.observableType_ ) )
        {
            const observation_models::ResidualWrappingSettings residualWrappingSettings =
                    observationSimulatorMap.at( observedMetadata.observableType_ )
                            ->getResidualWrappingSettings(
                                    observationDataset->getLinkDefinition( observedMetadata.linkDefinitionId_ ).linkEnds_ );
            for( std::size_t i = 0; i < residuals.size( ); ++i )
            {
                wrapObservationResiduals< ObservationScalarType >(
                        residuals.at( i ),
                        std::make_pair( 0, static_cast< int >( observedMetadata.observableSize_ ) ),
                        observedMetadata.observableType_,
                        observedValues.at( i ),
                        residualWrappingSettings );
            }
        }

        // Restore the source row order after simulation, which sorts tabulated epochs for deterministic model evaluation.
        observationDataset->setResidualsForSet( setId, residuals );
        if( !reorderedDependentVariables.empty( ) )
        {
            // The layout of the computed dependent variables differs from that of the dataset if it contained deferred dependent
            // variables (light-time correction components), which get their size when they are computed
            const std::shared_ptr< simulation_setup::ObservationDependentVariableBookkeeping >& computedBookkeeping =
                    computedObservationDataset->getDependentVariableBookkeeping(
                            computedObservationDataset->getObservationSetMetadata( setId ).dependentVariableLayoutId_ );
            const std::shared_ptr< simulation_setup::ObservationDependentVariableBookkeeping >& observedBookkeeping =
                    observationDataset->getDependentVariableBookkeeping( observedMetadata.dependentVariableLayoutId_ );
            if( computedBookkeeping != nullptr && observedBookkeeping != nullptr &&
                computedBookkeeping->getTotalDependentVariableSize( ) != observedBookkeeping->getTotalDependentVariableSize( ) )
            {
                observationDataset->setDependentVariablesForSet( setId, std::vector< Eigen::VectorXd >( ) );
                observationDataset->resetDependentVariableBookkeepingForSet( setId, computedBookkeeping->clone( ) );
            }
            observationDataset->setDependentVariablesForSet( setId, reorderedDependentVariables );
        }
    }
}

//! Compute the residuals of an observation dataset, and delete the observations that satisfy the condition and have a residual
//! component larger than sigmaLimit times its standard deviation.
template< typename ObservationScalarType = double, typename TimeType = double >
void removeOutliers(
        const std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > observationDataset,
        const std::vector< std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > > >&
                observationSimulators,
        const SystemOfBodies& bodies,
        const double sigmaLimit,
        const observation_models::ObservationSelectionCondition< ObservationScalarType, TimeType >& condition =
                observation_models::ObservationSelectionCondition< ObservationScalarType, TimeType >::all( ) )
{
    computeResidualsAndDependentVariables< ObservationScalarType, TimeType >( observationDataset, observationSimulators, bodies );
    observationDataset->rejectObservations( condition, sigmaLimit );
    observationDataset->deleteRejectedObservations( );
}

template< typename ObservationScalarType = double, typename TimeType = double >
Eigen::VectorXd getNumericalObservationTimePartial(
        const std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > >& observationSimulationSettings,
        const std::vector< std::shared_ptr< observation_models::ObservationSimulatorBase< ObservationScalarType, TimeType > > >&
                observationSimulators,
        const SystemOfBodies& bodies,
        const double timePerturbation )
{
    std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > > upPerturbedObservationSimulationSettings;
    for( unsigned int i = 0; i < observationSimulationSettings.size( ); i++ )
    {
        upPerturbedObservationSimulationSettings.push_back(
                perturbObservationTime< TimeType >( observationSimulationSettings.at( i ), timePerturbation ) );
    }
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > computedUpperturbedObservationDataset =
            simulateObservationDataset( upPerturbedObservationSimulationSettings, observationSimulators, bodies );

    std::vector< std::shared_ptr< simulation_setup::ObservationSimulationSettings< TimeType > > >
            downPerturbedObservationSimulationSettings;
    for( unsigned int i = 0; i < observationSimulationSettings.size( ); i++ )
    {
        downPerturbedObservationSimulationSettings.push_back(
                perturbObservationTime< TimeType >( observationSimulationSettings.at( i ), -timePerturbation ) );
    }
    std::shared_ptr< observation_models::ObservationDataset< ObservationScalarType, TimeType > > computedDownperturbedObservationDataset =
            simulateObservationDataset( downPerturbedObservationSimulationSettings, observationSimulators, bodies );

    return ( computedUpperturbedObservationDataset->createObservationVectorData( true ).getObservationVector( ).template cast< double >( ) -
             computedDownperturbedObservationDataset->createObservationVectorData( true )
                     .getObservationVector( )
                     .template cast< double >( ) ) /
            ( 2.0 * timePerturbation );
}

template< typename ObservationScalarType = double, typename TimeType = double >
void estimateTimeBiasPerSet(
        const std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > > observationCollection,
        const Eigen::VectorXd& timePartials,
        std::vector< double >& timeBiases,
        Eigen::VectorXd& correctedResiduals )
{
    std::vector< std::pair< int, int > > startEndIndices = observationCollection->getConcatenatedObservationSetStartAndSize( );
    Eigen::VectorXd residualVector = observationCollection->getConcatenatedResiduals( ).template cast< double >( );
    correctedResiduals.resize( residualVector.rows( ), 1 );

    for( unsigned int i = 0; i < startEndIndices.size( ); i++ )
    {
        Eigen::VectorXd currentPartials = timePartials.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second );
        double currentTimeBias = ( ( currentPartials.transpose( ) * currentPartials ).inverse( ) *
                                   ( currentPartials.transpose( ) *
                                     residualVector.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ) ) )( 0 );
        correctedResiduals.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ) =
                residualVector.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ) - currentTimeBias * currentPartials;
        timeBiases.push_back( currentTimeBias );
    }
}

template< typename ObservationScalarType = double, typename TimeType = double >
void estimateTimeBiasAndPolynomialFitPerSet(
        const std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > > observationCollection,
        const Eigen::VectorXd& timePartials,
        std::vector< double >& timeBiases,
        std::vector< Eigen::VectorXd >& polynomialCoefficientsList,
        Eigen::VectorXd& correctedResiduals )
{
    estimateTimeBiasPerSet( observationCollection, timePartials, timeBiases, correctedResiduals );

    std::vector< double > stlTimeVector =
            utilities::staticCastVector< double, TimeType >( observationCollection->getConcatenatedTimeVector( ) );
    Eigen::VectorXd timeVector = utilities::convertStlVectorToEigenVector< double >( stlTimeVector );

    std::vector< std::pair< int, int > > startEndIndices = observationCollection->getConcatenatedObservationSetStartAndSize( );

    //    for( unsigned int i = 0; i < startEndIndices.size( ); i++ )
    //    {
    //        Eigen::VectorXd currentTimes =
    //            timeVector.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ).array( ) - timeVector(
    //            startEndIndices.at( i ).first );
    //        Eigen::VectorXd currentResiduals = correctedResiduals.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second
    //        ); Eigen::VectorXd polynomialCoefficients = linear_algebra::getLeastSquaresPolynomialFit(
    //            currentTimes, currentResiduals, { 0, 1 } );
    //        polynomialCoefficientsList.push_back( polynomialCoefficients );
    //        Eigen::VectorXd polynomialValues = linear_algebra::evaluatePolynomial( currentTimes, polynomialCoefficients, { 0, 1, 2, 3 } );
    //        correctedResiduals.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ) -= polynomialValues;
    //    }
}

template< typename ObservationScalarType = double, typename TimeType = double >
void getResidualStatistics(
        const std::shared_ptr< observation_models::ObservationCollection< ObservationScalarType, TimeType > > observationCollection,
        Eigen::VectorXd& startTimes,
        Eigen::VectorXd& durations,
        Eigen::VectorXd& meanValues,
        Eigen::VectorXd& rmsValues )
{
    std::vector< double > stlTimeVector =
            utilities::staticCastVector< double, TimeType >( observationCollection->getConcatenatedTimeVector( ) );
    Eigen::VectorXd timeVector = utilities::convertStlVectorToEigenVector< double >( stlTimeVector );

    Eigen::VectorXd residuals = observationCollection->getConcatenatedResiduals( ).template cast< double >( );

    std::vector< std::pair< int, int > > startEndIndices = observationCollection->getConcatenatedObservationSetStartAndSize( );
    startTimes = Eigen::VectorXd::Zero( startEndIndices.size( ) );
    durations = Eigen::VectorXd::Zero( startEndIndices.size( ) );
    meanValues = Eigen::VectorXd::Zero( startEndIndices.size( ) );
    rmsValues = Eigen::VectorXd::Zero( startEndIndices.size( ) );

    for( unsigned int i = 0; i < startEndIndices.size( ); i++ )
    {
        Eigen::VectorXd currentTimes = timeVector.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second ).array( ) -
                timeVector( startEndIndices.at( i ).first );
        Eigen::VectorXd currentResiduals = residuals.segment( startEndIndices.at( i ).first, startEndIndices.at( i ).second );

        startTimes( i ) = timeVector( startEndIndices.at( i ).first );
        durations( i ) = currentTimes( currentTimes.rows( ) - 1 ) - currentTimes( 0 );
        meanValues( i ) = linear_algebra::getVectorEntryMean( currentResiduals );
        rmsValues( i ) = linear_algebra::getVectorEntryRootMeanSquare( currentResiduals );
    }
}

}  // namespace simulation_setup

}  // namespace tudat
// Preserve the original include path for the base-branch simulation API.
#include "tudat/simulation/estimation_setup/simulateObservationsLegacy.h"
#endif  // TUDAT_SIMULATEOBSERVATIONS_H
