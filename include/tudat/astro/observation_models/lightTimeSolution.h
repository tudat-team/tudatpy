/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_LIGHT_TIME_SOLUTIONS_H
#define TUDAT_LIGHT_TIME_SOLUTIONS_H

#include <memory>

#include <algorithm>
#include <functional>
#include <iostream>
#include <iomanip>
#include <map>
#include <numeric>
#include <vector>

#include "tudat/basics/basicTypedefs.h"
#include "tudat/basics/tudatExceptions.h"
#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/ephemerides/ephemeris.h"
#include "tudat/astro/observation_models/observationAncillarySettings.h"
#include "tudat/astro/observation_models/linkTypeDefs.h"
#include "tudat/astro/observation_models/corrections/lightTimeCorrection.h"

namespace tudat
{
namespace observation_models
{

//! Function to retrieve the default tolerance for the light-time equation solution.
/*!
 *  Function to retrieve the default tolerance for the light-time equation solution. This tolerance denotes the
 *  difference between two subsequent light time solutions (in s) that is deemed acceptable for convergence/
 *  \return Default light-time tolerance for given template arguments.
 */
template< typename ObservationScalarType = double >
ObservationScalarType getDefaultLightTimeTolerance( );

//! Typedef for function calculating light-time correction in light-time calculation loop.
typedef std::function< double( const Eigen::Vector6d&,
                               const Eigen::Vector6d&,
                               const double,
                               const double,
                               const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ) >
        LightTimeCorrectionFunctionSingleLeg;

typedef std::function< double( const std::vector< Eigen::Vector6d >&,
                               const std::vector< double >&,
                               const unsigned int,
                               const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ) >
        LightTimeCorrectionFunctionMultiLeg;

enum LightTimeFailureHandling { accept_without_warning, print_warning_and_accept, throw_exception };

class LightTimeConvergenceCriteria
{
public:
    LightTimeConvergenceCriteria( const bool iterateCorrections = false,
                                  const int maximumNumberOfIterations = 50,
                                  const double fractionOfLightTimeTolerance = TUDAT_NAN,
                                  const LightTimeFailureHandling failureHandling = accept_without_warning ):
        iterateCorrections_( iterateCorrections ), maximumNumberOfIterations_( maximumNumberOfIterations ),
        failureHandling_( failureHandling ), fractionOfLightTimeTolerance_( fractionOfLightTimeTolerance )
    {}

    virtual ~LightTimeConvergenceCriteria( ) {}

    template< typename ScalarType = double >
    double getFractionOfLightTimeTolerance( )
    {
        if( fractionOfLightTimeTolerance_ == fractionOfLightTimeTolerance_ )
        {
            return fractionOfLightTimeTolerance_;
        }
        else
        {
            return getDefaultLightTimeTolerance< ScalarType >( );
        }
    }
    bool iterateCorrections_;

    int maximumNumberOfIterations_;

    LightTimeFailureHandling failureHandling_;

protected:
    double fractionOfLightTimeTolerance_;
};

template< typename ObservationScalarType, typename TimeType >
bool isSingleLegLightTimeSolutionConverged( const std::shared_ptr< LightTimeConvergenceCriteria > convergenceCriteria,
                                            const ObservationScalarType previousLightTimeCalculation,
                                            const ObservationScalarType newLightTimeCalculation,
                                            const int numberOfIterations,
                                            const double currentCorrection,
                                            const TimeType& currentTime,
                                            bool& updateLightTimeCorrections )
{
    bool isToleranceReached = false;
    // Check for convergence.
    if( std::fabs( newLightTimeCalculation - previousLightTimeCalculation ) <
        convergenceCriteria->getFractionOfLightTimeTolerance< ObservationScalarType >( ) * newLightTimeCalculation )
    {
        // If convergence reached, but light-time corrections not iterated,
        // perform 1 more iteration to check for change in correction.
        if( !updateLightTimeCorrections )
        {
            updateLightTimeCorrections = true;
        }
        else
        {
            isToleranceReached = true;
        }
    }
    else
    {
        // Get out of infinite loop (for instance due to low accuracy state functions,
        // to stringent tolerance or limit case for trop. corrections).
        if( numberOfIterations == convergenceCriteria->maximumNumberOfIterations_ )
        {
            std::string errorMessage = "light time unconverged at level " +
                    std::to_string( std::fabs( newLightTimeCalculation - previousLightTimeCalculation ) ) +
                    "; current light-time corrections are: " + std::to_string( currentCorrection ) + " and current time was " +
                    std::to_string( static_cast< double >( currentTime ) );
            switch( convergenceCriteria->failureHandling_ )
            {
                case accept_without_warning:
                    isToleranceReached = true;
                    break;
                case print_warning_and_accept:
                    std::cerr << "Warning, " << errorMessage << std::endl;
                    break;
                case throw_exception:
                    throw std::runtime_error( "Error, " + errorMessage );
                    break;
                default:
                    throw std::runtime_error( "Error, did not recognize light ime failure handling; " + errorMessage );
            }
        }
    }
    return isToleranceReached;
}

template< typename ObservationScalarType, typename TimeType >
bool isMultiLegLightTimeSolutionConverged( const std::shared_ptr< LightTimeConvergenceCriteria > convergenceCriteria,
                                           const ObservationScalarType previousLightTimeCalculation,
                                           const ObservationScalarType newLightTimeCalculation,
                                           const int numberOfIterations,
                                           const TimeType& currentTime )
{
    bool isToleranceReached = false;
    // Check for convergence.
    if( std::fabs( newLightTimeCalculation - previousLightTimeCalculation ) <
        convergenceCriteria->getFractionOfLightTimeTolerance< ObservationScalarType >( ) * newLightTimeCalculation )
    {
        isToleranceReached = true;
    }
    else
    {
        // Get out of infinite loop (for instance due to low accuracy state functions,
        // to stringent tolerance or limit case for trop. corrections).
        if( numberOfIterations == convergenceCriteria->maximumNumberOfIterations_ )
        {
            std::string errorMessage = "multi-leg light time unconverged at level " +
                    std::to_string( std::fabs( newLightTimeCalculation - previousLightTimeCalculation ) ) +
                    " seconds. Current reference time was " + std::to_string( static_cast< double >( currentTime ) );
            switch( convergenceCriteria->failureHandling_ )
            {
                case accept_without_warning:
                    isToleranceReached = true;
                    break;
                case print_warning_and_accept:
                    std::cerr << "Warning, " << errorMessage << std::endl;
                    break;
                case throw_exception:
                    throw std::runtime_error( "Error, " + errorMessage );
                    break;
                default:
                    throw std::runtime_error( "Error, did not recognize light time failure handling; " + errorMessage );
            }
        }
    }
    return isToleranceReached;
}

//! Class for wrapping a custom light-time correction function
class LightTimeCorrectionFunctionWrapper : public LightTimeCorrection
{
public:
    //! Constructor
    /*!
     * Constructor
     * \param lightTimeCorrectionFunction Custom light-time correction functions, as a function of transmitter and receiver
     * state and time.
     */
    LightTimeCorrectionFunctionWrapper( const LightTimeCorrectionFunctionSingleLeg lightTimeCorrectionFunction ):
        LightTimeCorrection( function_wrapper_light_time_correction )
    {
        lightTimeCorrectionFunction_ =
                [ = ]( const std::vector< Eigen::Vector6d >& linkEndsStates,
                       const std::vector< double >& linkEndsTimes,
                       const unsigned int currentMultiLegTransmitterIndex,
                       const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings ) -> double {
            return lightTimeCorrectionFunction( linkEndsStates.at( currentMultiLegTransmitterIndex ),
                                                linkEndsStates.at( currentMultiLegTransmitterIndex + 1 ),
                                                linkEndsTimes.at( currentMultiLegTransmitterIndex ),
                                                linkEndsTimes.at( currentMultiLegTransmitterIndex + 1 ),
                                                ancillarySettings );
        };
    }

    LightTimeCorrectionFunctionWrapper( const LightTimeCorrectionFunctionMultiLeg lightTimeCorrectionFunction ):
        LightTimeCorrection( function_wrapper_light_time_correction ), lightTimeCorrectionFunction_( lightTimeCorrectionFunction )
    {}

    //! Function to compute the light-time correction
    /*!
     * Function to compute the custom light-time correction
     * \param transmitterState State of transmitted at transmission time
     * \param receiverState State of receiver at reception time
     * \param transmissionTime Time of signal transmission
     * \param receptionTime Time of singal reception
     * \return Light-time correction
     */
    double calculateLightTimeCorrectionWithMultiLegLinkEndStates(
            const std::vector< Eigen::Vector6d >& linkEndsStates,
            const std::vector< double >& linkEndsTimes,
            const unsigned int currentMultiLegTransmitterIndex,
            const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr ) override
    {
        return lightTimeCorrectionFunction_( linkEndsStates, linkEndsTimes, currentMultiLegTransmitterIndex, ancillarySettings );
    }

private:
    //! Custom light-time correction functions, as a function of transmitter and receiver state and time.
    LightTimeCorrectionFunctionMultiLeg lightTimeCorrectionFunction_;
};

//! Non-templated base class providing type-erased access to the most recent light-time solution.
/*!
 *  Non-templated base class of `LightTimeCalculator`, exposing only the subset of the API that
 *  does not depend on the `ObservationScalarType` / `TimeType` template parameters. This allows
 *  callers that do not want to commit to a specific instantiation (e.g. dependent-variable
 *  plumbing) to hold a pointer to any `LightTimeCalculator` and read the
 *  solved light time or its per-correction breakdown from the last evaluation.
 */
class LightTimeCalculatorBase
{
public:
    virtual ~LightTimeCalculatorBase( ) {}

    //! Returns the per-correction values cached during the last call to `setTotalLightTimeCorrection`.
    //! Order matches `getLightTimeCorrectionList()`.
    virtual const std::vector< double >& getCurrentLightTimeCorrectionComponents( ) const = 0;

    //! Returns the total solved light time from the most recent evaluation, including configured corrections.
    virtual double getCurrentTotalLightTime( ) const = 0;

    //! Returns the list of light-time correction objects registered on this calculator.
    virtual std::vector< std::shared_ptr< LightTimeCorrection > > getLightTimeCorrectionList( ) const = 0;
};

//! Function to determine whether any of the light-time corrections of a set of light-time calculators has a fallback model
template< typename LightTimeCalculatorType >
bool doLightTimeCorrectionsHaveFallback( const std::vector< std::shared_ptr< LightTimeCalculatorType > >& legCalculators )
{
    for( const std::shared_ptr< LightTimeCalculatorType >& legCalculator : legCalculators )
    {
        for( const std::shared_ptr< LightTimeCorrection >& correction : legCalculator->getLightTimeCorrectionList( ) )
        {
            if( correction->hasFallback( ) )
            {
                return true;
            }
        }
    }
    return false;
}

//! Function to force the fallback model of each light-time correction that used it at only one of the start and end of an integrated
//! observable (e.g. averaged Doppler)
/*!
 * Function to force the fallback model of each light-time correction that used it at only one of the start and end of an integrated
 * observable (e.g. averaged Doppler), at both the start and the end. This is done per leg, so that each leg uses the same model at
 * the start and the end.
 * \param arcStartLegCalculators Light-time calculators (per leg) at the start of the integrated observable
 * \param arcEndLegCalculators Light-time calculators (per leg) at the end of the integrated observable
 * \return True if the fallback model was forced for any light-time correction (in which case the observable is to be recomputed)
 */
template< typename LightTimeCalculatorType >
bool forceConsistentLightTimeCorrectionFallbacks( const std::vector< std::shared_ptr< LightTimeCalculatorType > >& arcStartLegCalculators,
                                                  const std::vector< std::shared_ptr< LightTimeCalculatorType > >& arcEndLegCalculators )
{
    bool isFallbackForced = false;
    for( unsigned int i = 0; i < arcStartLegCalculators.size( ); i++ )
    {
        const std::vector< std::shared_ptr< LightTimeCorrection > > arcStartCorrections =
                arcStartLegCalculators.at( i )->getLightTimeCorrectionList( );
        const std::vector< std::shared_ptr< LightTimeCorrection > > arcEndCorrections =
                arcEndLegCalculators.at( i )->getLightTimeCorrectionList( );
        for( unsigned int j = 0; j < arcStartCorrections.size( ); j++ )
        {
            if( arcStartCorrections.at( j )->isFallbackUsed( ) != arcEndCorrections.at( j )->isFallbackUsed( ) )
            {
                arcStartCorrections.at( j )->setForceFallback( true );
                arcEndCorrections.at( j )->setForceFallback( true );
                isFallbackForced = true;
            }
        }
    }
    return isFallbackForced;
}

//! Function to remove the forcing of the fallback model of all light-time corrections (see forceConsistentLightTimeCorrectionFallbacks)
template< typename LightTimeCalculatorType >
void resetLightTimeCorrectionFallbacks( const std::vector< std::shared_ptr< LightTimeCalculatorType > >& legCalculators )
{
    for( const std::shared_ptr< LightTimeCalculatorType >& legCalculator : legCalculators )
    {
        for( const std::shared_ptr< LightTimeCorrection >& correction : legCalculator->getLightTimeCorrectionList( ) )
        {
            correction->setForceFallback( false );
        }
    }
}

//! Class to calculate the light time between two points.
/*!
 *  This class calculates the light time between two points, of which the state functions
 *  have to be provided. Additionally, light-time corrections (such as tropospheric or
 *  relatvistic corrections) can be applied. The motion of the ends of the link during the
 *  light time is taken into account in the calculations.
 */
template< typename ObservationScalarType = double, typename TimeType = double >
class LightTimeCalculator : public LightTimeCalculatorBase
{
public:
    typedef Eigen::Matrix< ObservationScalarType, 6, 1 > StateType;
    typedef Eigen::Matrix< ObservationScalarType, 3, 1 > PositionType;

    //! Class constructor.
    /*!
     *  This constructor is used to initialize the state functions and light-time correction
     *  objects.
     *  \param positionFunctionOfTransmittingBody State function of transmitter.
     *  \param positionFunctionOfReceivingBody State function of receiver.
     *  \param correctionFunctions List of light-time correction objects.
     */
    LightTimeCalculator( const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfTransmittingBody,
                         const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfReceivingBody,
                         const std::vector< std::shared_ptr< LightTimeCorrection > > correctionFunctions =
                                 std::vector< std::shared_ptr< LightTimeCorrection > >( ),
                         const std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria =
                                 std::make_shared< LightTimeConvergenceCriteria >( ) ):
        ephemerisOfTransmittingBody_( ephemerisOfTransmittingBody ), ephemerisOfReceivingBody_( ephemerisOfReceivingBody ),
        correctionFunctions_( correctionFunctions ), lightTimeConvergenceCriteria_( lightTimeConvergenceCriteria ),
        currentCorrection_( 0.0 )
    {}

    //! Class constructor.
    /*!
     *  This constructor is used to initialize the state functions and light-time functions
     *  \param ephemerisOfTransmittingBody State function of transmitter.
     *  \param ephemerisOfReceivingBody State function of receiver.
     *  \param correctionFunctions List of light-time correction functions.
     */
    LightTimeCalculator( const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfTransmittingBody,
                         const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfReceivingBody,
                         const std::vector< LightTimeCorrectionFunctionMultiLeg > correctionFunctions,
                         const std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria =
                                 std::make_shared< LightTimeConvergenceCriteria >( ) ):
        ephemerisOfTransmittingBody_( ephemerisOfTransmittingBody ), ephemerisOfReceivingBody_( ephemerisOfReceivingBody ),
        lightTimeConvergenceCriteria_( lightTimeConvergenceCriteria ), currentCorrection_( 0.0 )
    {
        for( unsigned int i = 0; i < correctionFunctions.size( ); i++ )
        {
            correctionFunctions_.push_back( std::make_shared< LightTimeCorrectionFunctionWrapper >( correctionFunctions.at( i ) ) );
        }
    }

    LightTimeCalculator( const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfTransmittingBody,
                         const std::shared_ptr< ephemerides::Ephemeris > ephemerisOfReceivingBody,
                         const std::vector< LightTimeCorrectionFunctionSingleLeg > correctionFunctions,
                         const std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria =
                                 std::make_shared< LightTimeConvergenceCriteria >( ) ):
        ephemerisOfTransmittingBody_( ephemerisOfTransmittingBody ), ephemerisOfReceivingBody_( ephemerisOfReceivingBody ),
        lightTimeConvergenceCriteria_( lightTimeConvergenceCriteria ), currentCorrection_( 0.0 )
    {
        for( unsigned int i = 0; i < correctionFunctions.size( ); i++ )
        {
            correctionFunctions_.push_back( std::make_shared< LightTimeCorrectionFunctionWrapper >( correctionFunctions.at( i ) ) );
        }
    }

    //! Function to calculate the light time.
    /*!
     *  This function calculates the light time between the link ends defined in the constructor.
     *  The input time can be either at transmission or at reception (default) time.
     *  \param time Time at reception or transmission.
     *  \param isTimeAtReception True if input time is at reception, false if at transmission.
     *  \param tolerance Maximum allowed light-time difference between two subsequent iterations
     *  for which solution is accepted.
     *  \return The value of the light time between the link ends.
     */
    ObservationScalarType calculateLightTime( const TimeType time, const bool isTimeAtReception = true )
    {
        // Declare and initialize variables for receiver and transmitter state (returned by reference).
        StateType receiverState;
        StateType transmitterState;

        // Calculate light time.
        ObservationScalarType lightTime = calculateLightTimeWithLinkEndsStates( receiverState, transmitterState, time, isTimeAtReception );
        return lightTime;
    }

    //! Function to calculate the 'measured' vector from transmitter to receiver.
    /*!
     *  Function to calculate the vector from transmitter at transmitter time to receiver at
     *  reception time.
     *  The input time can be either at transmission or reception (default) time.
     *  \param time Time at reception or transmission.
     *  \param isTimeAtReception True if input time is at reception, false if at transmission.
     *  \param tolerance Maximum allowed light-time difference between two subsequent iterations
     *  for which solution is accepted.
     *  \return The vector from the transmitter to the reciever.
     */
    PositionType calculateRelativeRangeVector( const TimeType time, const bool isTimeAtReception = 1 )
    {
        // Declare and initialize variables for receiver and transmitter state (returned by reference).
        StateType receiverState;
        StateType transmitterState;

        // Calculate link end states and the determine range vector.
        calculateLightTimeWithLinkEndsStates( receiverState, transmitterState, time, isTimeAtReception );
        return ( receiverState - transmitterState ).segment( 0, 3 );
    }

    //! Function to calculate the light time and link-ends states.
    /*!
     *  Function to calculate the transmitter state at transmission time, the receiver state at
     *  reception time, and the light time.
     *  The input time can be either at transmission or reception (default) time.
     *  \param receiverStateOutput Output by reference of receiver state.
     *  \param transmitterStateOutput Output by reference of transmitter state.
     *  \param time Time at reception or transmission.
     *  \param isTimeAtReception True if input time is at reception, false if at transmission.
     *  \param tolerance Maximum allowed light-time difference between two subsequent iterations
     *  for which solution is accepted.
     *  \return The value of the light time between the reciever state and the transmitter state.
     */
    ObservationScalarType calculateLightTimeWithLinkEndsStates(
            StateType& receiverStateOutput,
            StateType& transmitterStateOutput,
            const TimeType time,
            const bool isTimeAtReception = 1,
            const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr )
    {
        std::vector< StateType > linkEndsStates( 2, StateType::Constant( TUDAT_NAN ) );
        std::vector< TimeType > linkEndsTimes( 2, TUDAT_NAN );

        ObservationScalarType lightTime = calculateLightTimeWithMultiLegLinkEndsStates(
                linkEndsStates, linkEndsTimes, time, isTimeAtReception, 0, ancillarySettings );

        transmitterStateOutput = linkEndsStates.at( 0 );
        receiverStateOutput = linkEndsStates.at( 1 );

        return lightTime;
    }

    ObservationScalarType calculateFirstIterationLightTime( const TimeType time, const bool isTimeAtReception = 1 )
    {
        try
        {
            return ( ephemerisOfReceivingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( time ) -
                     ephemerisOfTransmittingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( time ) )
                           .segment( 0, 3 )
                           .norm( ) /
                    physical_constants::SPEED_OF_LIGHT;
        }
        catch( std::runtime_error& caughtException )
        {
            throw exceptions::LightTimeSolutionError< TimeType >( time, isTimeAtReception, caughtException.what( ) );
        }
    }

    //! Function to calculate the light time and link-ends states, given an initial guess for all legs.
    /*!
     *  Function to calculate the transmitter state at transmission time, the receiver state at
     *  reception time, and the light time. Calculation uses the states and times at each link end of the model (which
     *  are provided as argument) as initial guess.
     *  The input time can be either at transmission or reception (default) time.
     *  \param linkEndsStates Input/output link end states over all legs of model.
     *  \param linkEndsTimes Input/output link end times over all legs of model.
     *  \param time Time at reception or transmission.
     *  \param isTimeAtReception True if input time is at reception, false if at transmission.
     *  \param currentMultiLegTransmitterIndex Index of current transmitter in multi-leg model
     *  \return The value of the light time between the reciever state and the transmitter state.
     */
    ObservationScalarType calculateLightTimeWithMultiLegLinkEndsStates(
            std::vector< StateType >& linkEndsStates,
            std::vector< TimeType >& linkEndsTimes,
            const TimeType time,
            const bool isTimeAtReception = true,
            const unsigned int currentMultiLegTransmitterIndex = 0,
            const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
            const bool computeLightTimeCorrections = true )
    {
        try
        {
            const unsigned int currentMultiLegReceiverIndex = currentMultiLegTransmitterIndex + 1;

            if( linkEndsStates.size( ) != linkEndsTimes.size( ) || currentMultiLegReceiverIndex > linkEndsTimes.size( ) - 1 )
            {
                throw std::runtime_error(
                        "Error when calculating light time with multi-leg information: size of provided"
                        "state and time vectors is inconsistent." );
            }

            // Initialize reception and transmission times
            TimeType receptionTime = time, transmissionTime = time;
            StateType receiverState, transmitterState;
            ObservationScalarType previousLightTimeCalculation = 0.0;

            // If link end times are provided as input, use that as initial guess
            if( !std::isnan( static_cast< double >( linkEndsTimes.at( currentMultiLegTransmitterIndex ) ) ) &&
                !std::isnan( static_cast< double >( linkEndsTimes.at( currentMultiLegReceiverIndex ) ) ) )
            {
                previousLightTimeCalculation = currentCorrection_ + currentIdealLightTime_;
            }
            // If no link end times are provided, compute an initial guess for the light time without corrections
            else
            {
                receiverState =
                        ephemerisOfReceivingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( receptionTime );
                transmitterState =
                        ephemerisOfTransmittingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( transmissionTime );

                currentCorrection_ = 0.0;
                currentCorrectionComponents_.clear( );

                previousLightTimeCalculation = calculateNewLightTimeEstimate( receiverState, transmitterState );
            }

            // Set value of transmission and reception times based on initial guess for light time
            if( isTimeAtReception )  // reference time is at reception
            {
                transmissionTime = receptionTime - previousLightTimeCalculation;
            }
            else  // reference time is at transmission
            {
                receptionTime = transmissionTime + previousLightTimeCalculation;
            }
            // Set receiver and transmitter states to initial guess
            receiverState = ephemerisOfReceivingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( receptionTime );
            transmitterState =
                    ephemerisOfTransmittingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( transmissionTime );

            // Set variables for iteration of light time
            iterationCounter_ = 0;

            // Set variable determining whether to update the light time each iteration.
            bool updateLightTimeCorrections = false;
            if( lightTimeConvergenceCriteria_->iterateCorrections_ )
            {
                updateLightTimeCorrections = true;
            }

            // Set initial light-time correction.
            updateCurrentLinkEndStatesAndTimes( linkEndsTimes,
                                                linkEndsStates,
                                                currentMultiLegTransmitterIndex,
                                                receptionTime,
                                                transmissionTime,
                                                receiverState,
                                                transmitterState );
            if( computeLightTimeCorrections )
            {
                setTotalLightTimeCorrection( linkEndsStates, linkEndsTimes, currentMultiLegTransmitterIndex, ancillarySettings );
            }
            else
            {
                currentCorrection_ = 0.0;
                currentCorrectionComponents_.clear( );
            }

            // Compute new light time estimate
            ObservationScalarType newLightTimeCalculation = calculateNewLightTimeEstimate( receiverState, transmitterState );

            // Check whether estimate is already within tolerance
            bool trueBool = true;
            bool isToleranceReached = isSingleLegLightTimeSolutionConverged( lightTimeConvergenceCriteria_,
                                                                             previousLightTimeCalculation,
                                                                             newLightTimeCalculation,
                                                                             iterationCounter_,
                                                                             currentCorrection_,
                                                                             time,
                                                                             trueBool );
            previousLightTimeCalculation = newLightTimeCalculation;

            // Iterate until tolerance reached.
            while( !isToleranceReached )
            {
                // Update light-time corrections, if necessary.
                if( updateLightTimeCorrections && computeLightTimeCorrections )
                {
                    updateCurrentLinkEndStatesAndTimes( linkEndsTimes,
                                                        linkEndsStates,
                                                        currentMultiLegTransmitterIndex,
                                                        receptionTime,
                                                        transmissionTime,
                                                        receiverState,
                                                        transmitterState );
                    setTotalLightTimeCorrection( linkEndsStates, linkEndsTimes, currentMultiLegTransmitterIndex, ancillarySettings );
                }

                // Update light-time estimate for this iteration.
                if( isTimeAtReception )
                {
                    receptionTime = time;
                    transmissionTime = time - previousLightTimeCalculation;
                    transmitterState = ephemerisOfTransmittingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >(
                            transmissionTime );
                }
                else
                {
                    receptionTime = time + previousLightTimeCalculation;
                    transmissionTime = time;
                    receiverState =
                            ephemerisOfReceivingBody_->getTemplatedStateFromEphemeris< ObservationScalarType, TimeType >( receptionTime );
                }
                newLightTimeCalculation = calculateNewLightTimeEstimate( receiverState, transmitterState );
                isToleranceReached = isSingleLegLightTimeSolutionConverged( lightTimeConvergenceCriteria_,
                                                                            previousLightTimeCalculation,
                                                                            newLightTimeCalculation,
                                                                            iterationCounter_,
                                                                            currentCorrection_,
                                                                            time,
                                                                            updateLightTimeCorrections );

                // Update light time for new iteration.
                previousLightTimeCalculation = newLightTimeCalculation;
                iterationCounter_++;
            }

            // Set output variables and return the light time.
            updateCurrentLinkEndStatesAndTimes( linkEndsTimes,
                                                linkEndsStates,
                                                currentMultiLegTransmitterIndex,
                                                receptionTime,
                                                transmissionTime,
                                                receiverState,
                                                transmitterState );

            return newLightTimeCalculation;
        }
        catch( std::runtime_error& caughtException )
        {
            throw exceptions::LightTimeSolutionError< TimeType >( time, isTimeAtReception, caughtException.what( ) );
        }
    }

    //! Function to get the part wrt linkend position
    /*!
     *  Function to get the part wrt linkend position
     *  \param transmitterState State of transmitter.
     *  \param receiverState State of receiver.
     *  \param transmitterTime Time at transmission.
     *  \param receiverTime Time at reiver.
     *  \param isPartialWrtReceiver If partial is to be calculated w.r.t. receiver or transmitter.
     */
    Eigen::Matrix< ObservationScalarType, 1, 3 > getPartialOfLightTimeWrtLinkEndPosition(
            const Eigen::Vector6d& transmitterState,
            const Eigen::Vector6d& receiverState,
            const double transmitterTime,
            const double receiverTime,
            const bool isPartialWrtReceiver,
            const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr )
    {
        setTotalLightTimeCorrection( transmitterState.template cast< ObservationScalarType >( ),
                                     receiverState.template cast< ObservationScalarType >( ),
                                     transmitterTime,
                                     receiverTime,
                                     ancillarySettings );

        Eigen::Matrix< ObservationScalarType, 3, 1 > relativePosition =
                ( receiverState.segment( 0, 3 ) - transmitterState.segment( 0, 3 ) ).template cast< ObservationScalarType >( );
        Eigen::Matrix< ObservationScalarType, 1, 3 > partialWrtLinkEndPosition = ( relativePosition.normalized( ) ).transpose( ) *
                ( isPartialWrtReceiver ? mathematical_constants::getFloatingInteger< ObservationScalarType >( 1 )
                                       : mathematical_constants::getFloatingInteger< ObservationScalarType >( -1 ) );

        for( unsigned int i = 0; i < correctionFunctions_.size( ); i++ )
        {
            partialWrtLinkEndPosition += correctionFunctions_.at( i )
                                                 ->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndPosition(
                                                         transmitterState.template cast< double >( ),
                                                         receiverState.template cast< double >( ),
                                                         transmitterTime,
                                                         receiverTime,
                                                         isPartialWrtReceiver ? receiver : transmitter,
                                                         ancillarySettings )
                                                 .template cast< ObservationScalarType >( ) *
                    physical_constants::SPEED_OF_LIGHT;
        }
        return partialWrtLinkEndPosition;
    }

    ObservationScalarType getPartialOfLightTimeWrtLinkEndTime(
            const Eigen::Vector6d& transmitterState,
            const Eigen::Vector6d& receiverState,
            const double transmitterTime,
            const double receiverTime,
            const bool isPartialWrtReceiver,
            const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings = nullptr )
    {
        setTotalLightTimeCorrection( transmitterState.template cast< ObservationScalarType >( ),
                                     receiverState.template cast< ObservationScalarType >( ),
                                     transmitterTime,
                                     receiverTime,
                                     ancillarySettings );

        ObservationScalarType partialWrtLinkEndTime = mathematical_constants::getFloatingInteger< ObservationScalarType >( 0 );

        for( unsigned int i = 0; i < correctionFunctions_.size( ); i++ )
        {
            partialWrtLinkEndTime += correctionFunctions_.at( i )->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndTime(
                                             transmitterState.template cast< double >( ),
                                             receiverState.template cast< double >( ),
                                             transmitterTime,
                                             receiverTime,
                                             isPartialWrtReceiver ? receiver : transmitter,
                                             ancillarySettings ) *
                    physical_constants::SPEED_OF_LIGHT;
        }
        return partialWrtLinkEndTime;
    }

    //! Function to get list of light-time correction functions
    /*!
     * Function to get list of light-time correction functions
     * \return List of light-time correction functions
     */
    std::vector< std::shared_ptr< LightTimeCorrection > > getLightTimeCorrection( )
    {
        return correctionFunctions_;
    }

    //! Function to get the current ideal light time (distance divided by the speed of light)
    ObservationScalarType getCurrentIdealLightTime( )
    {
        return currentIdealLightTime_;
    }

    //! Function to get the value of the current light time corrections
    ObservationScalarType getCurrentLightTimeCorrection( )
    {
        return currentCorrection_;
    }

    //! Function to get the values of the individual light-time corrections that were summed into
    //! `currentCorrection_` during the last call to `setTotalLightTimeCorrection`. Order matches
    //! `correctionFunctions_` / `getLightTimeCorrection()`. Stored as `double` to match the
    //! native return type of `LightTimeCorrection::calculateLightTimeCorrectionWithMultiLegLinkEndStates`
    //! — the values are computed in `double` regardless of `ObservationScalarType`, so a wider
    //! cache would not buy precision.
    const std::vector< double >& getCurrentLightTimeCorrectionComponents( ) const override
    {
        return currentCorrectionComponents_;
    }

    double getCurrentTotalLightTime( ) const override
    {
        return static_cast< double >( currentIdealLightTime_ + currentCorrection_ );
    }

    std::vector< std::shared_ptr< LightTimeCorrection > > getLightTimeCorrectionList( ) const override
    {
        return correctionFunctions_;
    }

    unsigned int getNumberOfIterations( )
    {
        return iterationCounter_;
    }

    std::shared_ptr< ephemerides::Ephemeris > getEphemerisOfTransmittingBody( )
    {
        return ephemerisOfTransmittingBody_;
    }

    std::shared_ptr< ephemerides::Ephemeris > getEphemerisOfReceivingBody( )
    {
        return ephemerisOfReceivingBody_;
    }

    bool doCorrectionsNeedFrequency( )
    {
        bool correctionsNeedFrequency = false;
        for( unsigned int i = 0; i < correctionFunctions_.size( ); i++ )
        {
            if( requiresMultiLegIterations( correctionFunctions_.at( i )->getLightTimeCorrectionType( ) ) )
            {
                correctionsNeedFrequency = true;
            }
        }
        return correctionsNeedFrequency;
    }

    std::shared_ptr< LightTimeConvergenceCriteria > getLightTimeConvergenceCriteria( ) const
    {
        return lightTimeConvergenceCriteria_;
    }

protected:
    //! Transmitter state function.
    /*!
     *  Transmitter state function.
     */
    std::shared_ptr< ephemerides::Ephemeris > ephemerisOfTransmittingBody_;

    //! Receiver state function.
    /*!
     *  Receiver state function.
     */
    std::shared_ptr< ephemerides::Ephemeris > ephemerisOfReceivingBody_;

    //! List of light-time correction functions.
    /*!
     *  List of light-time correction functions, i.e. tropospheric, relativistic, etc.
     */
    std::vector< std::shared_ptr< LightTimeCorrection > > correctionFunctions_;

    //! Boolean deciding whether to recalculate the correction during each iteration.
    /*!
     *  Boolean deciding whether to recalculate the correction during each iteration.
     *  If it is set true, the corrections are calculated during each iteration of the
     *  light-time calculations. If it is set to false, it is calculated once at the begining.
     *  Additionally, when convergence is reached, it is recalculated to check
     *  whether the light time with new correction violates the convergence. If so,
     *  another iteration is performed.
     */

    std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria_;

    //! Current ideal light-time (i.e. without corrections)
    ObservationScalarType currentIdealLightTime_;

    //! Current light-time correction.
    ObservationScalarType currentCorrection_;

    //! Per-correction values from the last `setTotalLightTimeCorrection` call (same order as
    //! `correctionFunctions_`). Stored as `double` (the native type returned by
    //! `LightTimeCorrection::calculateLightTimeCorrectionWithMultiLegLinkEndStates`).
    std::vector< double > currentCorrectionComponents_;

    // Number of iterations until light time convergence
    unsigned int iterationCounter_;

    //! Function to calculate a new light-time estimate from the link-ends states.
    /*!
     *  Function to calculate a new light-time estimate from the states of the two ends of the
     *  link. This function recalculates the light time each iteration from the assumed
     *  receiver/transmitter state, as well as the currentCorrection_ variable.
     *  \param receiverState Assumed state of receiver.
     *  \param transmitterState Assumed state of transmitter.
     *  \return New value of the light-time estimate.
     */
    ObservationScalarType calculateNewLightTimeEstimate( const StateType& receiverState, const StateType& transmitterState )
    {
        currentIdealLightTime_ = ( receiverState - transmitterState ).segment( 0, 3 ).norm( ) /
                physical_constants::getSpeedOfLight< ObservationScalarType >( );

        return currentIdealLightTime_ + currentCorrection_;
    }

    //! Function to reset the currentCorrection_ variable during current iteration.
    /*!
     *  Function to reset the currentCorrection_ variable during current iteration, representing
     *  the sum of all corrections causing the light time to deviate from the Euclidean value.
     *  \param transmitterState State of transmitter.
     *  \param receiverState State of receiver.
     *  \param transmissionTime Time at transmission.
     *  \param receptionTime Time at reception.
     */
    void setTotalLightTimeCorrection(
            const StateType& transmitterState,
            const StateType& receiverState,
            const TimeType transmissionTime,
            const TimeType receptionTime,
            const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings )
    {
        std::vector< StateType > linkEndStates = { transmitterState, receiverState };
        std::vector< TimeType > linkEndTimes = { transmissionTime, receptionTime };
        unsigned int currentMultiLegTransmitterIndex = 0;

        setTotalLightTimeCorrection( linkEndStates, linkEndTimes, currentMultiLegTransmitterIndex, ancillarySettings );
    }

    void setTotalLightTimeCorrection(
            std::vector< StateType >& linkEndStates,
            std::vector< TimeType >& linkEndTimes,
            const unsigned int currentMultiLegTransmitterIndex,
            const std::shared_ptr< observation_models::ObservationAncillarySimulationSettings > ancillarySettings )
    {
        // Frequency-dependent corrections retrieve the frequency from the ancillary settings
        if( ancillarySettings == nullptr && doCorrectionsNeedFrequency( ) )
        {
            throw std::runtime_error(
                    "Error when computing light-time corrections: frequency-dependent corrections (e.g. ionosphere, solar corona) are "
                    "used, but no ancillary settings (containing the link frequencies) are available. Check that a transmitter "
                    "frequency is defined for the link, or that the observation model provides the frequencies." );
        }

        ObservationScalarType totalLightTimeCorrections = mathematical_constants::getFloatingInteger< ObservationScalarType >( 0 );

        std::vector< double > linkEndTimesDouble( linkEndTimes.size( ) );
        std::vector< Eigen::Vector6d > linkEndStatesDouble( linkEndStates.size( ) );
        for( unsigned int i = 0; i < linkEndTimesDouble.size( ); ++i )
        {
            linkEndTimesDouble.at( i ) = static_cast< double >( linkEndTimes.at( i ) );
            linkEndStatesDouble.at( i ) = linkEndStates.at( i ).template cast< double >( );
        }

        // Cache each correction's contribution; they are returned as `double` regardless of
        // `ObservationScalarType`. The cumulative total is then formed by widening to the
        // calculator's working precision.
        currentCorrectionComponents_.resize( correctionFunctions_.size( ) );
        for( unsigned int i = 0; i < correctionFunctions_.size( ); i++ )
        {
            const double singleCorrection = correctionFunctions_[ i ]->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                    linkEndStatesDouble, linkEndTimesDouble, currentMultiLegTransmitterIndex, ancillarySettings );
            currentCorrectionComponents_[ i ] = singleCorrection;
            totalLightTimeCorrections += static_cast< ObservationScalarType >( singleCorrection );
        }
        currentCorrection_ = totalLightTimeCorrections;
    }

private:
    void updateCurrentLinkEndStatesAndTimes( std::vector< TimeType >& linkEndsTimes,
                                             std::vector< StateType >& linkEndsStates,
                                             const unsigned int currentMultiLegTransmitterIndex,
                                             const TimeType receptionTime,
                                             const TimeType transmissionTime,
                                             const StateType receiverState,
                                             const StateType transmitterState )
    {
        linkEndsTimes.at( currentMultiLegTransmitterIndex + 1 ) = receptionTime;
        linkEndsTimes.at( currentMultiLegTransmitterIndex ) = transmissionTime;
        linkEndsStates.at( currentMultiLegTransmitterIndex + 1 ) = receiverState;
        linkEndsStates.at( currentMultiLegTransmitterIndex ) = transmitterState;
    }
};

template< typename ObservationScalarType = double, typename TimeType = double >
class FullLinkLightTimeCalculator
{
public:
    typedef Eigen::Matrix< ObservationScalarType, 6, 1 > StateType;

    FullLinkLightTimeCalculator(
            const std::vector< std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > > lightTimeCalculators,
            const std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria =
                    std::make_shared< LightTimeConvergenceCriteria >( ),
            const bool iterateMultiLegLightTime = true ):
        lightTimeCalculators_( lightTimeCalculators ), lightTimeConvergenceCriteria_( lightTimeConvergenceCriteria ),
        numberOfLinks_( lightTimeCalculators.size( ) ), numberOfLinkEnds_( lightTimeCalculators.size( ) + 1 ),
        hasDefaultLinkEndDelayFunctions_( false ), iterateMultiLegLightTime_( iterateMultiLegLightTime )
    {
        initializeFullLinkLightTimeCalculator( );
    }

    // Constructor for a single leg
    FullLinkLightTimeCalculator( const std::function< StateType( const TimeType ) > ephemerisOfTransmittingBody,
                                 const std::function< StateType( const TimeType ) > ephemerisOfReceivingBody,
                                 const std::vector< std::shared_ptr< LightTimeCorrection > > correctionFunctions =
                                         std::vector< std::shared_ptr< LightTimeCorrection > >( ),
                                 const std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria =
                                         std::make_shared< LightTimeConvergenceCriteria >( ) ):
        lightTimeConvergenceCriteria_( lightTimeConvergenceCriteria ), numberOfLinks_( 1 ), numberOfLinkEnds_( 2 ),
        hasDefaultLinkEndDelayFunctions_( false ), iterateMultiLegLightTime_( false )
    {
        lightTimeCalculators_.clear( );
        lightTimeCalculators_.push_back( std::make_shared< LightTimeCalculator< ObservationScalarType, TimeType > >(
                ephemerisOfTransmittingBody, ephemerisOfReceivingBody, correctionFunctions, lightTimeConvergenceCriteria ) );
        initializeFullLinkLightTimeCalculator( );
    }

    void resetLinkEndDelays( const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
                             const bool performFullComputation = true )
    {
        linkEndsDelays_.clear( );
        if( ancillarySettings != nullptr )
        {
            linkEndsDelays_ = ancillarySettings->getAncillaryDoubleVectorData( link_ends_delays, false );
        }

        if( !linkEndsDelays_.empty( ) )
        {
            // Delays vector not including delays at receiving and transmitting stations: set them to 0
            if( linkEndsDelays_.size( ) == numberOfLinkEnds_ - 2 )
            {
                linkEndsDelays_.insert( linkEndsDelays_.begin( ), 0.0 );
                linkEndsDelays_.push_back( 0.0 );
            }
            else if( linkEndsDelays_.size( ) != numberOfLinkEnds_ )
            {
                throw std::runtime_error( "Error when computing multi-leg light time: size of retransmission delays (" +
                                          std::to_string( linkEndsDelays_.size( ) ) + ") is invalid, should be " +
                                          std::to_string( numberOfLinkEnds_ ) + " or " + std::to_string( numberOfLinkEnds_ - 2 ) + "." );
            }

            if( hasDefaultLinkEndDelayFunctions_ )
            {
                for( unsigned int i = 1; i < numberOfLinkEnds_ - 1; i++ )
                {
                    if( defaultLinkEndDelayFunctions_.at( i ) != nullptr )
                    {
                        linkEndsDelays_.at( i ) = defaultLinkEndDelayFunctions_.at( i )( );
                    }
                }
            }
        }
        else
        {
            if( hasDefaultLinkEndDelayFunctions_ )
            {
                for( unsigned int i = 0; i < numberOfLinkEnds_; i++ )
                {
                    linkEndsDelays_.push_back(
                            defaultLinkEndDelayFunctions_.at( i ) == nullptr ? 0.0 : defaultLinkEndDelayFunctions_.at( i )( ) );
                }
            }
            else
            {
                for( unsigned int i = 0; i < numberOfLinkEnds_; i++ )
                {
                    linkEndsDelays_.push_back( 0.0 );
                }
            }
        }
    }

    void setDefaultLinkEndDelayFunctions( const std::vector< std::function< double( ) > >& defaultLinkEndDelayFunctions )
    {
        if( !defaultLinkEndDelayFunctions.empty( ) && defaultLinkEndDelayFunctions.size( ) != numberOfLinkEnds_ )
        {
            throw std::runtime_error( "Error when setting default link-end delay functions: size (" +
                                      std::to_string( defaultLinkEndDelayFunctions.size( ) ) +
                                      ") is inconsistent with number of link ends (" + std::to_string( numberOfLinkEnds_ ) + ")." );
        }
        defaultLinkEndDelayFunctions_ = defaultLinkEndDelayFunctions;
        hasDefaultLinkEndDelayFunctions_ = false;
        for( const auto& defaultLinkEndDelayFunction : defaultLinkEndDelayFunctions_ )
        {
            if( defaultLinkEndDelayFunction != nullptr )
            {
                hasDefaultLinkEndDelayFunctions_ = true;
                break;
            }
        }
    }

    void setStartLinkIndex( const LinkEndType linkEndAssociatedWithTime )
    {
        startLinkEndIndex_ = getNWayLinkIndexFromLinkEndType( linkEndAssociatedWithTime, numberOfLinkEnds_ );

        // If start is not at transmitter or receiver, compute and add retransmission delay.
        if( ( startLinkEndIndex_ != 0 ) && ( startLinkEndIndex_ != numberOfLinkEnds_ - 1 ) )
        {
            if( linkEndsDelays_.at( startLinkEndIndex_ ) != 0.0 )
            {
                throw std::runtime_error(
                        "Error when computing light time with reference link end that is not receiver or transmitter: "
                        "dealing with non-zero retransmission delays at the reference link end is not implemented. It "
                        "would require distinguishing between reception and transmission delays at the retransmitting link end." );
            }
        }
    }

    ObservationScalarType calculateLightTimeWithLinkEndsStates(
            const TimeType time,
            const LinkEndType linkEndAssociatedWithTime,
            std::vector< double >& linkEndsTimesOutput,
            std::vector< Eigen::Matrix< double, 6, 1 > >& linkEndsStatesOutput,
            const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr )
    {
        if( numberOfLinks_ == 1 )
        {
            resetLinkEndDelays( ancillarySettings, true );

            bool isTimeAtReception;
            if( linkEndAssociatedWithTime == receiver )
            {
                isTimeAtReception = true;
            }
            else if( linkEndAssociatedWithTime == transmitter )
            {
                isTimeAtReception = false;
            }
            else
            {
                throw std::runtime_error(
                        "Error when computing single-leg light time with FullLinkLightTimeCalculator: reference link end is invalid." );
            }

            StateType receiverState;
            StateType transmitterState;
            TimeType linkEndTime = isTimeAtReception ? time - linkEndsDelays_.at( 1 ) : time + linkEndsDelays_.at( 0 );
            ObservationScalarType lightTime = getSingleLegLightTimeCalculator( )->calculateLightTimeWithLinkEndsStates(
                    receiverState, transmitterState, linkEndTime, isTimeAtReception, ancillarySettings );
            ObservationScalarType totalSignalTime =
                    lightTime + static_cast< ObservationScalarType >( linkEndsDelays_.at( 0 ) + linkEndsDelays_.at( 1 ) );

            linkEndsTimesOutput.clear( );
            linkEndsStatesOutput.clear( );
            if( isTimeAtReception )
            {
                linkEndsTimesOutput.push_back( static_cast< double >( linkEndTime - lightTime ) );
                linkEndsTimesOutput.push_back( static_cast< double >( linkEndTime ) );
            }
            else
            {
                linkEndsTimesOutput.push_back( static_cast< double >( linkEndTime ) );
                linkEndsTimesOutput.push_back( static_cast< double >( linkEndTime + lightTime ) );
            }
            linkEndsStatesOutput.push_back( transmitterState.template cast< double >( ) );
            linkEndsStatesOutput.push_back( receiverState.template cast< double >( ) );
            currentLinkEndTimes_ = isTimeAtReception
                    ? std::vector< TimeType >( { static_cast< TimeType >( linkEndTime - lightTime ), linkEndTime } )
                    : std::vector< TimeType >( { linkEndTime, static_cast< TimeType >( linkEndTime + lightTime ) } );
            return totalSignalTime;
        }

        resetLinkEndDelays( ancillarySettings, true );
        setStartLinkIndex( linkEndAssociatedWithTime );

        // Initialize vectors with states and times
        std::vector< TimeType > linkEndTimes( 2 * numberOfLinks_, TUDAT_NAN );
        std::vector< StateType > linkEndStates( 2 * numberOfLinks_, StateType::Constant( TUDAT_NAN ) );

        // Get initial estimate of light time
        ObservationScalarType previousLightTimeEstimate;

        // If multi-leg iterations are required, then compute the light time without corrections (because some
        // corrections depend on the state/time at other legs)
        if( iterateMultiLegLightTime_ )
        {
            previousLightTimeEstimate = calculateMultiLegLightTimeEstimate( time, linkEndTimes, linkEndStates, ancillarySettings, false );
        }
        // If none of the legs' light-times depends on the other legs, directly compute the first light time estimate with
        // corrections
        else
        {
            previousLightTimeEstimate = calculateMultiLegLightTimeEstimate( time, linkEndTimes, linkEndStates, ancillarySettings, true );
        }

        ObservationScalarType newLightTimeEstimate = previousLightTimeEstimate;

        // Iterate light times only if necessary, i.e. don't iterate if the model is constituted by a single leg or if
        // it is consituted by multiple legs but doesn't require multiple leg iterations.
        iterationCounter_ = 0;
        if( numberOfLinks_ == 1 || !iterateMultiLegLightTime_ )
        {
            newLightTimeEstimate = previousLightTimeEstimate;
        }
        else
        {
            bool isToleranceReached = false;

            while( !isToleranceReached )
            {
                newLightTimeEstimate = calculateMultiLegLightTimeEstimate( time, linkEndTimes, linkEndStates, ancillarySettings, true );

                isToleranceReached = isMultiLegLightTimeSolutionConverged(
                        lightTimeConvergenceCriteria_, previousLightTimeEstimate, newLightTimeEstimate, iterationCounter_, time );

                // Update light time for next iteration
                previousLightTimeEstimate = newLightTimeEstimate;

                ++iterationCounter_;
            }
        }

        // Save output
        linkEndsTimesOutput.clear( );
        linkEndsStatesOutput.clear( );
        linkEndsTimesOutput.resize( 2 * numberOfLinks_ );
        linkEndsStatesOutput.resize( 2 * numberOfLinks_ );
        for( unsigned int i = 0; i < linkEndTimes.size( ); ++i )
        {
            linkEndsStatesOutput.at( i ) = linkEndStates.at( i ).template cast< double >( );
            linkEndsTimesOutput.at( i ) = linkEndTimes.at( i );
        }
        currentLinkEndTimes_ = linkEndTimes;
        return newLightTimeEstimate;
    }

    ObservationScalarType calculateFirstIterationLightTime( const TimeType time, const LinkEndType linkEndAssociatedWithTime )
    {
        resetLinkEndDelays( nullptr, false );
        setStartLinkIndex( linkEndAssociatedWithTime );

        // Initialize vectors with states and times
        std::vector< TimeType > linkEndTimes( 2 * numberOfLinks_, TUDAT_NAN );
        std::vector< StateType > linkEndStates( 2 * numberOfLinks_, StateType::Constant( TUDAT_NAN ) );

        // Get initial estimate of light time
        ObservationScalarType previousLightTimeEstimate;

        return calculateMultiLegLightTimeEstimate( time, linkEndTimes, linkEndStates, nullptr, false );
    }

    ObservationScalarType getTotalIdealLightTime( )
    {
        ObservationScalarType lightTime = 0;
        for( unsigned int i = 0; i < lightTimeCalculators_.size( ); ++i )
        {
            lightTime += lightTimeCalculators_.at( i )->getCurrentIdealLightTime( );
        }
        return lightTime;
    }

    ObservationScalarType getTotalLightTimeCorrections( )
    {
        ObservationScalarType lightTimeCorrections = 0;
        for( unsigned int i = 0; i < lightTimeCalculators_.size( ); ++i )
        {
            lightTimeCorrections += lightTimeCalculators_.at( i )->getCurrentLightTimeCorrection( );
        }
        return lightTimeCorrections;
    }

    std::vector< std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > > getLightTimeCalculators( )
    {
        return lightTimeCalculators_;
    }

    //! Link-end times of the last call to calculateLightTimeWithLinkEndsStates, in TimeType (the output argument there is double)
    const std::vector< TimeType >& getCurrentLinkEndTimes( ) const
    {
        return currentLinkEndTimes_;
    }

    bool isSingleLegCalculator( ) const
    {
        return numberOfLinks_ == 1;
    }

    std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > getSingleLegLightTimeCalculator(
            const unsigned int legIndex = 0 ) const
    {
        if( legIndex >= lightTimeCalculators_.size( ) || lightTimeCalculators_.at( legIndex ) == nullptr )
        {
            throw std::runtime_error( "Error when retrieving single-leg light-time calculator: leg index is invalid." );
        }
        return lightTimeCalculators_.at( legIndex );
    }

    unsigned int getNumberOfMultiLegIterations( )
    {
        return iterationCounter_;
    }

    bool getIterateMultiLegLightTime( )
    {
        return iterateMultiLegLightTime_;
    }

    bool doCorrectionsNeedFrequency( )
    {
        return correctionsNeedFrequency_;
    }

private:
    void initializeFullLinkLightTimeCalculator( )
    {
        correctionsNeedFrequency_ = false;
        for( unsigned int i = 0; i < lightTimeCalculators_.size( ); i++ )
        {
            if( lightTimeCalculators_.at( i )->doCorrectionsNeedFrequency( ) )
            {
                correctionsNeedFrequency_ = true;
            }
        }
    }

    ObservationScalarType calculateMultiLegLightTimeEstimate(
            const TimeType time,
            std::vector< TimeType >& linkEndTimes,
            std::vector< StateType >& linkEndStates,
            const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr,
            bool computeLightTimeCorrections = true )
    {
        // Define objects to keep light times
        ObservationScalarType totalLightTime = 0.0;
        ObservationScalarType currentLightTime;

        // Initialize light time with initial delay
        totalLightTime += linkEndsDelays_.at( startLinkEndIndex_ );

        // Define 'current reception time': time at the receiving antenna
        TimeType currentLinkEndReceptionTime = time - linkEndsDelays_.at( startLinkEndIndex_ );

        // Move 'backwards' from reference link end to transmitter.
        for( unsigned int currentDownIndex = startLinkEndIndex_; currentDownIndex > 0; --currentDownIndex )
        {
            unsigned int transmitterIndex = 2 * ( currentDownIndex - 1 );
            currentLightTime = lightTimeCalculators_.at( currentDownIndex - 1 )
                                       ->calculateLightTimeWithMultiLegLinkEndsStates( linkEndStates,
                                                                                       linkEndTimes,
                                                                                       currentLinkEndReceptionTime,
                                                                                       true,
                                                                                       transmitterIndex,
                                                                                       ancillarySettings,
                                                                                       computeLightTimeCorrections );

            // If an additional leg is required, retrieve retransmission delay and update current time
            currentLightTime += linkEndsDelays_.at( currentDownIndex - 1 );
            currentLinkEndReceptionTime -= currentLightTime;

            // Add computed light-time to total time and move to next leg
            totalLightTime += currentLightTime;
        }

        // Define 'current transmission time': time at the transmitting antenna
        TimeType currentLinkEndTransmissionTime = time + linkEndsDelays_.at( startLinkEndIndex_ );

        // Move 'forwards' from reference link end to receiver.
        for( unsigned int currentUpIndex = startLinkEndIndex_; currentUpIndex < numberOfLinkEnds_ - 1; ++currentUpIndex )
        {
            unsigned int transmitterIndex = 2 * currentUpIndex;
            currentLightTime = lightTimeCalculators_.at( currentUpIndex )
                                       ->calculateLightTimeWithMultiLegLinkEndsStates( linkEndStates,
                                                                                       linkEndTimes,
                                                                                       currentLinkEndTransmissionTime,
                                                                                       false,
                                                                                       transmitterIndex,
                                                                                       ancillarySettings,
                                                                                       computeLightTimeCorrections );

            // If an additional leg is required, retrieve retransmission delay and update current time
            currentLightTime += linkEndsDelays_.at( currentUpIndex + 1 );

            currentLinkEndTransmissionTime += currentLightTime;

            // Add computed light-time to total time and move to next leg
            totalLightTime += currentLightTime;
        }

        return totalLightTime;
    }

    std::vector< std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > > lightTimeCalculators_;

    std::shared_ptr< LightTimeConvergenceCriteria > lightTimeConvergenceCriteria_;

    //! Number of links in multi-leg light-time model
    const unsigned int numberOfLinks_;

    //! Number of link ends in multi-leg light-time model (=number of links + 1)
    const unsigned int numberOfLinkEnds_;

    std::vector< double > linkEndsDelays_;

    std::vector< TimeType > currentLinkEndTimes_;

    std::vector< std::function< double( ) > > defaultLinkEndDelayFunctions_;

    bool hasDefaultLinkEndDelayFunctions_;

    unsigned int startLinkEndIndex_;

    unsigned int iterationCounter_;

    std::vector< std::vector< unsigned int > > singleLegIterationsPerMultiLegIteration_;

    const bool iterateMultiLegLightTime_;

    bool correctionsNeedFrequency_;
};

}  // namespace observation_models
}  // namespace tudat

#endif  // TUDAT_LIGHT_TIME_SOLUTIONS_H
