/*    Copyright (c) 2010-2023, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    References:
 *          T. Moyer (2000), Formulation for Observed and Computed Values of Deep Space Network Data Types for Navigation,
 *              DEEP SPACE COMMUNICATIONS AND NAVIGATION SERIES, JPL/NASA
 */

#ifndef TUDAT_DSNNWAYAVERAGEDDOPPLEROBSERVATIONMODEL_H
#define TUDAT_DSNNWAYAVERAGEDDOPPLEROBSERVATIONMODEL_H

#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "tudat/astro/ground_stations/groundStationState.h"
#include "tudat/astro/ground_stations/transmittingFrequencies.h"
#include "tudat/astro/observation_models/observableTypes.h"
#include "tudat/astro/basic_astro/frequencyBands.h"
#include "tudat/astro/observation_models/linkEndMotionQuadrature.h"
#include "tudat/astro/observation_models/nWayRangeObservationModel.h"
#include "tudat/astro/observation_models/transmissionFrequencyInterface.h"

namespace tudat
{

namespace observation_models
{

/*! Calculate the scaling factor for computing partials via DifferencedObservablePartial.
 *
 * Calculate the scaling factor for computing partials via DifferencedObservablePartial, for DSN n-way Doppler
 * observations. The scaling factor are selected according to eq. 13-59 of Moyer(2000).
 * The scaling factor depends on whether it is the first or the second partial being calculated. In
 * DifferencedObservablePartial, the first partial is multiplied by -1, hence here corresponds to the start of the
 * integration interval. The second partial is multiplied by +1, hence here corresponds to the end of the
 * integration interval.
 *
 * @param receivedFrequencyFunction Function returning the frequency received at the receiver (transmitted frequency
 *      multiplied by the turnaround ratios), as a function of the frequency bands and the transmission time in UTC.
 * @param subtractDopplerSignature Boolean indicating whether the Doppler signature is subtracted from the reference
 *      frequency in the observable (determines the sign of the scaling factor).
 * @param timeScaleConverter Object converting the transmission time (TDB) to UTC, at which the frequency is evaluated.
 * @param referenceLinkEnd Link end at which given time is valid, i.e. link end for which associated time
 *      is kept constant (to input value)
 * @param linkEndStates List of states at each link end during observation.
 * @param linkEndTimes List of times at each link end during observation.
 * @param ancillarySettings Observation ancillary simulation settings.
 * @param isFirstPartial Boolean indicating whether the scaling factor should be computed for the first (true) or
 *      second (false) partial.
 * @return Scaling factor
 */
template< typename ObservationScalarType >
inline double getDsnNWayAveragedDopplerScalingFactor(
        const std::function< double( std::vector< basic_astrodynamics::FrequencyBands > frequencyBands, double time ) >
                receivedFrequencyFunction,
        const bool subtractDopplerSignature,
        const std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter > timeScaleConverter,
        const observation_models::LinkEndType referenceLinkEnd,
        const std::vector< Eigen::Vector6d >& linkEndStates,
        const std::vector< double >& linkEndTimes,
        const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings,
        const bool isFirstPartial )
{
    double integrationTime;
    std::vector< basic_astrodynamics::FrequencyBands > frequencyBands;
    try
    {
        integrationTime = ancillarySettings->getAncillaryDoubleData( doppler_integration_time );
        frequencyBands = basic_astrodynamics::convertDoubleVectorToFrequencyBands(
                ancillarySettings->getAncillaryDoubleVectorData( frequency_bands ) );
    }
    catch( std::runtime_error& caughtException )
    {
        throw std::runtime_error( "Error when retrieving integration ancillary settings for DSN N-way averaged Doppler observable: " +
                                  std::string( caughtException.what( ) ) );
    }

    double transmissionTime;
    if( referenceLinkEnd == receiver )
    {
        if( isFirstPartial )
        {
            transmissionTime = linkEndTimes.at( 0 );
        }
        else
        {
            transmissionTime = linkEndTimes.at( 4 );
        }
    }
    //    else if ( referenceLinkEnd == transmitter )
    //    {
    //        if ( isFirstPartial )
    //        {
    //            transmissionTime = linkEndTimes.at( 3 );
    //        }
    //        else
    //        {
    //            transmissionTime = linkEndTimes.at( 7 );
    //        }
    //    }
    else
    {
        throw std::runtime_error( "Error when getting DSN N-way Doppler partials scaling factor: the selected reference link end (" +
                                  getLinkEndTypeString( referenceLinkEnd ) + ") is not valid." );
    }
    const double utcTransmissionTime = timeScaleConverter->getCurrentTime< double >(
            basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, transmissionTime, Eigen::Vector3d::Zero( ) );
    double frequency = receivedFrequencyFunction( frequencyBands, utcTransmissionTime );

    // Moyer (2000), eq. 13-59
    return ( subtractDopplerSignature ? mathematical_constants::getFloatingInteger< ObservationScalarType >( 1.0 )
                                      : mathematical_constants::getFloatingInteger< ObservationScalarType >( -1.0 ) ) *
            frequency / integrationTime / physical_constants::getSpeedOfLight< double >( );
}

template< typename ObservationScalarType = double, typename TimeType = Time >
class DsnNWayAveragedDopplerObservationModel : public ObservationModel< 1, ObservationScalarType, TimeType >
{
public:
    typedef Eigen::Matrix< ObservationScalarType, 6, 1 > StateType;

    using ObservationModel< 1, ObservationScalarType, TimeType >::turnaroundRatio_;
    using ObservationModel< 1, ObservationScalarType, TimeType >::timeScaleConverter_;
    using ObservationModel< 1, ObservationScalarType, TimeType >::frequencyInterpolator_;

    /*! Constructor.
     *
     * @param linkEnds Map of the linkEnds defining the observation model
     * @param arcStartObservationModel N-way range observation model associated with the start of the Doppler integration time.
     * @param arcEndObservationModel N-way range observation model associated with the end of the Doppler integration time.
     * @param bodyWithGroundStations Body object where the ground stations are located.
     * @param observationBiasCalculator Object for calculating (system-dependent) errors in the
     *  observable, i.e. deviations from the physically ideal observable between reference points (default none).
     */
    DsnNWayAveragedDopplerObservationModel(
            const LinkEnds& linkEnds,
            const std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > arcStartObservationModel,
            const std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > arcEndObservationModel,
            const std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmittingFrequencyCalculator,
            const std::function< double( basic_astrodynamics::FrequencyBands uplinkBand,
                                         basic_astrodynamics::FrequencyBands downlinkBand ) >& turnaroundRatio,
            const std::shared_ptr< ObservationBias< 1 > > observationBiasCalculator = nullptr,
            const std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > > groundStationStates =
                    std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > >( ),
            const bool subtractDopplerSignature = true ):
        ObservationModel< 1, ObservationScalarType, TimeType >(
                dsn_n_way_averaged_doppler,
                linkEnds,
                observationBiasCalculator,
                std::vector< std::shared_ptr< FullLinkLightTimeCalculator< ObservationScalarType, TimeType > > >{
                        arcStartObservationModel->getFullLinkLightTimeCalculator( ),
                        arcEndObservationModel->getFullLinkLightTimeCalculator( ) } ),
        arcStartObservationModel_( arcStartObservationModel ), arcEndObservationModel_( arcEndObservationModel ),
        numberOfLinkEnds_( linkEnds.size( ) ), stationStates_( groundStationStates ), subtractDopplerSignature_( subtractDopplerSignature ),
        checkLightTimeCorrectionFallbacks_( doLightTimeCorrectionsHaveFallback( arcStartObservationModel->getLightTimeCalculators( ) ) )
    {
        this->setFrequencyInterpolatorAndTurnaroundRatio( transmittingFrequencyCalculator, turnaroundRatio );
        if( !std::is_same< Time, TimeType >::value )
        {
            //            std::cerr<<
            //                    "Warning when defining DSN N-way averaged Doppler observation model: the selected time type "
            //                    "is not valid, using it would lead to large numerical errors."<<std::endl;
        }

        if( numberOfLinkEnds_ != 3 )
        {
            throw std::runtime_error(
                    "Error when defining DSN N-way averaged Doppler observation model: model allows exactly 3 link ends, " +
                    std::to_string( numberOfLinkEnds_ ) + "were selected." );
        }
    }

    //! Destructor
    ~DsnNWayAveragedDopplerObservationModel( ) {}

    /*! Function to compute DSN n-way Doppler observation at given time.
     *
     * Function to compute DSN n-way Doppler observation at given time. Only implemented for receiver as the
     * linkEndAssociatedWithTime. Computes the observable according to section 13.3.2.2 of Moyer (2000).
     *
     * @param time Time at which observable is to be evaluated.
     * @param linkEndAssociatedWithTime Link end at which given time is valid, i.e. link end for which associated time
     *  is kept constant (to input value)
     * @param linkEndTimes List of times at each link end during observation.
     * @param linkEndStates List of states at each link end during observation.
     * @param ancillarySettings Observation ancillary simulation settings.
     * @return Observation value.
     */
    Eigen::Matrix< ObservationScalarType, 1, 1 > computeIdealObservationsWithLinkEndData(
            const TimeType time,
            const LinkEndType linkEndAssociatedWithTime,
            std::vector< double >& linkEndTimes,
            std::vector< Eigen::Matrix< double, 6, 1 > >& linkEndStates,
            const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr ) override
    {
        // Check if selected reference link end is valid
        if( linkEndAssociatedWithTime != receiver )
        {
            throw std::runtime_error( "Error when computing DSN N-way Doppler observables: the selected reference link end (" +
                                      getLinkEndTypeString( linkEndAssociatedWithTime ) + ") is not valid." );
        }
        // Check if ancillary settings were provided
        if( ancillarySettings == nullptr )
        {
            throw std::runtime_error( "Error when simulating n-way DSN averaged Doppler observable; no ancillary settings found. " );
        }

        std::vector< double > arcStartLinkEndTimes;
        std::vector< Eigen::Matrix< double, 6, 1 > > arcStartLinkEndStates;
        std::vector< double > arcEndLinkEndTimes;
        std::vector< Eigen::Matrix< double, 6, 1 > > arcEndLinkEndStates;

        TimeType integrationTime;
        ObservationScalarType referenceFrequency;
        std::vector< basic_astrodynamics::FrequencyBands > frequencyBands;
        basic_astrodynamics::FrequencyBands referenceUplinkBand;
        try
        {
            integrationTime = ancillarySettings->getAncillaryDoubleData( doppler_integration_time );
            referenceFrequency = ancillarySettings->getAncillaryDoubleData( doppler_reference_frequency );
            frequencyBands = basic_astrodynamics::convertDoubleVectorToFrequencyBands(
                    ancillarySettings->getAncillaryDoubleVectorData( frequency_bands ) );
            referenceUplinkBand = basic_astrodynamics::convertDoubleToFrequencyBand(
                    ancillarySettings->getAncillaryDoubleData( reception_reference_frequency_band ) );
        }
        catch( std::runtime_error& caughtException )
        {
            throw std::runtime_error( "Error when retrieving ancillary settings for DSN N-way averaged Doppler observable: " +
                                      std::string( caughtException.what( ) ) );
        }

        if( frequencyBands.size( ) != numberOfLinkEnds_ - 1 )
        {
            throw std::runtime_error(
                    "Error when retrieving frequency bands ancillary settings for DSN N-way averaged Doppler observable: "
                    "size (" +
                    std::to_string( frequencyBands.size( ) ) + ") is inconsistent with number of links (" +
                    std::to_string( numberOfLinkEnds_ - 1 ) + ")." );
        }
        basic_astrodynamics::FrequencyBands uplinkBand = frequencyBands.at( 0 );
        basic_astrodynamics::FrequencyBands downlinkBand = frequencyBands.at( 1 );

        // Set approximate up- and down-link frequencies.
        ObservationScalarType currentTurnAroundRatio = static_cast< ObservationScalarType >( turnaroundRatio_( uplinkBand, downlinkBand ) );
        ObservationScalarType currentReferenceTurnAroundRatio =
                static_cast< ObservationScalarType >( turnaroundRatio_( referenceUplinkBand, downlinkBand ) );

        Eigen::Vector3d nominalReceivingStationState = ( stationStates_.count( receiver ) == 0 )
                ? Eigen::Vector3d::Zero( )
                : stationStates_.at( receiver )->getNominalCartesianPosition( );
        TimeType utcTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, time, nominalReceivingStationState );

        TimeType receptionUtcStartTime = utcTime - integrationTime / 2.0;
        TimeType receptionUtcEndTime = utcTime + integrationTime / 2.0;

        TimeType receptionTdbStartTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::utc_scale, basic_astrodynamics::tdb_scale, receptionUtcStartTime, nominalReceivingStationState );
        TimeType receptionTdbEndTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::utc_scale, basic_astrodynamics::tdb_scale, receptionUtcEndTime, nominalReceivingStationState );

        // Length (TDB) of the count at the receiver, from the count time, not from the count edges (see computeTdbMinusUtcChange)
        const ObservationScalarType receptionTdbIntervalLength = static_cast< ObservationScalarType >( integrationTime ) +
                computeTdbMinusUtcChange( receptionTdbStartTime,
                                          receptionTdbEndTime,
                                          receptionUtcStartTime,
                                          receptionUtcEndTime,
                                          nominalReceivingStationState );

        Eigen::Vector3d nominalTransmittingStationState = ( stationStates_.count( transmitter ) == 0 )
                ? Eigen::Vector3d::Zero( )
                : stationStates_.at( transmitter )->getNominalCartesianPosition( );

        // Compute light times at the start and end of the integration time
        if( checkLightTimeCorrectionFallbacks_ )
        {
            resetLightTimeCorrectionFallbacks( arcStartObservationModel_->getLightTimeCalculators( ) );
            resetLightTimeCorrectionFallbacks( arcEndObservationModel_->getLightTimeCalculators( ) );
        }
        TimeType startLightTime = computeArcLightTime( arcStartObservationModel_,
                                                       receptionTdbStartTime,
                                                       linkEndAssociatedWithTime,
                                                       ancillarySettings,
                                                       currentTurnAroundRatio,
                                                       arcStartLinkEndTimes,
                                                       arcStartLinkEndStates );
        TimeType endLightTime = computeArcLightTime( arcEndObservationModel_,
                                                     receptionTdbEndTime,
                                                     linkEndAssociatedWithTime,
                                                     ancillarySettings,
                                                     currentTurnAroundRatio,
                                                     arcEndLinkEndTimes,
                                                     arcEndLinkEndStates );

        // If a light-time correction used its fallback model at only one of the start and end (e.g. at the edge of measured
        // tropospheric data), recompute with the fallback model forced at both. The forcing remains set until the next call of this
        // function.
        if( checkLightTimeCorrectionFallbacks_ &&
            forceConsistentLightTimeCorrectionFallbacks( arcStartObservationModel_->getLightTimeCalculators( ),
                                                         arcEndObservationModel_->getLightTimeCalculators( ) ) )
        {
            startLightTime = computeArcLightTime( arcStartObservationModel_,
                                                  receptionTdbStartTime,
                                                  linkEndAssociatedWithTime,
                                                  ancillarySettings,
                                                  currentTurnAroundRatio,
                                                  arcStartLinkEndTimes,
                                                  arcStartLinkEndStates );
            endLightTime = computeArcLightTime( arcEndObservationModel_,
                                                receptionTdbEndTime,
                                                linkEndAssociatedWithTime,
                                                ancillarySettings,
                                                currentTurnAroundRatio,
                                                arcEndLinkEndTimes,
                                                arcEndLinkEndStates );
        }

        // Change of the light time over the count from the link-end displacements, instead of differencing the two light times,
        // whose rounding dominates the numerical error at short count times
        ObservationScalarType lightTimeChange = static_cast< ObservationScalarType >( endLightTime - startLightTime );
        if( linkEndMotionQuadrature_ != nullptr && static_cast< double >( integrationTime ) < maximumLinkEndMotionCountTime_ )
        {
            lightTimeChange = computeLightTimeChange( receptionTdbIntervalLength, arcStartLinkEndStates );
            endLightTime = startLightTime + lightTimeChange;
        }

        // Moyer (2000), eqs. 13-52 and 13-53
        TimeType transmissionTdbStartTime = receptionTdbStartTime - startLightTime;
        TimeType transmissionTdbEndTime = receptionTdbEndTime - endLightTime;

        TimeType transmissionUtcStartTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, transmissionTdbStartTime, nominalTransmittingStationState );
        TimeType transmissionUtcEndTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, transmissionTdbEndTime, nominalTransmittingStationState );

        // Length (UTC) of the count at the transmitter, from the length at the receiver, not from the count edges
        const ObservationScalarType transmissionUtcIntervalLength = receptionTdbIntervalLength - lightTimeChange -
                computeTdbMinusUtcChange( transmissionTdbStartTime,
                                          transmissionTdbEndTime,
                                          transmissionUtcStartTime,
                                          transmissionUtcEndTime,
                                          nominalTransmittingStationState );

        // Frequency integral between the count edges, corrected to the length of the count: the edges are rounded to the resolution
        // of TimeType (4.5E-13 s where long double is double), which would enter the observable as frequency x rounding / count time
        ObservationScalarType transmitterFrequencyIntegral =
                frequencyInterpolator_->template getTemplatedFrequencyIntegral< ObservationScalarType, TimeType >(
                        transmissionUtcStartTime, transmissionUtcEndTime, uplinkBand ) +
                frequencyInterpolator_->template getTemplatedCurrentFrequency< ObservationScalarType, TimeType >( transmissionUtcEndTime,
                                                                                                                  uplinkBand ) *
                        ( transmissionUtcIntervalLength -
                          static_cast< ObservationScalarType >( transmissionUtcEndTime - transmissionUtcStartTime ) );

        // Moyer (2000), eq. 13-54
        Eigen::Matrix< ObservationScalarType, 1, 1 > observation =
                ( Eigen::Matrix< ObservationScalarType, 1, 1 >( ) << currentReferenceTurnAroundRatio * referenceFrequency +
                          ( subtractDopplerSignature_ ? mathematical_constants::getFloatingInteger< ObservationScalarType >( -1.0 )
                                                      : mathematical_constants::getFloatingInteger< ObservationScalarType >( 1.0 ) ) *
                                  currentTurnAroundRatio / static_cast< ObservationScalarType >( integrationTime ) *
                                  transmitterFrequencyIntegral )
                        .finished( );

        linkEndTimes.clear( );
        linkEndStates.clear( );
        linkEndTimes.resize( 4 * ( numberOfLinkEnds_ - 1 ) );
        linkEndStates.resize( 4 * ( numberOfLinkEnds_ - 1 ) );

        for( unsigned int i = 0; i < 2 * ( numberOfLinkEnds_ - 1 ); i++ )
        {
            linkEndTimes[ i ] = arcStartLinkEndTimes[ i ];
            linkEndTimes[ i + 2 * ( numberOfLinkEnds_ - 1 ) ] = arcEndLinkEndTimes[ i ];

            linkEndStates[ i ] = arcStartLinkEndStates[ i ];
            linkEndStates[ i + 2 * ( numberOfLinkEnds_ - 1 ) ] = arcEndLinkEndStates[ i ];
        }

        return observation;
    }

    // Function to retrieve the arc end observation model
    std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > getArcEndObservationModel( )
    {
        return arcEndObservationModel_;
    }

    // Function to retrieve the arc start observation model
    std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > getArcStartObservationModel( )
    {
        return arcStartObservationModel_;
    }

    bool getSubtractDopplerSignature( )
    {
        return subtractDopplerSignature_;
    }

    /*! Set the computation of the link-end displacements over the count, used to compute the light-time change over counts
     * shorter than maximumCountTime (s) without differencing the two light times, whose rounding dominates the numerical error at
     * short count times
     */
    void setLinkEndMotionQuadrature( const std::shared_ptr< LinkEndMotionQuadrature > linkEndMotionQuadrature,
                                     const double maximumCountTime )
    {
        linkEndMotionQuadrature_ = linkEndMotionQuadrature;
        maximumLinkEndMotionCountTime_ = maximumCountTime;
    }

    std::map< std::pair< LinkEndType, LinkEndType >, std::vector< std::shared_ptr< LightTimeCalculatorBase > > >
    getLegLightTimeCalculators( ) const override
    {
        std::map< std::pair< LinkEndType, LinkEndType >, std::vector< std::shared_ptr< LightTimeCalculatorBase > > > legMap =
                arcStartObservationModel_->getLegLightTimeCalculators( );
        const std::map< std::pair< LinkEndType, LinkEndType >, std::vector< std::shared_ptr< LightTimeCalculatorBase > > > endLegMap =
                arcEndObservationModel_->getLegLightTimeCalculators( );
        for( const auto& endLegEntry : endLegMap )
        {
            legMap[ endLegEntry.first ].insert(
                    legMap[ endLegEntry.first ].end( ), endLegEntry.second.begin( ), endLegEntry.second.end( ) );
        }
        return legMap;
    }

private:
    /*! Change of TDB - UTC at a station from the start to the end of a count, without differencing the count edges, whose rounding
     * to the resolution of TimeType would remain in the result. The change of TDB - TT is evaluated directly. The change of TT - UTC
     * over a count is normally zero; where the edges show a change well above their rounding (1E-9 s), it is used as is.
     */
    ObservationScalarType computeTdbMinusUtcChange( const TimeType tdbStartTime,
                                                    const TimeType tdbEndTime,
                                                    const TimeType utcStartTime,
                                                    const TimeType utcEndTime,
                                                    const Eigen::Vector3d& stationPosition )
    {
        const ObservationScalarType tdbMinusTtChange = static_cast< ObservationScalarType >(
                timeScaleConverter_->getTDBminusTT( static_cast< double >( tdbEndTime ), stationPosition ) -
                timeScaleConverter_->getTDBminusTT( static_cast< double >( tdbStartTime ), stationPosition ) );
        const ObservationScalarType ttMinusUtcChange =
                static_cast< ObservationScalarType >( ( tdbEndTime - utcEndTime ) - ( tdbStartTime - utcStartTime ) ) - tdbMinusTtChange;
        return tdbMinusTtChange + ( std::fabs( ttMinusUtcChange ) > 1.0E-9 ? ttMinusUtcChange : 0.0 );
    }

    // Function to compute the light time of the start or end of the Doppler integration time, setting the frequencies (for
    // ionosphere/corona) if needed
    TimeType computeArcLightTime( const std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > arcObservationModel,
                                  const TimeType receptionTdbTime,
                                  const LinkEndType linkEndAssociatedWithTime,
                                  const std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings,
                                  const ObservationScalarType turnAroundRatio,
                                  std::vector< double >& arcLinkEndTimes,
                                  std::vector< Eigen::Matrix< double, 6, 1 > >& arcLinkEndStates )
    {
        if( arcObservationModel->getFullLinkLightTimeCalculator( )->doCorrectionsNeedFrequency( ) )
        {
            setTransmissionReceptionFrequencies( arcObservationModel->getFullLinkLightTimeCalculator( ),
                                                 timeScaleConverter_,
                                                 frequencyInterpolator_,
                                                 receptionTdbTime,
                                                 linkEndAssociatedWithTime,
                                                 ancillarySettings,
                                                 turnAroundRatio );
        }
        return arcObservationModel->computeIdealObservationsWithLinkEndData(
                       receptionTdbTime, linkEndAssociatedWithTime, arcLinkEndTimes, arcLinkEndStates, ancillarySettings )( 0, 0 ) /
                physical_constants::getSpeedOfLight< ObservationScalarType >( );
    }

    /*! Change of the light time (with corrections) between the signals received at the start and at the end of the count,
     * without differencing the two light times (see LinkEndMotionQuadrature).
     */
    ObservationScalarType computeLightTimeChange( const ObservationScalarType receptionIntervalLength,
                                                  const std::vector< Eigen::Matrix< double, 6, 1 > >& arcStartLinkEndStates )
    {
        // Per leg, change over the count of the light time (with corrections) and of its corrections
        std::vector< std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > > startLegs =
                arcStartObservationModel_->getLightTimeCalculators( );
        std::vector< std::shared_ptr< LightTimeCalculator< ObservationScalarType, TimeType > > > endLegs =
                arcEndObservationModel_->getLightTimeCalculators( );
        std::vector< double > legLightTimeChanges( startLegs.size( ) );
        std::vector< double > legCorrectionChanges( startLegs.size( ) );
        for( unsigned int leg = 0; leg < startLegs.size( ); leg++ )
        {
            legCorrectionChanges.at( leg ) = static_cast< double >( endLegs.at( leg )->getCurrentLightTimeCorrection( ) -
                                                                    startLegs.at( leg )->getCurrentLightTimeCorrection( ) );
            legLightTimeChanges.at( leg ) = static_cast< double >( endLegs.at( leg )->getCurrentIdealLightTime( ) -
                                                                   startLegs.at( leg )->getCurrentIdealLightTime( ) ) +
                    legCorrectionChanges.at( leg );
        }

        // Link-end times of the signal received at the start of the count
        const std::vector< TimeType >& startLinkEndTimes =
                arcStartObservationModel_->getFullLinkLightTimeCalculator( )->getCurrentLinkEndTimes( );

        return linkEndMotionQuadrature_->computeLightTimeChange(
                static_cast< double >( receptionIntervalLength ),
                legLightTimeChanges,
                legCorrectionChanges,
                std::vector< Time >( startLinkEndTimes.begin( ), startLinkEndTimes.end( ) ),
                arcStartLinkEndStates );
    }

    // Light-time change over the count from the link-end motion (see setLinkEndMotionQuadrature); nullptr: light times differenced
    std::shared_ptr< LinkEndMotionQuadrature > linkEndMotionQuadrature_;

    // Count time (s) below which linkEndMotionQuadrature_ is used
    double maximumLinkEndMotionCountTime_ = 0.0;

    // N-way range observation model associated with the start of the Doppler integration time.
    std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > arcStartObservationModel_;

    // N-way range observation model associated with the end of the Doppler integration time.
    std::shared_ptr< NWayRangeObservationModel< ObservationScalarType, TimeType > > arcEndObservationModel_;

    // Number of link ends
    unsigned int numberOfLinkEnds_;

    std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > > stationStates_;

    bool subtractDopplerSignature_;

    // Boolean denoting whether any light-time correction has a fallback model, for which consistency between start and end of the
    // integration time is to be checked
    bool checkLightTimeCorrectionFallbacks_;
};

}  // namespace observation_models

}  // namespace tudat

#endif  // TUDAT_DSNNWAYAVERAGEDDOPPLEROBSERVATIONMODEL_H
