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
 *          T. Moyer (2000), Formulation for Observed and Computed Values of Deep Space Network Data
 * Types for Navigation, DEEP SPACE COMMUNICATIONS AND NAVIGATION SERIES, JPL/NASA
 */

#ifndef TUDAT_DSNNWAYRANGEOBSERVATIONMODEL_H
#define TUDAT_DSNNWAYRANGEOBSERVATIONMODEL_H

#include <stdexcept>
#include <string>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/ground_stations/groundStationState.h"
#include "tudat/astro/ground_stations/transmittingFrequencies.h"
#include "tudat/astro/observation_models/nWayRangeObservationModel.h"
#include "tudat/astro/observation_models/observableTypes.h"
#include "tudat/astro/basic_astro/frequencyBands.h"

namespace tudat
{

namespace observation_models
{

/*! Get the factor to convert a transmitter frequency integral to DSN n-way range observables in range units.
 *
 * Get the factor C_b by which the integral of the transmitted frequency over the round-trip light time is
 * multiplied to obtain the DSN n-way (sequential) range observable in range units (Moyer (2003), section
 * 13.5.2). The factor depends on the uplink frequency band.
 *
 * @param uplinkBand Frequency band of the uplink signal.
 * @return Conversion factor from transmitter frequency integral (cycles) to range units.
 */
inline double getDsnRangeUnitConversionFactor( const basic_astrodynamics::FrequencyBands uplinkBand )
{
    switch( uplinkBand )
    {
        case basic_astrodynamics::FrequencyBands::s_band:
            return 0.5;
        case basic_astrodynamics::FrequencyBands::x_band:
            return 221.0 / ( 749.0 * 2.0 );
        case basic_astrodynamics::FrequencyBands::ka_band:
            return 221.0 / ( 3599.0 * 2.0 );
        default:
            throw std::runtime_error( "Error when computing DSN range unit conversion factor: unsupported uplink frequency band " +
                                      basic_astrodynamics::getFrequencyBandString( uplinkBand ) );
    }
}

template< typename ObservationScalarType = double, typename TimeType = Time >
class DsnNWayRangeObservationModel : public ObservationModel< 1, ObservationScalarType, TimeType >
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
     *  observable, i.e. deviations from the physically ideal observable between reference points
     * (default none).
     */
    DsnNWayRangeObservationModel(
            const LinkEnds& linkEnds,
            const std::shared_ptr< observation_models::FullLinkLightTimeCalculator< ObservationScalarType, TimeType > > lightTimeCalculator,
            const std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmittingFrequencyCalculator,
            const std::function< double( basic_astrodynamics::FrequencyBands uplinkBand,
                                         basic_astrodynamics::FrequencyBands downlinkBand ) >& turnaroundRatio,
            const std::shared_ptr< ObservationBias< 1 > > observationBiasCalculator = nullptr,
            const std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > > groundStationStates =
                    std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > >( ) ):
        ObservationModel< 1, ObservationScalarType, TimeType >(
                dsn_n_way_range,
                linkEnds,
                observationBiasCalculator,
                std::vector< std::shared_ptr< FullLinkLightTimeCalculator< ObservationScalarType, TimeType > > >{ lightTimeCalculator } ),
        numberOfLinkEnds_( linkEnds.size( ) ), stationStates_( groundStationStates )
    {
        this->setFrequencyInterpolatorAndTurnaroundRatio( transmittingFrequencyCalculator, turnaroundRatio );

        if( !std::is_same< Time, TimeType >::value )
        {
            //            std::cerr<<
            //                    "Warning when defining DSN N-way range observation model: the
            //                    selected time type " "is not valid, using it would lead to large
            //                    numerical errors."<<std::endl;
        }

        if( numberOfLinkEnds_ != 3 )
        {
            throw std::runtime_error(
                    "Error when defining DSN N-way range observation model: model allows exactly 3 "
                    "link ends, " +
                    std::to_string( numberOfLinkEnds_ ) + "were selected." );
        }
    }

    //! Destructor
    ~DsnNWayRangeObservationModel( ) {}

    /*! Function to compute DSN n-way Doppler observation at given time.
     *
     * Function to compute DSN n-way Doppler observation at given time. Only implemented for
     * receiver as the linkEndAssociatedWithTime. Computes the observable according to
     * section 13.3.2.2 of Moyer (2000).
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
            throw std::runtime_error(
                    "Error when computing DSN N-way range observables: the selected reference link "
                    "end (" +
                    getLinkEndTypeString( linkEndAssociatedWithTime ) + ") is not valid." );
        }
        // Check if ancillary settings were provided
        if( ancillarySettings == nullptr )
        {
            throw std::runtime_error(
                    "Error when simulating n-way DSN range observable; no ancillary settings "
                    "found. " );
        }

        ObservationScalarType lowestRangingComponent;
        std::vector< basic_astrodynamics::FrequencyBands > frequencyBands;
        try
        {
            lowestRangingComponent = ancillarySettings->getAncillaryDoubleData( sequential_range_lowest_ranging_component );
            //            referenceFrequency = ancillarySettings->getAncillaryDoubleData(
            //            sequential_range_reference_frequency );
            frequencyBands = basic_astrodynamics::convertDoubleVectorToFrequencyBands(
                    ancillarySettings->getAncillaryDoubleVectorData( frequency_bands ) );
        }
        catch( std::runtime_error& caughtException )
        {
            throw std::runtime_error( "Error when retrieving ancillary settings for DSN N-way range observable: " +
                                      std::string( caughtException.what( ) ) );
        }

        if( frequencyBands.size( ) != numberOfLinkEnds_ - 1 )
        {
            throw std::runtime_error(
                    "Error when retrieving frequency bands ancillary settings for DSN N-way range "
                    "observable: "
                    "size (" +
                    std::to_string( frequencyBands.size( ) ) + ") is inconsistent with number of links (" +
                    std::to_string( numberOfLinkEnds_ - 1 ) + ")." );
        }
        basic_astrodynamics::FrequencyBands uplinkBand = frequencyBands.at( 0 );
        basic_astrodynamics::FrequencyBands downlinkBand = frequencyBands.at( 1 );

        // Define the conversion factor based on the value of the uplink frequency band
        double conversionFactor = getDsnRangeUnitConversionFactor( uplinkBand );

        // Set approximate up- and down-link frequencies.
        const auto& currentTurnAroundRatio = static_cast< ObservationScalarType >( turnaroundRatio_( uplinkBand, downlinkBand ) );

        std::shared_ptr< observation_models::FullLinkLightTimeCalculator< ObservationScalarType, TimeType > > lightTimeCalculator =
                getLightTimeCalculator( );
        if( lightTimeCalculator->doCorrectionsNeedFrequency( ) )
        {
            setTransmissionReceptionFrequencies( lightTimeCalculator,
                                                 timeScaleConverter_,
                                                 frequencyInterpolator_,
                                                 time,
                                                 linkEndAssociatedWithTime,
                                                 ancillarySettings,
                                                 currentTurnAroundRatio );
        }

        TimeType lightTime = lightTimeCalculator->calculateLightTimeWithLinkEndsStates(
                time, linkEndAssociatedWithTime, linkEndTimes, linkEndStates, ancillarySettings );

        Eigen::Vector3d nominalReceivingStationState = ( stationStates_.count( receiver ) == 0 )
                ? Eigen::Vector3d::Zero( )
                : stationStates_.at( receiver )->getNominalCartesianPosition( );
        Eigen::Vector3d nominalTransmittingStationState = ( stationStates_.count( transmitter ) == 0 )
                ? Eigen::Vector3d::Zero( )
                : stationStates_.at( transmitter )->getNominalCartesianPosition( );
        TimeType utcReceptionTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, time, nominalReceivingStationState );
        TimeType utcTransmissionTime = timeScaleConverter_->template getCurrentTime< TimeType >(
                basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, time - lightTime, nominalTransmittingStationState );

        ObservationScalarType uplinkFrequency =
                frequencyInterpolator_->template getTemplatedCurrentFrequency< ObservationScalarType, TimeType >( utcTransmissionTime,
                                                                                                                  uplinkBand );
        ancillarySettings->setAncillaryDoubleData( observation_models::range_conversion_factor,
                                                   physical_constants::SPEED_OF_LIGHT / ( uplinkFrequency * conversionFactor ) );

        ObservationScalarType transmitterFrequencyIntegral =
                frequencyInterpolator_->template getTemplatedFrequencyIntegral< ObservationScalarType, TimeType >(
                        utcTransmissionTime, utcReceptionTime, uplinkBand );
        ObservationScalarType rangeUnitIntegral = conversionFactor * transmitterFrequencyIntegral;

        // Moyer (2000), eq. 13-54
        Eigen::Matrix< ObservationScalarType, 1, 1 > observation =
                ( Eigen::Matrix< ObservationScalarType, 1, 1 >( ) << static_cast< ObservationScalarType >(
                          basic_mathematics::computeModulo( rangeUnitIntegral, std::pow( 2.0, lowestRangingComponent + 6.0 ) ) ) )
                        .finished( );

        return observation;
    }

    std::shared_ptr< observation_models::FullLinkLightTimeCalculator< ObservationScalarType, TimeType > > getLightTimeCalculator( )
    {
        return this->getFullLinkLightTimeCalculatorFromBase( );
    }

    std::map< std::pair< LinkEndType, LinkEndType >, std::vector< std::shared_ptr< LightTimeCalculatorBase > > >
    getLegLightTimeCalculators( ) const override
    {
        std::map< std::pair< LinkEndType, LinkEndType >, std::vector< std::shared_ptr< LightTimeCalculatorBase > > > legMap;
        const auto legCalculators = this->getLightTimeCalculatorsFromBase( );
        const int numberOfLinkEnds = static_cast< int >( legCalculators.size( ) ) + 1;
        for( unsigned int i = 0; i < legCalculators.size( ); i++ )
        {
            const auto fromType = getNWayLinkEnumFromIndex( static_cast< int >( i ), numberOfLinkEnds );
            const auto toType = getNWayLinkEnumFromIndex( static_cast< int >( i ) + 1, numberOfLinkEnds );
            legMap[ std::make_pair( fromType, toType ) ].push_back( legCalculators.at( i ) );
        }
        return legMap;
    }

private:
    // Number of link ends
    unsigned int numberOfLinkEnds_;

    std::map< LinkEndType, std::shared_ptr< ground_stations::GroundStationState > > stationStates_;
};

}  // namespace observation_models

}  // namespace tudat

#endif  // TUDAT_DSNNWAYRANGEOBSERVATIONMODEL_H
