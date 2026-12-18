/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_ANCILLARYSETTINGS_H
#define TUDAT_ANCILLARYSETTINGS_H

#include <cmath>
#include <Eigen/Core>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "tudat/astro/observation_models/linkTypeDefs.h"
#include "tudat/astro/observation_models/observableTypes.h"
#include "tudat/astro/basic_astro/frequencyBands.h"
#include "tudat/basics/basicTypedefs.h"
#include "tudat/basics/timeType.h"
#include "tudat/basics/tudatTypeTraits.h"
#include "tudat/basics/utilities.h"
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/vector.hpp>
#include "tudat/io/serialization/file_io_declarations.h"

namespace tudat
{

namespace observation_models
{

enum ObservationAncillarySimulationVariable {
    link_ends_delays,
    frequency_bands,
    reception_reference_frequency_band,
    doppler_integration_time,
    doppler_reference_frequency,
    sequential_range_lowest_ranging_component,
    range_conversion_factor,
    position_angle_reference_frame,
    position_angle_reference_epoch,
    position_angle_custom_reference_pole,
    position_angle_use_stellar_aberration,
};

//! Celestial reference frame whose north pole defines a position-angle observable.
enum PositionAngleReferenceFrame {
    j2000_position_angle_reference_frame = 0,
    b1950_position_angle_reference_frame = 1,
    mean_of_date_iau_1976_position_angle_reference_frame = 2,
    true_of_date_iau_1976_1980_position_angle_reference_frame = 3,
    mean_of_date_iau_2006_position_angle_reference_frame = 4,
    true_of_date_iau_2006_2000a_position_angle_reference_frame = 5,
    custom_position_angle_reference_pole = 6
};

enum ObservationIntermediateSimulationVariable { transmitter_frequency_intermediate, received_frequency_intermediate };

struct ObservationAncillarySimulationSettings {
public:
    ObservationAncillarySimulationSettings( ) {}

    virtual ~ObservationAncillarySimulationSettings( ) {}

    //! Save ancillary settings to a JSON file
    TUDAT_DECLARE_FILE_IO( ObservationAncillarySimulationSettings )

    void setAncillaryDoubleData( const ObservationAncillarySimulationVariable& variableType, const double variable )
    {
        switch( variableType )
        {
            case doppler_integration_time:
            case doppler_reference_frequency:
            case reception_reference_frequency_band:
            case sequential_range_lowest_ranging_component:
            case range_conversion_factor:
            case position_angle_reference_epoch:
                doubleData_[ variableType ] = variable;
                break;
            default:
                throw std::runtime_error(
                        "Error when setting double ancillary observation "
                        "data; could not set type " +
                        getAncillaryDataName( variableType ) );
        }
    }

    //! Store an integer-valued ancillary option (currently the P/S reference frame, or use of stellar aberration).
    void setAncillaryIntData( const ObservationAncillarySimulationVariable& variableType, const int variable )
    {
        switch( variableType )
        {
            case position_angle_reference_frame:
            case position_angle_use_stellar_aberration:
                intData_[ variableType ] = variable;
                break;
            default:
                throw std::runtime_error( "Error when setting integer ancillary observation data; could not set type " +
                                          getAncillaryDataName( variableType ) );
        }
    }

    //! Check whether an integer-valued ancillary option was explicitly set.
    bool hasAncillaryIntData( const ObservationAncillarySimulationVariable& variableType ) const
    {
        return intData_.count( variableType ) != 0;
    }

    //! Retrieve an integer-valued ancillary option, throwing if its type is invalid or its value is absent.
    int getAncillaryIntData( const ObservationAncillarySimulationVariable& variableType ) const
    {
        switch( variableType )
        {
            case position_angle_reference_frame:
            case position_angle_use_stellar_aberration:
                break;
            default:
                throw std::runtime_error( "Error when getting integer ancillary observation data; could not retrieve type " +
                                          getAncillaryDataName( variableType ) );
        }
        const auto setting = intData_.find( variableType );
        if( setting == intData_.end( ) )
        {
            throw std::runtime_error( "Integer ancillary observation data not set for " + getAncillaryDataName( variableType ) );
        }
        return setting->second;
    }

    void setAncillaryDoubleVectorData( const ObservationAncillarySimulationVariable& variableType, const std::vector< double >& variable )
    {
        switch( variableType )
        {
            case link_ends_delays:
            case frequency_bands:
            case position_angle_custom_reference_pole:
                doubleVectorData_[ variableType ] = variable;
                break;
            default:
                throw std::runtime_error(
                        "Error when setting double vector ancillary "
                        "observation data; could not set type " +
                        getAncillaryDataName( variableType ) );
        }
    }

    double getAncillaryDoubleData( const ObservationAncillarySimulationVariable& variableType, const bool throwException = true )
    {
        double returnVariable = TUDAT_NAN;
        try
        {
            switch( variableType )
            {
                case doppler_integration_time:
                case doppler_reference_frequency:
                case reception_reference_frequency_band:
                case sequential_range_lowest_ranging_component:
                case range_conversion_factor:
                case position_angle_reference_epoch:
                    returnVariable = doubleData_.at( variableType );
                    break;
                default:
                    if( throwException )
                    {
                        throw std::runtime_error(
                                "Error when getting double ancillary observation "
                                "data; could not retrieve type " +
                                getAncillaryDataName( variableType ) );
                    }
                    break;
            }
        }
        catch( ... )
        {
            if( throwException )
            {
                throw std::runtime_error(
                        "Error when getting double ancillary observation "
                        "data; could not retrieve type " +
                        getAncillaryDataName( variableType ) );
            }
        }
        return returnVariable;
    }

    std::vector< double > getAncillaryDoubleVectorData( const ObservationAncillarySimulationVariable& variableType,
                                                        const bool throwException = true )
    {
        std::vector< double > returnVariable;
        try
        {
            switch( variableType )
            {
                case link_ends_delays:
                case frequency_bands:
                case position_angle_custom_reference_pole:
                    returnVariable = doubleVectorData_.at( variableType );
                    break;
                default:
                    if( throwException )
                    {
                        throw std::runtime_error(
                                "Error when getting double vector ancillary "
                                "observation data; could not retrieve type " +
                                getAncillaryDataName( variableType ) );
                    }
                    break;
            }
        }
        catch( ... )
        {
            if( throwException )
            {
                throw std::runtime_error(
                        "Error when getting double vector ancillary observation "
                        "data; could not retrieve type " +
                        getAncillaryDataName( variableType ) );
            }
        }
        return returnVariable;
    }

    std::string getAncillaryDataName( const ObservationAncillarySimulationVariable& variableType ) const
    {
        std::string name;

        switch( variableType )
        {
            case link_ends_delays:
                name = "link ends time delays";
                break;
            case frequency_bands:
                name = "frequency bands";
                break;
            case doppler_integration_time:
                name = "Doppler observable integration time";
                break;
            case doppler_reference_frequency:
                name = "DSN Doppler reference frequency";
                break;
            case reception_reference_frequency_band:
                name = "DSN reference frequency band at reception";
                break;
            case sequential_range_lowest_ranging_component:
                name = "DSN sequential range lowest ranging component";
                break;
            case range_conversion_factor:
                name = "DSN range conversion factor from RU to meter";
                break;
            case position_angle_reference_frame:
                name = "position-angle celestial reference frame";
                break;
            case position_angle_reference_epoch:
                name = "position-angle celestial reference epoch";
                break;
            case position_angle_custom_reference_pole:
                name = "custom position-angle reference pole";
                break;
            case position_angle_use_stellar_aberration:
                name = "position-angle use of stellar aberration";
                break;
            default:
                throw std::runtime_error(
                        "Error when getting ancillary observation data name; "
                        "variable type not recognized." );
                break;
        }

        return name;
    }

    ObservationAncillarySimulationVariable getAncillaryVariableFromString( const std::string& name )
    {
        std::map< std::string, ObservationAncillarySimulationVariable > ancillaryVariableFromStringMap = {
            { "link ends time delays", link_ends_delays },
            { "frequency bands", frequency_bands },
            { "Doppler observable integration time", doppler_integration_time },
            { "DSN Doppler reference frequency", doppler_reference_frequency },
            { "DSN reference frequency band at reception", reception_reference_frequency_band },
            { "DSN sequential range lowest ranging component", sequential_range_lowest_ranging_component },
            { "DSN range conversion factor from RU to meter", range_conversion_factor }
        };

        const auto it = ancillaryVariableFromStringMap.find( name );
        if( it == ancillaryVariableFromStringMap.end( ) )
        {
            std::string validAncillaryVariableStrings;
            for( const auto& entry : ancillaryVariableFromStringMap )
                validAncillaryVariableStrings += ( validAncillaryVariableStrings.empty( ) ? "" : ", " ) + entry.first;
            throw std::runtime_error( "Error when converting ancillary setting key " + name +
                                      ", ancillary variable not recognised. Valid options are: " + validAncillaryVariableStrings + "." );
        }
        return it->second;
    }

    void setIntermediateDoubleData( const ObservationIntermediateSimulationVariable& variableType, const double variable )
    {
        switch( variableType )
        {
            case transmitter_frequency_intermediate:
            case received_frequency_intermediate:
                doubleIntermediateData_[ variableType ] = variable;
                break;
            default:
                throw std::runtime_error(
                        "Error when setting double intermediate observation "
                        "data; could not set type " +
                        std::to_string( static_cast< int >( variableType ) ) );
        }
    }

    double getIntermediateDoubleData( const ObservationIntermediateSimulationVariable& variableType, const bool throwException = true )
    {
        double returnVariable = TUDAT_NAN;
        try
        {
            switch( variableType )
            {
                case transmitter_frequency_intermediate:
                case received_frequency_intermediate:
                    returnVariable = doubleIntermediateData_.at( variableType );
                    break;
                default:
                    if( throwException )
                    {
                        throw std::runtime_error(
                                "Error when getting double intermediate observation "
                                "data; could not retrieve type " +
                                std::to_string( static_cast< int >( variableType ) ) );
                    }
                    break;
            }
        }
        catch( ... )
        {
            if( throwException )
            {
                throw std::runtime_error(
                        "Error when getting double intermediate observation "
                        "data; could not retrieve type " +
                        std::to_string( static_cast< int >( variableType ) ) );
            }
        }
        return returnVariable;
    }

    bool operator==( const ObservationAncillarySimulationSettings& rightSettings ) const
    {
        return equals( rightSettings );
    }

    bool operator!=( const ObservationAncillarySimulationSettings& rightSettings ) const
    {
        return !( *this == rightSettings );
    }

    //! Equality comparison via equals method
    bool equals( const ObservationAncillarySimulationSettings& rhs ) const
    {
        return doubleData_ == rhs.doubleData_ && intData_ == rhs.intData_ && doubleVectorData_ == rhs.doubleVectorData_ &&
                doubleIntermediateData_ == rhs.doubleIntermediateData_;
    }

    std::map< ObservationAncillarySimulationVariable, double > getDoubleData( ) const
    {
        return doubleData_;
    }

    std::map< ObservationAncillarySimulationVariable, int > getIntData( ) const
    {
        return intData_;
    }

    std::map< ObservationAncillarySimulationVariable, std::vector< double > > getDoubleVectorData( ) const
    {
        return doubleVectorData_;
    }

protected:
    std::map< ObservationAncillarySimulationVariable, double > doubleData_;
    std::map< ObservationAncillarySimulationVariable, int > intData_;
    std::map< ObservationAncillarySimulationVariable, std::vector< double > > doubleVectorData_;

    std::map< ObservationIntermediateSimulationVariable, double > doubleIntermediateData_;

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( CEREAL_NVP( doubleData_ ) );
        ar( CEREAL_NVP( intData_ ) );
        ar( CEREAL_NVP( doubleVectorData_ ) );
        ar( CEREAL_NVP( doubleIntermediateData_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( CEREAL_NVP( doubleData_ ) );
        ar( CEREAL_NVP( intData_ ) );
        ar( CEREAL_NVP( doubleVectorData_ ) );
        ar( CEREAL_NVP( doubleIntermediateData_ ) );
    }
};

/*!
 * Function to retrieve the frequency band of the transmitter of an observation, i.e. the band of the first leg of the
 * link (uplink band for two-way and n-way observables, downlink band for one-way observables).
 *
 * @param ancillarySettings Ancillary settings of the observation (may be null).
 * @return Frequency band of the transmitter, or no value if the frequency bands are not defined in the ancillary settings.
 */
inline std::optional< basic_astrodynamics::FrequencyBands > getTransmitterFrequencyBand(
        const std::shared_ptr< ObservationAncillarySimulationSettings >& ancillarySettings )
{
    if( ancillarySettings == nullptr )
    {
        return std::nullopt;
    }

    std::vector< double > frequencyBands = ancillarySettings->getAncillaryDoubleVectorData( frequency_bands, false );
    if( frequencyBands.empty( ) )
    {
        return std::nullopt;
    }
    return basic_astrodynamics::convertDoubleToFrequencyBand( frequencyBands.at( 0 ) );
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getAveragedDopplerAncillarySettings( const double integrationTime = 60.0 )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    ancillarySettings->setAncillaryDoubleData( doppler_integration_time, integrationTime );
    return ancillarySettings;
}

//! Create ancillary settings selecting the celestial pole, and the use of stellar aberration, for P/S.
inline std::shared_ptr< ObservationAncillarySimulationSettings > getPositionAngleAncillarySettings(
        const PositionAngleReferenceFrame referenceFrame = j2000_position_angle_reference_frame,
        const double referenceEpoch = TUDAT_NAN,
        const bool useStellarAberration = false )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    ancillarySettings->setAncillaryIntData( position_angle_reference_frame, static_cast< int >( referenceFrame ) );
    ancillarySettings->setAncillaryIntData( position_angle_use_stellar_aberration, static_cast< int >( useStellarAberration ) );
    if( !std::isnan( referenceEpoch ) )
    {
        ancillarySettings->setAncillaryDoubleData( position_angle_reference_epoch, referenceEpoch );
    }
    return ancillarySettings;
}

//! Create ancillary settings defining a custom position-angle reference pole in ICRF/J2000 coordinates.
inline std::shared_ptr< ObservationAncillarySimulationSettings > getCustomPositionAngleAncillarySettings(
        const Eigen::Vector3d& referencePole,
        const bool useStellarAberration = false )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            getPositionAngleAncillarySettings( custom_position_angle_reference_pole, TUDAT_NAN, useStellarAberration );
    ancillarySettings->setAncillaryDoubleVectorData( position_angle_custom_reference_pole,
                                                     { referencePole.x( ), referencePole.y( ), referencePole.z( ) } );
    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getNWayRangeAncillarySettings(
        const std::vector< double > linkEndsDelays = std::vector< double >( ),
        const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands = std::vector< basic_astrodynamics::FrequencyBands >( ) )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    ancillarySettings->setAncillaryDoubleVectorData( link_ends_delays, linkEndsDelays );
    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands,
                                                     basic_astrodynamics::convertFrequencyBandsToDoubleVector( frequencyBands ) );
    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getNWayAveragedDopplerAncillarySettings(
        const double integrationTime = 60.0,
        const std::vector< double > linkEndsDelays = std::vector< double >( ),
        const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands = std::vector< basic_astrodynamics::FrequencyBands >( ) )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    ancillarySettings->setAncillaryDoubleData( doppler_integration_time, integrationTime );
    ancillarySettings->setAncillaryDoubleVectorData( link_ends_delays, linkEndsDelays );
    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands,
                                                     basic_astrodynamics::convertFrequencyBandsToDoubleVector( frequencyBands ) );
    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getTwoWayRangeAncillarySettings( const double retransmissionTime )
{
    return getNWayRangeAncillarySettings( std::vector< double >( { retransmissionTime } ) );
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getTwoWayAveragedDopplerAncillarySettings(
        const double integrationTime = 60.0,
        const double retransmissionTime = 0.0 )
{
    return getNWayAveragedDopplerAncillarySettings( integrationTime, std::vector< double >( { retransmissionTime } ) );
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getDsnNWayAveragedDopplerAncillarySettings(
        const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands,
        const basic_astrodynamics::FrequencyBands receptionReferenceFrequencyBand,
        const double referenceFrequency,
        const double integrationTime = 60.0,
        const std::vector< double > linkEndsDelays = std::vector< double >( ) )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );

    ancillarySettings->setAncillaryDoubleData( doppler_integration_time, integrationTime );
    ancillarySettings->setAncillaryDoubleData( doppler_reference_frequency, referenceFrequency );
    ancillarySettings->setAncillaryDoubleData( reception_reference_frequency_band,
                                               basic_astrodynamics::convertFrequencyBandToDouble( receptionReferenceFrequencyBand ) );

    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands,
                                                     basic_astrodynamics::convertFrequencyBandsToDoubleVector( frequencyBands ) );
    ancillarySettings->setAncillaryDoubleVectorData( link_ends_delays, linkEndsDelays );

    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getDsnNWayRangeAncillarySettings(
        const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands,
        const double lowestRangingComponent,
        const std::vector< double > linkEndsDelays = std::vector< double >( ) )

{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );

    ancillarySettings->setAncillaryDoubleData( sequential_range_lowest_ranging_component, lowestRangingComponent );

    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands,
                                                     basic_astrodynamics::convertFrequencyBandsToDoubleVector( frequencyBands ) );
    ancillarySettings->setAncillaryDoubleVectorData( link_ends_delays, linkEndsDelays );

    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getDopplerMeasuredFrequencyAncillarySettings(
        const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );

    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands,
                                                     basic_astrodynamics::convertFrequencyBandsToDoubleVector( frequencyBands ) );

    return ancillarySettings;
}

inline std::shared_ptr< ObservationAncillarySimulationSettings > getDefaultAncillaryObservationSettings(
        const observation_models::ObservableType observableType )
{
    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = nullptr;
    switch( observableType )
    {
        case observation_models::one_way_differenced_range:
            ancillarySettings = getAveragedDopplerAncillarySettings( 60.0 );
            break;
        case observation_models::n_way_differenced_range:
            ancillarySettings = getAveragedDopplerAncillarySettings( 60.0 );
            break;
        default:
            break;
    }
    return ancillarySettings;
}

inline std::vector< ObservationAncillarySimulationVariable > getListRequiredAncillaryVariables(
        const observation_models::ObservableType observableType )
{
    switch( observableType )
    {
        case observation_models::one_way_differenced_range:
        case observation_models::n_way_differenced_range:
            return { doppler_integration_time };
        case observation_models::dsn_n_way_averaged_doppler:
            return { doppler_integration_time, doppler_reference_frequency, reception_reference_frequency_band, frequency_bands };
        case observation_models::dsn_n_way_range:
            return { sequential_range_lowest_ranging_component, frequency_bands };
        case observation_models::doppler_measured_frequency:
        case observation_models::one_way_doppler_measured_frequency:
            return { frequency_bands };
        default:
            return {};
    }
}

inline void checkTrackingDataAncillarySettings( const observation_models::ObservableType observableType,
                                                const std::shared_ptr< ObservationAncillarySimulationSettings >& ancillarySettings )
{
    // Extract ancillary data
    const auto doubleData = ancillarySettings->getDoubleData( );
    const auto doubleVectorData = ancillarySettings->getDoubleVectorData( );

    std::vector< ObservationAncillarySimulationVariable > requiredAncillaryVariables = getListRequiredAncillaryVariables( observableType );

    for( const ObservationAncillarySimulationVariable requiredAncillary : requiredAncillaryVariables )
    {
        bool ancillaryVariableDetected = doubleData.count( requiredAncillary ) > 0 || doubleVectorData.count( requiredAncillary ) > 0;
        if( !ancillaryVariableDetected )
        {
            throw std::runtime_error( "Error when checking ancillary settings consistency: observable '" +
                                      observation_models::getObservableName( observableType ) + "' requires ancillary setting '" +
                                      ancillarySettings->getAncillaryDataName( requiredAncillary ) + "', which was not provided." );
        }
    }
}

}  // namespace observation_models

}  // namespace tudat

#endif  // TUDAT_ANCILLARYSETTINGS_H
