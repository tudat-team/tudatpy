#include "tudat/simulation/estimation_setup/createObservationCollection.h"
#include "tudat/simulation/environment_setup/createCameras.h"
#include "tudat/simulation/environment_setup/createGroundStations.h"

#include "tudat/astro/basic_astro/timeConversions.h"
#include "tudat/astro/earth_orientation/terrestrialTimeScaleConverter.h"
#include "tudat/math/basic/nearestNeighbourSearch.h"

#include <algorithm>
#include <cmath>
#include <iterator>

namespace tudat
{

namespace observation_models
{

observation_models::ObservableType getObservableTypeFromTrackingDataString( const std::string& observableTypeString )
{
    if( observableTypeString == "DsnNWayAveragedDoppler" )
    {
        return observation_models::dsn_n_way_averaged_doppler;
    }
    else if( observableTypeString == "DopplerMeasuredFrequency" )
    {
        return observation_models::doppler_measured_frequency;
    }

    try
    {
        return observation_models::getObservableType( observableTypeString );
    }
    catch( const std::exception& e )
    {
        throw std::runtime_error( "Error when creating observations from TrackingData: observable type '" + observableTypeString +
                                  "' is not recognised. Underlying error: " + e.what( ) );
    }
}

observation_models::LinkEnds getLinkEndsFromTrackingData(
        const std::vector< std::pair< std::pair< std::string, std::string >, std::string > >& rawLinkEnds )
{
    observation_models::LinkEnds linkEnds;
    for( const auto& linkEnd : rawLinkEnds )
    {
        observation_models::LinkEndType type = observation_models::getLinkEndTypeFromString( linkEnd.second );
        observation_models::LinkEndId id = observation_models::LinkEndId( linkEnd.first );
        if( !linkEnds.emplace( type, id ).second )
        {
            throw std::runtime_error( "Duplicate link-end type '" + linkEnd.second + "' in tracking data." );
        }
    }
    return linkEnds;
}

void checkTrackingDataLinkEnds( const observation_models::ObservableType observableType,
                                const observation_models::LinkEnds& linkEnds,
                                const observation_models::LinkEndType referenceLinkEnd )
{
    // Check that link ends are provided
    if( linkEnds.empty( ) )
    {
        throw std::runtime_error( "Error when creating observations from TrackingData object: no link ends provided for observable " +
                                  observation_models::getObservableName( observableType ) + "." );
    }

    // Check that the reference link end is defined
    if( linkEnds.count( referenceLinkEnd ) == 0 )
    {
        throw std::runtime_error( "Error when creating observations from TrackingData object: the reference link end " +
                                  observation_models::getLinkEndTypeString( referenceLinkEnd ) + " is not defined." );
    }

    // Missing check for link ends size and content depending on observable type?
}

bool shouldSkipObservationCollectionAncillarySetting( const std::string& ancillarySetting )
{
    return ancillarySetting == "Doppler base frequency" || data::isOpticalObservationMetadata( ancillarySetting );
}

std::vector< double > getTdbPictureEpochs( const std::map< double, Eigen::Quaterniond >& rotationFromInertialToCameraFrameHistory )
{
    std::vector< double > tdbPictureEpochs;
    std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter > timeScaleConverter =
            earth_orientation::createDefaultTimeConverter( );
    for( const auto& rotationEntry : rotationFromInertialToCameraFrameHistory )
    {
        tdbPictureEpochs.push_back( timeScaleConverter->getCurrentTime< double >(
                basic_astrodynamics::utc_scale, basic_astrodynamics::tdb_scale, rotationEntry.first, Eigen::Vector3d::Zero( ) ) );
    }
    return tdbPictureEpochs;
}

std::function< Eigen::Quaterniond( const double ) > createNearestCameraPointingFunction(
        const std::vector< double >& tdbPictureEpochs,
        const std::map< double, Eigen::Quaterniond >& rotationFromInertialToCameraFrameHistory )
{
    if( tdbPictureEpochs.empty( ) )
    {
        return nullptr;
    }

    // The same nearest-picture search as Camera::getPictureIndex, so the nominal pointing and the pointing correction always
    // belong to the same picture.
    const Eigen::VectorXd pictureEpochs = Eigen::Map< const Eigen::VectorXd >( tdbPictureEpochs.data( ), tdbPictureEpochs.size( ) );
    std::vector< Eigen::Quaterniond > pictureRotations;
    for( const auto& rotationEntry : rotationFromInertialToCameraFrameHistory )
    {
        pictureRotations.push_back( rotationEntry.second );
    }
    return [ = ]( const double time ) {
        return pictureRotations.at( basic_mathematics::computeNearestNeighborUsingBinarySearch( pictureEpochs, time ) );
    };
}

std::function< Eigen::Quaterniond( const double ) > createCameraPointingFunction(
        const simulation_setup::SystemOfBodies& bodies,
        const data::CameraInstrumentSupplementaryData& cameraSupplementaryData,
        const std::vector< double >& tdbPictureEpochs )
{
    std::function< Eigen::Quaterniond( const double ) > nearestPointingFunction =
            createNearestCameraPointingFunction( tdbPictureEpochs, cameraSupplementaryData.getRotationFromInertialToCameraFrameHistory( ) );
    const std::string& referenceBodyName = cameraSupplementaryData.getPointingReferenceBodyName( );
    if( referenceBodyName.empty( ) || nearestPointingFunction == nullptr )
    {
        return nearestPointingFunction;
    }

    if( !bodies.doesBodyExist( referenceBodyName ) || bodies.at( referenceBodyName )->getRotationalEphemeris( ) == nullptr )
    {
        throw std::runtime_error( "Error when setting camera supplementary data for camera " + cameraSupplementaryData.getCameraId( ) +
                                  ": pointing is given relative to body " + referenceBodyName +
                                  ", which does not exist or has no rotation model." );
    }

    // The stored pointing starts from the body-fixed frame, so the body's rotation completes it from the inertial frame.
    const std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris =
            bodies.at( referenceBodyName )->getRotationalEphemeris( );
    return [ = ]( const double time ) {
        return Eigen::Quaterniond( nearestPointingFunction( time ).toRotationMatrix( ) *
                                   rotationalEphemeris->getRotationToTargetFrame( time ).toRotationMatrix( ) )
                .normalized( );
    };
}

void resetTabulatedEphemerisFromTrackingSupplementaryStateHistory( const std::map< double, Eigen::Vector6d >& stateHistory,
                                                                   const std::shared_ptr< ephemerides::Ephemeris > ephemeris,
                                                                   const std::string& bodyName )
{
    if( std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< double, double > >( ephemeris ) != nullptr )
    {
        resetTabulatedEphemerisFromTrackingSupplementaryStateHistory(
                stateHistory, std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< double, double > >( ephemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< long double, double > >( ephemeris ) != nullptr )
    {
        resetTabulatedEphemerisFromTrackingSupplementaryStateHistory(
                stateHistory, std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< long double, double > >( ephemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< double, Time > >( ephemeris ) != nullptr )
    {
        resetTabulatedEphemerisFromTrackingSupplementaryStateHistory(
                stateHistory, std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< double, Time > >( ephemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< long double, Time > >( ephemeris ) != nullptr )
    {
        resetTabulatedEphemerisFromTrackingSupplementaryStateHistory(
                stateHistory, std::dynamic_pointer_cast< ephemerides::TabulatedCartesianEphemeris< long double, Time > >( ephemeris ) );
    }
    else
    {
        throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                  ", tabulated ephemeris type was not recognized." );
    }
}

void resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory(
        const std::map< double, Eigen::Vector7d >& rotationalStateHistory,
        const std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris,
        const std::string& bodyName )
{
    if( std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< double, double > >( rotationalEphemeris ) != nullptr )
    {
        resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory(
                rotationalStateHistory,
                std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< double, double > >( rotationalEphemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< long double, double > >( rotationalEphemeris ) !=
             nullptr )
    {
        resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory(
                rotationalStateHistory,
                std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< long double, double > >( rotationalEphemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< double, Time > >( rotationalEphemeris ) != nullptr )
    {
        resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory(
                rotationalStateHistory,
                std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< double, Time > >( rotationalEphemeris ) );
    }
    else if( std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< long double, Time > >( rotationalEphemeris ) != nullptr )
    {
        resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory(
                rotationalStateHistory,
                std::dynamic_pointer_cast< ephemerides::TabulatedRotationalEphemeris< long double, Time > >( rotationalEphemeris ) );
    }
    else
    {
        throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                  ", tabulated rotational ephemeris type was not recognized." );
    }
}

std::map< double, Eigen::Vector6d > getTranslationalStateHistoryWithVelocity(
        const data::TranslationalStateSupplementaryData& translationalStateSupplementaryData )
{
    std::map< double, Eigen::Vector6d > stateHistory = translationalStateSupplementaryData.getStateHistory( );

    if( stateHistory.size( ) > 0 && !translationalStateSupplementaryData.isVelocityDefined( ) )
    {
        if( stateHistory.size( ) == 1 )
        {
            stateHistory.begin( )->second.segment( 3, 3 ).setZero( );
        }
        else
        {
            for( auto stateIterator = stateHistory.begin( ); stateIterator != stateHistory.end( ); ++stateIterator )
            {
                Eigen::Vector3d velocity = Eigen::Vector3d::Zero( );

                auto nextStateIterator = stateIterator;
                ++nextStateIterator;

                if( stateIterator == stateHistory.begin( ) )
                {
                    velocity = ( nextStateIterator->second.segment( 0, 3 ) - stateIterator->second.segment( 0, 3 ) ) /
                            ( nextStateIterator->first - stateIterator->first );
                }
                else if( nextStateIterator == stateHistory.end( ) )
                {
                    auto previousStateIterator = stateIterator;
                    --previousStateIterator;

                    velocity = ( stateIterator->second.segment( 0, 3 ) - previousStateIterator->second.segment( 0, 3 ) ) /
                            ( stateIterator->first - previousStateIterator->first );
                }
                else
                {
                    auto previousStateIterator = stateIterator;
                    --previousStateIterator;

                    const double previousTime = previousStateIterator->first;
                    const double currentTime = stateIterator->first;
                    const double nextTime = nextStateIterator->first;

                    const double previousCoefficient =
                            ( currentTime - nextTime ) / ( ( previousTime - currentTime ) * ( previousTime - nextTime ) );
                    const double currentCoefficient = ( 2.0 * currentTime - previousTime - nextTime ) /
                            ( ( currentTime - previousTime ) * ( currentTime - nextTime ) );
                    const double nextCoefficient =
                            ( currentTime - previousTime ) / ( ( nextTime - previousTime ) * ( nextTime - currentTime ) );

                    velocity = previousCoefficient * previousStateIterator->second.segment( 0, 3 ) +
                            currentCoefficient * stateIterator->second.segment( 0, 3 ) +
                            nextCoefficient * nextStateIterator->second.segment( 0, 3 );
                }

                stateIterator->second.segment( 3, 3 ) = velocity;
            }
        }
    }

    return stateHistory;
}

std::map< double, Eigen::Vector6d > convertTranslationalStateHistoryToTdb(
        const data::TranslationalStateSupplementaryData& translationalStateSupplementaryData,
        const std::map< double, Eigen::Vector6d >& stateHistory,
        std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter >& timeScaleConverter )
{
    const basic_astrodynamics::TimeScales inputTimeScale =
            basic_astrodynamics::timeScaleFromString( translationalStateSupplementaryData.getTimeScale( ) );

    if( inputTimeScale == basic_astrodynamics::tdb_scale )
    {
        return stateHistory;
    }
    if( inputTimeScale != basic_astrodynamics::utc_scale )
    {
        throw std::runtime_error(
                "Error when processing translational state tracking supplementary data: "
                "only TDB and UTC time scales are supported, received " +
                translationalStateSupplementaryData.getTimeScale( ) + "." );
    }

    if( timeScaleConverter == nullptr )
    {
        timeScaleConverter = earth_orientation::createDefaultTimeConverter( );
    }

    std::map< double, Eigen::Vector6d > tdbStateHistory;
    for( const auto& [ utcTime, state ] : stateHistory )
    {
        tdbStateHistory[ timeScaleConverter->getCurrentTime(
                inputTimeScale, basic_astrodynamics::tdb_scale, utcTime, Eigen::Vector3d::Zero( ) ) ] = state;
    }
    return tdbStateHistory;
}

void setTranslationalStateSupplementaryDataInBodies(
        simulation_setup::SystemOfBodies& bodies,
        const std::map< std::pair< std::string, std::string >, std::vector< data::TranslationalStateSupplementaryData > >&
                translationalStateSupplementaryData )
{
    for( auto it = translationalStateSupplementaryData.begin( ); it != translationalStateSupplementaryData.end( ); ++it )
    {
        std::string bodyName = it->first.first;
        std::string referencePointName = it->first.second;
        if( referencePointName != "" )
        {
            throw std::runtime_error(
                    "Error, reference point ID for setting ephemeris from tracking supplementary data must be empty, but found " +
                    referencePointName );
        }
        if( bodies.count( bodyName ) == 0 )
        {
            bodies.createEmptyBody( bodyName, false );
        }
        std::map< double, Eigen::Vector6d > stateHistory;
        std::vector< std::pair< double, std::pair< Eigen::Vector6d, Eigen::Vector6d > > > inconsistentDuplicateStateHistoryEntries;
        std::string frameOrigin;
        std::string frameOrientation;
        std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter > timeScaleConverter;

        for( unsigned int i = 0; i < it->second.size( ); ++i )
        {
            if( i == 0 )
            {
                frameOrigin = it->second.at( i ).getFrameOrigin( );
                frameOrientation = it->second.at( i ).getFrameOrientation( );
            }
            else if( it->second.at( i ).getFrameOrigin( ) != frameOrigin )
            {
                throw std::runtime_error(
                        "Error, inconsistent frame origins found when setting translational state from tracking "
                        "supplementary data for body " +
                        bodyName + ". Found " + it->second.at( i ).getFrameOrigin( ) + " but expected " + frameOrigin + "." );
            }
            else if( it->second.at( i ).getFrameOrientation( ) != frameOrientation )
            {
                throw std::runtime_error(
                        "Error, inconsistent frame orientations found when setting translational state from tracking "
                        "supplementary data for body " +
                        bodyName + ". Found " + it->second.at( i ).getFrameOrientation( ) + " but expected " + frameOrientation + "." );
            }

            std::map< double, Eigen::Vector6d > currentStateHistory = convertTranslationalStateHistoryToTdb(
                    it->second.at( i ), getTranslationalStateHistoryWithVelocity( it->second.at( i ) ), timeScaleConverter );
            for( auto stateIterator = currentStateHistory.begin( ); stateIterator != currentStateHistory.end( ); ++stateIterator )
            {
                if( stateHistory.count( stateIterator->first ) == 0 )
                {
                    stateHistory[ stateIterator->first ] = stateIterator->second;
                }
                else if( !stateHistory.at( stateIterator->first ).isApprox( stateIterator->second, 0.0 ) )
                {
                    inconsistentDuplicateStateHistoryEntries.push_back( std::make_pair(
                            stateIterator->first, std::make_pair( stateHistory.at( stateIterator->first ), stateIterator->second ) ) );
                }
            }
        }

        std::shared_ptr< ephemerides::Ephemeris > ephemeris = bodies.at( bodyName )->getEphemeris( );
        if( ephemeris != nullptr )
        {
            if( ephemeris->getReferenceFrameOrigin( ) != frameOrigin )
            {
                throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                          ", existing ephemeris frame origin is " + ephemeris->getReferenceFrameOrigin( ) +
                                          " but supplementary data frame origin is " + frameOrigin + "." );
            }
            if( ephemeris->getReferenceFrameOrientation( ) != frameOrientation )
            {
                throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                          ", existing ephemeris frame orientation is " + ephemeris->getReferenceFrameOrientation( ) +
                                          " but supplementary data frame orientation is " + frameOrientation + "." );
            }

            if( !ephemerides::isTabulatedEphemeris( ephemeris ) )
            {
                throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                          ", existing ephemeris is not tabulated." );
            }

            resetTabulatedEphemerisFromTrackingSupplementaryStateHistory( stateHistory, ephemeris, bodyName );
        }
        else
        {
            std::map< Time, Eigen::Vector6d > timeStateHistory;
            utilities::castMatrixMap< double, double, Time, double, 6, 1 >( stateHistory, timeStateHistory );
            bodies.at( bodyName )
                    ->setEphemeris( std::make_shared< ephemerides::TabulatedCartesianEphemeris< double, Time > >(
                            interpolators::createOneDimensionalInterpolator(
                                    timeStateHistory,
                                    interpolators::linearInterpolation( interpolators::huntingAlgorithm,
                                                                        interpolators::extrapolate_at_boundary ) ),
                            frameOrigin,
                            frameOrientation ) );
        }
    }

    if( !translationalStateSupplementaryData.empty( ) )
    {
        // The ephemeris object stores the state with respect to its own frame
        // origin. Rebuild the SystemOfBodies frame links so later observation
        // models obtain states with respect to the global frame origin.
        bodies.processBodyFrameDefinitions< double, Time >( );
    }
}

void setRotationalStateSupplementaryDataInBodies(
        simulation_setup::SystemOfBodies& bodies,
        const std::map< std::pair< std::string, std::string >, std::vector< data::RotationalStateSupplementaryData > >&
                rotationalStateSupplementaryData )
{
    for( auto it = rotationalStateSupplementaryData.begin( ); it != rotationalStateSupplementaryData.end( ); ++it )
    {
        std::string bodyName = it->first.first;
        std::string referencePointName = it->first.second;
        if( referencePointName != "" )
        {
            throw std::runtime_error(
                    "Error, reference point ID for setting rotational ephemeris from tracking supplementary data must be empty, but "
                    "found " +
                    referencePointName );
        }
        std::map< double, Eigen::Vector7d > rotationalStateHistory;
        std::vector< std::pair< double, std::pair< Eigen::Vector7d, Eigen::Vector7d > > >
                inconsistentDuplicateRotationalStateHistoryEntries;
        std::string baseFrameOrientation;

        for( unsigned int i = 0; i < it->second.size( ); ++i )
        {
            if( i == 0 )
            {
                baseFrameOrientation = it->second.at( i ).getBaseFrameOrientation( );
            }
            else if( it->second.at( i ).getBaseFrameOrientation( ) != baseFrameOrientation )
            {
                throw std::runtime_error(
                        "Error, inconsistent base frame orientations found when setting rotational state from tracking "
                        "supplementary data for body " +
                        bodyName + ". Found " + it->second.at( i ).getBaseFrameOrientation( ) + " but expected " + baseFrameOrientation +
                        "." );
            }

            const std::map< double, Eigen::Vector7d >& currentRotationalStateHistory = it->second.at( i ).getRotationalStateHistory( );
            for( auto stateIterator = currentRotationalStateHistory.begin( ); stateIterator != currentRotationalStateHistory.end( );
                 ++stateIterator )
            {
                if( rotationalStateHistory.count( stateIterator->first ) == 0 )
                {
                    rotationalStateHistory[ stateIterator->first ] = stateIterator->second;
                }
                else if( !rotationalStateHistory.at( stateIterator->first ).isApprox( stateIterator->second, 0.0 ) )
                {
                    inconsistentDuplicateRotationalStateHistoryEntries.push_back(
                            std::make_pair( stateIterator->first,
                                            std::make_pair( rotationalStateHistory.at( stateIterator->first ), stateIterator->second ) ) );
                }
            }
        }

        std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris = bodies.at( bodyName )->getRotationalEphemeris( );
        if( rotationalEphemeris != nullptr )
        {
            if( rotationalEphemeris->getBaseFrameOrientation( ) != baseFrameOrientation )
            {
                throw std::runtime_error( "Error when setting tracking supplementary rotational data in body " + bodyName +
                                          ", existing rotational ephemeris base frame orientation is " +
                                          rotationalEphemeris->getBaseFrameOrientation( ) +
                                          " but supplementary data base frame orientation is " + baseFrameOrientation + "." );
            }

            if( !ephemerides::isTabulatedRotationalEphemeris( rotationalEphemeris ) )
            {
                throw std::runtime_error( "Error when setting tracking supplementary data in body " + bodyName +
                                          ", existing rotational ephemeris is not tabulated." );
            }

            resetTabulatedRotationalEphemerisFromTrackingSupplementaryStateHistory( rotationalStateHistory, rotationalEphemeris, bodyName );
        }
        else
        {
            std::map< Time, Eigen::Vector7d > timeRotationalStateHistory;
            utilities::castMatrixMap< double, double, Time, double, 7, 1 >( rotationalStateHistory, timeRotationalStateHistory );
            bodies.at( bodyName )
                    ->setRotationalEphemeris( std::make_shared< ephemerides::TabulatedRotationalEphemeris< double, Time > >(
                            interpolators::createOneDimensionalInterpolator( timeRotationalStateHistory,
                                                                             interpolators::linearInterpolation( ) ),
                            baseFrameOrientation,
                            bodyName + "_Fixed" ) );
        }
    }
}

//! Function to create a piecewise linear frequency interpolator from frequency supplementary data entries (of a single
//! transmitter and frequency band), using the given handling of gaps between ramps. Returns nullptr if the entries are of
//! an unsupported kind.
std::shared_ptr< ground_stations::PiecewiseLinearFrequencyInterpolator > createFrequencyInterpolatorFromSupplementaryData(
        const std::vector< std::shared_ptr< data::FrequencySupplementaryData > >& frequencyDataEntries,
        const std::string& bodyName,
        const std::string& referencePointName,
        const ground_stations::FrequencyGapHandling gapHandling )
{
    std::vector< data::RampedFrequencySupplementaryData::FrequencyRamp > frequencyRamps;
    std::map< double, double > piecewiseConstantFrequencyHistory;

    for( unsigned int i = 0; i < frequencyDataEntries.size( ); ++i )
    {
        if( i > 0 &&
            frequencyDataEntries.at( i )->getFrequencySupplementaryDataKind( ) !=
                    frequencyDataEntries.at( 0 )->getFrequencySupplementaryDataKind( ) )
        {
            throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                      referencePointName +
                                      ": all frequency supplementary data entries of the same frequency band must have the same type." );
        }

        if( frequencyDataEntries.at( i )->getFrequencySupplementaryDataKind( ) == "ramped_frequency" )
        {
            std::shared_ptr< data::RampedFrequencySupplementaryData > rampedFrequencySupplementaryData =
                    std::dynamic_pointer_cast< data::RampedFrequencySupplementaryData >( frequencyDataEntries.at( i ) );
            if( rampedFrequencySupplementaryData == nullptr )
            {
                throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                          referencePointName +
                                          ": frequency data type is ramped, but derived object type is inconsistent." );
            }
            const std::vector< data::RampedFrequencySupplementaryData::FrequencyRamp >& currentFrequencyRamps =
                    rampedFrequencySupplementaryData->getFrequencyRamps( );
            frequencyRamps.insert( frequencyRamps.end( ), currentFrequencyRamps.begin( ), currentFrequencyRamps.end( ) );
        }
        else if( frequencyDataEntries.at( i )->getFrequencySupplementaryDataKind( ) == "piecewise_constant_frequency" )
        {
            std::shared_ptr< data::PiecewiseConstantFrequencySupplementaryData > piecewiseConstantFrequencySupplementaryData =
                    std::dynamic_pointer_cast< data::PiecewiseConstantFrequencySupplementaryData >( frequencyDataEntries.at( i ) );
            if( piecewiseConstantFrequencySupplementaryData == nullptr )
            {
                throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                          referencePointName +
                                          ": frequency data type is piecewise constant, but derived object type is inconsistent." );
            }
            for( const auto& [ epoch, frequency ] : piecewiseConstantFrequencySupplementaryData->getFrequencyHistory( ) )
            {
                // Match ramp-table merging: later entries replace earlier values at the same epoch.
                piecewiseConstantFrequencyHistory[ epoch ] = frequency;
            }
        }
    }

    if( frequencyDataEntries.at( 0 )->getFrequencySupplementaryDataKind( ) == "piecewise_constant_frequency" )
    {
        for( auto entry = piecewiseConstantFrequencyHistory.begin( ); entry != piecewiseConstantFrequencyHistory.end( ); ++entry )
        {
            const auto nextEntry = std::next( entry );
            const Time startTime( entry->first );
            // The final ramp needs a positive nominal duration. The existing
            // interpolator extrapolates it beyond this end time at zero rate.
            const Time endTime = nextEntry != piecewiseConstantFrequencyHistory.end( ) ? Time( nextEntry->first ) : startTime + 1.0;
            frequencyRamps.emplace_back( startTime, endTime, entry->second, 0.0 );
        }
    }

    if( frequencyDataEntries.at( 0 )->getFrequencySupplementaryDataKind( ) != "ramped_frequency" &&
        frequencyDataEntries.at( 0 )->getFrequencySupplementaryDataKind( ) != "piecewise_constant_frequency" )
    {
        return nullptr;
    }

    if( frequencyRamps.empty( ) )
    {
        throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                  referencePointName + ": no frequency entries were found." );
    }

    std::vector< Time > startTimes;
    std::vector< Time > endTimes;
    std::vector< double > rampRates;
    std::vector< double > startFrequencies;

    for( unsigned int i = 0; i < frequencyRamps.size( ); ++i )
    {
        startTimes.push_back( Time( frequencyRamps.at( i ).startTime_ ) );
        endTimes.push_back( Time( frequencyRamps.at( i ).endTime_ ) );
        rampRates.push_back( frequencyRamps.at( i ).frequencyRate_ );
        startFrequencies.push_back( frequencyRamps.at( i ).startFrequency_ );
    }

    return std::make_shared< ground_stations::PiecewiseLinearFrequencyInterpolator >(
            startTimes, endTimes, rampRates, startFrequencies, gapHandling );
}

void setFrequencySupplementaryDataInBodies(
        simulation_setup::SystemOfBodies& bodies,
        const std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::FrequencySupplementaryData > > >&
                frequencySupplementaryData )
{
    for( const auto& [ bodyReferencePoint, frequencyDataVector ] : frequencySupplementaryData )
    {
        std::string bodyName = bodyReferencePoint.first;
        std::string referencePointName = bodyReferencePoint.second;

        if( frequencyDataVector.empty( ) )
        {
            continue;
        }
        if( referencePointName != "" && bodies.at( bodyName )->getGroundStationMap( ).count( referencePointName ) == 0 )
        {
            throw std::runtime_error( "Error when setting ramped frequency supplementary data in body " + bodyName + ", ground station " +
                                      referencePointName + " was not found." );
        }

        // Group frequency data per frequency band
        std::map< std::string, std::vector< std::shared_ptr< data::FrequencySupplementaryData > > > frequencyDataPerBand;
        for( const auto& frequencyDataEntry : frequencyDataVector )
        {
            if( frequencyDataEntry == nullptr )
            {
                throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                          referencePointName + ": frequency data entry is null." );
            }
            frequencyDataPerBand[ frequencyDataEntry->getFrequencyBand( ) ].push_back( frequencyDataEntry );
        }

        // Band-specific and band-independent frequency data cannot be combined for a single transmitter
        const bool hasBandIndependentData = frequencyDataPerBand.count( "" ) > 0;
        if( hasBandIndependentData && frequencyDataPerBand.size( ) > 1 )
        {
            throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                      referencePointName + ": frequency data with and without frequency band cannot be combined." );
        }

        // Create the full frequency calculator for this transmitter before modifying any body, so that the existing calculator
        // is unchanged if an exception is thrown.
        std::shared_ptr< ground_stations::StationFrequencyInterpolator > frequencyCalculatorToAdd;
        if( hasBandIndependentData )
        {
            frequencyCalculatorToAdd = createFrequencyInterpolatorFromSupplementaryData(
                    frequencyDataPerBand.at( "" ), bodyName, referencePointName, ground_stations::extrapolate_at_gaps );
        }
        else
        {
            std::map< basic_astrodynamics::FrequencyBands, std::shared_ptr< ground_stations::StationFrequencyInterpolator > >
                    bandFrequencyInterpolators;
            for( auto const& [ frequencyBandName, frequencyDataEntries ] : frequencyDataPerBand )
            {
                basic_astrodynamics::FrequencyBands frequencyBand;
                try
                {
                    frequencyBand = basic_astrodynamics::getFrequencyBandFromString( frequencyBandName );
                }
                catch( const std::runtime_error& caughtException )
                {
                    throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                              referencePointName + ": " + std::string( caughtException.what( ) ) );
                }

                std::shared_ptr< ground_stations::PiecewiseLinearFrequencyInterpolator > frequencyInterpolator =
                        createFrequencyInterpolatorFromSupplementaryData(
                                frequencyDataEntries, bodyName, referencePointName, ground_stations::print_error_once_at_gaps );
                if( frequencyInterpolator != nullptr )
                {
                    bandFrequencyInterpolators[ frequencyBand ] = frequencyInterpolator;
                }
            }

            if( !bandFrequencyInterpolators.empty( ) )
            {
                frequencyCalculatorToAdd =
                        std::make_shared< ground_stations::MultiBandFrequencyInterpolator >( bandFrequencyInterpolators );
            }
        }

        if( frequencyCalculatorToAdd == nullptr )
        {
            continue;
        }

        try
        {
            if( referencePointName != "" )
            {
                bodies.at( bodyName )
                        ->getGroundStation( referencePointName )
                        ->addTransmittingFrequencyCalculator( frequencyCalculatorToAdd );
            }
            else
            {
                if( bodies.at( bodyName )->getVehicleSystems( ) == nullptr )
                {
                    bodies.at( bodyName )->setVehicleSystems( std::make_shared< system_models::VehicleSystems >( ) );
                }
                bodies.at( bodyName )->getVehicleSystems( )->addTransmittedFrequencyCalculator( frequencyCalculatorToAdd );
            }
        }
        catch( const std::runtime_error& caughtException )
        {
            throw std::runtime_error( "Error when setting frequency supplementary data in body " + bodyName + ", reference point " +
                                      referencePointName + ": " + std::string( caughtException.what( ) ) );
        }
    }
}

void setInstrumentSupplementaryDataInBodies(
        simulation_setup::SystemOfBodies& bodies,
        const std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::InstrumentSupplementaryData > > >&
                instrumentSupplementaryData )
{
    for( auto it = instrumentSupplementaryData.begin( ); it != instrumentSupplementaryData.end( ); ++it )
    {
        std::string bodyName = it->first.first;
        std::string referencePointName = it->first.second;

        for( unsigned int i = 0; i < it->second.size( ); ++i )
        {
            if( it->second.at( i ) == nullptr )
            {
                throw std::runtime_error( "Error when setting instrument supplementary data in body " + bodyName + ", reference point " +
                                          referencePointName + ": instrument data entry is null." );
            }

            if( it->second.at( i )->getInstrumentSupplementaryDataKind( ) == "camera_settings" )
            {
                std::shared_ptr< data::CameraInstrumentSupplementaryData > cameraSupplementaryData =
                        std::dynamic_pointer_cast< data::CameraInstrumentSupplementaryData >( it->second.at( i ) );
                if( cameraSupplementaryData == nullptr )
                {
                    throw std::runtime_error( "Error when setting camera supplementary data in body " + bodyName + ", reference point " +
                                              referencePointName +
                                              ": instrument data type is camera, but derived object type is inconsistent." );
                }

                if( referencePointName != "" && referencePointName != cameraSupplementaryData->getCameraId( ) )
                {
                    throw std::runtime_error( "Error when setting camera supplementary data in body " + bodyName + ", reference point " +
                                              referencePointName + " does not match camera id " + cameraSupplementaryData->getCameraId( ) +
                                              "." );
                }

                if( bodies.at( bodyName )->getVehicleSystems( ) == nullptr )
                {
                    bodies.at( bodyName )->setVehicleSystems( std::make_shared< system_models::VehicleSystems >( ) );
                }

                if( bodies.at( bodyName )->getVehicleSystems( )->getCameraMap( ).count( cameraSupplementaryData->getCameraId( ) ) != 0 )
                {
                    throw std::runtime_error( "Error when setting camera supplementary data in body " + bodyName + ", camera " +
                                              cameraSupplementaryData->getCameraId( ) +
                                              " already exists. Overriding camera settings is not allowed." );
                }

                // One projection model per picture, or a single one if the calibration is the same for all pictures.
                std::vector< data::CameraCalibration > calibrations;
                for( const auto& rotationEntry : cameraSupplementaryData->getRotationFromInertialToCameraFrameHistory( ) )
                {
                    calibrations.push_back( cameraSupplementaryData->getCalibration( rotationEntry.first ) );
                }
                if( calibrations.empty( ) )
                {
                    calibrations.push_back( cameraSupplementaryData->getCalibration( ) );
                }
                else if( std::all_of( calibrations.begin( ), calibrations.end( ), [ & ]( const data::CameraCalibration& calibration ) {
                             return calibration.isApprox( calibrations.front( ) );
                         } ) )
                {
                    calibrations.resize( 1 );
                }
                std::vector< std::shared_ptr< system_models::CameraProjectionModel > > projectionModels;
                for( const data::CameraCalibration& calibration : calibrations )
                {
                    projectionModels.push_back( std::make_shared< system_models::PsfCameraProjectionModel >(
                            calibration.focalLength_,
                            calibration.principalPoint_,
                            calibration.kMatrix_,
                            cameraSupplementaryData->getDistortionCoefficients( ),
                            cameraSupplementaryData->getMountingOffsets( ),
                            calibration.fieldOfViewBounds_ ) );
                }

                // For a calibration that changes between pictures, the projection model of the first picture is replaced by those of
                // all pictures in setPictures below.
                const std::vector< double > tdbPictureEpochs =
                        getTdbPictureEpochs( cameraSupplementaryData->getRotationFromInertialToCameraFrameHistory( ) );
                std::shared_ptr< simulation_setup::CameraSettings > cameraSettings = std::make_shared< simulation_setup::CameraSettings >(
                        cameraSupplementaryData->getCameraId( ),
                        Eigen::Vector3d::Zero( ),
                        projectionModels.at( 0 ),
                        cameraSupplementaryData->getBodyFixedPosition( ),
                        createCameraPointingFunction( bodies, *cameraSupplementaryData, tdbPictureEpochs ) );
                simulation_setup::createCamera( bodies.at( bodyName ), cameraSettings );
                const std::shared_ptr< system_models::Camera > camera =
                        bodies.at( bodyName )->getVehicleSystems( )->getCamera( cameraSupplementaryData->getCameraId( ) );
                camera->setPointingReferenceBodyName( cameraSupplementaryData->getPointingReferenceBodyName( ) );

                // One pointing correction per picture, with the picture identifiers in time order.
                camera->setPictures( tdbPictureEpochs,
                                     cameraSupplementaryData->getPerPictureValues( cameraSupplementaryData->getPictureIdHistory( ),
                                                                                   "picture identifiers" ),
                                     projectionModels.size( ) > 1 ? projectionModels : decltype( projectionModels )( ) );
            }
            else
            {
                throw std::runtime_error( "Error when setting instrument supplementary data in body " + bodyName + ", reference point " +
                                          referencePointName + ": unsupported instrument data type." );
            }
        }
    }
}

void setReferencePointSupplementaryDataInBodies(
        simulation_setup::SystemOfBodies& bodies,
        const std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::ReferencePointSupplementaryData > > >&
                referencePointSupplementaryData )
{
    for( auto it = referencePointSupplementaryData.begin( ); it != referencePointSupplementaryData.end( ); ++it )
    {
        const std::string& bodyName = it->first.first;
        const std::string& referencePointName = it->first.second;
        if( referencePointName.empty( ) )
        {
            throw std::runtime_error( "Error when setting reference point supplementary data in body " + bodyName +
                                      ": reference point name is empty." );
        }
        if( !bodies.doesBodyExist( bodyName ) )
        {
            throw std::runtime_error( "Error when setting reference point supplementary data: body " + bodyName + " does not exist." );
        }

        const Eigen::Vector3d position = it->second.at( 0 )->getBodyFixedPosition( );
        for( const std::shared_ptr< data::ReferencePointSupplementaryData >& currentData : it->second )
        {
            if( !currentData->getBodyFixedPosition( ).isApprox( position ) )
            {
                throw std::runtime_error( "Error when setting reference point supplementary data in body " + bodyName +
                                          ": conflicting positions given for reference point " + referencePointName + "." );
            }
        }

        std::shared_ptr< simulation_setup::Body > body = bodies.at( bodyName );
        if( body->getGroundStationMap( ).count( referencePointName ) == 0 )
        {
            simulation_setup::createGroundStation( body, referencePointName, position, coordinate_conversions::cartesian_position );
        }
        else
        {
            const Eigen::Vector3d existingPosition =
                    body->getGroundStation( referencePointName )->getNominalStationState( )->getNominalCartesianPosition( );
            if( !existingPosition.isApprox( position ) )
            {
                throw std::runtime_error( "Error when setting reference point supplementary data in body " + bodyName +
                                          ": reference point " + referencePointName + " already exists at a different position." );
            }
        }
    }
}

void setTrackingSupplementaryDataInBodies( simulation_setup::SystemOfBodies& bodies,
                                           const std::vector< data::TrackingSupplementaryData >& supplementaryData )
{
    std::map< std::pair< std::string, std::string >, std::vector< data::TranslationalStateSupplementaryData > >
            translationalStateSupplementaryData;
    std::map< std::pair< std::string, std::string >, std::vector< data::RotationalStateSupplementaryData > >
            rotationalStateSupplementaryData;
    std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::FrequencySupplementaryData > > >
            frequencySupplementaryData;
    std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::InstrumentSupplementaryData > > >
            instrumentSupplementaryData;
    std::map< std::pair< std::string, std::string >, std::vector< std::shared_ptr< data::ReferencePointSupplementaryData > > >
            referencePointSupplementaryData;

    for( const data::TrackingSupplementaryData& currentSupplementaryData : supplementaryData )
    {
        const std::pair< std::string, std::string > bodyReferencePoint =
                std::make_pair( currentSupplementaryData.getBodyName( ), currentSupplementaryData.getReferencePointName( ) );

        if( currentSupplementaryData.isPassiveRadarReflector( ) )
        {
            std::shared_ptr< simulation_setup::Body > body = bodies.at( currentSupplementaryData.getBodyName( ) );
            if( body->getVehicleSystems( ) == nullptr )
            {
                body->setVehicleSystems( std::make_shared< system_models::VehicleSystems >( ) );
            }
            body->getVehicleSystems( )->setTransponderTurnaroundRatio(
                    []( basic_astrodynamics::FrequencyBands, basic_astrodynamics::FrequencyBands ) { return 1.0; } );
        }

        if( !currentSupplementaryData.getTranslationalStateSupplementaryData( ).getStateHistory( ).empty( ) )
        {
            translationalStateSupplementaryData[ bodyReferencePoint ].push_back(
                    currentSupplementaryData.getTranslationalStateSupplementaryData( ) );
        }
        if( !currentSupplementaryData.getRotationalStateSupplementaryData( ).getRotationalStateHistory( ).empty( ) )
        {
            rotationalStateSupplementaryData[ bodyReferencePoint ].push_back(
                    currentSupplementaryData.getRotationalStateSupplementaryData( ) );
        }

        const std::vector< std::shared_ptr< data::FrequencySupplementaryData > >& currentFrequencySupplementaryData =
                currentSupplementaryData.getFrequencySupplementaryData( );
        if( !currentFrequencySupplementaryData.empty( ) )
        {
            frequencySupplementaryData[ bodyReferencePoint ].insert( frequencySupplementaryData[ bodyReferencePoint ].end( ),
                                                                     currentFrequencySupplementaryData.begin( ),
                                                                     currentFrequencySupplementaryData.end( ) );
        }

        if( currentSupplementaryData.getReferencePointSupplementaryData( ) != nullptr )
        {
            referencePointSupplementaryData[ bodyReferencePoint ].push_back(
                    currentSupplementaryData.getReferencePointSupplementaryData( ) );
        }

        const std::vector< std::shared_ptr< data::InstrumentSupplementaryData > >& currentInstrumentSupplementaryData =
                currentSupplementaryData.getInstrumentSupplementaryData( );
        if( !currentInstrumentSupplementaryData.empty( ) )
        {
            instrumentSupplementaryData[ bodyReferencePoint ].insert( instrumentSupplementaryData[ bodyReferencePoint ].end( ),
                                                                      currentInstrumentSupplementaryData.begin( ),
                                                                      currentInstrumentSupplementaryData.end( ) );
        }
    }

    setTranslationalStateSupplementaryDataInBodies( bodies, translationalStateSupplementaryData );
    setRotationalStateSupplementaryDataInBodies( bodies, rotationalStateSupplementaryData );
    setReferencePointSupplementaryDataInBodies( bodies, referencePointSupplementaryData );
    setFrequencySupplementaryDataInBodies( bodies, frequencySupplementaryData );
    setInstrumentSupplementaryDataInBodies( bodies, instrumentSupplementaryData );
}

void setTrackingSupplementaryDataInBodies( simulation_setup::SystemOfBodies& bodies,
                                           const std::vector< std::shared_ptr< data::TrackingSupplementaryData > >& supplementaryData )
{
    std::vector< data::TrackingSupplementaryData > supplementaryDataValues;
    supplementaryDataValues.reserve( supplementaryData.size( ) );
    for( const std::shared_ptr< data::TrackingSupplementaryData >& currentSupplementaryData : supplementaryData )
    {
        if( currentSupplementaryData == nullptr )
        {
            throw std::runtime_error( "Error when setting tracking supplementary data in bodies, supplementary data entry is null." );
        }
        supplementaryDataValues.push_back( *currentSupplementaryData );
    }

    setTrackingSupplementaryDataInBodies( bodies, supplementaryDataValues );
}

}  // namespace observation_models

}  // namespace tudat
