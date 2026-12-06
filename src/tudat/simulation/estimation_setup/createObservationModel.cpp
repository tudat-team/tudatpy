/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include <map>

#include <functional>

#include "tudat/simulation/estimation_setup/createObservationModelFactory.h"

namespace tudat
{

namespace observation_models
{

std::vector< LinkDefinition > getObservationModelListLinkEnds(
        const std::vector< std::shared_ptr< ObservationModelSettings > >& observationModelList )
{
    std::vector< LinkDefinition > linkEndsList;
    for( unsigned int i = 0; i < observationModelList.size( ); i++ )
    {
        linkEndsList.push_back( observationModelList.at( i )->linkEnds_ );
    }
    return linkEndsList;
}

std::map< ObservableType, std::vector< std::shared_ptr< ObservationModelSettings > > > sortObservationModelSettingsByType(
        const std::vector< std::shared_ptr< ObservationModelSettings > >& observationModelSettings )
{
    std::map< ObservableType, std::vector< std::shared_ptr< ObservationModelSettings > > > sortedObservationModelSettings;
    for( unsigned int i = 0; i < observationModelSettings.size( ); i++ )
    {
        sortedObservationModelSettings[ observationModelSettings.at( i )->observableType_ ].push_back( observationModelSettings.at( i ) );
    }
    return sortedObservationModelSettings;
}

std::function< double( basic_astrodynamics::FrequencyBands, basic_astrodynamics::FrequencyBands ) > getTurnaroundFunction(
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEnds& linkEnds )
{
    std::function< double( basic_astrodynamics::FrequencyBands, basic_astrodynamics::FrequencyBands ) > turnaroundRatioFunction;
    // Check if retransmitter is a body
    if( linkEnds.at( observation_models::retransmitter ).getReferencePointName( ) == "" ||
        !simulation_setup::isReferencePointGroundStation( bodies,
                                                          linkEnds.at( observation_models::retransmitter ).bodyName_,
                                                          linkEnds.at( observation_models::retransmitter ).getReferencePointName( ) ) )
    {
        if( bodies.getBody( linkEnds.at( observation_models::retransmitter ).bodyName_ )->getVehicleSystems( ) == nullptr )
        {
            throw std::runtime_error(
                    "Error when retrieving turnaround ratio: vehicle systems are not "
                    "defined for retransmitter link end body " +
                    linkEnds.at( observation_models::retransmitter ).bodyName_ + "." );
        }
        turnaroundRatioFunction = bodies.getBody( linkEnds.at( observation_models::retransmitter ).bodyName_ )
                                          ->getVehicleSystems( )
                                          ->getTransponderTurnaroundRatio( );
    }
    // If retransmitter is a ground station of the body
    else
    {
        if( bodies.getBody( linkEnds.at( observation_models::retransmitter ).bodyName_ )
                    ->getGroundStation( linkEnds.at( observation_models::retransmitter ).getReferencePointName( ) )
                    ->getVehicleSystems( ) == nullptr )
        {
            throw std::runtime_error(
                    "Error when retrieving turnaround ratio: vehicle systems are not "
                    "defined for retransmitter link end ID " +
                    linkEnds.at( observation_models::retransmitter ).getReferencePointName( ) + "." );
        }
        turnaroundRatioFunction = bodies.getBody( linkEnds.at( observation_models::retransmitter ).bodyName_ )
                                          ->getGroundStation( linkEnds.at( observation_models::retransmitter ).getReferencePointName( ) )
                                          ->getVehicleSystems( )
                                          ->getTransponderTurnaroundRatio( );
    }
    return turnaroundRatioFunction;
}

std::shared_ptr< ground_stations::StationFrequencyInterpolator > getTransmittingFrequencyInterpolator(
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEnds& linkEnds )
{
    std::string transmittingBody = linkEnds.at( observation_models::transmitter ).bodyName_;
    std::string transmittingPoint = linkEnds.at( observation_models::transmitter ).getReferencePointName( );

    bool transmitterFound = false;
    std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmitterFrequency;

    if( bodies.at( transmittingBody )->getVehicleSystems( ) != nullptr )
    {
        if( bodies.at( transmittingBody )->getVehicleSystems( )->getTransmittedFrequencyCalculator( ) != nullptr )
        {
            transmitterFrequency = bodies.at( transmittingBody )->getVehicleSystems( )->getTransmittedFrequencyCalculator( );
            transmitterFound = true;
        }
    }

    if( bodies.at( transmittingBody )->getGroundStationMap( ).count( transmittingPoint ) != 0 )
    {
        if( bodies.getBody( transmittingBody )->getGroundStation( transmittingPoint )->getTransmittingFrequencyCalculator( ) != nullptr )
        {
            transmitterFrequency =
                    bodies.getBody( transmittingBody )->getGroundStation( transmittingPoint )->getTransmittingFrequencyCalculator( );
            if( transmitterFound == false )
            {
                transmitterFound = true;
            }
            else
            {
                throw std::runtime_error( "Error when finding transmitter, two candidates found (in body station and in body systems)" );
            }
        }
    }

    if( transmitterFound == false )
    {
        throw std::runtime_error(
                "Error when creating observation model: transmitted frequency not  "
                "defined for link end " +
                linkEnds.at( observation_models::transmitter ).bodyName_ + ", " +
                linkEnds.at( observation_models::transmitter ).getReferencePointName( ) );
    }
    return transmitterFrequency;
}

std::shared_ptr< LinkEndMotionQuadrature > createLinkEndMotionQuadrature(
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEnds& linkEnds,
        const std::shared_ptr< DsnDopplerQuadratureSettings > quadratureSettings )
{
    // Per link end (transmitter to receiver): state of its body, and position of its reference point w.r.t. the body
    std::vector< std::function< Eigen::Vector6d( const Time& ) > > bodyStateFunctions;
    std::vector< std::function< Eigen::Vector3d( const Time& ) > > referencePointPositionFunctions;
    for( unsigned int i = 0; i < linkEnds.size( ); i++ )
    {
        LinkEndId linkEnd = linkEnds.at( getNWayLinkEnumFromIndex( i, linkEnds.size( ) ) );
        std::shared_ptr< simulation_setup::Body > body = bodies.at( linkEnd.bodyName_ );
        std::string referencePoint = linkEnd.getReferencePointName( );

        // State of the body in the global frame
        bodyStateFunctions.push_back(
                [ = ]( const Time& time ) { return body->getStateInBaseFrameFromEphemeris< double, Time >( time ); } );

        // Reference point w.r.t. the body, in the orientation of the global frame (as in createReferencePointEphemerisFromId)
        if( referencePoint == "" )
        {
            // Body center
            referencePointPositionFunctions.push_back( nullptr );
        }
        else if( !simulation_setup::isReferencePointGroundStation( body, referencePoint ) )
        {
            // Reference point of the vehicle systems (e.g. spacecraft antenna), rotated with the spacecraft attitude
            std::shared_ptr< system_models::VehicleSystems > vehicleSystems = body->getVehicleSystems( );
            referencePointPositionFunctions.push_back( [ = ]( const Time& time ) {
                return Eigen::Vector3d(
                        ephemerides::transformStateToInertialOrientation< double, Time >(
                                vehicleSystems->getReferencePointStateInBodyFixedFrame< double, Time >( referencePoint, time ),
                                time,
                                body->getRotationalEphemeris( ) )
                                .segment( 0, 3 ) );
            } );
        }
        else
        {
            // Ground station, rotated with the body
            std::shared_ptr< ground_stations::GroundStation > station = body->getGroundStation( referencePoint );
            std::string frameOrigin = bodies.getFrameOrigin( );
            referencePointPositionFunctions.push_back( [ = ]( const Time& time ) {
                return Eigen::Vector3d( ephemerides::transformStateToInertialOrientation< double, Time >(
                                                station->getStateInPlanetFixedFrame< double, Time >( time, frameOrigin ),
                                                time,
                                                body->getRotationalEphemeris( ) )
                                                .segment( 0, 3 ) );
            } );
        }
    }
    return std::make_shared< LinkEndMotionQuadrature >( bodyStateFunctions,
                                                        referencePointPositionFunctions,
                                                        quadratureSettings->maximumSubIntervalLength_,
                                                        quadratureSettings->numberOfNodes_ );
}

}  // namespace observation_models

}  // namespace tudat
