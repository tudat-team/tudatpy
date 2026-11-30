/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_VEHICLESYSTEMS_H
#define TUDAT_VEHICLESYSTEMS_H

#include <cmath>
#include <map>
#include <iostream>

#include <memory>

#include "tudat/astro/electromagnetism/reflectionLaw.h"
#include "tudat/astro/ephemerides/rotationalEphemeris.h"
#include "tudat/astro/ground_stations/transmittingFrequencies.h"
#include "tudat/astro/system_models/engineModel.h"
#include "tudat/astro/system_models/vehicleExteriorPanels.h"
#include "tudat/astro/basic_astro/frequencyBands.h"
#include "tudat/astro/system_models/transponderTurnaroundRatios.h"
#include "tudat/astro/ephemerides/constantEphemeris.h"

namespace tudat
{

namespace system_models
{

class TimingSystem;
class Camera;

//! Wrapper class that contains the relevant hardware systems of a vehicle.
/*!
 *  Wrapper class that contains the relevant hardware systems of a vehicle. Not all member objects need to be set; nullptr
 *  member objects denote that the vehicle does not contain the associated hardware.
 */
class VehicleSystems
{
public:
    //! Constructor
    /*!
     * Constructor
     * \param dryMass Total dry mass of the vehicle (not defined; NaN by default).
     */
    VehicleSystems( const double dryMass = TUDAT_NAN ):
        currentOrientationTime_( TUDAT_NAN ), dryMass_( dryMass ), transponderDelay_( TUDAT_NAN )
    {}

    //! Destructor
    ~VehicleSystems( ) {}

    //! Function to retrieve the engine models
    /*!
     * Function to retrieve the engine models
     * \return Named list of engine models in the vehicle
     */
    std::map< std::string, std::shared_ptr< EngineModel > > getEngineModels( )
    {
        return engineModels_;
    }

    std::shared_ptr< EngineModel > getEngineModel( const std::string engineName )
    {
        if( engineModels_.count( engineName ) == 0 )
        {
            throw std::runtime_error( "Error when retrieving engine " + engineName + ", no such engine found." );
        }
        return engineModels_.at( engineName );
    }

    //! Function to set a single engine in the vehicle
    /*!
     * Function to set a single engine in the vehicle. Each engine can be identified by a string. If only a single
     * engine is set, the default (empty string) can be used.
     * \param engineModel Model of engine that is to be set
     * \param engineName Reference id of the engine that is to be set.
     */
    void setEngineModel( const std::shared_ptr< EngineModel > engineModel )
    {
        // Check if engine with this name already exists.
        if( engineModels_.count( engineModel->getEngineName( ) ) )
        {
            std::cerr << "Warning, engine model of name " << engineModel->getEngineName( ) << " already exists, overriding old model"
                      << std::endl;
        }

        engineModels_[ engineModel->getEngineName( ) ] = engineModel;
    }

    std::shared_ptr< system_models::TimingSystem > getTimingSystem( )
    {
        return timingSystem_;
    }

    void setTimingSystem( const std::shared_ptr< system_models::TimingSystem > timingSystem )
    {
        timingSystem_ = timingSystem;
    }

    //! Function to retrieve the total dry mass of the vehicle
    /*!
     * Function to retrieve the  total dry mass of the vehicle
     * \return Total dry mass of the vehicle
     */
    double getDryMass( )
    {
        return dryMass_;
    }

    //! Function to set the current deflection of a single control surface
    /*!
     * Function to set the current deflection of a single control surface
     * \param controlSurfaceId Name of control surface for which deflection is to be set
     * \param deflectionAngle Current deflection of control surface that is to be set.
     */
    void setCurrentControlSurfaceDeflection( const std::string& controlSurfaceId, const double deflectionAngle )
    {
        currentControlSurfaceDeflections_[ controlSurfaceId ] = deflectionAngle;
    }

    bool doesControlSurfaceExist( const std::string& controlSurfaceName )
    {
        return ( currentControlSurfaceDeflections_.count( controlSurfaceName ) > 0 );
    }

    //! Function to retrieve the current deflection of a single control surface
    /*!
     * Function to retrieve the current deflection of a single control surface
     * \param controlSurfaceId Name of control surface for which deflection is to be set
     * \return Current deflection of control surface that is requested.
     */
    double getCurrentControlSurfaceDeflection( const std::string& controlSurfaceId )
    {
        if( currentControlSurfaceDeflections_.count( controlSurfaceId ) == 0 )
        {
            throw std::runtime_error( "Error when retrieving control surface deflection of control surface " + controlSurfaceId +
                                      ", control surface not yet created" );
        }
        return currentControlSurfaceDeflections_.at( controlSurfaceId );
    }

    //! Function to (re)set the vehicle nose radius
    /*!
     * Function to (re)set the vehicle nose radius
     * \param noseRadius The  vehicle nose radius that is to be set
     */
    void setNoseRadius( const double noseRadius )
    {
        noseRadius_ = noseRadius;
    }

    //! Function to retrieve the vehicle nose radius
    /*!
     * Function to retrieve the vehicle nose radius
     * \return The vehicle nose radius
     */
    double getNoseRadius( )
    {
        return noseRadius_;
    }

    //! Function to (re)set the vehicle wall emissivity
    /*!
     * Function to (re)set the vehicle wall emissivity
     * \param wallEmissivity The vehicle wall emissivity that is to be set
     */
    void setWallEmissivity( const double wallEmissivity )
    {
        wallEmissivity_ = wallEmissivity;
    }

    //! Function to retrieve the vehicle wall emissivity
    /*!
     * Function to retrieve the vehicle wall emissivity
     * \return The vehicle wall emissivity
     */
    double getWallEmissivity( )
    {
        return wallEmissivity_;
    }

    void resetTime( )
    {
        currentOrientationTime_ = TUDAT_NAN;
    }

    void updatePartOrientations( const double time )
    {
        if( !( time == currentOrientationTime_ ) )
        {
            for( auto it : vehiclePartOrientation_ )
            {
                currentVehiclePartRotationToBodyFixedFrame_[ it.first ] = it.second->getRotationToBaseFrame( time );
            }
            currentVehiclePartRotationToBodyFixedFrame_[ "" ] = Eigen::Quaterniond::Identity( );
            unsigned int buffer = 0;
            for( auto it : vehicleExteriorPanels_ )
            {
                for( unsigned int i = 0; i < it.second.size( ); i++ )
                {
                    allPanels_.at( i + buffer )->updatePanel( currentVehiclePartRotationToBodyFixedFrame_.at( it.first ) );
                }
                buffer += it.second.size( );
            }
            currentOrientationTime_ = time;
        }
    }

    Eigen::Quaterniond getPartRotationToBaseFrame( const std::string& partName )
    {
        if( currentOrientationTime_ == TUDAT_NAN )
        {
            throw std::runtime_error( "Error when retrieving orientation of body part " + partName + ", current time is NaN" );
        }
        else if( currentVehiclePartRotationToBodyFixedFrame_.count( partName ) == 0 )
        {
            if( vehiclePartOrientation_.count( partName ) == 0 )
            {
                throw std::runtime_error( "Error when retrieving orientation of body part " + partName +
                                          ", part rotation model not defined" );
            }
            else
            {
                throw std::runtime_error( "Error when retrieving orientation of body part " + partName + ", part not updated" );
            }
        }

        return currentVehiclePartRotationToBodyFixedFrame_.at( partName );
    }

    void setVehicleExteriorPanels(
            const std::map< std::string, std::vector< std::shared_ptr< VehicleExteriorPanel > > > vehicleExteriorPanels )
    {
        vehicleExteriorPanels_ = vehicleExteriorPanels;
        // group all panels in a vector
        totalNumberOfPanels_ = 0;
        for( auto it : vehicleExteriorPanels_ )
        {
            allPanels_.insert( allPanels_.end( ), it.second.begin( ), it.second.end( ) );
            totalNumberOfPanels_ += it.second.size( );
        }
        // check if macro-model is loaded (find at least one isGeometryDefined == false)
        panelGeometryDefined_ = true;
        for( int i = 0; i < totalNumberOfPanels_; i++ )
        {
            if( !allPanels_.at( i )->isGeometryDefined( ) )
            {
                panelGeometryDefined_ = false;
                break;
            }
        }
        if( panelGeometryDefined_ )
        {
            system_models::Triangle3d triangleI, triangleJ;
            std::vector< Eigen::Vector3d > verticesI, verticesJ;
            // find neighbours
            for( int i = 0; i < totalNumberOfPanels_; i++ )
            {
                std::vector< int > neighboringSurfaces;
                for( int j = 0; j < totalNumberOfPanels_; j++ )
                {
                    if( i == j )
                    {
                        continue;
                    }
                    system_models::Triangle3d triangleI = allPanels_.at( i )->getFrameFixedTriangle3d( );
                    system_models::Triangle3d triangleJ = allPanels_.at( j )->getFrameFixedTriangle3d( );
                    verticesI = { triangleI.getVertexA( ), triangleI.getVertexB( ), triangleI.getVertexC( ) };
                    verticesJ = { triangleJ.getVertexA( ), triangleJ.getVertexB( ), triangleJ.getVertexC( ) };
                    int match = 0;
                    for( int n = 0; n < 3; n++ )
                    {
                        for( int m = 0; m < 3; m++ )
                        {
                            if( verticesI[ n ].isApprox( verticesJ[ m ] ) )
                            {
                                match++;
                            }
                        }
                    }
                    if( match == 2 )
                    {
                        neighboringSurfaces.push_back( j );
                    }
                    if( neighboringSurfaces.size( ) == 3 )
                    {
                        allPanels_.at( i )->setNeighboringSurfaces( neighboringSurfaces );
                        break;  // found all the neighbours, skip to next panel
                    }
                }
            }
        }
    }

    std::map< std::string, std::vector< std::shared_ptr< VehicleExteriorPanel > > > getVehicleExteriorPanels( )
    {
        return vehicleExteriorPanels_;
    }

    std::vector< std::shared_ptr< system_models::VehicleExteriorPanel > >& getAllPanels( )
    {
        return allPanels_;
    }

    int getTotalNumberOfPanels( )
    {
        int numberOfPanels = 0;
        for( auto it : vehicleExteriorPanels_ )
        {
            numberOfPanels += it.second.size( );
        }
        return numberOfPanels;
    }

    void setVehiclePartOrientation(
            const std::map< std::string, std::shared_ptr< ephemerides::RotationalEphemeris > > vehiclePartOrientation )
    {
        vehiclePartOrientation_ = vehiclePartOrientation;
    }

    void setTransponderTurnaroundRatio(
            std::function< double( basic_astrodynamics::FrequencyBands uplinkBand, basic_astrodynamics::FrequencyBands downlinkBand ) >
                    transponderRatioFunction = &getDsnDefaultTurnaroundRatios )
    {
        transponderTurnaroundRatio_ = transponderRatioFunction;
    }

    void setDefaultTransponderTurnaroundRatio( )
    {
        setTransponderTurnaroundRatio( );
    }

    void setTransponderTurnaroundRatio(
            const std::map< std::pair< basic_astrodynamics::FrequencyBands, basic_astrodynamics::FrequencyBands >, double >&
                    transponderRatioPerUplinkAndDownlinkFrequencyBand )
    {
        transponderTurnaroundRatio_ = [ = ]( basic_astrodynamics::FrequencyBands uplinkBand,
                                             basic_astrodynamics::FrequencyBands downlinkBand ) {
            return transponderRatioPerUplinkAndDownlinkFrequencyBand.at( std::make_pair( uplinkBand, downlinkBand ) );
        };
    }

    std::function< double( basic_astrodynamics::FrequencyBands uplinkBand, basic_astrodynamics::FrequencyBands downlinkBand ) >
    getTransponderTurnaroundRatio( )
    {
        if( transponderTurnaroundRatio_ == nullptr )
        {
            throw std::runtime_error(
                    "Error when retrieving transponder turnaround ratio from vehicle systems: "
                    "turnaround ratio function is not defined." );
        }
        return transponderTurnaroundRatio_;
    }

    void setTransponderDelay( const double transponderDelay )
    {
        transponderDelay_ = transponderDelay;
    }

    bool isTransponderDelayDefined( ) const
    {
        return !std::isnan( transponderDelay_ );
    }

    double getTransponderDelay( )
    {
        if( !isTransponderDelayDefined( ) )
        {
            throw std::runtime_error( "Error when retrieving transponder delay from vehicle systems: transponder delay is not defined." );
        }
        return transponderDelay_;
    }

    bool doesReferencePointExist( const std::string referencePoint )
    {
        return ( referencePoints_.count( referencePoint ) > 0 );
    }

    std::shared_ptr< ephemerides::Ephemeris > getReferencePointEphemerisInBodyFixedFrame( const std::string referencePoint )
    {
        return referencePoints_.at( referencePoint );
    }

    Eigen::Vector3d getReferencePointPositionInBodyFixedFrame( const std::string referencePoint, const double time )
    {
        return referencePoints_.at( referencePoint )->getCartesianPosition( time );
    }

    void setReferencePointPosition( const std::string referencePoint,
                                    const Eigen::Vector3d& location,
                                    const std::string frameOrigin = "",
                                    const std::string frameOrientation = "" )
    {
        Eigen::Vector6d pointState = Eigen::Vector6d::Zero( );
        pointState.segment( 0, 3 ) = location;
        referencePoints_[ referencePoint ] =
                std::make_shared< ephemerides::ConstantEphemeris >( pointState, frameOrigin, frameOrientation );
    }

    void setReferencePointPosition( const std::string referencePoint, std::shared_ptr< ephemerides::Ephemeris > referencePointEphemeris )
    {
        referencePoints_[ referencePoint ] = referencePointEphemeris;
    }

    std::map< std::string, std::shared_ptr< ephemerides::Ephemeris > > getReferencePoints( )
    {
        return referencePoints_;
    }

    //! Function to return reference points with fixed position in body-fixed frame only.
    std::map< std::string, std::shared_ptr< ephemerides::ConstantEphemeris > > getFixedReferencePoints( )
    {
        std::map< std::string, std::shared_ptr< ephemerides::ConstantEphemeris > > fixedReferencePoints;
        for( auto it : referencePoints_ )
        {
            if( std::dynamic_pointer_cast< ephemerides::ConstantEphemeris >( it.second ) != nullptr )
            {
                fixedReferencePoints[ it.first ] = std::dynamic_pointer_cast< ephemerides::ConstantEphemeris >( it.second );
            }
        }
        return fixedReferencePoints;
    }

    template< typename StateScalarType, typename TimeType >
    Eigen::Matrix< StateScalarType, 6, 1 > getReferencePointStateInBodyFixedFrame( const std::string referencePoint, const TimeType& time )
    {
        return referencePoints_.at( referencePoint )->getTemplatedStateFromEphemeris< StateScalarType, TimeType >( time );
    }

    bool isPanelGeometryDefined( ) const
    {
        return panelGeometryDefined_;
    }

    int getTotalNumberOfPanels( ) const
    {
        return totalNumberOfPanels_;
    }

    std::shared_ptr< ground_stations::StationFrequencyInterpolator > getTransmittedFrequencyCalculator( )
    {
        return transmittedFrequencyCalculator_;
    }

    void setTransmittedFrequencyCalculator(
            const std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmittedFrequencyCalculator )
    {
        transmittedFrequencyCalculator_ = transmittedFrequencyCalculator;
    }

    //! Function to add an object used to compute the transmitted frequency, combining it with any existing calculator
    //! (see ground_stations::combineTransmittingFrequencyCalculators). The calculator is stored as given (not copied), and
    //! later additions are merged into the stored calculator in place.
    void addTransmittedFrequencyCalculator(
            const std::shared_ptr< ground_stations::StationFrequencyInterpolator >& transmittedFrequencyCalculator,
            const std::optional< basic_astrodynamics::FrequencyBands >& frequencyBand = std::nullopt )
    {
        transmittedFrequencyCalculator_ = ground_stations::combineTransmittingFrequencyCalculators(
                transmittedFrequencyCalculator_, transmittedFrequencyCalculator, frequencyBand );
    }

    //! Function to add a camera to the vehicle systems
    /*!
     * Function to add a camera to the vehicle systems
     * Also creates a reference point at the camera location with the same name as the camera.
     * \param cameraName Name of camera
     * \param camera Camera object that is to be set
     * \param bodyFixedCameraPosition Position of the camera in the body-fixed frame [m]
     */
    void addCamera( const std::string& cameraName,
                    const std::shared_ptr< system_models::Camera >& camera,
                    const Eigen::Vector3d& bodyFixedCameraPosition = Eigen::Vector3d::Zero( ) )
    {
        if( cameraMap.count( cameraName ) != 0 )
        {
            std::cerr << "Warning, camera with name " << cameraName << " already exists, overriding old camera" << std::endl;
        }
        cameraMap[ cameraName ] = camera;
        this->setReferencePointPosition( cameraName, bodyFixedCameraPosition );
    }

    //! Function to retrieve a camera
    /*!
     * Function to retrieve a camera
     * \param cameraName Name of camera
     * \return Camera object that is retrieved
     */
    std::shared_ptr< system_models::Camera > getCamera( const std::string& cameraName ) const
    {
        if( cameraMap.count( cameraName ) == 0 )
        {
            throw std::runtime_error( "Error, camera " + cameraName + " does not exist" );
        }
        return cameraMap.at( cameraName );
    }

    //! Function to retrieve full list of cameras
    /*!
     * Function to retrieve full list of cameras
     * \return Full list of cameras
     */
    std::map< std::string, std::shared_ptr< system_models::Camera > > getCameraMap( ) const
    {
        return cameraMap;
    }

private:
    std::map< std::string, std::shared_ptr< ephemerides::Ephemeris > > referencePoints_;

    std::map< std::string, std::shared_ptr< ephemerides::RotationalEphemeris > > vehiclePartOrientation_;

    std::map< std::string, std::vector< std::shared_ptr< VehicleExteriorPanel > > > vehicleExteriorPanels_;

    std::vector< std::shared_ptr< system_models::VehicleExteriorPanel > > allPanels_;

    //! List of camera objects
    std::map< std::string, std::shared_ptr< system_models::Camera > > cameraMap;

    bool panelGeometryDefined_;

    int totalNumberOfPanels_;

    double currentOrientationTime_;

    std::map< std::string, Eigen::Quaterniond > currentVehiclePartRotationToBodyFixedFrame_;

    //! Named list of engine models in the vehicle
    std::map< std::string, std::shared_ptr< EngineModel > > engineModels_;

    std::shared_ptr< system_models::TimingSystem > timingSystem_;

    //! Total dry mass of the vehicle
    double dryMass_;

    //! List if current control surface deflections (with key the control surface id).
    std::map< std::string, double > currentControlSurfaceDeflections_;

    //! Nose radius of the vehicle (used for heating computations)
    double noseRadius_;

    //! Wall emissivity of the vehicle (used for heating computations)
    double wallEmissivity_;

    std::function< double( basic_astrodynamics::FrequencyBands uplinkBand, basic_astrodynamics::FrequencyBands downlinkBand ) >
            transponderTurnaroundRatio_;

    double transponderDelay_;

    std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmittedFrequencyCalculator_;
};

}  // namespace system_models

}  // namespace tudat

#endif  // TUDAT_VEHICLESYSTEMS_H
