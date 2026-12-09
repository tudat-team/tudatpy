/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/io/readViennaMappingFunctionData.h"
#include "tudat/io/readSinexFile.h"
#include "tudat/io/readIonexFile.h"
#include "tudat/astro/gravitation/gravityFieldModel.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/environment_setup/defaultGroundStationSettings.h"
#include "tudat/simulation/estimation_setup/createLightTimeCorrection.h"
#include "tudat/astro/observation_models/corrections/firstOrderRelativisticCorrection.h"
#include "tudat/astro/observation_models/corrections/solarCoronaCorrection.h"
#include "tudat/astro/observation_models/corrections/neQuick2IonosphericCorrection.h"
#include "tudat/io/readNeQuick2Data.h"
#include "tudat/astro/relativity/metric.h"
#include "tudat/astro/basic_astro/sphericalBodyShapeModel.h"
#include "tudat/astro/basic_astro/oblateSpheroidBodyShapeModel.h"
#include "tudat/math/basic/coordinateConversions.h"
#include "tudat/astro/ground_stations/groundStation.h"
#include "tudat/astro/system_models/vehicleSystems.h"

namespace tudat
{

namespace observation_models
{

//! Function to create object that computes a single (type of) correction to the light-time
std::shared_ptr< LightTimeCorrection > createLightTimeCorrections( const std::shared_ptr< LightTimeCorrectionSettings > correctionSettings,
                                                                   const simulation_setup::SystemOfBodies& bodies,
                                                                   const LinkEnds& linkEnds,
                                                                   const LinkEndType& transmittingLinkEndType,
                                                                   const LinkEndType& receivingLinkEndType,
                                                                   const ObservableType observableType )
{
    using namespace tudat::ephemerides;
    using namespace tudat::gravitation;

    std::shared_ptr< LightTimeCorrection > lightTimeCorrection;

    LinkEndId transmitter = linkEnds.at( transmittingLinkEndType );
    LinkEndId receiver = linkEnds.at( receivingLinkEndType );

    // Identify type of light time correction to be created.
    switch( correctionSettings->getCorrectionType( ) )
    {
        case first_order_relativistic: {
            // Check input consistency
            if( std::dynamic_pointer_cast< FirstOrderRelativisticLightTimeCorrectionSettings >( correctionSettings ) != nullptr )
            {
                // Retrieve list of bodies causing light time perturbation
                std::vector< std::string > perturbingBodies =
                        std::dynamic_pointer_cast< FirstOrderRelativisticLightTimeCorrectionSettings >( correctionSettings )
                                ->getPerturbingBodies( );

                std::vector< std::function< Eigen::Vector6d( const double ) > > perturbingBodyStateFunctions;
                std::vector< std::function< double( ) > > perturbingBodyGravitationalParameterFunctions;

                // Retrieve mass and state functions for each perturbing body.
                for( unsigned int i = 0; i < perturbingBodies.size( ); i++ )
                {
                    if( bodies.count( perturbingBodies[ i ] ) == 0 )
                    {
                        throw std::runtime_error( "Error when making 1st order relativistic light time correction, could not find body " +
                                                  perturbingBodies.at( i ) );
                    }
                    else
                    {
                        // Set state function.
                        perturbingBodyStateFunctions.push_back(
                                std::bind( &simulation_setup::Body::getStateInBaseFrameFromEphemeris< double, double >,
                                           bodies.at( perturbingBodies[ i ] ),
                                           std::placeholders::_1 ) );

                        // Set gravitational parameter function.
                        perturbingBodyGravitationalParameterFunctions.push_back(
                                std::bind( &gravitation::GravityFieldModel::getGravitationalParameter,
                                           bodies.at( perturbingBodies[ i ] )->getGravityFieldModel( ) ) );
                    }
                }

                // Create light-time correction function
                std::shared_ptr< FirstOrderRelativisticLightTimeCorrectionSettings > relativisticCorrectionSettings =
                        std::dynamic_pointer_cast< FirstOrderRelativisticLightTimeCorrectionSettings >( correctionSettings );
                std::shared_ptr< relativity::PPNParameterSet > ppnParameterSet = bodies.getSpaceTimeProperties( )->getPpnParameterSet( );
                lightTimeCorrection = std::make_shared< FirstOrderLightTimeCorrectionCalculator >(
                        perturbingBodyStateFunctions,
                        perturbingBodyGravitationalParameterFunctions,
                        perturbingBodies,
                        transmitter.bodyName_,
                        receiver.bodyName_,
                        std::bind( &relativity::PPNParameterSet::getParameterGamma, ppnParameterSet ),
                        relativisticCorrectionSettings->getBendingFlag( ),
                        relativisticCorrectionSettings->getComputeMassiveBodyAtClosestApproach( ) );
            }
            else
            {
                throw std::runtime_error( "Error, correction settings type (1st order relativistic) does not coincide with data type." );
            }

            break;
        }
        case tabulated_tropospheric: {
            std::shared_ptr< TabulatedTroposphericCorrectionSettings > troposphericCorrectionSettings =
                    std::dynamic_pointer_cast< TabulatedTroposphericCorrectionSettings >( correctionSettings );
            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating tabulated tropospheric correction: incompatible settings type." );
            }

            if( !isRadiometricObservableType( observableType ) )
            {
                throw std::runtime_error(
                        "Error when creating tabulated tropospheric correction: selected observable type is not radiometric." );
            }

            // If one of the link ends is the body with the atmosphere then create the tropospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) ||
                  receiver.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation;
                if( transmitter.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                }

                std::shared_ptr< TroposhericElevationMapping > troposphericElevationMapping =
                        createTroposphericElevationMapping( troposphericCorrectionSettings->getTroposphericMappingModelType( ),
                                                            bodies,
                                                            transmitter,
                                                            receiver,
                                                            isUplinkCorrection );

                ObservableType baseObservableType = getBaseObservableType( observableType );

                std::shared_ptr< TabulatedMediaReferenceCorrectionManager > dryCorrectionCalculator, wetCorrectionCalculator;
                std::pair< std::string, std::string > stationSpacecraftPair = std::make_pair( groundStation.getReferencePointName( ), "" );

                auto const& dryTroposphericCorrection = troposphericCorrectionSettings->getTroposphericDryCorrection( );
                auto const& wetTroposphericCorrection = troposphericCorrectionSettings->getTroposphericWetCorrection( );
                auto const& dryTroposphericCorrectionAdjustment = troposphericCorrectionSettings->getTroposphericDryCorrectionAdjustment( );
                auto const& wetTroposphericCorrectionAdjustment = troposphericCorrectionSettings->getTroposphericWetCorrectionAdjustment( );

                if( dryTroposphericCorrection.count( stationSpacecraftPair ) &&
                    dryTroposphericCorrection.at( stationSpacecraftPair ).count( baseObservableType ) &&
                    wetTroposphericCorrection.count( stationSpacecraftPair ) &&
                    wetTroposphericCorrection.at( stationSpacecraftPair ).count( baseObservableType ) &&
                    dryTroposphericCorrectionAdjustment.count( stationSpacecraftPair ) &&
                    dryTroposphericCorrectionAdjustment.at( stationSpacecraftPair ).count( baseObservableType ) &&
                    wetTroposphericCorrectionAdjustment.count( stationSpacecraftPair ) &&
                    wetTroposphericCorrectionAdjustment.at( stationSpacecraftPair ).count( baseObservableType ) )
                {
                    lightTimeCorrection = std::make_shared< TabulatedTroposphericCorrection >(
                            dryTroposphericCorrection.at( stationSpacecraftPair ).at( baseObservableType ),
                            wetTroposphericCorrection.at( stationSpacecraftPair ).at( baseObservableType ),
                            dryTroposphericCorrectionAdjustment.at( stationSpacecraftPair ).at( baseObservableType ),
                            wetTroposphericCorrectionAdjustment.at( stationSpacecraftPair ).at( baseObservableType ),
                            troposphericElevationMapping,
                            isUplinkCorrection );
                }
                else
                {
                    throw std::runtime_error( "Error when creating tabulated tropospheric corrections for " +
                                              groundStation.getReferencePointName( ) + "ground station and " +
                                              getObservableName( observableType ) + " observable: tabulated data not available. " );
                }
            }
            // Set correction to nullptr if correction isn't valid for selected link ends
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case measured_tropospheric: {
            std::shared_ptr< MeasuredTroposphericCorrectionSettings > settings =
                    std::dynamic_pointer_cast< MeasuredTroposphericCorrectionSettings >( correctionSettings );
            if( settings == nullptr )
            {
                throw std::runtime_error( "Error, correction settings type (measured tropospheric) does not coincide with data type." );
            }

            // Only apply correction to links with one link end on the body with the atmosphere
            if( transmitter.bodyName_ == receiver.bodyName_ ||
                ( transmitter.bodyName_ != settings->getBodyWithAtmosphere( ) &&
                  receiver.bodyName_ != settings->getBodyWithAtmosphere( ) ) )
            {
                break;
            }

            // Create fallback correction, which is used directly if there are no measurements for the ground station
            bool isUplink = transmitter.bodyName_ == settings->getBodyWithAtmosphere( );
            LinkEndId station = isUplink ? transmitter : receiver;
            lightTimeCorrection = createLightTimeCorrections(
                    settings->getFallbackSettings( ), bodies, linkEnds, transmittingLinkEndType, receivingLinkEndType, observableType );
            auto stationZenithDelays = settings->getZenithDelaysPerStation( ).find( station.getReferencePointName( ) );
            if( stationZenithDelays == settings->getZenithDelaysPerStation( ).end( ) )
            {
                break;
            }
            std::shared_ptr< MappedTroposphericCorrection > fallback =
                    std::dynamic_pointer_cast< MappedTroposphericCorrection >( lightTimeCorrection );
            if( fallback == nullptr )
            {
                throw std::runtime_error(
                        "Error when creating measured tropospheric correction, fallback must be a mapped tropospheric correction" );
            }
            const Eigen::Vector3d stationPosition = bodies.at( station.bodyName_ )
                                                            ->getGroundStation( station.getReferencePointName( ) )
                                                            ->getNominalStationState( )
                                                            ->getNominalCartesianPosition( );

            // Convert measurement epochs from UTC to TDB
            const auto timeConverter = earth_orientation::createDefaultTimeConverter( );
            std::map< double, Eigen::Vector2d > tdbZenithDelays;
            for( const auto& [ utcTime, zenithDelay ] : stationZenithDelays->second )
            {
                tdbZenithDelays[ timeConverter->getCurrentTime(
                        basic_astrodynamics::utc_scale, basic_astrodynamics::tdb_scale, utcTime, stationPosition ) ] = zenithDelay;
            }
            lightTimeCorrection = std::make_shared< MeasuredTroposphericCorrection >(
                    tdbZenithDelays,
                    fallback,
                    createTroposphericElevationMapping(
                            settings->getTroposphericMappingModelType( ), bodies, transmitter, receiver, isUplink ),
                    isUplink,
                    settings->getMaximumInterpolationGap( ),
                    settings->getUseMeasuredDryDelay( ),
                    settings->getInterpolatorSettings( ) );
            break;
        }
        case saastamoinen_tropospheric: {
            std::shared_ptr< SaastamoinenTroposphericCorrectionSettings > troposphericCorrectionSettings =
                    std::dynamic_pointer_cast< SaastamoinenTroposphericCorrectionSettings >( correctionSettings );
            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating Saastamoinen tropospheric correction: incompatible settings type." );
            }

            if( !isRadiometricObservableType( observableType ) )
            {
                throw std::runtime_error(
                        "Error when creating saastamoinen tropospheric correction: selected observable type is not radiometric." );
            }

            // If one of the link ends is the body with the atmosphere then create the tropospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) ||
                  receiver.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation;
                if( transmitter.bodyName_ == troposphericCorrectionSettings->getBodyWithAtmosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                }

                std::shared_ptr< TroposhericElevationMapping > troposphericElevationMapping =
                        createTroposphericElevationMapping( troposphericCorrectionSettings->getTroposphericMappingModelType( ),
                                                            bodies,
                                                            transmitter,
                                                            receiver,
                                                            isUplinkCorrection );

                // Using nominal geodetic position, i.e. ignoring station motion
                std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                        std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getNominalStationState( ) );

                std::function< double( const double ) > waterVaporPartialPressureFunction;
                if( troposphericCorrectionSettings->getWaterVaporPartialPressureModelType( ) == tabulated )
                {
                    waterVaporPartialPressureFunction = bodies.getBody( groundStation.bodyName_ )
                                                                ->getGroundStation( groundStation.getReferencePointName( ) )
                                                                ->getWaterVaporPartialPressureFunction( );
                }
                else if( troposphericCorrectionSettings->getWaterVaporPartialPressureModelType( ) == bean_and_dutton )
                {
                    waterVaporPartialPressureFunction = ground_stations::getBeanAndDuttonWaterVaporPartialPressureFunction(
                            bodies.getBody( groundStation.bodyName_ )
                                    ->getGroundStation( groundStation.getReferencePointName( ) )
                                    ->getRelativeHumidityFunction( ),
                            bodies.getBody( groundStation.bodyName_ )
                                    ->getGroundStation( groundStation.getReferencePointName( ) )
                                    ->getTemperatureFunction( ) );
                }
                else
                {
                    throw std::runtime_error(
                            "Error when creating Saastamoinen tropospheric correction: water vapor partial "
                            "pressure model type not recognized." );
                }

                lightTimeCorrection = std::make_shared< SaastamoinenTroposphericCorrection >(
                        groundStationGeodeticPositionFunction,
                        bodies.getBody( groundStation.bodyName_ )
                                ->getGroundStation( groundStation.getReferencePointName( ) )
                                ->getPressureFunction( ),
                        bodies.getBody( groundStation.bodyName_ )
                                ->getGroundStation( groundStation.getReferencePointName( ) )
                                ->getTemperatureFunction( ),
                        waterVaporPartialPressureFunction,
                        troposphericElevationMapping,
                        isUplinkCorrection );
            }
            // Set correction to nullptr if correction isn't valid for selected link ends
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case vmf3_tropospheric:
        case vmf3o_tropospheric: {
            // Cast correction settings
            std::shared_ptr< VMF3TroposphericCorrectionSettings > vmf3Settings =
                    std::dynamic_pointer_cast< VMF3TroposphericCorrectionSettings >( correctionSettings );

            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating VMF3 tropospheric correction: incompatible settings type." );
            }

            if( !isRadiometricObservableType( observableType ) )
            {
                throw std::runtime_error(
                        "Error when creating VMF3 tropospheric correction: selected observable type is not radiometric." );
            }

            // If one of the link ends is the body with the atmosphere then create the tropospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == vmf3Settings->getBodyWithAtmosphere( ) ||
                  receiver.bodyName_ == vmf3Settings->getBodyWithAtmosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation;
                if( transmitter.bodyName_ == vmf3Settings->getBodyWithAtmosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                }

                // Create elevation mapping (currently fixed to Niell)
                std::shared_ptr< TroposhericElevationMapping > troposphericElevationMapping =
                        createTroposphericElevationMapping( vmf3Settings->getTroposphericMappingModelType( ),
                                                            bodies,
                                                            transmitter,
                                                            receiver,
                                                            isUplinkCorrection,
                                                            vmf3Settings->getCorrectionType( ) );

                // Get geodetic position function
                std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                        std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getNominalStationState( ) );

                // Get tropospheric data
                std::shared_ptr< ground_stations::StationTroposphereData > troposphereData =
                        bodies.getBody( groundStation.bodyName_ )
                                ->getGroundStation( groundStation.getReferencePointName( ) )
                                ->getTroposphereData( );

                if( troposphereData == nullptr )
                {
                    throw std::runtime_error(
                            "Error when creating vmf3 tropospheric correction: no troposphere data set in ground station." );
                }
                bool useGradientCorrection = vmf3Settings->getUseGradientCorrection( );

                if( useGradientCorrection )
                {
                    auto interpolatedData =
                            std::dynamic_pointer_cast< ground_stations::InterpolatedStationTroposphereData >( troposphereData );
                    if( interpolatedData == nullptr || !interpolatedData->hasGradientData( ) )
                    {
                        std::cerr << "Warning: VMF3 gradient correction requested, but no gradient data available for station "
                                  << groundStation.getReferencePointName( ) << ". Proceeding without gradient terms." << std::endl;
                        useGradientCorrection = false;
                    }
                }

                // Create the light-time correction object
                lightTimeCorrection = std::make_shared< VMF3TroposphericCorrection >( troposphericElevationMapping,
                                                                                      isUplinkCorrection,
                                                                                      troposphereData,
                                                                                      useGradientCorrection,
                                                                                      vmf3Settings->getCorrectionType( ),
                                                                                      vmf3Settings->getObservationWavelengthNm( ) );
            }
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case tabulated_ionospheric: {
            std::shared_ptr< TabulatedIonosphericCorrectionSettings > ionosphericCorrectionSettings =
                    std::dynamic_pointer_cast< TabulatedIonosphericCorrectionSettings >( correctionSettings );
            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating tabulated ionospheric correction: incompatible settings type." );
            }

            // If one of the link ends is the body with the atmosphere then create the tropospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) ||
                  receiver.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation, spacecraft;
                if( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                    spacecraft = receiver;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                    spacecraft = transmitter;
                }

                ObservableType baseObservableType = getBaseObservableType( observableType );

                std::shared_ptr< TabulatedMediaReferenceCorrectionManager > correctionCalculator;
                std::pair< std::string, std::string > stationSpacecraftPair =
                        std::make_pair( groundStation.getReferencePointName( ), spacecraft.bodyName_ );

                if( ionosphericCorrectionSettings->getReferenceRangeCorrection( ).count( stationSpacecraftPair ) &&
                    ionosphericCorrectionSettings->getReferenceRangeCorrection( ).at( stationSpacecraftPair ).count( baseObservableType ) )
                {
                    lightTimeCorrection = std::make_shared< TabulatedIonosphericCorrection >(
                            ionosphericCorrectionSettings->getReferenceRangeCorrection( )
                                    .at( stationSpacecraftPair )
                                    .at( baseObservableType ),
                            baseObservableType,
                            isUplinkCorrection,
                            ionosphericCorrectionSettings->getReferenceFrequency( ) );
                }
                else
                {
                    throw std::runtime_error( "Error when creating tabulated ionospheric corrections for " +
                                              groundStation.getReferencePointName( ) + " ground station, " + spacecraft.bodyName_ +
                                              " spacecraft, and " + getObservableName( observableType ) +
                                              " observable: tabulated data not available. " );
                }
            }
            // Set correction to nullptr if correction isn't valid for selected link ends
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case jakowski_vtec_ionospheric: {
            std::shared_ptr< JakowskiIonosphericCorrectionSettings > ionosphericCorrectionSettings =
                    std::dynamic_pointer_cast< JakowskiIonosphericCorrectionSettings >( correctionSettings );
            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating Jakowski VTEC ionospheric correction: incompatible settings type." );
            }

            // If one of the link ends is the body with the atmosphere then create the tropospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) ||
                  receiver.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation, spacecraft;
                if( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithAtmosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                    spacecraft = receiver;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                    spacecraft = transmitter;
                }

                ObservableType baseObservableType = getBaseObservableType( observableType );

                std::shared_ptr< TabulatedMediaReferenceCorrectionManager > correctionCalculator;
                std::pair< std::string, std::string > stationSpacecraftPair =
                        std::make_pair( groundStation.getReferencePointName( ), spacecraft.bodyName_ );

                // Create Jakowski VTEC calculator
                std::shared_ptr< input_output::solar_activity::SolarActivityContainer > solarActivityContainer =
                        std::make_shared< input_output::solar_activity::SolarActivityContainer >(
                                ionosphericCorrectionSettings->getSolarActivityData( ) );
                std::function< double( double ) > flux10p7Function = [ = ]( double time ) {
                    return solarActivityContainer->getSolarActivityData( time )->solarRadioFlux107Observed;
                };

                // Elevation computed wrt to body-fixed frame of body with ground station
                // In principle the elevation is defined wrt a body-centered inertial frame, but since this frame has the same
                // z axis as the body-fixed frame we can use either of them to compute the elevation. This wouldn't be valid
                // for computing the right ascension though.
                std::function< double( double ) > sunElevationFunction = [ = ]( double time ) {
                    Eigen::Vector3d bodyFixedCartesianRelativePosition =
                            bodies.getBody( groundStation.bodyName_ )->getRotationalEphemeris( )->getRotationMatrixToTargetFrame( time ) *
                            ( bodies.getBody( "Sun" )->getStateInBaseFrameFromEphemeris( time ) -
                              bodies.getBody( groundStation.bodyName_ )->getStateInBaseFrameFromEphemeris( time ) )
                                    .segment( 0, 3 );
                    Eigen::Vector3d bodyFixedSphericalRelativePosition =
                            coordinate_conversions::convertCartesianToSpherical( bodyFixedCartesianRelativePosition );
                    return mathematical_constants::PI / 2.0 - bodyFixedSphericalRelativePosition.y( );
                };

                std::shared_ptr< JakowskiVtecCalculator > vtecCalculator =
                        std::make_shared< JakowskiVtecCalculator >( sunElevationFunction,
                                                                    flux10p7Function,
                                                                    ionosphericCorrectionSettings->getUseUtcTimeForLocalTime( ),
                                                                    ionosphericCorrectionSettings->getGeomagneticPoleLatitude( ),
                                                                    ionosphericCorrectionSettings->getGeomagneticPoleLongitude( ),
                                                                    ionosphericCorrectionSettings->getIonosphereHeight( ) );

                // Create ionospheric correction
                std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                        std::bind( &ground_stations::PointingAnglesCalculator::calculateElevationAngleFromInertialVector,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getPointingAnglesCalculator( ),
                                   std::placeholders::_1,
                                   std::placeholders::_2 );
                std::function< double( Eigen::Vector3d, double ) > azimuthFunction =
                        std::bind( &ground_stations::PointingAnglesCalculator::calculateAzimuthAngleFromInertialVector,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getPointingAnglesCalculator( ),
                                   std::placeholders::_1,
                                   std::placeholders::_2 );

                // Nominal geodetic position, i.e. ignoring station motion
                std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                        std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getNominalStationState( ) );

                // Get equatorial radius
                double equatorialRadius;
                std::shared_ptr< basic_astrodynamics::BodyShapeModel > shapeModel =
                        bodies.getBody( groundStation.bodyName_ )->getShapeModel( );
                if( std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel ) != nullptr )
                {
                    equatorialRadius =
                            std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel )->getAverageRadius( );
                }
                else if( std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel ) != nullptr )
                {
                    equatorialRadius = std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel )
                                               ->getEquatorialRadius( );
                }
                else
                {
                    throw std::runtime_error( "Error when creating Jakowski ionospheric corrections for body " + groundStation.bodyName_ +
                                              ": shape model not recognized" );
                }

                lightTimeCorrection = std::make_shared< MappedVtecIonosphericCorrection >(
                        vtecCalculator,
                        elevationFunction,
                        azimuthFunction,
                        groundStationGeodeticPositionFunction,
                        baseObservableType,
                        isUplinkCorrection,
                        equatorialRadius,
                        jakowski_vtec_ionospheric,
                        ionosphericCorrectionSettings->getFirstOrderDelayCoefficient( ) );
            }
            // Set correction to nullptr if correction isn't valid for selected link ends
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case ionex_vtec_ionospheric: {
            std::shared_ptr< IonexIonosphericCorrectionSettings > ionosphericCorrectionSettings =
                    std::dynamic_pointer_cast< IonexIonosphericCorrectionSettings >( correctionSettings );
            if( correctionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating Global TEC ionospheric correction: incompatible settings type." );
            }
            // check that the Earth ionosphere is defined, else throw an error

            // If one of the link ends is the body with the atmosphere then create the ionospheric correction
            if( transmitter.bodyName_ != receiver.bodyName_ &&
                ( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithIonosphere( ) ||
                  receiver.bodyName_ == ionosphericCorrectionSettings->getBodyWithIonosphere( ) ) )
            {
                bool isUplinkCorrection;
                LinkEndId groundStation, spacecraft;
                if( transmitter.bodyName_ == ionosphericCorrectionSettings->getBodyWithIonosphere( ) )
                {
                    isUplinkCorrection = true;
                    groundStation = transmitter;
                    spacecraft = receiver;
                }
                else
                {
                    isUplinkCorrection = false;
                    groundStation = receiver;
                    spacecraft = transmitter;
                }

                ObservableType baseObservableType = getBaseObservableType( observableType );

                std::shared_ptr< GlobalIonosphereModelVtecCalculator > vtecCalculator =
                        std::make_shared< GlobalIonosphereModelVtecCalculator >(
                                bodies.getBody( ionosphericCorrectionSettings->getBodyWithIonosphere( ) )->getIonosphereModel( ) );

                // Create ionospheric correction
                std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                        std::bind( &ground_stations::PointingAnglesCalculator::calculateElevationAngleFromInertialVector,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getPointingAnglesCalculator( ),
                                   std::placeholders::_1,
                                   std::placeholders::_2 );
                std::function< double( Eigen::Vector3d, double ) > azimuthFunction =
                        std::bind( &ground_stations::PointingAnglesCalculator::calculateAzimuthAngleFromInertialVector,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getPointingAnglesCalculator( ),
                                   std::placeholders::_1,
                                   std::placeholders::_2 );

                // Nominal geodetic position, i.e. ignoring station motion
                std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                        std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                                   bodies.getBody( groundStation.bodyName_ )
                                           ->getGroundStation( groundStation.getReferencePointName( ) )
                                           ->getNominalStationState( ) );

                // Get equatorial radius
                double equatorialRadius;
                std::shared_ptr< basic_astrodynamics::BodyShapeModel > shapeModel =
                        bodies.getBody( groundStation.bodyName_ )->getShapeModel( );
                if( std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel ) != nullptr )
                {
                    equatorialRadius =
                            std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel )->getAverageRadius( );
                }
                else if( std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel ) != nullptr )
                {
                    equatorialRadius = std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel )
                                               ->getEquatorialRadius( );
                }
                else
                {
                    throw std::runtime_error( "Error when creating Global TEC ionospheric corrections for body " + groundStation.bodyName_ +
                                              ": shape model not recognized" );
                }

                lightTimeCorrection = std::make_shared< MappedVtecIonosphericCorrection >(
                        vtecCalculator,
                        elevationFunction,
                        azimuthFunction,
                        groundStationGeodeticPositionFunction,
                        baseObservableType,
                        isUplinkCorrection,
                        equatorialRadius,
                        ionex_vtec_ionospheric,
                        ionosphericCorrectionSettings->getFirstOrderDelayCoefficient( ) );
            }
            // Set correction to nullptr if correction isn't valid for selected link ends
            else
            {
                lightTimeCorrection = nullptr;
            }

            break;
        }
        case inverse_power_series_solar_corona: {
            std::shared_ptr< InversePowerSeriesSolarCoronaCorrectionSettings > coronaCorrectionSettings =
                    std::dynamic_pointer_cast< InversePowerSeriesSolarCoronaCorrectionSettings >( correctionSettings );
            if( coronaCorrectionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating inverse power series solar corona correction: incompatible settings type." );
            }

            std::string sunBodyName = coronaCorrectionSettings->getSunBodyName( );

            std::function< Eigen::Vector6d( const double ) > sunStateFunction =
                    std::bind( &simulation_setup::Body::getStateInBaseFrameFromEphemeris< double, double >,
                               bodies.at( sunBodyName ),
                               std::placeholders::_1 );

            std::shared_ptr< basic_astrodynamics::BodyShapeModel > sunShapeModel = bodies.at( sunBodyName )->getShapeModel( );
            if( sunShapeModel == nullptr )
            {
                throw std::runtime_error(
                        "Error when creating inverse power series solar corona correction: no shape model "
                        "was found for the Sun" );
            }

            lightTimeCorrection = std::make_shared< InversePowerSeriesSolarCoronaCorrection >(
                    observableType,
                    sunStateFunction,
                    coronaCorrectionSettings->getCoefficients( ),
                    coronaCorrectionSettings->getPositiveExponents( ),
                    coronaCorrectionSettings->getCriticalPlasmaDensityDelayCoefficient( ),
                    sunShapeModel->getAverageRadius( ) );

            break;
        }
        case nequick2_ionospheric: {
            std::shared_ptr< NeQuick2IonosphericCorrectionSettings > nequick2Settings =
                    std::dynamic_pointer_cast< NeQuick2IonosphericCorrectionSettings >( correctionSettings );
            if( nequick2Settings == nullptr )
            {
                throw std::runtime_error( "Error when creating NeQuick-2 ionospheric correction: incompatible settings type." );
            }

            std::string bodyName = nequick2Settings->getBodyWithIonosphere( );

            // Determine CCIR data path
            std::string ccirDataPath = nequick2Settings->getCcirDataPath( );
            if( ccirDataPath.empty( ) )
            {
                ccirDataPath = paths::getNeQuick2DataPath( );
            }

            // Load CCIR coefficients and MODIP grid
            input_output::CcirData ccirData = input_output::readCcirCoefficients( ccirDataPath );
            Eigen::MatrixXd modipGrid = input_output::readModipGrid( ccirDataPath );

            // Create solar flux function from space weather data
            std::string solarActivityPath = nequick2Settings->getSolarActivityDataPath( );
            if( solarActivityPath.empty( ) )
            {
                solarActivityPath = paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt";
            }
            input_output::solar_activity::SolarActivityDataMap solarActivityData =
                    input_output::solar_activity::readSolarActivityData( solarActivityPath );
            std::shared_ptr< input_output::solar_activity::SolarActivityContainer > solarActivityContainer =
                    std::make_shared< input_output::solar_activity::SolarActivityContainer >( solarActivityData );
            std::function< double( double ) > fluxFunction = [ solarActivityContainer ]( double time ) {
                return solarActivityContainer->getSolarActivityData( time )->solarRadioFlux107Observed;
            };

            // Create NeQuick-2 model
            std::shared_ptr< environment::NeQuick2Model > neQuick2Model =
                    std::make_shared< environment::NeQuick2Model >( ccirData, modipGrid, fluxFunction );

            // Get IONEX model (used for rescaling and uncertainty)
            std::shared_ptr< environment::IonosphereModel > ionexModel = bodies.getBody( bodyName )->getIonosphereModel( );

            // Optionally create IONEX-constrained wrapper
            std::shared_ptr< environment::IonexConstrainedNeQuick2Model > rescaledModel = nullptr;
            if( nequick2Settings->getUseIonexRescaling( ) && ionexModel != nullptr )
            {
                rescaledModel = std::make_shared< environment::IonexConstrainedNeQuick2Model >( neQuick2Model, ionexModel );
            }

            // Create Earth state function
            std::function< Eigen::Vector6d( const double ) > earthStateFunction =
                    std::bind( &simulation_setup::Body::getStateInBaseFrameFromEphemeris< double, double >,
                               bodies.at( bodyName ),
                               std::placeholders::_1 );

            // Create Earth rotation-to-body-fixed function
            std::function< Eigen::Matrix3d( const double ) > earthRotationFunction = [ &bodies, bodyName ]( double time ) {
                return bodies.getBody( bodyName )->getRotationalEphemeris( )->getRotationMatrixToTargetFrame( time );
            };

            // Get equatorial radius from shape model
            double equatorialRadius;
            std::shared_ptr< basic_astrodynamics::BodyShapeModel > shapeModel = bodies.getBody( bodyName )->getShapeModel( );
            if( std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel ) != nullptr )
            {
                equatorialRadius =
                        std::dynamic_pointer_cast< basic_astrodynamics::SphericalBodyShapeModel >( shapeModel )->getAverageRadius( );
            }
            else if( std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel ) != nullptr )
            {
                equatorialRadius = std::dynamic_pointer_cast< basic_astrodynamics::OblateSpheroidBodyShapeModel >( shapeModel )
                                           ->getEquatorialRadius( );
            }
            else
            {
                throw std::runtime_error( "Error when creating NeQuick-2 ionospheric correction for body " + bodyName +
                                          ": shape model not recognized." );
            }

            ObservableType baseObservableType = getBaseObservableType( observableType );

            lightTimeCorrection = std::make_shared< NeQuick2IonosphericCorrection >( neQuick2Model,
                                                                                     rescaledModel,
                                                                                     ionexModel,
                                                                                     baseObservableType,
                                                                                     earthStateFunction,
                                                                                     earthRotationFunction,
                                                                                     equatorialRadius,
                                                                                     nequick2Settings->getFirstOrderDelayCoefficient( ),
                                                                                     nequick2Settings->getQuadratureOrder( ),
                                                                                     nequick2Settings->getIonexRmsBiasTecu( ) );

            break;
        }
        default: {
            std::string errorMessage =
                    "Error, light time correction type " + std::to_string( correctionSettings->getCorrectionType( ) ) + " not recognized.";
            throw std::runtime_error( errorMessage );

            break;
        }
    }
    return lightTimeCorrection;
}

std::shared_ptr< TroposhericElevationMapping > createTroposphericElevationMapping(
        const TroposphericMappingModel troposphericMappingModelType,
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEndId& transmitter,
        const LinkEndId& receiver,
        const bool isUplinkCorrection,
        const LightTimeCorrectionType vmfCorrectionType )
{
    std::shared_ptr< TroposhericElevationMapping > troposphericMappingModel;

    LinkEndId groundStation;
    if( isUplinkCorrection )
    {
        groundStation = transmitter;
    }
    else
    {
        groundStation = receiver;
    }

    switch( troposphericMappingModelType )
    {
        case TroposphericMappingModel::simplified_chao: {
            std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                    std::bind( &ground_stations::PointingAnglesCalculator::calculateElevationAngleFromInertialVector,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getPointingAnglesCalculator( ),
                               std::placeholders::_1,
                               std::placeholders::_2 );

            troposphericMappingModel = std::make_shared< SimplifiedChaoTroposphericMapping >( elevationFunction, isUplinkCorrection );

            break;
        }
        case TroposphericMappingModel::niell: {
            std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                    std::bind( &ground_stations::PointingAnglesCalculator::calculateElevationAngleFromInertialVector,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getPointingAnglesCalculator( ),
                               std::placeholders::_1,
                               std::placeholders::_2 );

            // Using nominal geodetic position, i.e. ignoring station motion
            std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                    std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getNominalStationState( ) );

            troposphericMappingModel = std::make_shared< NiellTroposphericMapping >(
                    elevationFunction, groundStationGeodeticPositionFunction, isUplinkCorrection );

            break;
        }
        case TroposphericMappingModel::vmf3: {
            std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                    std::bind( &ground_stations::PointingAnglesCalculator::calculateElevationAngleFromInertialVector,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getPointingAnglesCalculator( ),
                               std::placeholders::_1,
                               std::placeholders::_2 );

            std::function< double( Eigen::Vector3d, double ) > azimuthFunction =
                    std::bind( &ground_stations::PointingAnglesCalculator::calculateAzimuthAngleFromInertialVector,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getPointingAnglesCalculator( ),
                               std::placeholders::_1,
                               std::placeholders::_2 );

            std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction =
                    std::bind( &ground_stations::GroundStationState::getNominalGeodeticPosition,
                               bodies.getBody( groundStation.bodyName_ )
                                       ->getGroundStation( groundStation.getReferencePointName( ) )
                                       ->getNominalStationState( ) );

            troposphericMappingModel = std::make_shared< VMF3MappingModel >(
                    elevationFunction, azimuthFunction, groundStationGeodeticPositionFunction, isUplinkCorrection, vmfCorrectionType );

            break;
        }
        default:
            throw std::runtime_error( "Error when creating tropospheric elevation mapping model: model type " +
                                      std::to_string( static_cast< int >( troposphericMappingModelType ) ) + " not recognized." );

            break;
    }

    return troposphericMappingModel;
}

void setVmfTroposphereCorrections( const std::vector< std::string >& dataFiles,
                                   const bool fileHasMeteo,
                                   const bool fileHasGradient,
                                   const simulation_setup::SystemOfBodies& bodies,
                                   const bool setTropospherData,
                                   const bool setMeteoData,
                                   const std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings,
                                   const bool retrieveMappingInternally )
{
    std::map< std::string, input_output::VMFData > vmfData;
    input_output::readVMFFiles( dataFiles, vmfData, fileHasMeteo, fileHasGradient );

    const auto trimString = []( const std::string& input ) -> std::string {
        const std::string whiteSpace = " \t\n\r\f\v";
        const std::size_t first = input.find_first_not_of( whiteSpace );
        if( first == std::string::npos )
        {
            return "";
        }
        const std::size_t last = input.find_last_not_of( whiteSpace );
        return input.substr( first, last - first + 1 );
    };

    std::map< std::string, std::string > stationNameMapping;
    if( retrieveMappingInternally )
    {
        const std::map< int, input_output::IlrsStationRegistryEntry > stationRegistry =
                input_output::readIlrsStationRegistryFromSinexSiteId( simulation_setup::getDefaultIlrsSinexStateFilePath( ) );

        for( const auto& stationEntry : stationRegistry )
        {
            const std::string stationCode = std::to_string( stationEntry.first );
            const std::string domesId = trimString( stationEntry.second.domesId_ );

            if( domesId.empty( ) || domesId == "---" )
            {
                continue;
            }
            stationNameMapping[ stationCode ] = domesId;
            stationNameMapping[ domesId ] = stationCode;
        }
    }

    const auto resolveStationName = [ & ]( const std::string& vmfStationName ) -> std::string {
        const std::string trimmedStationName = trimString( vmfStationName );
        const auto& stationMap = bodies.at( "Earth" )->getGroundStationMap( );

        if( stationMap.count( trimmedStationName ) > 0 )
        {
            return trimmedStationName;
        }
        if( !retrieveMappingInternally )
        {
            return "";
        }

        auto mappingIterator = stationNameMapping.find( trimmedStationName );
        if( mappingIterator != stationNameMapping.end( ) && stationMap.count( mappingIterator->second ) > 0 )
        {
            return mappingIterator->second;
        }

        try
        {
            std::size_t parsedCharacters = 0;
            const int stationCode = std::stoi( trimmedStationName, &parsedCharacters );
            if( parsedCharacters == trimmedStationName.size( ) )
            {
                const std::string normalizedCode = std::to_string( stationCode );
                if( stationMap.count( normalizedCode ) > 0 )
                {
                    return normalizedCode;
                }
                mappingIterator = stationNameMapping.find( normalizedCode );
                if( mappingIterator != stationNameMapping.end( ) && stationMap.count( mappingIterator->second ) > 0 )
                {
                    return mappingIterator->second;
                }
            }
        }
        catch( ... )
        {
            // Non-integer station names are handled by direct/map-based lookup only.
        }

        return "";
    };

    for( auto it : vmfData )
    {
        const std::string currentStationName = resolveStationName( it.first );
        if( !currentStationName.empty( ) )
        {
            std::shared_ptr< ground_stations::GroundStation > currentStation =
                    bodies.at( "Earth" )->getGroundStationMap( ).at( currentStationName );

            std::map< double, Eigen::VectorXd > processedTroposphereData;
            std::map< double, Eigen::VectorXd > processedMeteoData;
            it.second.getFullDataSet( processedTroposphereData, processedMeteoData );

            if( setMeteoData )
            {
                std::map< ground_stations::MeteoDataEntries, int > vmfMeteoEntries = { { ground_stations::temperature_meteo_data, 1 },
                                                                                       { ground_stations::pressure_meteo_data, 0 },
                                                                                       { ground_stations::water_vapor_pressure_meteo_data,
                                                                                         2 } };

                std::shared_ptr< ground_stations::StationMeteoData > meteoData =
                        std::make_shared< ground_stations::ContinuousInterpolatedMeteoData >(
                                interpolators::createOneDimensionalInterpolator( processedMeteoData, interpolatorSettings ),
                                vmfMeteoEntries );

                currentStation->setMeteoData( meteoData );
            }

            if( setTropospherData )
            {
                currentStation->setTroposphereData( std::make_shared< ground_stations::InterpolatedStationTroposphereData >(
                        interpolators::createOneDimensionalInterpolator( processedTroposphereData, interpolatorSettings ),
                        fileHasMeteo,
                        fileHasGradient ) );
            }
        }
    }
}

void setIonosphereModelFromIonex( const std::vector< std::string >& dataFiles,
                                  const simulation_setup::SystemOfBodies& bodies,
                                  std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings,
                                  const std::vector< std::pair< std::string, std::string > >& stationSubset,
                                  double subsetPaddingDeg,
                                  const bool useRotatedMapInterpolation )
{
    // Use default interpolator if none provided
    if( interpolatorSettings == nullptr )
    {
        interpolatorSettings = std::make_shared< interpolators::InterpolatorSettings >(
                interpolators::multi_linear_interpolator,
                interpolators::huntingAlgorithm,
                false,
                std::vector< interpolators::BoundaryInterpolationType >( 3, interpolators::use_boundary_value_with_warning ) );
    }

    // Read TEC and RMS maps from IONEX file(s)
    input_output::IonexTecMap tecData;
    readIonexFiles( dataFiles, tecData, true );

    const std::vector< double >& times = tecData.epochs;
    std::vector< double > latitudes = tecData.latitudes;
    std::vector< double > longitudes = tecData.longitudes;

    // Determine latitude/longitude index ranges for subsetting
    std::size_t latStart = 0, latEnd = latitudes.size( );
    std::size_t lonStart = 0, lonEnd = longitudes.size( );

    if( !stationSubset.empty( ) )
    {
        // Collect geodetic positions of all specified stations
        double minLat = 90.0, maxLat = -90.0, minLon = 180.0, maxLon = -180.0;
        for( const auto& bodyStation : stationSubset )
        {
            const std::string& bodyName = bodyStation.first;
            const std::string& stationName = bodyStation.second;
            Eigen::Vector3d geodeticPos =
                    bodies.getBody( bodyName )->getGroundStation( stationName )->getNominalStationState( )->getNominalGeodeticPosition( );
            // geodeticPos = [altitude_m, latitude_rad, longitude_rad]
            double latDeg = geodeticPos( 1 ) * 180.0 / mathematical_constants::PI;
            double lonDeg = geodeticPos( 2 ) * 180.0 / mathematical_constants::PI;
            minLat = std::min( minLat, latDeg );
            maxLat = std::max( maxLat, latDeg );
            minLon = std::min( minLon, lonDeg );
            maxLon = std::max( maxLon, lonDeg );
        }

        // Rotated maps are evaluated up to one map interval of Earth rotation (w.r.t. the Sun) away in longitude
        if( useRotatedMapInterpolation && times.size( ) > 1 )
        {
            subsetPaddingDeg += 360.0 / 86400.0 * ( times.back( ) - times.front( ) ) / static_cast< double >( times.size( ) - 1 );
        }

        // Expand bounding box by padding
        minLat = std::max( -87.5, minLat - subsetPaddingDeg );
        maxLat = std::min( 87.5, maxLat + subsetPaddingDeg );
        minLon = std::max( -180.0, minLon - subsetPaddingDeg );
        maxLon = std::min( 180.0, maxLon + subsetPaddingDeg );

        // Find index ranges in the sorted lat/lon arrays
        for( std::size_t i = 0; i < latitudes.size( ); ++i )
        {
            if( latitudes[ i ] >= minLat )
            {
                latStart = i;
                break;
            }
        }
        for( std::size_t i = latitudes.size( ); i > 0; --i )
        {
            if( latitudes[ i - 1 ] <= maxLat )
            {
                latEnd = i;
                break;
            }
        }
        for( std::size_t j = 0; j < longitudes.size( ); ++j )
        {
            if( longitudes[ j ] >= minLon )
            {
                lonStart = j;
                break;
            }
        }
        for( std::size_t j = longitudes.size( ); j > 0; --j )
        {
            if( longitudes[ j - 1 ] <= maxLon )
            {
                lonEnd = j;
                break;
            }
        }

        // Extract subset vectors
        latitudes = std::vector< double >( latitudes.begin( ) + latStart, latitudes.begin( ) + latEnd );
        longitudes = std::vector< double >( longitudes.begin( ) + lonStart, longitudes.begin( ) + lonEnd );

        std::cerr << "IONEX subset: lat [" << latitudes.front( ) << ", " << latitudes.back( ) << "] (" << latitudes.size( )
                  << " pts), lon [" << longitudes.front( ) << ", " << longitudes.back( ) << "] (" << longitudes.size( ) << " pts)"
                  << std::endl;
    }

    // Initialize 3D TEC grid: [time][lat][lon]
    boost::multi_array< double, 3 > tecGrid( boost::extents[ times.size( ) ][ latitudes.size( ) ][ longitudes.size( ) ] );

    for( std::size_t t = 0; t < times.size( ); ++t )
    {
        const Eigen::MatrixXd& map = tecData.tecMaps.at( times.at( t ) );
        for( std::size_t i = 0; i < latitudes.size( ); ++i )
        {
            for( std::size_t j = 0; j < longitudes.size( ); ++j )
            {
                tecGrid[ t ][ i ][ j ] = map( latStart + i, lonStart + j );
            }
        }
    }

    // Create TEC interpolator
    std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > > interpolator =
            interpolators::createMultiDimensionalInterpolator< double, double, 3 >(
                    { times, latitudes, longitudes }, tecGrid, interpolatorSettings );

    // Create model and assign to Earth
    std::shared_ptr< environment::TabulatedIonosphereModel > ionosphereModel = std::make_shared< environment::TabulatedIonosphereModel >(
            interpolator, tecData.referenceIonosphereHeight_, times, useRotatedMapInterpolation );

    // Build RMS interpolator if RMS maps are available
    if( !tecData.rmsMaps.empty( ) && tecData.rmsMaps.size( ) == tecData.tecMaps.size( ) )
    {
        boost::multi_array< double, 3 > rmsGrid( boost::extents[ times.size( ) ][ latitudes.size( ) ][ longitudes.size( ) ] );

        for( std::size_t t = 0; t < times.size( ); ++t )
        {
            const Eigen::MatrixXd& rmsMap = tecData.rmsMaps.at( times.at( t ) );
            for( std::size_t i = 0; i < latitudes.size( ); ++i )
            {
                for( std::size_t j = 0; j < longitudes.size( ); ++j )
                {
                    rmsGrid[ t ][ i ][ j ] = rmsMap( latStart + i, lonStart + j );
                }
            }
        }

        std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > > rmsInterpolator =
                interpolators::createMultiDimensionalInterpolator< double, double, 3 >(
                        { times, latitudes, longitudes }, rmsGrid, interpolatorSettings );

        ionosphereModel->setRmsInterpolator( rmsInterpolator );
    }

    bodies.at( "Earth" )->setIonosphereModel( ionosphereModel );
}

std::function< double( std::vector< basic_astrodynamics::FrequencyBands >, double ) > createLinkFrequencyFunction(
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEnds& linkEnds,
        const LinkEndType& transmittingLinkEndType,
        const LinkEndType& receivingLinkEndType )
{
    std::shared_ptr< ground_stations::StationFrequencyInterpolator > transmittedFrequencyCalculator;

    if( bodies.getBody( linkEnds.at( transmitter ).bodyName_ )
                ->getGroundStationMap( )
                .count( linkEnds.at( transmitter ).getReferencePointName( ) ) > 0 )
    {
        if( bodies.getBody( linkEnds.at( transmitter ).bodyName_ )
                    ->getGroundStation( linkEnds.at( transmitter ).getReferencePointName( ) )
                    ->getTransmittingFrequencyCalculator( ) != nullptr )
        {
            transmittedFrequencyCalculator = bodies.getBody( linkEnds.at( transmitter ).bodyName_ )
                                                     ->getGroundStation( linkEnds.at( transmitter ).getReferencePointName( ) )
                                                     ->getTransmittingFrequencyCalculator( );
        }
        else
        {
            throw std::runtime_error( "Error when creating link frequency function, no transmitter found in station " +
                                      linkEnds.at( transmitter ).bodyName_ + "; " + linkEnds.at( transmitter ).getReferencePointName( ) );
        }
    }
    else if( bodies.getBody( linkEnds.at( transmitter ).bodyName_ )->getVehicleSystems( ) != nullptr )
    {
        if( bodies.getBody( linkEnds.at( transmitter ).bodyName_ )->getVehicleSystems( )->getTransmittedFrequencyCalculator( ) != nullptr )
        {
            transmittedFrequencyCalculator =
                    bodies.getBody( linkEnds.at( transmitter ).bodyName_ )->getVehicleSystems( )->getTransmittedFrequencyCalculator( );
        }
        else
        {
            throw std::runtime_error( "Error when creating link frequency function, no transmitter found in vehicle systems of " +
                                      linkEnds.at( transmitter ).bodyName_ );
        }
    }
    else
    {
        throw std::runtime_error( "Error when creating link frequency function, " + linkEnds.at( transmitter ).bodyName_ + "; " +
                                  linkEnds.at( transmitter ).getReferencePointName( ) +
                                  " has not transmitter in either the vehicle systems of station" );
    }

    std::vector< std::function< double( basic_astrodynamics::FrequencyBands, basic_astrodynamics::FrequencyBands ) > >
            turnaroundRatioFunctions;

    for( auto retransmitterLinkEndsIt = ++linkEnds.begin( ); retransmitterLinkEndsIt->first != receivingLinkEndType;
         ++retransmitterLinkEndsIt )
    {
        std::shared_ptr< system_models::VehicleSystems > vehicleSystems;
        // Check if retransmitter is a body
        if( retransmitterLinkEndsIt->second.getReferencePointName( ) == "" ||
            !simulation_setup::isReferencePointGroundStation(
                    bodies, retransmitterLinkEndsIt->second.bodyName_, retransmitterLinkEndsIt->second.getReferencePointName( ) ) )
        {
            vehicleSystems = bodies.getBody( retransmitterLinkEndsIt->second.bodyName_ )->getVehicleSystems( );
        }
        // If retransmitter is a ground station of the body
        else
        {
            vehicleSystems = bodies.getBody( retransmitterLinkEndsIt->second.bodyName_ )
                                     ->getGroundStation( retransmitterLinkEndsIt->second.getReferencePointName( ) )
                                     ->getVehicleSystems( );
        }

        if( vehicleSystems == nullptr )
        {
            throw std::runtime_error( "Error when creating link frequency function: vehicle systems are not defined for " +
                                      retransmitterLinkEndsIt->second.bodyName_ + "/" +
                                      retransmitterLinkEndsIt->second.getReferencePointName( ) + " link end." );
        }

        turnaroundRatioFunctions.push_back( vehicleSystems->getTransponderTurnaroundRatio( ) );
    }

    std::function< double( std::vector< basic_astrodynamics::FrequencyBands >, double ) > linkFrequencyFunction =
            [ = ]( const std::vector< basic_astrodynamics::FrequencyBands >& frequencyBands, const double time ) {
                // Transmitter band is the band of the first leg of the link
                const std::optional< basic_astrodynamics::FrequencyBands > transmitterBand = frequencyBands.empty( )
                        ? std::nullopt
                        : std::optional< basic_astrodynamics::FrequencyBands >( frequencyBands.at( 0 ) );
                double frequency = transmittedFrequencyCalculator->getTemplatedCurrentFrequency< double, double >( time, transmitterBand );

                if( !turnaroundRatioFunctions.empty( ) && frequencyBands.size( ) <= turnaroundRatioFunctions.size( ) )
                {
                    throw std::runtime_error( "Error when computing link frequency, found incompatible number of frequency bands: " +
                                              std::to_string( frequencyBands.size( ) ) + " and turnaround ratios " +
                                              std::to_string( turnaroundRatioFunctions.size( ) ) );
                }
                for( unsigned int i = 0; i < turnaroundRatioFunctions.size( ); ++i )
                {
                    frequency *= turnaroundRatioFunctions.at( i )( frequencyBands.at( i ), frequencyBands.at( i + 1 ) );
                }

                return frequency;
            };

    return linkFrequencyFunction;
}

}  // namespace observation_models

}  // namespace tudat
