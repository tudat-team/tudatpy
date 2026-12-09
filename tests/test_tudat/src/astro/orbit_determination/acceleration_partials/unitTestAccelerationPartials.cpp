/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#define BOOST_TEST_MAIN

#include <cmath>
#include <limits>
#include <string>
#include "tudat/basics/testMacros.h"
#include "tudat/simulation/environment_setup/createAtmosphereModel.h"
#include "tudat/astro/basic_astro/orbitalElementConversions.h"
#include "tudat/astro/basic_astro/unitConversions.h"

#include <boost/test/included/unit_test.hpp>

#include "tudat/astro/aerodynamics/exponentialAtmosphere.h"
#include "tudat/astro/basic_astro/sphericalBodyShapeModel.h"
#include "tudat/astro/basic_astro/sphericalStateConversions.h"
#include "tudat/astro/ephemerides/customRotationalEphemeris.h"
#include "tudat/astro/gravitation/centralGravityModel.h"
#include "tudat/astro/system_models/vehicleSystems.h"
#include "tudat/astro/system_models/rtgAccelerationModel.h"
#include "tudat/interface/spice/spiceInterface.h"
#include "tudat/io/basicInputOutput.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/constantDragCoefficient.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/empiricalAccelerationCoefficients.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/gravitationalParameter.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/initialTranslationalState.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/radiationPressureCoefficient.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/threeCoefficientRadiationPressureCoefficients.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/ppnParameters.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/directTidalTimeLag.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/constantThrust.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/rtgForceVector.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/marsdenAccelerationParameters.h"
#include "tudat/astro/relativity/metric.h"
#include "tudat/astro/orbit_determination/acceleration_partials/numericalAccelerationPartial.h"
#include "tudat/astro/relativity/relativisticAccelerationCorrection.h"
#include "tudat/simulation/estimation_setup/createAccelerationPartials.h"
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/propagation_setup/createAccelerationModels.h"
#include "tudat/simulation/estimation_setup/createEstimatableParametersFactory.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"
#include "tudat/simulation/environment_setup/createRotationModel.h"
#include "tudat/simulation/environment_setup/createGravityField.h"
#include "tudat/simulation/environment_setup/thrustSettings.h"
#include "tudat/simulation/environment_setup/createSystemModel.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/relativeGravitationalParameterRate.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/aerodynamicScalingCoefficient.h"

namespace tudat
{
namespace unit_tests
{

using namespace tudat::relativity;
using namespace tudat::gravitation;
using namespace tudat::aerodynamics;
using namespace tudat::ephemerides;
using namespace tudat::simulation_setup;
using namespace tudat::orbital_element_conversions;
using namespace tudat::unit_conversions;
using namespace tudat::orbit_determination;
using namespace tudat::acceleration_partials;
using namespace tudat::spice_interface;
using namespace tudat::orbit_determination;
using namespace tudat::estimatable_parameters;
using namespace tudat::electromagnetism;
using namespace tudat::basic_astrodynamics;
using namespace tudat::propulsion;

BOOST_AUTO_TEST_SUITE( test_acceleration_partials )

BOOST_AUTO_TEST_CASE( testThreeCoefficientRadiationPressureAccelerationPartials )
{
    auto vehicle = std::make_shared< Body >( );
    auto earth = std::make_shared< Body >( );
    auto sun = std::make_shared< Body >( );
    const double vehicleMass = 2800.0;
    vehicle->setConstantBodyMass( vehicleMass );

    sun->setState( ( Eigen::Vector6d( ) << 2.0e9, -3.0e9, 7.0e8, 110.0, -75.0, 30.0 ).finished( ) );
    earth->setState( ( Eigen::Vector6d( ) << 1.22e11, 7.7e10, -1.3e9, -1.389e4, 2.2925e4, 1.13e3 ).finished( ) );
    vehicle->setState( ( Eigen::Vector6d( ) << 1.2203e11, 7.704e10, -1.29e9, -1.1e4, 2.5e4, 1.0e3 ).finished( ) );

    SystemOfBodies bodies;
    bodies.addBody( vehicle, "Vehicle" );
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );
    sun->setShapeModel( std::make_shared< basic_astrodynamics::SphericalBodyShapeModel >( 6.96e8 ) );
    sun->setRadiationSourceModel( std::make_shared< IsotropicPointRadiationSourceModel >(
            std::make_shared< ConstantLuminosityModel >( computeLuminosityFromIrradiance( 1361.0, physical_constants::ASTRONOMICAL_UNIT ) ),
            "Sun" ) );
    vehicle->addRadiationPressureTargetModel( std::make_shared< CannonballRadiationPressureTargetModel >( 37.14, 1.3 ) );

    const Eigen::Vector3d coefficients( -48.282, 2.3, -0.7 );
    auto accelerationModel = createThreeCoefficientRadiationPressureAccelerationModel(
            vehicle, sun, "Vehicle", "Sun", earth, "Earth", bodies, threeCoefficientRadiationPressureAcceleration( coefficients ) );
    BOOST_CHECK_EQUAL( accelerationModel->getReferenceBodyName( ), "Earth" );
    sun->getRadiationSourceModel( )->updateMembers( 0.0 );
    vehicle->getRadiationPressureTargetModel( )->updateMembers( 0.0 );
    accelerationModel->updateMembers( 0.0 );

    auto accelerationPartial = createAnalyticalAccelerationPartial(
            accelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Sun", sun ), bodies );
    accelerationPartial->update( 0.0 );

    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    accelerationPartial->wrtPositionOfAdditionalBody( "Earth", partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    accelerationPartial->wrtVelocityOfAdditionalBody( "Earth", partialWrtEarthVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    Eigen::MatrixXd partialWrtMass = Eigen::MatrixXd::Zero( 3, 1 );
    accelerationPartial->wrtNonTranslationalStateOfAdditionalBody(
            partialWrtMass.block( 0, 0, 3, 1 ), std::make_pair( "Vehicle", "" ), propagators::body_mass_state );

    AccelerationMap parameterAccelerationMap;
    parameterAccelerationMap[ "Vehicle" ][ "Sun" ].push_back( accelerationModel );
    std::shared_ptr< propagators::PropagatorSettings< double > > parameterPropagatorSettings =
            std::make_shared< propagators::TranslationalStatePropagatorSettings< double > >( std::vector< std::string >( { "Earth" } ),
                                                                                             parameterAccelerationMap,
                                                                                             std::vector< std::string >( { "Vehicle" } ),
                                                                                             vehicle->getState( ),
                                                                                             1.0,
                                                                                             propagators::cowell );
    const auto parameterSet = createParametersToEstimate( std::vector< std::shared_ptr< EstimatableParameterSettings > >(
                                                                  { threeCoefficientRadiationPressureCoefficients( "Vehicle", "Sun" ) } ),
                                                          bodies,
                                                          parameterPropagatorSettings );
    BOOST_CHECK_EQUAL( parameterSet->getEstimatedParameterSetSize( ), 3 );
    const auto vectorParameters = parameterSet->getEstimatedVectorParameters( );
    BOOST_REQUIRE_EQUAL( vectorParameters.size( ), 1 );
    const auto coefficientParameter = vectorParameters.front( );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( coefficientParameter->getParameterValue( ), coefficients, 1.0E-15 );
    const Eigen::MatrixXd partialWrtCoefficients = accelerationPartial->wrtParameter( coefficientParameter );

    const auto updateEnvironment = [ = ]( ) {
        sun->getRadiationSourceModel( )->updateMembers( 0.0 );
        vehicle->getRadiationPressureTargetModel( )->updateMembers( 0.0 );
    };
    const Eigen::Vector3d positionPerturbation = Eigen::Vector3d::Constant( 1000.0 );
    const Eigen::Vector3d velocityPerturbation = Eigen::Vector3d::Constant( 100.0 );
    const Eigen::Matrix3d numericalVehiclePosition =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { vehicle->setState( state ); },
                                                   accelerationModel,
                                                   vehicle->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::Matrix3d numericalVehicleVelocity =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { vehicle->setState( state ); },
                                                   accelerationModel,
                                                   vehicle->getState( ),
                                                   velocityPerturbation,
                                                   3,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::Matrix3d numericalSunPosition =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { sun->setState( state ); },
                                                   accelerationModel,
                                                   sun->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::Matrix3d numericalSunVelocity =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { sun->setState( state ); },
                                                   accelerationModel,
                                                   sun->getState( ),
                                                   velocityPerturbation,
                                                   3,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::Matrix3d numericalEarthPosition =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { earth->setState( state ); },
                                                   accelerationModel,
                                                   earth->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::Matrix3d numericalEarthVelocity =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { earth->setState( state ); },
                                                   accelerationModel,
                                                   earth->getState( ),
                                                   velocityPerturbation,
                                                   3,
                                                   updateEnvironment,
                                                   0.0 );
    const Eigen::MatrixXd numericalCoefficients = calculateAccelerationWrtParameterPartials(
            coefficientParameter, accelerationModel, Eigen::Vector3d::Constant( 1.0e-4 ), updateEnvironment, 0.0 );
    const Eigen::Vector3d numericalMass =
            calculateAccelerationWrtMassPartials( [ = ]( const double mass ) { vehicle->setConstantBodyMass( mass ); },
                                                  accelerationModel,
                                                  vehicleMass,
                                                  0.1,
                                                  updateEnvironment,
                                                  0.0 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalVehiclePosition, partialWrtVehiclePosition, 2.0e-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalVehicleVelocity, partialWrtVehicleVelocity, 1.0e-15 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalSunPosition, partialWrtSunPosition, 3.0e-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalSunVelocity, partialWrtSunVelocity, 1.0e-4 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalEarthPosition, partialWrtEarthPosition, 2.0e-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalEarthVelocity, partialWrtEarthVelocity, 1.0e-4 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalCoefficients, partialWrtCoefficients, 2.0e-9 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalMass, partialWrtMass, 2.0e-9 );

    // Selecting the accelerated body as reference makes the A1-only model exactly equal to cannonball SRP.
    const Eigen::Vector3d cannonballCoefficients( -37.14 * 1.3, 0.0, 0.0 );
    const auto targetReferenceAccelerationModel = createThreeCoefficientRadiationPressureAccelerationModel(
            vehicle,
            sun,
            "Vehicle",
            "Sun",
            earth,
            "Earth",
            bodies,
            threeCoefficientRadiationPressureAcceleration( cannonballCoefficients, "Vehicle" ) );
    const auto cannonballAccelerationModel = createRadiationPressureAccelerationModel( vehicle, sun, "Vehicle", "Sun", bodies );
    BOOST_CHECK_EQUAL( targetReferenceAccelerationModel->getReferenceBodyName( ), "Vehicle" );

    const auto targetReferencePartial = createAnalyticalAccelerationPartial(
            targetReferenceAccelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Sun", sun ), bodies );
    const auto cannonballPartial = createAnalyticalAccelerationPartial(
            cannonballAccelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Sun", sun ), bodies );
    sun->getRadiationSourceModel( )->updateMembers( 1.0 );
    vehicle->getRadiationPressureTargetModel( )->updateMembers( 1.0 );
    targetReferencePartial->update( 1.0 );
    cannonballPartial->update( 1.0 );

    Eigen::MatrixXd targetReferencePartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd targetReferencePartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd targetReferencePartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd targetReferencePartialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd cannonballPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd cannonballPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd cannonballPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::MatrixXd cannonballPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    targetReferencePartial->wrtPositionOfAcceleratedBody( targetReferencePartialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    targetReferencePartial->wrtVelocityOfAcceleratedBody( targetReferencePartialWrtVehicleVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    targetReferencePartial->wrtPositionOfAcceleratingBody( targetReferencePartialWrtSunPosition.block( 0, 0, 3, 3 ) );
    targetReferencePartial->wrtVelocityOfAcceleratingBody( targetReferencePartialWrtSunVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    cannonballPartial->wrtPositionOfAcceleratedBody( cannonballPartialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    cannonballPartial->wrtVelocityOfAcceleratedBody( cannonballPartialWrtVehicleVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );
    cannonballPartial->wrtPositionOfAcceleratingBody( cannonballPartialWrtSunPosition.block( 0, 0, 3, 3 ) );
    cannonballPartial->wrtVelocityOfAcceleratingBody( cannonballPartialWrtSunVelocity.block( 0, 0, 3, 3 ), true, 0, 0 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            targetReferenceAccelerationModel->getAcceleration( ), cannonballAccelerationModel->getAcceleration( ), 2.0e-15 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( targetReferencePartialWrtVehiclePosition, cannonballPartialWrtVehiclePosition, 2.0e-14 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( targetReferencePartialWrtSunPosition, cannonballPartialWrtSunPosition, 2.0e-14 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( targetReferencePartialWrtVehicleVelocity, cannonballPartialWrtVehicleVelocity, 1.0e-15 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( targetReferencePartialWrtSunVelocity, cannonballPartialWrtSunVelocity, 1.0e-15 );

    BOOST_CHECK( !targetReferencePartial->isAccelerationPartialWrtAdditionalBodyNonnullptr( "Earth" ) );
    Eigen::MatrixXd targetReferencePartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    targetReferencePartial->wrtPositionOfAdditionalBody( "Earth", targetReferencePartialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    BOOST_CHECK_SMALL( targetReferencePartialWrtEarthPosition.norm( ), std::numeric_limits< double >::epsilon( ) );

    const Eigen::Matrix3d numericalTargetReferenceVehiclePosition =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { vehicle->setState( state ); },
                                                   targetReferenceAccelerationModel,
                                                   vehicle->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   updateEnvironment,
                                                   2.0 );
    const Eigen::Matrix3d numericalTargetReferenceSunPosition =
            calculateAccelerationWrtStatePartials( [ = ]( const Eigen::Vector6d state ) { sun->setState( state ); },
                                                   targetReferenceAccelerationModel,
                                                   sun->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   updateEnvironment,
                                                   2.0 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalTargetReferenceVehiclePosition, targetReferencePartialWrtVehiclePosition, 2.0e-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( numericalTargetReferenceSunPosition, targetReferencePartialWrtSunPosition, 3.0e-6 );
}

BOOST_AUTO_TEST_CASE( testPanelledRadiationPressureAccelerationPartials )
{
    tudat::spice_interface::loadStandardSpiceKernels( );

    for( int testIndex = 0; testIndex < 8; testIndex++ )
    {
        // Create empty bodies, earth and sun.
        std::shared_ptr< Body > vehicle = std::make_shared< Body >( );
        double vehicleMass = 400.0;
        vehicle->setConstantBodyMass( vehicleMass );
        std::shared_ptr< Body > sun = std::make_shared< Body >( );
        SystemOfBodies bodies;
        bodies.addBody( vehicle, "Vehicle" );
        bodies.addBody( sun, "Sun" );

        // Load spice kernels.

        // Set current state of sun and earth.
        sun->setState( Eigen::Vector6d::Zero( ) );  // getBodyCartesianStateAtEpoch( "Sun", "SSB", "J2000", "NONE", 1.0E6 ) );
        sun->setRadiationSourceModel(
                createRadiationSourceModel( getDefaultRadiationSourceModelSettings( "Sun", TUDAT_NAN, TUDAT_NAN ), "Sun", bodies ) );
        vehicle->setState( ( Eigen::Vector6d( ) << 1.4E11, 1.0E11, 1.1E11, 0.0, 0.0, 0.0 )
                                   .finished( ) );  // getBodyCartesianStateAtEpoch(  "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );
        vehicle->setRotationalEphemeris(
                //        std::make_shared< ephemerides::CustomRotationalEphemeris >(
                //            [=](const double){return Eigen::Quaterniond( Eigen::Matrix3d::Identity( ) ); }, "ECLIPJ2000", "VehicleFixed" )
                //            );
                std::make_shared< tudat::ephemerides::SimpleRotationalEphemeris >(
                        0.2, 0.4, -0.2, 1.0E-5, 0.0, "ECLIPJ2000", "VehicleFixed" ) );
        vehicle->setCurrentRotationalStateToLocalFrameFromEphemeris( 0.0 );

        // Create links to set and get state functions of bodies.
        std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
        std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
        std::function< Eigen::Vector6d( ) > sunStateGetFunction = std::bind( &Body::getState, sun );
        std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );

        double specularReflectivity = 0.5;
        double diffuseReflectivity = 0.1;
        bool useInstantaneousReradiation = false;
        std::vector< std::shared_ptr< BodyPanelSettings > > panelSettingsList;
        std::map< std::string, std::shared_ptr< RotationModelSettings > > partRotationModelSettings;

        if( testIndex < 6 )
        {
            if( testIndex % 2 == 1 )
            {
                useInstantaneousReradiation = true;
            }
            std::string panelName = "SolarPanel";
            double scalingValue = 1.0;
            if( testIndex > 3 )
            {
                scalingValue = 0.5;
                panelName = "PanelName";
            }
            panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                    std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitX( ), 1.0 ),
                    std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                            specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                    "SolarPanel" ) );
            if( testIndex > 2 )
            {
                panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                        std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitY( ), 3.254 ),
                        std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                        "SolarPanel" ) );
                panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                        std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitZ( ), 8.654 ),
                        std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                        "SolarPanel" ) );
                panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                        std::make_shared< FrameFixedBodyPanelGeometrySettings >( Eigen::Vector3d::UnitX( ), 1.346 ),
                        std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                scalingValue * specularReflectivity, scalingValue * diffuseReflectivity, useInstantaneousReradiation ),
                        panelName ) );
                panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                        std::make_shared< FrameFixedBodyPanelGeometrySettings >( Eigen::Vector3d::UnitY( ), 10.4783 ),
                        std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                scalingValue * specularReflectivity, scalingValue * diffuseReflectivity, useInstantaneousReradiation ),
                        panelName ) );
                panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                        std::make_shared< FrameFixedBodyPanelGeometrySettings >( Eigen::Vector3d::UnitZ( ), 6.4235 ),
                        std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                scalingValue * specularReflectivity, scalingValue * diffuseReflectivity, useInstantaneousReradiation ),
                        panelName ) );
            }
        }
        else if( testIndex == 7 )
        {
            // Panels on a separate vehicle part, with a constant (non-identity) rotation w.r.t. the vehicle-fixed frame
            panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                    std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitX( ), 1.0 ),
                    std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                            specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                    "SolarPanel" ) );
            panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                    std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitY( ), 3.254, "Array" ),
                    std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                            specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                    "SolarPanel" ) );
            panelSettingsList.push_back( std::make_shared< BodyPanelSettings >(
                    std::make_shared< FrameFixedBodyPanelGeometrySettings >( -Eigen::Vector3d::UnitZ( ), 8.654, "Array" ),
                    std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                            specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                    "SolarPanel" ) );
            partRotationModelSettings[ "Array" ] = constantRotationModelSettings(
                    "", "Vehicle_Array", Eigen::Quaterniond( Eigen::AngleAxisd( 0.7, Eigen::Vector3d( 1.0, 2.0, -0.5 ).normalized( ) ) ) );
        }
        else
        {
            panelSettingsList.push_back(
                    std::make_shared< BodyPanelSettings >( bodyTrackingPanelGeometry( "Sun", true, 1.0 ),
                                                           std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                                                   specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                                                           "SolarPanel" ) );
            panelSettingsList.push_back(
                    std::make_shared< BodyPanelSettings >( bodyTrackingPanelGeometry( "Sun", false, 1.346 ),
                                                           std::make_shared< SpecularDiffuseBodyPanelReflectionLawSettings >(
                                                                   specularReflectivity, diffuseReflectivity, useInstantaneousReradiation ),
                                                           "SolarPanel" ) );
        }

        addBodyExteriorPanelledShape(
                std::make_shared< FullPanelledBodySettings >( panelSettingsList, partRotationModelSettings ), "Vehicle", bodies );

        auto paneledRadiationPressureTargetSettings = std::make_shared< PaneledRadiationPressureTargetModelSettings >( );

        std::shared_ptr< electromagnetism::PaneledRadiationPressureTargetModel > radiationPressureInterface =
                std::dynamic_pointer_cast< electromagnetism::PaneledRadiationPressureTargetModel >(
                        createRadiationPressureTargetModel( paneledRadiationPressureTargetSettings, "Vehicle", bodies ).at( 0 ) );
        vehicle->addRadiationPressureTargetModel( radiationPressureInterface );
        vehicle->getVehicleSystems( )->updatePartOrientations( 0.0 );

        // Create acceleration model.
        std::shared_ptr< RadiationPressureAcceleration > accelerationModel = std::dynamic_pointer_cast< RadiationPressureAcceleration >(
                createRadiationPressureAccelerationModel( vehicle, sun, "Vehicle", "Sun", bodies ) );
        accelerationModel->updateMembers( 0.0 );
        // Create partial-calculating object.
        std::shared_ptr< AccelerationPartial > accelerationPartial =
                createAnalyticalAccelerationPartial( accelerationModel, { "Vehicle", vehicle }, { "Sun", sun }, bodies );

        std::shared_ptr< EstimatableParameter< double > > parallelScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
                accelerationModel, source_direction_radiation_pressure_scaling_factor, "Vehicle", "Sun" );
        std::shared_ptr< EstimatableParameter< double > > perpendicularScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
                accelerationModel, source_perpendicular_direction_radiation_pressure_scaling_factor, "Vehicle", "Sun" );
        std::shared_ptr< EstimatableParameter< double > > diffuseReflectivityParameter = createDoubleParameterToEstimate< double, double >(
                std::make_shared< EstimatableParameterSettings >( "Vehicle", diffuse_reflectivity, "SolarPanel" ), bodies );
        std::shared_ptr< EstimatableParameter< double > > specularReflectivityParameter = createDoubleParameterToEstimate< double, double >(
                std::make_shared< EstimatableParameterSettings >( "Vehicle", specular_reflectivity, "SolarPanel" ), bodies );
        std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
                std::make_shared< FullAccelerationScalingFactorParameter >( accelerationModel, "Vehicle", "Sun" );
        std::shared_ptr< EstimatableParameter< double > > areaToMassScalingFactor = std::make_shared< AreaToMassScalingFactor >(
                std::vector< std::shared_ptr< basic_astrodynamics::AccelerationModel3d > >( { accelerationModel } ), "Vehicle" );

        // Calculate analytical partials.
        accelerationPartial->update( 0.0 );
        Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );

        Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ) );

        Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );

        Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ) );

        // Eigen::MatrixXd partialWrtEmissivities = accelerationPartial->wrtParameter( panelEmissivitiesParameter );
        Eigen::MatrixXd partialWrtParallelScaling = accelerationPartial->wrtParameter( parallelScalingFactor );
        Eigen::MatrixXd partialWrtPerpendicularScaling = accelerationPartial->wrtParameter( perpendicularScalingFactor );
        Eigen::Vector3d partialWrtSpecularReflectivity = accelerationPartial->wrtParameter( specularReflectivityParameter );
        Eigen::Vector3d partialWrtDiffuseReflectivity = accelerationPartial->wrtParameter( diffuseReflectivityParameter );
        Eigen::Vector3d partialWrtAccelerationScaling = accelerationPartial->wrtParameter( accelerationScalingParameter );
        Eigen::Vector3d partialWrtAreaToMassScaling = accelerationPartial->wrtParameter( areaToMassScalingFactor );

        // Declare numerical partials.
        Eigen::Matrix3d testPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
        Eigen::Matrix3d testPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
        Eigen::Matrix3d testPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
        Eigen::Matrix3d testPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );
        Eigen::MatrixXd testPartialWrtEmissivities = Eigen::MatrixXd::Zero( 3, 2 );
        Eigen::MatrixXd testPartialWrtParallelScaling = Eigen::MatrixXd::Zero( 3, 1 );
        Eigen::MatrixXd testPartialWrtPerpendicularScaling = Eigen::MatrixXd::Zero( 3, 1 );
        Eigen::Vector3d testPartialWrtSpecularReflectivity = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtDiffuseReflectivity = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtAccelerationScaling = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtAreaToMassScaling = Eigen::Vector3d::Zero( );

        // Declare perturbations in position for numerical partial/
        Eigen::Vector3d positionPerturbation;
        positionPerturbation << 10000.0, 10000.0, 10000.0;
        Eigen::Vector3d velocityPerturbation;
        velocityPerturbation << 0.1, 0.1, 0.1;

        // Calculate numerical partials.
        std::function< void( const double ) > updateFunction1 = std::bind(
                &RadiationPressureTargetModel::updateMembers, vehicle->getRadiationPressureTargetModel( ), std::placeholders::_1 );
        std::function< void( const double ) > updateFunction2 =
                std::bind( &RadiationSourceModel::updateMembers, sun->getRadiationSourceModel( ), std::placeholders::_1 );
        std::function< void( ) > updateFunction = [ = ]( ) {
            updateFunction2( 0.0 );
            updateFunction1( 0.0 );
        };

        testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
                sunStateSetFunction, accelerationModel, sun->getState( ), positionPerturbation, 0, updateFunction );
        testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
                vehicleStateSetFunction, accelerationModel, vehicle->getState( ), positionPerturbation, 0, updateFunction );
        testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
                sunStateSetFunction, accelerationModel, sun->getState( ), velocityPerturbation, 3, updateFunction );
        testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
                vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3, updateFunction );

        testPartialWrtParallelScaling =
                calculateAccelerationWrtParameterPartials( parallelScalingFactor, accelerationModel, 10.0, updateFunction );
        testPartialWrtPerpendicularScaling =
                calculateAccelerationWrtParameterPartials( perpendicularScalingFactor, accelerationModel, 10.0, updateFunction );

        testPartialWrtDiffuseReflectivity =
                calculateAccelerationWrtParameterPartials( diffuseReflectivityParameter, accelerationModel, 0.1, updateFunction );
        testPartialWrtSpecularReflectivity =
                calculateAccelerationWrtParameterPartials( specularReflectivityParameter, accelerationModel, 0.1, updateFunction );
        testPartialWrtAccelerationScaling =
                calculateAccelerationWrtParameterPartials( accelerationScalingParameter, accelerationModel, 10.0 );
        testPartialWrtAreaToMassScaling = calculateAccelerationWrtParameterPartials( areaToMassScalingFactor, accelerationModel, 10.0 );

        // Compare numerical and analytical results.
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0e-6 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, std::numeric_limits< double >::epsilon( ) );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0e-6 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
                testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, std::numeric_limits< double >::epsilon( ) );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtParallelScaling, partialWrtParallelScaling, 1.0E-13 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtPerpendicularScaling, partialWrtPerpendicularScaling, 1.0E-13 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtSpecularReflectivity, testPartialWrtSpecularReflectivity, 1.0E-8 );
        if( !useInstantaneousReradiation )
        {
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtDiffuseReflectivity, testPartialWrtDiffuseReflectivity, 1.0E-13 );
        }
        else
        {
            BOOST_CHECK_EQUAL( testPartialWrtDiffuseReflectivity.norm( ), 0.0 );
            BOOST_CHECK_EQUAL( partialWrtDiffuseReflectivity.norm( ), 0.0 );
        }

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAreaToMassScaling, testPartialWrtAreaToMassScaling, 1.0E-8 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
                partialWrtAreaToMassScaling, partialWrtAccelerationScaling, std::numeric_limits< double >::epsilon( ) );
    }
}

BOOST_AUTO_TEST_CASE( testCentralGravityPartials )
{
    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Set current state of sun and earth.
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "Sun", "J2000", "NONE", 1.0E6 ) );
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "Sun", "J2000", "NONE", 1.0E6 ) );

    // Get sun gravitational parameter and set gravity field model.
    double sunsGravitationalParameter = getBodyGravitationalParameter( "Sun" );
    std::shared_ptr< GravityFieldModel > sunGravityFieldModel = std::make_shared< GravityFieldModel >( sunsGravitationalParameter );
    sun->setGravityFieldModel( sunGravityFieldModel );
    double earthGravitationalParameter = getBodyGravitationalParameter( "Earth" );
    std::shared_ptr< GravityFieldModel > earthGravityFieldModel = std::make_shared< GravityFieldModel >( earthGravitationalParameter );
    earth->setGravityFieldModel( earthGravityFieldModel );

    // Create acceleration due to sun on earth.
    std::shared_ptr< CentralGravitationalAccelerationModel3d > gravitationalAcceleration =
            createCentralGravityAcceleratioModel( earth, sun, "Earth", "Sun", 1 );

    // Create central gravity partial.
    std::shared_ptr< AccelerationPartial > centralGravitationPartial = createAnalyticalAccelerationPartial(
            gravitationalAcceleration, std::make_pair( "Earth", earth ), std::make_pair( "Sun", sun ), bodies );

    // Create gravitational parameter object.
    std::shared_ptr< EstimatableParameter< double > > sunGravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( sunGravityFieldModel, "Sun" );
    std::shared_ptr< EstimatableParameter< double > > earthGravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( earthGravityFieldModel, "Earth" );
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( gravitationalAcceleration, "Earth", "Sun" );

    // Calculate analytical partials.
    centralGravitationPartial->update( 0.0 );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    centralGravitationPartial->wrtPositionOfAcceleratedBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    centralGravitationPartial->wrtVelocityOfAcceleratedBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    centralGravitationPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    centralGravitationPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::Vector3d partialWrtSunGravitationalParameter = centralGravitationPartial->wrtParameter( sunGravitationalParameterParameter );
    Eigen::Vector3d partialWrtEarthGravitationalParameter = centralGravitationPartial->wrtParameter( earthGravitationalParameterParameter );
    Eigen::Vector3d partialWrtAccelerationScaling = centralGravitationPartial->wrtParameter( accelerationScalingParameter );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10000.0, 10000.0, 10000.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Create state access/modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );
    std::function< Eigen::Vector6d( ) > sunStateGetFunction = std::bind( &Body::getState, sun );

    // Calculate numerical partials.
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, gravitationalAcceleration, earth->getState( ), positionPerturbation, 0 );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, gravitationalAcceleration, earth->getState( ), velocityPerturbation, 3 );
    testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, gravitationalAcceleration, sun->getState( ), positionPerturbation, 0 );
    testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, gravitationalAcceleration, sun->getState( ), velocityPerturbation, 3 );
    Eigen::Vector3d testPartialWrtSunGravitationalParameter =
            calculateAccelerationWrtParameterPartials( sunGravitationalParameterParameter, gravitationalAcceleration, 1.0E12 );
    Eigen::Vector3d testPartialWrtEarthGravitationalParameter =
            calculateAccelerationWrtParameterPartials( earthGravitationalParameterParameter, gravitationalAcceleration, 1.0E12 );
    Eigen::Vector3d testPartialWrtAccelerationScaling =
            calculateAccelerationWrtParameterPartials( accelerationScalingParameter, gravitationalAcceleration, 10.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunGravitationalParameter, partialWrtSunGravitationalParameter, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtEarthGravitationalParameter, testPartialWrtEarthGravitationalParameter, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            partialWrtEarthGravitationalParameter, partialWrtSunGravitationalParameter, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
}

BOOST_AUTO_TEST_CASE( testCannonballRadiationPressureAccelerationPartials )
{
    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > vehicle = std::make_shared< Body >( );
    vehicle->setConstantBodyMass( 400.0 );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( vehicle, "Vehicle" );
    bodies.addBody( sun, "Sun" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Set current state of sun and earth.
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "SSB", "J2000", "NONE", 1.0E6 ) );
    vehicle->setState( getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );

    // Create links to set and get state functions of bodies.
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > sunStateGetFunction = std::bind( &Body::getState, sun );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );
    bodies.at( "Sun" )->setRadiationSourceModel(
            createRadiationSourceModel( getDefaultRadiationSourceModelSettings( "Sun", TUDAT_NAN, TUDAT_NAN ), "Sun", bodies ) );

    // Create radiation pressure properties of vehicle
    std::shared_ptr< CannonballRadiationPressureTargetModel > radiationPressureInterface =
            std::make_shared< CannonballRadiationPressureTargetModel >( mathematical_constants::PI * 0.3 * 0.3, 1.2 );
    vehicle->addRadiationPressureTargetModel( radiationPressureInterface );

    // Create acceleration model.
    std::shared_ptr< RadiationPressureAcceleration > accelerationModel =
            createRadiationPressureAccelerationModel( bodies.at( "Vehicle" ), bodies.at( "Sun" ), "Vehicle", "Sun", bodies );

    // Create partial-calculating object.
    std::shared_ptr< AccelerationPartial > accelerationPartial = createAnalyticalAccelerationPartial(
            accelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Sun", sun ), bodies );

    // Create parameter object
    std::string vehicleName = "Vehicle";
    std::shared_ptr< EstimatableParameter< double > > radiationPressureCoefficient =
            std::make_shared< RadiationPressureCoefficient >( radiationPressureInterface, vehicleName );

    std::shared_ptr< EstimatableParameter< double > > radiationPressureScalingSourceDirection =
            std::make_shared< RadiationPressureScalingFactor >(
                    accelerationModel, source_direction_radiation_pressure_scaling_factor, vehicleName, "Sun" );
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( accelerationModel, "Vehicle", "Sun" );
    std::shared_ptr< EstimatableParameter< double > > areaToMassScalingFactor = std::make_shared< AreaToMassScalingFactor >(
            std::vector< std::shared_ptr< basic_astrodynamics::AccelerationModel3d > >( { accelerationModel } ), "Vehicle" );

    std::vector< double > timeLimits;
    timeLimits.push_back( 0.0 );
    timeLimits.push_back( 3600.0 );
    timeLimits.push_back( 7200.0 );
    timeLimits.push_back( 10800.0 );

    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > arcWiseRadiationPressureCoefficient =
            std::make_shared< ArcWiseRadiationPressureCoefficient >( radiationPressureInterface, timeLimits, vehicleName );

    // Calculate analytical partials.
    double currentTime = 0.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::Vector3d partialWrtRadiationPressureCoefficient = accelerationPartial->wrtParameter( radiationPressureCoefficient );
    Eigen::Vector3d partialWrtScalingFactor = accelerationPartial->wrtParameter( radiationPressureScalingSourceDirection );
    Eigen::Vector3d partialWrtAccelerationScaling = accelerationPartial->wrtParameter( accelerationScalingParameter );
    Eigen::Vector3d partialWrtAreaToMassScaling = accelerationPartial->wrtParameter( areaToMassScalingFactor );

    // Get arc-wise radiation pressure coefficient partials
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );
    currentTime = 1000.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise2 =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );
    currentTime = 4000.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise3 =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );
    currentTime = 7000.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise4 =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );
    currentTime = 10000.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise5 =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );
    currentTime = 12000.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtRadiationPressureCoefficientArcwise6 =
            accelerationPartial->wrtParameter( arcWiseRadiationPressureCoefficient );

    // Check whether arc-wise radiation pressure partials are properly segmented
    for( unsigned int i = 0; i < 3; i++ )
    {
        for( unsigned int j = 0; j < 4; j++ )
        {
            if( j != 0 )
            {
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise( i, j ), 0.0 );
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise2( i, j ), 0.0 );
            }
            else
            {
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise2( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
            }

            if( j != 1 )
            {
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise3( i, j ), 0.0 );
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise4( i, j ), 0.0 );
            }
            else
            {
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise3( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise4( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
            }

            if( j != 2 )
            {
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise5( i, j ), 0.0 );
            }
            else
            {
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise5( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
            }

            if( j != 3 )
            {
                BOOST_CHECK_EQUAL( partialWrtRadiationPressureCoefficientArcwise6( i, j ), 0.0 );
            }
            else
            {
                BOOST_CHECK_SMALL(
                        std::fabs( partialWrtRadiationPressureCoefficientArcwise6( i, j ) - partialWrtRadiationPressureCoefficient( i ) ),
                        1.0E-24 );
            }
        }
    }

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Vector3d testPartialWrtRadiationPressureCoefficient = Eigen::Vector3d::Zero( );
    Eigen::Vector3d testPartialWrtScalingFactor = Eigen::Vector3d::Zero( );
    Eigen::Vector3d testPartialWrtAccelerationScaling = Eigen::Vector3d::Zero( );
    Eigen::Vector3d testPartialWrtAreaToMassScaling = Eigen::Vector3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10000.0, 10000.0, 10000.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Calculate numerical partials.
    std::function< void( ) > updateFunction = std::bind( &RadiationPressureTargetModel::updateMembers, radiationPressureInterface, 0.0 );
    testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, accelerationModel, sun->getState( ), positionPerturbation, 0, updateFunction );
    testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), positionPerturbation, 0, updateFunction );
    testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, accelerationModel, sun->getState( ), velocityPerturbation, 3, updateFunction );
    testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3, updateFunction );
    testPartialWrtRadiationPressureCoefficient =
            calculateAccelerationWrtParameterPartials( radiationPressureCoefficient, accelerationModel, 1.0E-2, updateFunction );
    testPartialWrtScalingFactor =
            calculateAccelerationWrtParameterPartials( radiationPressureScalingSourceDirection, accelerationModel, 100.0, updateFunction );
    testPartialWrtAccelerationScaling = calculateAccelerationWrtParameterPartials( accelerationScalingParameter, accelerationModel, 10.0 );
    testPartialWrtAreaToMassScaling = calculateAccelerationWrtParameterPartials( areaToMassScalingFactor, accelerationModel, 10.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRadiationPressureCoefficient, partialWrtRadiationPressureCoefficient, 1.0E-12 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtScalingFactor, partialWrtScalingFactor, 1.0E-12 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAreaToMassScaling, testPartialWrtAreaToMassScaling, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            partialWrtAreaToMassScaling, partialWrtAccelerationScaling, std::numeric_limits< double >::epsilon( ) );
}

BOOST_AUTO_TEST_CASE( testThirdBodyGravityPartials )
{
    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );
    std::shared_ptr< Body > moon = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );
    bodies.addBody( moon, "Moon" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Set current state of sun and earth.
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "Sun", "J2000", "NONE", 1.0E6 ) );
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "Sun", "J2000", "NONE", 1.0E6 ) );
    moon->setState( getBodyCartesianStateAtEpoch( "Moon", "Sun", "J2000", "NONE", 1.0E6 ) );

    // Get sun gravitational parameter and set gravity field model.
    double sunsGravitationalParameter = getBodyGravitationalParameter( "Sun" );
    std::shared_ptr< GravityFieldModel > sunGravityFieldModel = std::make_shared< GravityFieldModel >( sunsGravitationalParameter );
    sun->setGravityFieldModel( sunGravityFieldModel );

    double moonsGravitationalParameter = getBodyGravitationalParameter( "Moon" );
    std::shared_ptr< GravityFieldModel > moonGravityFieldModel = std::make_shared< GravityFieldModel >( moonsGravitationalParameter );
    moon->setGravityFieldModel( moonGravityFieldModel );

    double earthGravitationalParameter = getBodyGravitationalParameter( "Earth" );
    std::shared_ptr< GravityFieldModel > earthGravityFieldModel = std::make_shared< GravityFieldModel >( earthGravitationalParameter );
    earth->setGravityFieldModel( earthGravityFieldModel );

    // Create acceleration due to moon on earth.
    std::shared_ptr< ThirdBodyCentralGravityAcceleration > gravitationalAcceleration =
            createThirdBodyCentralGravityAccelerationModel( moon, sun, earth, "Moon", "Sun", "Earth" );

    // Create central gravity partial.
    std::shared_ptr< AccelerationPartial > thirdBodyGravitationPartial = createAnalyticalAccelerationPartial(
            gravitationalAcceleration, std::make_pair( "Moon", moon ), std::make_pair( "Sun", sun ), bodies );

    // Create gravitational parameter object.
    std::shared_ptr< EstimatableParameter< double > > gravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( sunGravityFieldModel, "Sun" );
    std::shared_ptr< EstimatableParameter< double > > moonGravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( moonGravityFieldModel, "Moon" );
    std::shared_ptr< EstimatableParameter< double > > earthGravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( earthGravityFieldModel, "Earth" );
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( gravitationalAcceleration, "Moon", "Sun" );

    // Calculate analytical partials.
    thirdBodyGravitationPartial->update( 1.0E6 );
    Eigen::MatrixXd partialWrtMoonPosition = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtPositionOfAcceleratedBody( partialWrtMoonPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtMoonVelocity = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtVelocityOfAcceleratedBody( partialWrtMoonVelocity.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtPositionOfAdditionalBody( "Earth", partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    thirdBodyGravitationPartial->wrtVelocityOfAdditionalBody( "Earth", partialWrtEarthVelocity.block( 0, 0, 3, 3 ) );

    Eigen::MatrixXd partialWrtSunGravitationalParameter = thirdBodyGravitationPartial->wrtParameter( gravitationalParameterParameter );
    Eigen::MatrixXd partialWrtMoonGravitationalParameter = thirdBodyGravitationPartial->wrtParameter( moonGravitationalParameterParameter );
    Eigen::MatrixXd partialWrtEarthGravitationalParameter =
            thirdBodyGravitationPartial->wrtParameter( earthGravitationalParameterParameter );
    Eigen::MatrixXd partialWrtAccelerationScaling = thirdBodyGravitationPartial->wrtParameter( accelerationScalingParameter );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtMoonPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtMoonVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10000.0, 10000.0, 10000.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Create state access/modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > moonStateSetFunction = std::bind( &Body::setState, moon, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );

    // Calculate numerical partials.
    testPartialWrtMoonPosition = calculateAccelerationWrtStatePartials(
            moonStateSetFunction, gravitationalAcceleration, moon->getState( ), positionPerturbation, 0 );
    testPartialWrtMoonVelocity = calculateAccelerationWrtStatePartials(
            moonStateSetFunction, gravitationalAcceleration, moon->getState( ), velocityPerturbation, 3 );
    testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, gravitationalAcceleration, sun->getState( ), positionPerturbation, 0 );
    testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, gravitationalAcceleration, sun->getState( ), velocityPerturbation, 3 );
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, gravitationalAcceleration, earth->getState( ), positionPerturbation, 0 );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, gravitationalAcceleration, earth->getState( ), velocityPerturbation, 3 );
    Eigen::Vector3d testPartialWrtSunGravitationalParameter =
            calculateAccelerationWrtParameterPartials( gravitationalParameterParameter, gravitationalAcceleration, 1.0E16 );
    Eigen::Vector3d testPartialWrtEarthGravitationalParameter =
            calculateAccelerationWrtParameterPartials( earthGravitationalParameterParameter, gravitationalAcceleration, 1.0E16 );
    Eigen::Vector3d testPartialWrtMoonGravitationalParameter =
            calculateAccelerationWrtParameterPartials( moonGravitationalParameterParameter, gravitationalAcceleration, 1.0E16 );
    Eigen::Vector3d testPartialWrtAccelerationScaling =
            calculateAccelerationWrtParameterPartials( accelerationScalingParameter, gravitationalAcceleration, 10.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtMoonPosition, partialWrtMoonPosition, 1.0E-7 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtMoonVelocity, partialWrtMoonVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunGravitationalParameter, partialWrtSunGravitationalParameter, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            testPartialWrtMoonGravitationalParameter, partialWrtMoonGravitationalParameter, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            testPartialWrtEarthGravitationalParameter, partialWrtEarthGravitationalParameter, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
}

void updateFlightConditionsWithPerturbedState( const std::shared_ptr< aerodynamics::FlightConditions > flightConditions,
                                               const double timeToUpdate )
{
    flightConditions->resetCurrentTime( );
    flightConditions->updateConditions( timeToUpdate );
}

BOOST_AUTO_TEST_CASE( testAerodynamicAccelerationPartials )
{
    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    using namespace tudat;
    // Create Earth object
    BodyListSettings defaultBodySettings = getDefaultBodySettings( { "Earth" } );
    defaultBodySettings.at( "Earth" )->ephemerisSettings = std::make_shared< ConstantEphemerisSettings >( Eigen::Vector6d::Zero( ) );
    SystemOfBodies bodies = createSystemOfBodies( defaultBodySettings );

    // Create vehicle objects.
    double vehicleMass = 5.0E3;
    bodies.createEmptyBody( "Vehicle" );
    bodies.at( "Vehicle" )->setConstantBodyMass( vehicleMass );

    bool areCoefficientsInAerodynamicFrame = 1;
    Eigen::Vector3d aerodynamicCoefficients = ( Eigen::Vector3d( ) << 2.5, -0.1, 0.5 ).finished( );

    std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings =
            std::make_shared< ConstantAerodynamicCoefficientSettings >(
                    2.0,
                    4.0,
                    Eigen::Vector3d::Zero( ),
                    aerodynamicCoefficients,
                    Eigen::Vector3d::Zero( ),
                    aerodynamics::getAerodynamicCoefficientFrame( areCoefficientsInAerodynamicFrame, 1 ),
                    aerodynamics::getAerodynamicCoefficientFrame( areCoefficientsInAerodynamicFrame, 1 ) );
    bodies.at( "Vehicle" )
            ->setAerodynamicCoefficientInterface(
                    createAerodynamicCoefficientInterface( aerodynamicCoefficientSettings, "Vehicle", bodies ) );

    // Set spherical elements for vehicle.
    Eigen::Vector6d vehicleSphericalEntryState;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::radiusIndex ) = spice_interface::getAverageRadius( "Earth" ) + 120.0E3;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::latitudeIndex ) = 0.0;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::longitudeIndex ) = 1.2;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::speedIndex ) = 7.7E3;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::flightPathIndex ) = -0.9 * mathematical_constants::PI / 180.0;
    vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::headingAngleIndex ) = 0.6;

    // Convert vehicle state from spherical elements to Cartesian elements.
    Eigen::Vector6d systemInitialState = tudat::ephemerides::transformStateToTargetFrame(
            convertSphericalOrbitalToCartesianState( vehicleSphericalEntryState ), 0.0, bodies.at( "Earth" )->getRotationalEphemeris( ) );

    bodies.at( "Earth" )->setStateFromEphemeris( 0.0 );
    bodies.at( "Earth" )->setCurrentRotationToLocalFrameFromEphemeris( 0.0 );

    bodies.at( "Vehicle" )->setState( systemInitialState );

    std::shared_ptr< basic_astrodynamics::AccelerationModel3d > accelerationModel =
            simulation_setup::createAerodynamicAcceleratioModel( bodies.at( "Vehicle" ), bodies.at( "Earth" ), "Vehicle", "Earth" );
    bodies.at( "Vehicle" )->getFlightConditions( )->updateConditions( 0.0 );
    accelerationModel->updateMembers( 0.0 );

    std::shared_ptr< AccelerationPartial > aerodynamicAccelerationPartial =
            createAnalyticalAccelerationPartial( accelerationModel,
                                                 std::make_pair( "Vehicle", bodies.at( "Vehicle" ) ),
                                                 std::make_pair( "Earth", bodies.at( "Earth" ) ),
                                                 bodies );

    // constant drag parameter
    std::shared_ptr< EstimatableParameter< double > > dragCoefficientParameter =
            std::make_shared< ConstantDragCoefficient >( std::dynamic_pointer_cast< aerodynamics::CustomAerodynamicCoefficientInterface >(
                                                                 bodies.at( "Vehicle" )->getAerodynamicCoefficientInterface( ) ),
                                                         "Vehicle",
                                                         bodies.at( "Vehicle" )->getFlightConditions( )->getAerodynamicAngleCalculator( ) );

    // drag/side/lift direction scaling parameters
    auto aeroAccelerationModel = std::dynamic_pointer_cast< aerodynamics::AerodynamicAcceleration >( accelerationModel );
    std::shared_ptr< EstimatableParameter< double > > dragDirectionScaling =
            std::make_shared< AerodynamicScalingFactor >( aeroAccelerationModel, drag_component_scaling_factor, "Vehicle" );
    std::shared_ptr< EstimatableParameter< double > > sideDirectionScaling =
            std::make_shared< AerodynamicScalingFactor >( aeroAccelerationModel, side_component_scaling_factor, "Vehicle" );
    std::shared_ptr< EstimatableParameter< double > > liftDirectionScaling =
            std::make_shared< AerodynamicScalingFactor >( aeroAccelerationModel, lift_component_scaling_factor, "Vehicle" );

    // other scaling parameters
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( accelerationModel, "Vehicle", "Earth" );
    std::shared_ptr< EstimatableParameter< double > > areaToMassScalingFactor = std::make_shared< AreaToMassScalingFactor >(
            std::vector< std::shared_ptr< basic_astrodynamics::AccelerationModel3d > >( { accelerationModel } ), "Vehicle" );

    // Calculate analytical partials.
    aerodynamicAccelerationPartial->update( 0.0 );
    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    aerodynamicAccelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    aerodynamicAccelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    aerodynamicAccelerationPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    aerodynamicAccelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );

    Eigen::Vector3d partialWrtDragCoefficient = aerodynamicAccelerationPartial->wrtParameter( dragCoefficientParameter );
    Eigen::Vector3d partialWrtDragDirection = aerodynamicAccelerationPartial->wrtParameter( dragDirectionScaling );
    Eigen::Vector3d partialWrtSideDirection = aerodynamicAccelerationPartial->wrtParameter( sideDirectionScaling );
    Eigen::Vector3d partialWrtLiftDirection = aerodynamicAccelerationPartial->wrtParameter( liftDirectionScaling );

    Eigen::Vector3d partialWrtAccelerationScaling = aerodynamicAccelerationPartial->wrtParameter( accelerationScalingParameter );
    Eigen::Vector3d partialWrtAreaToMassScaling = aerodynamicAccelerationPartial->wrtParameter( areaToMassScalingFactor );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );

    std::function< void( ) > environmentUpdateFunction =
            std::bind( &updateFlightConditionsWithPerturbedState, bodies.at( "Vehicle" )->getFlightConditions( ), 0.0 );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 1.0, 1.0, 1.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0E-3, 1.0E-3, 1.0E-3;

    // Create state access/modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction =
            std::bind( &Body::setState, bodies.at( "Vehicle" ), std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction =
            std::bind( &Body::setState, bodies.at( "Earth" ), std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, bodies.at( "Vehicle" ) );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, bodies.at( "Earth" ) );

    // Calculate numerical partials.
    testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                                           accelerationModel,
                                                                           bodies.at( "Vehicle" )->getState( ),
                                                                           positionPerturbation,
                                                                           0,
                                                                           environmentUpdateFunction );
    testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                                           accelerationModel,
                                                                           bodies.at( "Vehicle" )->getState( ),
                                                                           velocityPerturbation,
                                                                           3,
                                                                           environmentUpdateFunction );
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials( earthStateSetFunction,
                                                                         accelerationModel,
                                                                         bodies.at( "Earth" )->getState( ),
                                                                         positionPerturbation,
                                                                         0,
                                                                         environmentUpdateFunction );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials( earthStateSetFunction,
                                                                         accelerationModel,
                                                                         bodies.at( "Earth" )->getState( ),
                                                                         velocityPerturbation,
                                                                         3,
                                                                         environmentUpdateFunction );

    Eigen::Vector3d testPartialWrtDragCoefficient =
            calculateAccelerationWrtParameterPartials( dragCoefficientParameter, accelerationModel, 1.0E-4, environmentUpdateFunction );
    Eigen::Vector3d testPartialWrtDragDirectionScaling =
            calculateAccelerationWrtParameterPartials( dragDirectionScaling, accelerationModel, 1.0E-4, environmentUpdateFunction );
    Eigen::Vector3d testPartialWrtSideDirectionScaling =
            calculateAccelerationWrtParameterPartials( sideDirectionScaling, accelerationModel, 1.0E-4, environmentUpdateFunction );
    Eigen::Vector3d testPartialWrtLiftDirectionScaling =
            calculateAccelerationWrtParameterPartials( liftDirectionScaling, accelerationModel, 1.0E-4, environmentUpdateFunction );
    Eigen::Vector3d testPartialWrtAccelerationScaling =
            calculateAccelerationWrtParameterPartials( accelerationScalingParameter, accelerationModel, 10.0 );
    Eigen::Vector3d testPartialWrtAreaToMassScaling =
            calculateAccelerationWrtParameterPartials( areaToMassScalingFactor, accelerationModel, 10.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-6 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0E-6 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtDragCoefficient, partialWrtDragCoefficient, 1.0E-10 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtDragDirectionScaling, partialWrtDragDirection, 1.0E-10 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSideDirectionScaling, partialWrtSideDirection, 1.0E-10 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtLiftDirectionScaling, partialWrtLiftDirection, 1.0E-10 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAreaToMassScaling, testPartialWrtAreaToMassScaling, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            partialWrtAreaToMassScaling, partialWrtAccelerationScaling, std::numeric_limits< double >::epsilon( ) );

    ///////////////         arcwise versions          ///////////////
    /// parameters should not be construced in testing of single versions, has funny interaction with the update functions, resulting
    /// in a nan current time...
    std::vector< double > arcTimes = { 0.0, 10.0, 25.0 };
    Eigen::VectorXd arcwiseParameterPerturbation = Eigen::VectorXd::Constant( 3, 1.0E-4 );

    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > arcwiseDragCoefficientParameter =
            std::make_shared< ArcWiseConstantDragCoefficient >(
                    std::dynamic_pointer_cast< aerodynamics::CustomAerodynamicCoefficientInterface >(
                            bodies.at( "Vehicle" )->getAerodynamicCoefficientInterface( ) ),
                    arcTimes,
                    "Vehicle" );

    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > arcwiseDragDirectionScaling =
            std::make_shared< ArcWiseAerodynamicScalingFactor >(
                    aeroAccelerationModel, arc_wise_drag_component_scaling_factor, arcTimes, "Vehicle" );

    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > arcwiseSideDirectionScaling =
            std::make_shared< ArcWiseAerodynamicScalingFactor >(
                    aeroAccelerationModel, arc_wise_side_component_scaling_factor, arcTimes, "Vehicle" );

    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > arcwiseLiftDirectionScaling =
            std::make_shared< ArcWiseAerodynamicScalingFactor >(
                    aeroAccelerationModel, arc_wise_lift_component_scaling_factor, arcTimes, "Vehicle" );

    // Get arc-wise coefficient partials
    int currentTime;

    Eigen::MatrixXd partialWrtArcWiseDragCoefficient;
    Eigen::MatrixXd partialWrtArcWiseDragDirection;
    Eigen::MatrixXd partialWrtArcWiseSideDirection;
    Eigen::MatrixXd partialWrtArcWiseLiftDirection;

    Eigen::MatrixXd testPartialWrtArcWiseDragCoefficient;
    Eigen::MatrixXd testPartialWrtArcWiseDragDirectionScaling;
    Eigen::MatrixXd testPartialWrtArcWiseSideDirectionScaling;
    Eigen::MatrixXd testPartialWrtArcWiseLiftDirectionScaling;

    Eigen::Vector6d systemStateUpdate = { 1000, -1000, 100, 100, -100, 10 };

    for( unsigned int i = 0; i < arcTimes.size( ); i++ )
    {
        currentTime = arcTimes.at( i );

        // test that environment dependencies work
        if( i == 1 )
        {
            bodies.at( "Vehicle" )->setState( systemInitialState + systemStateUpdate );
        }
        if( i == 2 )
        {
            bodies.at( "Vehicle" )->setConstantBodyMass( 4.0E3 );
        }

        aerodynamicAccelerationPartial->update( currentTime );

        // arcwise drag coefficient
        partialWrtArcWiseDragCoefficient = aerodynamicAccelerationPartial->wrtParameter( arcwiseDragCoefficientParameter );
        testPartialWrtArcWiseDragCoefficient = calculateAccelerationWrtParameterPartials(
                arcwiseDragCoefficientParameter, accelerationModel, arcwiseParameterPerturbation, environmentUpdateFunction, currentTime );

        // ISSUE WITH ARCWISE DRAG COEFFICIENT:
        //      analytical partial seems correct, but numerical partial keeps assigning (correct) partial values to first column of partials
        //      matrix...

        // std::cout << "partialWrtArcWiseDragCoefficient : " << partialWrtArcWiseDragCoefficient << std::endl;
        // std::cout << "testPartialWrtArcWiseDragCoefficient : " << testPartialWrtArcWiseDragCoefficient << std::endl;
        // TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtArcWiseDragCoefficient, partialWrtArcWiseDragCoefficient, 1.0e-7 );

        // arcwise component scaling
        partialWrtArcWiseDragDirection = aerodynamicAccelerationPartial->wrtParameter( arcwiseDragDirectionScaling );
        partialWrtArcWiseSideDirection = aerodynamicAccelerationPartial->wrtParameter( arcwiseSideDirectionScaling );
        partialWrtArcWiseLiftDirection = aerodynamicAccelerationPartial->wrtParameter( arcwiseLiftDirectionScaling );

        testPartialWrtArcWiseDragDirectionScaling = calculateAccelerationWrtParameterPartials(
                arcwiseDragDirectionScaling, accelerationModel, arcwiseParameterPerturbation, environmentUpdateFunction, currentTime );
        testPartialWrtArcWiseSideDirectionScaling = calculateAccelerationWrtParameterPartials(
                arcwiseSideDirectionScaling, accelerationModel, arcwiseParameterPerturbation, environmentUpdateFunction, currentTime );
        testPartialWrtArcWiseLiftDirectionScaling = calculateAccelerationWrtParameterPartials(
                arcwiseLiftDirectionScaling, accelerationModel, arcwiseParameterPerturbation, environmentUpdateFunction, currentTime );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtArcWiseDragDirectionScaling, partialWrtArcWiseDragDirection, 1.0e-7 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtArcWiseSideDirectionScaling, partialWrtArcWiseSideDirection, 1.0e-7 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtArcWiseLiftDirectionScaling, partialWrtArcWiseLiftDirection, 1.0e-7 );
    }
}

// Regression test for NaN bug in AerodynamicAccelerationPartial when a wind model is present.
// Pre-fit residuals path (observation simulators reading SPICE ephemerides) does not exercise the
// partial code; variational equations propagation inside the Estimator constructor does, and was
// producing NaN entries that broke the Lagrange interpolator construction downstream
// (lagrangeInterpolator.h:131). This test isolates AerodynamicAccelerationPartial::update() and
// wrtParameter(constantDragCoefficient) under different wind magnitudes — including a magnitude
// that drives airspeed through zero (where the aerodynamic frame becomes singular).
BOOST_AUTO_TEST_CASE( testAerodynamicAccelerationPartialsWithWind )
{
    spice_interface::loadStandardSpiceKernels( );

    // Sweep wind magnitude (m/s) in the vertical frame — the radial (z) component.
    // 0 = no wind (sanity baseline)
    // 1000 / 3000 = wind larger than but not exactly matching airspeed
    // 7700 = wind magnitude tuned to ~vehicle ground speed, driving airspeed near zero
    // -1500 = wind opposing vehicle motion (large airspeed regime, like Rosetta + 700 m/s outflow)
    const std::vector< double > windSpeeds = { 0.0, 1000.0, 3000.0, 7700.0, -1500.0 };

    for( const double windZ : windSpeeds )
    {
        BOOST_TEST_MESSAGE( "Sub-case: wind_z = " << windZ << " m/s in vertical frame" );

        BodyListSettings defaultBodySettings = getDefaultBodySettings( { "Earth" } );
        defaultBodySettings.at( "Earth" )->ephemerisSettings = std::make_shared< ConstantEphemerisSettings >( Eigen::Vector6d::Zero( ) );

        // Wire a constant wind into the Earth atmosphere — radial outflow in the vertical frame,
        // matching the way the failing Rosetta cases set up their wind models.
        const Eigen::Vector3d constantWindVerticalFrame( 0.0, 0.0, windZ );
        const auto windFunction = [ constantWindVerticalFrame ]( const double, const double, const double, const double ) {
            return constantWindVerticalFrame;
        };
        defaultBodySettings.at( "Earth" )->atmosphereSettings->setWindSettings(
                std::make_shared< CustomWindModelSettings >( windFunction, reference_frames::vertical_frame ) );

        SystemOfBodies bodies = createSystemOfBodies( defaultBodySettings );

        // Create vehicle (mirrors testAerodynamicAccelerationPartials).
        const double vehicleMass = 5.0E3;
        bodies.createEmptyBody( "Vehicle" );
        bodies.at( "Vehicle" )->setConstantBodyMass( vehicleMass );

        const bool areCoefficientsInAerodynamicFrame = true;
        const Eigen::Vector3d aerodynamicCoefficients = ( Eigen::Vector3d( ) << 2.5, -0.1, 0.5 ).finished( );

        std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings =
                std::make_shared< ConstantAerodynamicCoefficientSettings >(
                        2.0,
                        4.0,
                        Eigen::Vector3d::Zero( ),
                        aerodynamicCoefficients,
                        Eigen::Vector3d::Zero( ),
                        aerodynamics::getAerodynamicCoefficientFrame( areCoefficientsInAerodynamicFrame, true ),
                        aerodynamics::getAerodynamicCoefficientFrame( areCoefficientsInAerodynamicFrame, true ) );
        bodies.at( "Vehicle" )
                ->setAerodynamicCoefficientInterface(
                        createAerodynamicCoefficientInterface( aerodynamicCoefficientSettings, "Vehicle", bodies ) );

        // Spherical → Cartesian initial state at 120 km altitude, ~7.7 km/s ground speed.
        Eigen::Vector6d vehicleSphericalEntryState;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::radiusIndex ) =
                spice_interface::getAverageRadius( "Earth" ) + 120.0E3;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::latitudeIndex ) = 0.0;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::longitudeIndex ) = 1.2;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::speedIndex ) = 7.7E3;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::flightPathIndex ) = -0.9 * mathematical_constants::PI / 180.0;
        vehicleSphericalEntryState( SphericalOrbitalStateElementIndices::headingAngleIndex ) = 0.6;

        const Eigen::Vector6d systemInitialState =
                tudat::ephemerides::transformStateToTargetFrame( convertSphericalOrbitalToCartesianState( vehicleSphericalEntryState ),
                                                                 0.0,
                                                                 bodies.at( "Earth" )->getRotationalEphemeris( ) );

        bodies.at( "Earth" )->setStateFromEphemeris( 0.0 );
        bodies.at( "Earth" )->setCurrentRotationToLocalFrameFromEphemeris( 0.0 );
        bodies.at( "Vehicle" )->setState( systemInitialState );

        std::shared_ptr< basic_astrodynamics::AccelerationModel3d > accelerationModel =
                simulation_setup::createAerodynamicAcceleratioModel( bodies.at( "Vehicle" ), bodies.at( "Earth" ), "Vehicle", "Earth" );
        bodies.at( "Vehicle" )->getFlightConditions( )->updateConditions( 0.0 );
        accelerationModel->updateMembers( 0.0 );

        std::shared_ptr< AccelerationPartial > aerodynamicAccelerationPartial =
                createAnalyticalAccelerationPartial( accelerationModel,
                                                     std::make_pair( "Vehicle", bodies.at( "Vehicle" ) ),
                                                     std::make_pair( "Earth", bodies.at( "Earth" ) ),
                                                     bodies );

        std::shared_ptr< EstimatableParameter< double > > dragCoefficientParameter = std::make_shared< ConstantDragCoefficient >(
                std::dynamic_pointer_cast< aerodynamics::CustomAerodynamicCoefficientInterface >(
                        bodies.at( "Vehicle" )->getAerodynamicCoefficientInterface( ) ),
                "Vehicle",
                bodies.at( "Vehicle" )->getFlightConditions( )->getAerodynamicAngleCalculator( ) );

        // === The actual bug surface: update() and parameter partials must be finite. ===
        BOOST_REQUIRE_NO_THROW( aerodynamicAccelerationPartial->update( 0.0 ) );

        Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
        aerodynamicAccelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
        aerodynamicAccelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );

        const Eigen::Vector3d partialWrtDragCoefficient = aerodynamicAccelerationPartial->wrtParameter( dragCoefficientParameter );

        // No NaN/Inf anywhere — this is what fails today.
        for( int i = 0; i < 3; ++i )
        {
            for( int j = 0; j < 3; ++j )
            {
                BOOST_CHECK_MESSAGE( std::isfinite( partialWrtVehiclePosition( i, j ) ),
                                     "partialWrtVehiclePosition(" << i << "," << j << ") = " << partialWrtVehiclePosition( i, j )
                                                                  << " (wind_z=" << windZ << ")" );
                BOOST_CHECK_MESSAGE( std::isfinite( partialWrtVehicleVelocity( i, j ) ),
                                     "partialWrtVehicleVelocity(" << i << "," << j << ") = " << partialWrtVehicleVelocity( i, j )
                                                                  << " (wind_z=" << windZ << ")" );
            }
            BOOST_CHECK_MESSAGE(
                    std::isfinite( partialWrtDragCoefficient( i ) ),
                    "partialWrtDragCoefficient(" << i << ") = " << partialWrtDragCoefficient( i ) << " (wind_z=" << windZ << ")" );
        }

        // Numerical-vs-analytical cross-check for the non-singular sub-cases. The airspeed-zero
        // sub-case (wind_z = 7700) is excluded from the tolerance check because the partial there
        // is genuinely ill-conditioned even when finite — but it must still be NaN-free.
        if( std::abs( windZ - 7700.0 ) > 1.0 )
        {
            std::function< void( ) > environmentUpdateFunction =
                    std::bind( &updateFlightConditionsWithPerturbedState, bodies.at( "Vehicle" )->getFlightConditions( ), 0.0 );
            Eigen::Vector3d positionPerturbation;
            positionPerturbation << 1.0, 1.0, 1.0;
            Eigen::Vector3d velocityPerturbation;
            velocityPerturbation << 1.0E-3, 1.0E-3, 1.0E-3;

            std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction =
                    std::bind( &Body::setState, bodies.at( "Vehicle" ), std::placeholders::_1 );

            const Eigen::Matrix3d testPartialWrtVehiclePosition =
                    calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                           accelerationModel,
                                                           bodies.at( "Vehicle" )->getState( ),
                                                           positionPerturbation,
                                                           0,
                                                           environmentUpdateFunction );
            const Eigen::Matrix3d testPartialWrtVehicleVelocity =
                    calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                           accelerationModel,
                                                           bodies.at( "Vehicle" )->getState( ),
                                                           velocityPerturbation,
                                                           3,
                                                           environmentUpdateFunction );
            const Eigen::Vector3d testPartialWrtDragCoefficient = calculateAccelerationWrtParameterPartials(
                    dragCoefficientParameter, accelerationModel, 1.0E-4, environmentUpdateFunction );

            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-5 );
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0E-5 );
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtDragCoefficient, partialWrtDragCoefficient, 1.0E-8 );
        }
    }
}

BOOST_AUTO_TEST_CASE( testRelativisticAccelerationPartial )
{
    // Create earth and vehicle bodies.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > vehicle = std::make_shared< Body >( );

    // Create links to set and get state functions of bodies.
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );

    // Load spice kernel.
    spice_interface::loadStandardSpiceKernels( );

    // Set vehicle and earth state.
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );
    Eigen::Vector6d vehicleKeplerElements;
    vehicleKeplerElements << 6378.0E3 + 249E3, 0.0004318, convertDegreesToRadians( 96.5975 ), convertDegreesToRadians( 217.6968 ),
            convertDegreesToRadians( 268.2663 ), convertDegreesToRadians( 142.3958 );
    vehicle->setState( earth->getState( ) +
                       convertKeplerianToCartesianElements( vehicleKeplerElements, getBodyGravitationalParameter( "Earth" ) ) );

    SystemOfBodies bodies;
    bodies.addBody( vehicle, "Vehicle" );
    ;
    bodies.addBody( earth, "Earth" );

    // Create gravity field.
    std::shared_ptr< GravityFieldSettings > gravityFieldSettings = centralGravityFromSpiceSettings( );
    std::shared_ptr< gravitation::GravityFieldModel > earthGravityField = createGravityFieldModel( gravityFieldSettings, "Earth", bodies );
    earth->setGravityFieldModel( earthGravityField );

    // Create acceleration model.
    std::shared_ptr< PPNParameterSet > ppnParameterSet = bodies.getSpaceTimeProperties( )->getPpnParameterSet( );
    std::function< double( ) > ppnParameterGammaFunction = std::bind( &PPNParameterSet::getParameterGamma, ppnParameterSet );
    std::function< double( ) > ppnParameterBetaFunction = std::bind( &PPNParameterSet::getParameterBeta, ppnParameterSet );
    std::shared_ptr< RelativisticAccelerationCorrection > accelerationModel = std::make_shared< RelativisticAccelerationCorrection >(
            std::bind( &Body::getState, vehicle ),
            std::bind( &Body::getState, earth ),
            std::bind( &GravityFieldModel::getGravitationalParameter, earthGravityField ),
            ppnParameterGammaFunction,
            ppnParameterBetaFunction );

    // Create acceleration partial object.
    std::shared_ptr< RelativisticAccelerationPartial > accelerationPartial =
            std::make_shared< RelativisticAccelerationPartial >( accelerationModel, "Vehicle", "Earth" );

    // Create parameter objects.
    std::shared_ptr< EstimatableParameter< double > > gravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( earthGravityField, "Earth" );
    std::shared_ptr< EstimatableParameter< double > > ppnParameterGamma = std::make_shared< PPNParameterGamma >( ppnParameterSet );
    std::shared_ptr< EstimatableParameter< double > > ppnParameterBeta = std::make_shared< PPNParameterBeta >( ppnParameterSet );

    // Calculate analytical partials.
    accelerationModel->updateMembers( );
    accelerationPartial->update( );

    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );

    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ) );

    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );

    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ) );

    Eigen::Vector3d partialWrtEarthGravitationalParameter = accelerationPartial->wrtParameter( gravitationalParameterParameter );

    Eigen::Vector3d partialWrtGamma = accelerationPartial->wrtParameter( ppnParameterGamma );
    Eigen::Vector3d partialWrtBeta = accelerationPartial->wrtParameter( ppnParameterBeta );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10.0, 10.0, 10.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Calculate numerical partials.
    Eigen::Matrix3d testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), positionPerturbation, 0 );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3 );
    Eigen::Matrix3d testPartialWrtEarthPosition =
            calculateAccelerationWrtStatePartials( earthStateSetFunction, accelerationModel, earth->getState( ), positionPerturbation, 0 );
    Eigen::Matrix3d testPartialWrtEarthVelocity =
            calculateAccelerationWrtStatePartials( earthStateSetFunction, accelerationModel, earth->getState( ), velocityPerturbation, 3 );
    Eigen::Vector3d testPartialWrtEarthGravitationalParameter =
            calculateAccelerationWrtParameterPartials( gravitationalParameterParameter, accelerationModel, 1.0E10 );
    Eigen::Vector3d testPartialWrtPpnParameterGamma =
            calculateAccelerationWrtParameterPartials( ppnParameterGamma, accelerationModel, 100.0 );
    Eigen::Vector3d testPartialWrtPpnParameterBeta =
            calculateAccelerationWrtParameterPartials( ppnParameterBeta, accelerationModel, 100.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0e-7 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0e-7 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0e-7 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0e-7 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthGravitationalParameter, partialWrtEarthGravitationalParameter, 1.0e-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtPpnParameterGamma, partialWrtGamma, 1.0e-8 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtPpnParameterBeta, partialWrtBeta, 1.0e-8 );
}

//! Test partials of the relativistic acceleration correction with the Lense-Thirring (constant angular momentum of the central body)
//! and de Sitter (Sun as primary body) terms, with and without the Schwarzschild term, by comparing with numerical partials
BOOST_AUTO_TEST_CASE( testRelativisticAccelerationPartialLenseThirringDeSitter )
{
    spice_interface::loadStandardSpiceKernels( );
    for( bool calculateSchwarzschildCorrection : { false, true } )
    {
        // Create Sun, Earth and vehicle bodies, with the vehicle in low Earth orbit
        std::shared_ptr< Body > sun = std::make_shared< Body >( );
        std::shared_ptr< Body > earth = std::make_shared< Body >( );
        std::shared_ptr< Body > vehicle = std::make_shared< Body >( );
        sun->setState( getBodyCartesianStateAtEpoch( "Sun", "SSB", "J2000", "NONE", 1.0E6 ) );
        earth->setState( getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );
        Eigen::Vector6d vehicleKeplerElements;
        vehicleKeplerElements << 6378.0E3 + 249E3, 0.0004318, convertDegreesToRadians( 96.5975 ), convertDegreesToRadians( 217.6968 ),
                convertDegreesToRadians( 268.2663 ), convertDegreesToRadians( 142.3958 );
        vehicle->setState( earth->getState( ) +
                           convertKeplerianToCartesianElements( vehicleKeplerElements, getBodyGravitationalParameter( "Earth" ) ) );

        SystemOfBodies bodies;
        bodies.addBody( vehicle, "Vehicle" );
        bodies.addBody( earth, "Earth" );
        bodies.addBody( sun, "Sun" );
        std::shared_ptr< gravitation::GravityFieldModel > earthGravityField =
                createGravityFieldModel( centralGravityFromSpiceSettings( ), "Earth", bodies );
        earth->setGravityFieldModel( earthGravityField );
        std::shared_ptr< gravitation::GravityFieldModel > sunGravityField =
                createGravityFieldModel( centralGravityFromSpiceSettings( ), "Sun", bodies );
        sun->setGravityFieldModel( sunGravityField );

        // Create acceleration model, with a constant angular momentum (per unit mass) of the Earth
        std::shared_ptr< PPNParameterSet > ppnParameterSet = bodies.getSpaceTimeProperties( )->getPpnParameterSet( );
        const Eigen::Vector3d earthAngularMomentum( 1.0E7, -2.0E7, 9.8E8 );
        std::shared_ptr< RelativisticAccelerationCorrection > accelerationModel = std::make_shared< RelativisticAccelerationCorrection >(
                std::bind( &Body::getState, vehicle ),
                std::bind( &Body::getState, earth ),
                std::bind( &Body::getState, sun ),
                std::bind( &GravityFieldModel::getGravitationalParameter, earthGravityField ),
                std::bind( &GravityFieldModel::getGravitationalParameter, sunGravityField ),
                "Sun",
                [ = ]( ) { return earthAngularMomentum; },
                std::bind( &PPNParameterSet::getParameterGamma, ppnParameterSet ),
                std::bind( &PPNParameterSet::getParameterBeta, ppnParameterSet ),
                calculateSchwarzschildCorrection );
        std::shared_ptr< RelativisticAccelerationPartial > accelerationPartial =
                std::make_shared< RelativisticAccelerationPartial >( accelerationModel, "Vehicle", "Earth" );
        BOOST_CHECK( accelerationPartial->isAccelerationPartialWrtAdditionalBodyNonnullptr( "Sun" ) );

        std::shared_ptr< EstimatableParameter< double > > earthGravitationalParameter =
                std::make_shared< GravitationalParameter >( earthGravityField, "Earth" );
        std::shared_ptr< EstimatableParameter< double > > sunGravitationalParameter =
                std::make_shared< GravitationalParameter >( sunGravityField, "Sun" );
        std::shared_ptr< EstimatableParameter< double > > ppnParameterGamma = std::make_shared< PPNParameterGamma >( ppnParameterSet );
        std::shared_ptr< EstimatableParameter< double > > ppnParameterBeta = std::make_shared< PPNParameterBeta >( ppnParameterSet );

        // Calculate analytical partials
        accelerationModel->updateMembers( );
        accelerationPartial->update( );
        std::map< std::string, Eigen::MatrixXd > analyticalPartials;
        for( std::string name :
             { "vehicle position", "vehicle velocity", "Earth position", "Earth velocity", "Sun position", "Sun velocity" } )
        {
            analyticalPartials[ name ] = Eigen::Matrix3d::Zero( );
        }
        accelerationPartial->wrtPositionOfAcceleratedBody( analyticalPartials[ "vehicle position" ].block( 0, 0, 3, 3 ) );
        accelerationPartial->wrtVelocityOfAcceleratedBody( analyticalPartials[ "vehicle velocity" ].block( 0, 0, 3, 3 ) );
        accelerationPartial->wrtPositionOfAcceleratingBody( analyticalPartials[ "Earth position" ].block( 0, 0, 3, 3 ) );
        accelerationPartial->wrtVelocityOfAcceleratingBody( analyticalPartials[ "Earth velocity" ].block( 0, 0, 3, 3 ) );
        accelerationPartial->wrtPositionOfAdditionalBody( "Sun", analyticalPartials[ "Sun position" ].block( 0, 0, 3, 3 ) );
        accelerationPartial->wrtVelocityOfAdditionalBody( "Sun", analyticalPartials[ "Sun velocity" ].block( 0, 0, 3, 3 ), true, 0, 0 );
        Eigen::Vector3d partialWrtEarthGravitationalParameter = accelerationPartial->wrtParameter( earthGravitationalParameter );
        Eigen::Vector3d partialWrtSunGravitationalParameter = accelerationPartial->wrtParameter( sunGravitationalParameter );
        Eigen::Vector3d partialWrtGamma = accelerationPartial->wrtParameter( ppnParameterGamma );
        Eigen::Vector3d partialWrtBeta = accelerationPartial->wrtParameter( ppnParameterBeta );

        // Calculate numerical partials (larger perturbations for the Sun, on which only the small de Sitter term depends)
        std::map< std::string, Eigen::MatrixXd > numericalPartials;
        numericalPartials[ "vehicle position" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, vehicle, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       vehicle->getState( ),
                                                       Eigen::Vector3d::Constant( 10.0 ),
                                                       0 );
        numericalPartials[ "vehicle velocity" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, vehicle, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       vehicle->getState( ),
                                                       Eigen::Vector3d::Constant( 1.0 ),
                                                       3 );
        numericalPartials[ "Earth position" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, earth, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       earth->getState( ),
                                                       Eigen::Vector3d::Constant( 10.0 ),
                                                       0 );
        numericalPartials[ "Earth velocity" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, earth, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       earth->getState( ),
                                                       Eigen::Vector3d::Constant( 1.0 ),
                                                       3 );
        numericalPartials[ "Sun position" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, sun, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       sun->getState( ),
                                                       Eigen::Vector3d::Constant( 1.0E4 ),
                                                       0 );
        numericalPartials[ "Sun velocity" ] =
                calculateAccelerationWrtStatePartials( std::bind( &Body::setState, sun, std::placeholders::_1 ),
                                                       accelerationModel,
                                                       sun->getState( ),
                                                       Eigen::Vector3d::Constant( 10.0 ),
                                                       3 );
        Eigen::Vector3d testPartialWrtEarthGravitationalParameter =
                calculateAccelerationWrtParameterPartials( earthGravitationalParameter, accelerationModel, 1.0E10 );
        Eigen::Vector3d testPartialWrtSunGravitationalParameter =
                calculateAccelerationWrtParameterPartials( sunGravitationalParameter, accelerationModel, 1.0E15 );
        Eigen::Vector3d testPartialWrtGamma = calculateAccelerationWrtParameterPartials( ppnParameterGamma, accelerationModel, 100.0 );
        Eigen::Vector3d testPartialWrtBeta = calculateAccelerationWrtParameterPartials( ppnParameterBeta, accelerationModel, 100.0 );

        // Compare numerical and analytical results
        for( auto it : analyticalPartials )
        {
            BOOST_CHECK_GT( it.second.norm( ), 0.0 );
            BOOST_CHECK_SMALL( ( it.second - numericalPartials.at( it.first ) ).norm( ) / it.second.norm( ),
                               it.first.substr( 0, 3 ) == "Sun" ? 1.0E-6 : 1.0E-7 );
        }
        BOOST_CHECK_SMALL( ( partialWrtEarthGravitationalParameter - testPartialWrtEarthGravitationalParameter ).norm( ) /
                                   partialWrtEarthGravitationalParameter.norm( ),
                           1.0E-8 );
        BOOST_CHECK_SMALL( ( partialWrtSunGravitationalParameter - testPartialWrtSunGravitationalParameter ).norm( ) /
                                   partialWrtSunGravitationalParameter.norm( ),
                           1.0E-8 );
        BOOST_CHECK_SMALL( ( partialWrtGamma - testPartialWrtGamma ).norm( ) / partialWrtGamma.norm( ), 1.0E-8 );
        if( calculateSchwarzschildCorrection )
        {
            BOOST_CHECK_SMALL( ( partialWrtBeta - testPartialWrtBeta ).norm( ) / partialWrtBeta.norm( ), 1.0E-8 );
        }
        else
        {
            BOOST_CHECK_EQUAL( partialWrtBeta.norm( ), 0.0 );
            BOOST_CHECK_EQUAL( testPartialWrtBeta.norm( ), 0.0 );
        }
    }
}

BOOST_AUTO_TEST_CASE( testEmpiricalAccelerationPartial )
{
    // Create earth and vehicle bodies.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > vehicle = std::make_shared< Body >( );

    // Create links to set and get state functions of bodies.
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );

    // Load spice kernel.
    spice_interface::loadStandardSpiceKernels( );

    // Set vehicle and earth state.
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );
    Eigen::Vector6d vehicleKeplerElements;
    vehicleKeplerElements << 6378.0E3 + 249E3, 0.0004318, convertDegreesToRadians( 96.5975 ), convertDegreesToRadians( 217.6968 ),
            convertDegreesToRadians( 268.2663 ), convertDegreesToRadians( 142.3958 );
    vehicle->setState( earth->getState( ) +
                       convertKeplerianToCartesianElements( vehicleKeplerElements, getBodyGravitationalParameter( "Earth" ) ) );

    SystemOfBodies bodies;
    bodies.addBody( vehicle, "Vehicle" );
    ;
    bodies.addBody( earth, "Earth" );

    // Create gravity field.
    std::shared_ptr< GravityFieldSettings > gravityFieldSettings = centralGravityFromSpiceSettings( );
    std::shared_ptr< gravitation::GravityFieldModel > earthGravityField = createGravityFieldModel( gravityFieldSettings, "Earth", bodies );
    earth->setGravityFieldModel( earthGravityField );

    // Create rotation model
    std::shared_ptr< ephemerides::SimpleRotationalEphemeris > simpleRotationalEphemeris =
            std::make_shared< ephemerides::SimpleRotationalEphemeris >(
                    spice_interface::computeRotationQuaternionBetweenFrames( "ECLIPJ2000", "IAU_Earth", 0.0 ),
                    2.0 * mathematical_constants::PI / 86400.0,
                    1.0E7,
                    "ECLIPJ2000",
                    "IAU_Earth" );
    earth->setRotationalEphemeris( simpleRotationalEphemeris );
    earth->setCurrentRotationalStateToLocalFrameFromEphemeris( 0.0 );

    // Define empirical acceleration
    Eigen::Vector3d constantAcceleration = 0.0 * Eigen::Vector3d( 0.038, -0.7528, 0.00752 );
    Eigen::Vector3d sineAcceleration = Eigen::Vector3d( 0.984, 0.0427, -0.0764238 );
    Eigen::Vector3d cosineAcceleration = Eigen::Vector3d( -0.0024785, 1.839, -0.73288 );

    // Create acceleration model.
    std::shared_ptr< EmpiricalAcceleration > accelerationModel =
            std::make_shared< EmpiricalAcceleration >( constantAcceleration,
                                                       sineAcceleration,
                                                       cosineAcceleration,
                                                       std::bind( &Body::getState, vehicle ),
                                                       std::bind( &GravityFieldModel::getGravitationalParameter, earthGravityField ),
                                                       std::bind( &Body::getState, earth ) );

    // Create acceleration partial object.
    std::shared_ptr< EmpiricalAccelerationPartial > accelerationPartial =
            std::make_shared< EmpiricalAccelerationPartial >( accelerationModel, "Vehicle", "Earth" );

    // Define list of empirical accelerations w.r.t. which partials are to be computed
    std::vector< basic_astrodynamics::EmpiricalAccelerationFunctionalShapes > allEmpiricalShapesVector;
    allEmpiricalShapesVector.push_back( basic_astrodynamics::constant_empirical );
    allEmpiricalShapesVector.push_back( basic_astrodynamics::cosine_empirical );

    std::map< basic_astrodynamics::EmpiricalAccelerationComponents,
              std::vector< basic_astrodynamics::EmpiricalAccelerationFunctionalShapes > >
            empiricalComponentsToEstimate;
    empiricalComponentsToEstimate[ basic_astrodynamics::radial_empirical_acceleration_component ] = allEmpiricalShapesVector;
    empiricalComponentsToEstimate[ basic_astrodynamics::along_track_empirical_acceleration_component ] = allEmpiricalShapesVector;

    allEmpiricalShapesVector.push_back( basic_astrodynamics::sine_empirical );
    empiricalComponentsToEstimate[ basic_astrodynamics::across_track_empirical_acceleration_component ] = allEmpiricalShapesVector;

    // Create time-independent empirical acceleration object.
    std::shared_ptr< EmpiricalAccelerationCoefficientsParameter > empiricalAccelerationParameter =
            std::make_shared< EmpiricalAccelerationCoefficientsParameter >(
                    std::vector< std::shared_ptr< EmpiricalAcceleration > >( { accelerationModel } ),
                    "Vehicle",
                    "Earth",
                    empiricalComponentsToEstimate );

    {
        // Calculate analytical partials.
        accelerationModel->updateMembers( );
        accelerationPartial->update( );
        Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtEmpiricalCoefficients;
        accelerationPartial->wrtEmpiricalAccelerationCoefficient( empiricalAccelerationParameter, partialWrtEmpiricalCoefficients );

        // Declare perturbations in position for numerical partial
        Eigen::Vector3d positionPerturbation;
        positionPerturbation << 1.0, 1.0, 1.0;
        Eigen::Vector3d velocityPerturbation;
        velocityPerturbation << 1.0E-3, 1.0E-3, 1.0E-3;
        int parameterSize = empiricalAccelerationParameter->getParameterSize( );
        Eigen::VectorXd parameterPerturbation = Eigen::VectorXd::Constant( parameterSize, 1.0E-5 );

        // Calculate numerical partials.
        Eigen::MatrixXd testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
                vehicleStateSetFunction, accelerationModel, vehicle->getState( ), 10.0 * positionPerturbation, 0 );
        Eigen::MatrixXd testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
                vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3 );
        Eigen::MatrixXd testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
                earthStateSetFunction, accelerationModel, earth->getState( ), positionPerturbation, 0 );
        Eigen::MatrixXd testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
                earthStateSetFunction, accelerationModel, earth->getState( ), velocityPerturbation, 3 );
        Eigen::MatrixXd testPartialWrtEmpiricalCoefficients =
                calculateAccelerationWrtParameterPartials( empiricalAccelerationParameter, accelerationModel, parameterPerturbation );

        // Compare numerical and analytical results.
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0e-3 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0e-3 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0e-3 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0e-3 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEmpiricalCoefficients, partialWrtEmpiricalCoefficients, 1.0e-3 );
    }

    // Define arc split times of arc-wise empirical accelerations
    std::vector< double > arcStartTimes;
    arcStartTimes.push_back( 0.0 );
    arcStartTimes.push_back( 1.0E4 );
    arcStartTimes.push_back( 2.0E4 );
    arcStartTimes.push_back( 3.0E4 );
    arcStartTimes.push_back( 7.0E4 );
    std::shared_ptr< ArcWiseEmpiricalAccelerationCoefficientsParameter > arcWiseEmpiricalAccelerationParameter =
            std::make_shared< ArcWiseEmpiricalAccelerationCoefficientsParameter >(
                    std::vector< std::shared_ptr< EmpiricalAcceleration > >( { accelerationModel } ),
                    "Vehicle",
                    "Earth",
                    empiricalComponentsToEstimate,
                    arcStartTimes );

    // Define list of times at which to test empirical acceleration
    std::vector< double > evaluationTimes;

    evaluationTimes.push_back( 1.0 );
    evaluationTimes.push_back( 0.5E4 );
    evaluationTimes.push_back( 1.0E4 - 1.0 );
    evaluationTimes.push_back( 1.0E4 + 1.0 );
    evaluationTimes.push_back( 1.2E4 );
    evaluationTimes.push_back( 3.5E4 );
    evaluationTimes.push_back( 1.0E5 );

    Eigen::VectorXd accelerationPerturbationVector = Eigen::VectorXd::Zero( arcWiseEmpiricalAccelerationParameter->getParameterSize( ) );
    for( int i = 0; i < arcWiseEmpiricalAccelerationParameter->getParameterSize( ); i++ )
    {
        accelerationPerturbationVector( i ) = 1.0E-6;
    }

    // Iterate over all test times.
    for( unsigned int i = 0; i < evaluationTimes.size( ); i++ )
    {
        // Update models to current time
        accelerationModel->resetCurrentTime( );
        accelerationModel->updateMembers( evaluationTimes.at( i ) );
        accelerationPartial->update( evaluationTimes.at( i ) );

        // Compute analytical partials
        Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
        accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ) );
        Eigen::MatrixXd partialWrtEmpiricalCoefficients = accelerationPartial->wrtParameter( arcWiseEmpiricalAccelerationParameter );

        // Set numerical partial settings
        Eigen::Vector3d positionPerturbation;
        positionPerturbation << 1.0, 1.0, 1.0;
        Eigen::Vector3d velocityPerturbation;
        velocityPerturbation << 1.0E-3, 1.0E-3, 1.0E-3;
        int parameterSize = empiricalAccelerationParameter->getParameterSize( );
        Eigen::VectorXd parameterPerturbation = Eigen::VectorXd::Constant( parameterSize, 1.0E-5 );

        // Calculate numerical partials.
        Eigen::MatrixXd testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                                                               accelerationModel,
                                                                                               vehicle->getState( ),
                                                                                               positionPerturbation,
                                                                                               0,
                                                                                               emptyFunction,
                                                                                               evaluationTimes.at( i ) );
        Eigen::MatrixXd testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials( vehicleStateSetFunction,
                                                                                               accelerationModel,
                                                                                               vehicle->getState( ),
                                                                                               velocityPerturbation,
                                                                                               3,
                                                                                               emptyFunction,
                                                                                               evaluationTimes.at( i ) );
        Eigen::MatrixXd testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials( earthStateSetFunction,
                                                                                             accelerationModel,
                                                                                             earth->getState( ),
                                                                                             positionPerturbation,
                                                                                             0,
                                                                                             emptyFunction,
                                                                                             evaluationTimes.at( i ) );
        Eigen::MatrixXd testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials( earthStateSetFunction,
                                                                                             accelerationModel,
                                                                                             earth->getState( ),
                                                                                             velocityPerturbation,
                                                                                             3,
                                                                                             emptyFunction,
                                                                                             evaluationTimes.at( i ) );
        Eigen::MatrixXd testPartialWrtEmpiricalCoefficients =
                calculateAccelerationWrtParameterPartials( arcWiseEmpiricalAccelerationParameter,
                                                           accelerationModel,
                                                           accelerationPerturbationVector,
                                                           emptyFunction,
                                                           evaluationTimes.at( i ) );

        // Compare numerical and analytical results.
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0e-5 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0e-6 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0e-5 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0e-6 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEmpiricalCoefficients, partialWrtEmpiricalCoefficients, 1.0e-6 );
    }
}

BOOST_AUTO_TEST_CASE( testDirectDissipationAccelerationPartial )
{
    // Create bodies
    std::shared_ptr< Body > jupiter = std::make_shared< Body >( );
    std::shared_ptr< Body > io = std::make_shared< Body >( );

    // Create links to set and get state functions of bodies.
    std::function< void( Eigen::Vector6d ) > ioStateSetFunction = std::bind( &Body::setState, io, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > jupiterStateSetFunction = std::bind( &Body::setState, jupiter, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > ioStateGetFunction = std::bind( &Body::getState, io );
    std::function< Eigen::Vector6d( ) > jupiterStateGetFunction = std::bind( &Body::getState, jupiter );

    // Load spice kernel.
    spice_interface::loadStandardSpiceKernels( );

    // Set state.
    jupiter->setState( Eigen::Vector6d::Zero( ) );
    Eigen::Vector6d ioKeplerElements = ( Eigen::Vector6d( ) << 1.0 * 421.8E6, 1.0 * 0.004, 0.001, 2.0, 3.0, 0.4 ).finished( );
    io->setState( convertKeplerianToCartesianElements(
            ioKeplerElements, getBodyGravitationalParameter( "Jupiter" ) + getBodyGravitationalParameter( "Io" ) ) );

    SystemOfBodies bodies;
    bodies.addBody( io, "Io" );
    bodies.addBody( jupiter, "Jupiter" );

    Eigen::MatrixXd cosineCoefficients = Eigen::MatrixXd::Zero( 3, 3 );
    cosineCoefficients( 0, 0 ) = 1.0;
    Eigen::MatrixXd sineCoefficients = Eigen::MatrixXd::Zero( 3, 3 );

    // Create jupiter gravity field.
    std::shared_ptr< GravityFieldSettings > jupiterGravityFieldSettings =
            std::make_shared< SphericalHarmonicsGravityFieldSettings >( getBodyGravitationalParameter( "Jupiter" ),
                                                                        getAverageRadius( "Jupiter" ),
                                                                        cosineCoefficients,
                                                                        sineCoefficients,
                                                                        "IAU_Jupiter" );
    std::shared_ptr< gravitation::GravityFieldModel > jupiterGravityField =
            createGravityFieldModel( jupiterGravityFieldSettings, "Jupiter", bodies );
    jupiter->setGravityFieldModel( jupiterGravityField );

    // Create io gravity field.
    std::shared_ptr< GravityFieldSettings > ioGravityFieldSettings = std::make_shared< SphericalHarmonicsGravityFieldSettings >(
            getBodyGravitationalParameter( "Io" ), getAverageRadius( "Io" ), cosineCoefficients, sineCoefficients, "IAU_Io" );
    std::shared_ptr< gravitation::GravityFieldModel > ioGravityField = createGravityFieldModel( ioGravityFieldSettings, "Io", bodies );
    io->setGravityFieldModel( ioGravityField );

    // Create rotation model
    std::shared_ptr< ephemerides::SimpleRotationalEphemeris > simpleRotationalEphemeris =
            std::make_shared< ephemerides::SimpleRotationalEphemeris >( Eigen::Quaterniond( Eigen::Matrix3d::Identity( ) ),
                                                                        2.0 * mathematical_constants::PI / ( 9.925 * 3600.0 ),
                                                                        0.0,
                                                                        "ECLIPJ2000",
                                                                        "IAU_Jupiter" );
    jupiter->setRotationalEphemeris( simpleRotationalEphemeris );
    jupiter->setCurrentRotationalStateToLocalFrameFromEphemeris( 0.0 );

    double loveNumber = 0.1;
    double timeLag = 100.0;
    for( unsigned int useRadialTerm = 0; useRadialTerm < 2; useRadialTerm++ )
    {
        for( unsigned int usePlanetTide = 0; usePlanetTide < 2; usePlanetTide++ )
        {
            // Create acceleration model.
            std::shared_ptr< gravitation::DirectTidalDissipationAcceleration > accelerationModel =
                    std::dynamic_pointer_cast< gravitation::DirectTidalDissipationAcceleration >( simulation_setup::createAccelerationModel(
                            io,
                            jupiter,
                            std::make_shared< simulation_setup::DirectTidalDissipationAccelerationSettings >(
                                    loveNumber, timeLag, bool( useRadialTerm ), bool( usePlanetTide ) ),
                            "Io",
                            "Jupiter" ) );

            // Create acceleration partial object.
            std::shared_ptr< acceleration_partials::DirectTidalDissipationAccelerationPartial > accelerationPartial =
                    std::make_shared< acceleration_partials::DirectTidalDissipationAccelerationPartial >(
                            accelerationModel, "Io", "Jupiter" );

            // Create gravitational parameter object.
            std::shared_ptr< EstimatableParameter< double > > jupiterGravitationalParameterParameter =
                    std::make_shared< GravitationalParameter >( jupiterGravityField, "Jupiter" );
            std::shared_ptr< EstimatableParameter< double > > ioGravitationalParameterParameter =
                    std::make_shared< GravitationalParameter >( ioGravityField, "Io" );
            std::shared_ptr< EstimatableParameter< double > > tidalTimeLagParameter = std::make_shared< DirectTidalTimeLag >(
                    std::vector< std::shared_ptr< gravitation::DirectTidalDissipationAcceleration > >{ accelerationModel },
                    usePlanetTide ? "Jupiter" : "Io" );

            {
                // Calculate analytical partials.
                accelerationModel->updateMembers( );
                accelerationPartial->update( );
                Eigen::MatrixXd partialWrtJupiterPosition = Eigen::Matrix3d::Zero( );
                accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtJupiterPosition.block( 0, 0, 3, 3 ) );
                Eigen::MatrixXd partialWrtJupiterVelocity = Eigen::Matrix3d::Zero( );
                accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtJupiterVelocity.block( 0, 0, 3, 3 ) );
                Eigen::MatrixXd partialWrtIoPosition = Eigen::Matrix3d::Zero( );
                accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtIoPosition.block( 0, 0, 3, 3 ) );
                Eigen::MatrixXd partialWrtIoVelocity = Eigen::Matrix3d::Zero( );
                accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtIoVelocity.block( 0, 0, 3, 3 ) );
                Eigen::MatrixXd partialWrtJupiterGravitationalParameter =
                        accelerationPartial->wrtParameter( jupiterGravitationalParameterParameter );
                Eigen::MatrixXd partialWrtIoGravitationalParameter = accelerationPartial->wrtParameter( ioGravitationalParameterParameter );
                Eigen::MatrixXd partialWrtTidalTimeLag = accelerationPartial->wrtParameter( tidalTimeLagParameter );

                // Declare perturbations in position for numerical partial
                Eigen::Vector3d positionPerturbation;
                positionPerturbation << 10.0, 10.0, 10.0;
                Eigen::Vector3d velocityPerturbation;
                velocityPerturbation << 1.0E-1, 1.0E-1, 1.0E-1;
                double jupiterGravityFieldPerturbation = 1.0E8;
                double ioGravityFieldPerturbation = 1.0E8;
                double timelagPerturbation = 1.0;
                ;

                // Calculate numerical partials.
                Eigen::MatrixXd testPartialWrtIoPosition = calculateAccelerationWrtStatePartials(
                        ioStateSetFunction, accelerationModel, io->getState( ), positionPerturbation, 0 );
                Eigen::MatrixXd testPartialWrtIoVelocity = calculateAccelerationWrtStatePartials(
                        ioStateSetFunction, accelerationModel, io->getState( ), velocityPerturbation, 3 );
                Eigen::MatrixXd testPartialWrtJupiterPosition = calculateAccelerationWrtStatePartials(
                        jupiterStateSetFunction, accelerationModel, jupiter->getState( ), positionPerturbation, 0 );
                Eigen::MatrixXd testPartialWrtJupiterVelocity = calculateAccelerationWrtStatePartials(
                        jupiterStateSetFunction, accelerationModel, jupiter->getState( ), velocityPerturbation, 3 );
                Eigen::MatrixXd testPartialWrtJupiterGravitationalParameter = calculateAccelerationWrtParameterPartials(
                        jupiterGravitationalParameterParameter, accelerationModel, jupiterGravityFieldPerturbation );
                Eigen::MatrixXd testPartialWrtIoGravitationalParameter = calculateAccelerationWrtParameterPartials(
                        ioGravitationalParameterParameter, accelerationModel, ioGravityFieldPerturbation );
                Eigen::MatrixXd testPartialWrtTidalTimeLag =
                        calculateAccelerationWrtParameterPartials( tidalTimeLagParameter, accelerationModel, timelagPerturbation );

                // Compare numerical and analytical results.
                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtJupiterPosition, partialWrtJupiterPosition, 1.0e-5 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtJupiterVelocity, partialWrtJupiterVelocity, 1.0e-5 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtIoPosition, partialWrtIoPosition, 1.0e-5 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtIoVelocity, partialWrtIoVelocity, 1.0e-5 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
                        testPartialWrtJupiterGravitationalParameter, partialWrtJupiterGravitationalParameter, 1.0e-6 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtIoGravitationalParameter, partialWrtIoGravitationalParameter, 1.0e-6 );

                TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtTidalTimeLag, partialWrtTidalTimeLag, 1.0e-6 );
            }
        }
    }
}

BOOST_AUTO_TEST_CASE( testPanelledSurfaceRadiationPressureAccelerationPartials )
{
    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > vehicle = std::make_shared< Body >( );
    vehicle->setConstantBodyMass( 400.0 );
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( vehicle, "Vehicle" );
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    earth->setShapeModel( createBodyShapeModel( getDefaultBodyShapeSettings( "Earth", TUDAT_NAN, TUDAT_NAN ), "Earth" ) );
    // Set current state of sun and earth.
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "SSB", "J2000", "NONE", 1.0E6 ) );
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );

    const auto tle = std::make_shared< Tle >(
            "1 08820U 76039  A 77047.52561960  .00000002 +00000-0 +00000-0 0  9994\n"
            "2 08820 109.8332 127.3884 0044194 201.3006 158.6132 06.38663945018402" );
    const auto tleEphemeris = std::make_shared< TleEphemeris >( "Earth", "J2000", tle );
    vehicle->setState( tleEphemeris->getCartesianState( tle->getEpoch( ) ) +
                       getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ) );

    std::shared_ptr< ephemerides::SimpleRotationalEphemeris > simpleRotationalEphemeris =
            std::make_shared< ephemerides::SimpleRotationalEphemeris >(
                    spice_interface::computeRotationQuaternionBetweenFrames( "J2000", "IAU_Earth", 0.0 ),
                    2.0 * mathematical_constants::PI / 86400.0,
                    0.0,
                    "J2000",
                    "IAU_Earth" );
    earth->setRotationalEphemeris( simpleRotationalEphemeris );
    earth->setCurrentRotationalStateToLocalFrameFromEphemeris( 0.0 );

    // Create links to set and get state functions of bodies.
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > sunStateGetFunction = std::bind( &Body::getState, sun );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );
    bodies.at( "Sun" )->setRadiationSourceModel(
            createRadiationSourceModel( getDefaultRadiationSourceModelSettings( "Sun", TUDAT_NAN, TUDAT_NAN ), "Sun", bodies ) );
    bodies.at( "Sun" )->getRadiationSourceModel( )->updateMembers( 1.0E7 );

    bodies.at( "Earth" )->setRadiationSourceModel(
            createRadiationSourceModel( getKnockeEarthRadiationPressureSettings( ), "Earth", bodies ) );
    bodies.at( "Earth" )->getRadiationSourceModel( )->updateMembers( 1.0E7 );

    // Create radiation pressure properties of vehicle
    std::shared_ptr< CannonballRadiationPressureTargetModel > radiationPressureInterface =
            std::make_shared< CannonballRadiationPressureTargetModel >( mathematical_constants::PI * 0.3 * 0.3, 1.2 );
    vehicle->addRadiationPressureTargetModel( radiationPressureInterface );
    bodies.at( "Vehicle" )->getRadiationPressureTargetModel( )->updateMembers( 1.0E7 );

    std::vector< std::shared_ptr< EstimatableParameterSettings > > parametersNames;
    parametersNames.push_back( std::make_shared< InitialTranslationalStateEstimatableParameterSettings< double > >(
            "Vehicle", getBodyCartesianStateAtEpoch( "Earth", "SSB", "J2000", "NONE", 1.0E6 ), "SSB", "J2000" ) );
    parametersNames.push_back( std::make_shared< InitialTranslationalStateEstimatableParameterSettings< double > >(
            "Earth", tleEphemeris->getCartesianState( tle->getEpoch( ) ), "Earth", "J2000" ) );
    std::shared_ptr< EstimatableParameterSet< double > > parametersToEstimate =
            createParametersToEstimate< double >( parametersNames, bodies, nullptr );

    // Create acceleration model.
    std::shared_ptr< RadiationPressureAcceleration > accelerationModel =
            createRadiationPressureAccelerationModel( bodies.at( "Vehicle" ), bodies.at( "Earth" ), "Vehicle", "Earth", bodies );
    accelerationModel->updateMembers( 1.0E7 );

    // Create partial-calculating object.
    std::shared_ptr< AccelerationPartial > accelerationPartial = createAnalyticalAccelerationPartial(
            accelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Earth", earth ), bodies, parametersToEstimate );

    std::string vehicleName = "Vehicle";
    std::shared_ptr< EstimatableParameter< double > > radiationPressureCoefficient =
            std::make_shared< RadiationPressureCoefficient >( radiationPressureInterface, vehicleName );
    std::shared_ptr< EstimatableParameter< double > > parallelScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
            accelerationModel, source_direction_radiation_pressure_scaling_factor, "Vehicle", "Earth" );
    std::shared_ptr< EstimatableParameter< double > > perpendicularScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
            accelerationModel, source_perpendicular_direction_radiation_pressure_scaling_factor, "Vehicle", "Earth" );
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( accelerationModel, "Vehicle", "Earth" );

    // Calculate analytical partials.
    double currentTime = 0.0;
    accelerationPartial->update( currentTime );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::Vector3d partialWrtRadiationPressureCoefficient = accelerationPartial->wrtParameter( radiationPressureCoefficient );
    Eigen::MatrixXd partialWrtParallelScaling = accelerationPartial->wrtParameter( parallelScalingFactor );
    Eigen::MatrixXd partialWrtPerpendicularScaling = accelerationPartial->wrtParameter( perpendicularScalingFactor );
    Eigen::Vector3d partialWrtAccelerationScaling = accelerationPartial->wrtParameter( accelerationScalingParameter );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Vector3d testPartialWrtRadiationPressureCoefficient = Eigen::Vector3d::Zero( );
    Eigen::MatrixXd testPartialWrtParallelScaling = Eigen::MatrixXd::Zero( 3, 1 );
    Eigen::MatrixXd testPartialWrtPerpendicularScaling = Eigen::MatrixXd::Zero( 3, 1 );
    Eigen::Vector3d testPartialWrtAccelerationScaling = Eigen::Vector3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 100.0, 100.0, 100.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Calculate numerical partials.
    std::function< void( ) > updateFunction = std::bind( &RadiationPressureTargetModel::updateMembers, radiationPressureInterface, 0.0 );
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, accelerationModel, earth->getState( ), positionPerturbation, 0, updateFunction );
    testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), positionPerturbation, 0, updateFunction );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, accelerationModel, earth->getState( ), velocityPerturbation, 3, updateFunction );
    testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3, updateFunction );
    testPartialWrtRadiationPressureCoefficient =
            calculateAccelerationWrtParameterPartials( radiationPressureCoefficient, accelerationModel, 1.0E-2, updateFunction );
    testPartialWrtParallelScaling =
            calculateAccelerationWrtParameterPartials( parallelScalingFactor, accelerationModel, 10.0, updateFunction );
    testPartialWrtPerpendicularScaling =
            calculateAccelerationWrtParameterPartials( perpendicularScalingFactor, accelerationModel, 10.0, updateFunction );
    testPartialWrtAccelerationScaling = calculateAccelerationWrtParameterPartials( accelerationScalingParameter, accelerationModel, 10.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRadiationPressureCoefficient, partialWrtRadiationPressureCoefficient, 1.0E-12 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtParallelScaling, partialWrtParallelScaling, 1.0E-13 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtPerpendicularScaling, partialWrtPerpendicularScaling, 1.0E-13 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
}

//! Test partials of the radiation pressure acceleration from Mars, using the albedo and thermal emission models of Lemoine (1992)
//! (thermal emission in local time w.r.t. the Sun), on a cannonball target
BOOST_AUTO_TEST_CASE( testMarsLemoineRadiationPressureAccelerationPartials )
{
    spice_interface::loadStandardSpiceKernels( );
    const double testTime = 1.0E7;

    // Create Sun, Mars with the Lemoine (1992) models (for solar longitude 69 deg), and vehicle with cannonball target
    BodyListSettings bodySettings = getDefaultBodySettings( { "Sun", "Mars" }, "SSB", "J2000" );
    const double solarLongitude = convertDegreesToRadians( 69.0 );
    bodySettings.at( "Mars" )->radiationSourceModelSettings = extendedRadiationSourceModelSettings(
            { albedoPanelRadiosityModelSettingsGeneric(
                      sphericalHarmonicsSurfacePropertyDistributionSettings(
                              SphericalHarmonicsSurfacePropertyDistributionModel::albedo_mars_lemoine1992, solarLongitude ),
                      "Sun" ),
              delayedThermalPanelRadiosityModelSettingsGeneric(
                      sphericalHarmonicsSurfacePropertyDistributionSettings(
                              SphericalHarmonicsSurfacePropertyDistributionModel::emissivity_mars_lemoine1992, solarLongitude ),
                      "Sun" ) },
            { 6, 12 } );
    bodySettings.addSettings( "Vehicle" );
    bodySettings.at( "Vehicle" )->rigidBodyPropertiesSettings = constantRigidBodyPropertiesSettings( 1000.0 );
    bodySettings.at( "Vehicle" )->radiationPressureTargetModelSettings = cannonballRadiationPressureTargetModelSettings( 10.0, 1.2 );
    SystemOfBodies bodies = createSystemOfBodies( bodySettings );
    std::shared_ptr< Body > vehicle = bodies.at( "Vehicle" );
    std::shared_ptr< Body > mars = bodies.at( "Mars" );
    std::shared_ptr< Body > sun = bodies.at( "Sun" );

    // Set current states of Sun and Mars, and rotation of Mars
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "SSB", "J2000", "NONE", testTime ) );
    mars->setState( getBodyCartesianStateAtEpoch( "Mars", "SSB", "J2000", "NONE", testTime ) );
    mars->setCurrentRotationalStateToLocalFrameFromEphemeris( testTime );

    // Set vehicle state: circular orbit 400 km above the subsolar point (dayside: both albedo and thermal emission)
    const Eigen::Vector3d sunDirection = ( sun->getPosition( ) - mars->getPosition( ) ).normalized( );
    const double orbitRadius = mars->getShapeModel( )->getAverageRadius( ) + 400.0E3;
    Eigen::Vector6d vehicleStateWrtMars;
    vehicleStateWrtMars << orbitRadius * sunDirection,
            std::sqrt( mars->getGravitationalParameter( ) / orbitRadius ) * Eigen::Vector3d::UnitZ( ).cross( sunDirection ).normalized( );
    vehicle->setState( mars->getState( ) + vehicleStateWrtMars );

    // Update radiation source and target models
    sun->getRadiationSourceModel( )->updateMembers( testTime );
    mars->getRadiationSourceModel( )->updateMembers( testTime );
    std::shared_ptr< CannonballRadiationPressureTargetModel > radiationPressureInterface =
            std::dynamic_pointer_cast< CannonballRadiationPressureTargetModel >( vehicle->getRadiationPressureTargetModel( ) );
    radiationPressureInterface->updateMembers( testTime );

    // Create links to set state functions of bodies
    std::function< void( Eigen::Vector6d ) > marsStateSetFunction = std::bind( &Body::setState, mars, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );

    std::vector< std::shared_ptr< EstimatableParameterSettings > > parametersNames;
    parametersNames.push_back( std::make_shared< InitialTranslationalStateEstimatableParameterSettings< double > >(
            "Vehicle", vehicleStateWrtMars, "Mars", "J2000" ) );
    parametersNames.push_back( std::make_shared< InitialTranslationalStateEstimatableParameterSettings< double > >(
            "Mars", mars->getState( ), "SSB", "J2000" ) );
    std::shared_ptr< EstimatableParameterSet< double > > parametersToEstimate =
            createParametersToEstimate< double >( parametersNames, bodies, nullptr );

    // Create acceleration model.
    std::shared_ptr< RadiationPressureAcceleration > accelerationModel =
            createRadiationPressureAccelerationModel( vehicle, mars, "Vehicle", "Mars", bodies );
    accelerationModel->updateMembers( testTime );

    // Create partial-calculating object.
    std::shared_ptr< AccelerationPartial > accelerationPartial = createAnalyticalAccelerationPartial(
            accelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Mars", mars ), bodies, parametersToEstimate );

    std::shared_ptr< EstimatableParameter< double > > radiationPressureCoefficient =
            std::make_shared< RadiationPressureCoefficient >( radiationPressureInterface, "Vehicle" );
    std::shared_ptr< EstimatableParameter< double > > parallelScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
            accelerationModel, source_direction_radiation_pressure_scaling_factor, "Vehicle", "Mars" );
    std::shared_ptr< EstimatableParameter< double > > perpendicularScalingFactor = std::make_shared< RadiationPressureScalingFactor >(
            accelerationModel, source_perpendicular_direction_radiation_pressure_scaling_factor, "Vehicle", "Mars" );
    std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
            std::make_shared< FullAccelerationScalingFactorParameter >( accelerationModel, "Vehicle", "Mars" );

    // Calculate analytical partials.
    accelerationPartial->update( testTime );
    Eigen::MatrixXd partialWrtMarsPosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratingBody( partialWrtMarsPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtMarsVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratingBody( partialWrtMarsVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    accelerationPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::Vector3d partialWrtRadiationPressureCoefficient = accelerationPartial->wrtParameter( radiationPressureCoefficient );
    Eigen::MatrixXd partialWrtParallelScaling = accelerationPartial->wrtParameter( parallelScalingFactor );
    Eigen::MatrixXd partialWrtPerpendicularScaling = accelerationPartial->wrtParameter( perpendicularScalingFactor );
    Eigen::Vector3d partialWrtAccelerationScaling = accelerationPartial->wrtParameter( accelerationScalingParameter );

    // Declare perturbations in position and velocity for numerical partials
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 100.0, 100.0, 100.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Calculate numerical partials.
    std::function< void( ) > updateFunction =
            std::bind( &RadiationPressureTargetModel::updateMembers, radiationPressureInterface, testTime );
    Eigen::Matrix3d testPartialWrtMarsPosition = calculateAccelerationWrtStatePartials(
            marsStateSetFunction, accelerationModel, mars->getState( ), positionPerturbation, 0, updateFunction, testTime );
    Eigen::Matrix3d testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), positionPerturbation, 0, updateFunction, testTime );
    Eigen::Matrix3d testPartialWrtMarsVelocity = calculateAccelerationWrtStatePartials(
            marsStateSetFunction, accelerationModel, mars->getState( ), velocityPerturbation, 3, updateFunction, testTime );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, accelerationModel, vehicle->getState( ), velocityPerturbation, 3, updateFunction, testTime );
    Eigen::Vector3d testPartialWrtRadiationPressureCoefficient =
            calculateAccelerationWrtParameterPartials( radiationPressureCoefficient, accelerationModel, 1.0E-2, updateFunction, testTime );
    Eigen::MatrixXd testPartialWrtParallelScaling =
            calculateAccelerationWrtParameterPartials( parallelScalingFactor, accelerationModel, 10.0, updateFunction, testTime );
    Eigen::MatrixXd testPartialWrtPerpendicularScaling =
            calculateAccelerationWrtParameterPartials( perpendicularScalingFactor, accelerationModel, 10.0, updateFunction, testTime );
    Eigen::Vector3d testPartialWrtAccelerationScaling =
            calculateAccelerationWrtParameterPartials( accelerationScalingParameter, accelerationModel, 10.0, emptyFunction, testTime );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtMarsPosition, partialWrtMarsPosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtMarsVelocity, partialWrtMarsVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-5 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION(
            testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, std::numeric_limits< double >::epsilon( ) );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRadiationPressureCoefficient, partialWrtRadiationPressureCoefficient, 1.0E-12 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtParallelScaling, partialWrtParallelScaling, 1.0E-13 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtPerpendicularScaling, partialWrtPerpendicularScaling, 1.0E-13 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
}

BOOST_AUTO_TEST_CASE( testThrustPartials )
{
    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    for( unsigned int i = 0; i < 2; i++ )
    {
        // Create empty bodies, earth and sun.
        std::shared_ptr< Body > vehicle = std::make_shared< Body >( );

        SystemOfBodies bodies;
        bodies.addBody( vehicle, "Vehicle" );

        double vehicleMass = 5.0E3;
        bodies.at( "Vehicle" )->setConstantBodyMass( vehicleMass );

        Eigen::Vector3d thrustDirection;
        thrustDirection << -1.4, 2.4, 5.6;

        std::function< Eigen::Vector3d( const double ) > thrustDirectionFunction = [ = ]( const double ) {
            return thrustDirection.normalized( );
        };
        bodies.at( "Vehicle" )
                ->setRotationalEphemeris( createRotationModel( std::make_shared< BodyFixedDirectionBasedRotationSettings >(
                                                                       thrustDirectionFunction, "ECLIPJ2000", "VehicleFixed" ),
                                                               "Vehicle",
                                                               bodies ) );

        // Define propagator settings variables.
        SelectedAccelerationMap accelerationMap;
        std::vector< std::string > bodiesToPropagate;
        std::vector< std::string > centralBodies;

        double thrustMagnitude1 = 1.0E3;
        double specificImpulse1 = 250.0;
        addEngineModel(
                "Vehicle", "Engine1", std::make_shared< ConstantThrustMagnitudeSettings >( thrustMagnitude1, specificImpulse1 ), bodies );

        double thrustMagnitude2 = 20.0E3;
        double specificImpulse2 = 50.0;
        addEngineModel( "Vehicle",
                        "Engine2",
                        std::make_shared< ConstantThrustMagnitudeSettings >( thrustMagnitude2, specificImpulse2 ),
                        bodies,
                        Eigen::Vector3d::UnitY( ) );

        // Create acceleration due to sun on earth.
        std::shared_ptr< ThrustAcceleration > thrustAcceleration;
        if( i == 0 )
        {
            thrustAcceleration = std::dynamic_pointer_cast< ThrustAcceleration >( tudat::simulation_setup::createThrustAcceleratioModel(
                    std::make_shared< ThrustAccelerationSettings >( "Engine1" ), bodies, "Vehicle" ) );
        }
        else if( i == 1 )
        {
            thrustAcceleration = std::dynamic_pointer_cast< ThrustAcceleration >( tudat::simulation_setup::createThrustAcceleratioModel(
                    std::make_shared< ThrustAccelerationSettings >( std::vector< std::string >( { "Engine1", "Engine2" } ) ),
                    bodies,
                    "Vehicle" ) );
        }

        std::shared_ptr< EstimatableParameter< double > > constantThrustParameter1 = std::make_shared< ConstantThrustMagnitudeParameter >(
                std::dynamic_pointer_cast< propulsion::ConstantThrustMagnitudeWrapper >(
                        vehicle->getVehicleSystems( )->getEngineModels( ).at( "Engine1" )->getThrustMagnitudeWrapper( ) ),
                "Vehicle",
                "Engine1" );
        std::shared_ptr< EstimatableParameter< double > > constantThrustParameter2 = std::make_shared< ConstantThrustMagnitudeParameter >(
                std::dynamic_pointer_cast< propulsion::ConstantThrustMagnitudeWrapper >(
                        vehicle->getVehicleSystems( )->getEngineModels( ).at( "Engine2" )->getThrustMagnitudeWrapper( ) ),
                "Vehicle",
                "Engine2" );
        std::shared_ptr< EstimatableParameter< double > > accelerationScalingParameter =
                std::make_shared< FullAccelerationScalingFactorParameter >( thrustAcceleration, "Vehicle", "Vehicle" );

        // Create central gravity partial.
        std::shared_ptr< ThrustAccelerationPartial > thrustPartial =
                std::dynamic_pointer_cast< ThrustAccelerationPartial >( createAnalyticalAccelerationPartial(
                        thrustAcceleration, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Vehicle", vehicle ), bodies ) );

        // Calculate analytical partials.
        thrustPartial->update( 0.0 );

        Eigen::MatrixXd partialWrtMass = Eigen::Vector3d::Zero( );
        thrustPartial->wrtBodyMass( partialWrtMass.block( 0, 0, 3, 1 ) );
        Eigen::Vector3d partialWrtEngine1Thrust = thrustPartial->wrtParameter( constantThrustParameter1 );
        Eigen::Vector3d partialWrtEngine2Thrust = thrustPartial->wrtParameter( constantThrustParameter2 );
        Eigen::Vector3d partialWrtAccelerationScaling = thrustPartial->wrtParameter( accelerationScalingParameter );

        // Declare numerical partials.
        Eigen::Vector3d testPartialWrtMass = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtEngine1Thrust = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtEngine2Thrust = Eigen::Vector3d::Zero( );
        Eigen::Vector3d testPartialWrtAccelerationScaling = Eigen::Vector3d::Zero( );

        // Declare perturbations in position for numerical partial/
        double massPerturbation = 0.01;

        // Create state access/modification functions for bodies.
        std::function< void( double ) > massSetFunction = std::bind( &Body::setConstantBodyMass, vehicle, std::placeholders::_1 );

        // Calculate numerical partials.
        testPartialWrtMass = calculateAccelerationWrtMassPartials( massSetFunction, thrustAcceleration, vehicleMass, massPerturbation );
        testPartialWrtEngine1Thrust = calculateAccelerationWrtParameterPartials( constantThrustParameter1, thrustAcceleration, 1.0 );
        testPartialWrtEngine2Thrust = calculateAccelerationWrtParameterPartials( constantThrustParameter2, thrustAcceleration, 1.0 );
        testPartialWrtAccelerationScaling =
                calculateAccelerationWrtParameterPartials( accelerationScalingParameter, thrustAcceleration, 10.0 );

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtMass, testPartialWrtMass, 1.0E-9 );
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEngine1Thrust, partialWrtEngine1Thrust, 1.0E-9 );

        BOOST_CHECK_SMALL( std::fabs( partialWrtEngine2Thrust( 2 ) ), ( 1.0E-14 * partialWrtEngine2Thrust.norm( ) ) );
        testPartialWrtEngine2Thrust( 2 ) = 0.0;
        partialWrtEngine2Thrust( 2 ) = 0.0;
        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEngine2Thrust, partialWrtEngine2Thrust, 1.0E-9 );

        bool isPartialChecked = false;
        if( i == 0 )
        {
            for( int j = 0; j < 3; j++ )
            {
                BOOST_CHECK_EQUAL( partialWrtEngine2Thrust( j ), 0.0 );
                isPartialChecked = true;
            }
        }
        if( !isPartialChecked )
        {
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtMass, testPartialWrtMass, 1.0E-4 );
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtEngine1Thrust, testPartialWrtEngine1Thrust, 1.0E-4 );
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtEngine2Thrust, testPartialWrtEngine2Thrust, 1.0E-4 );
        }

        TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtAccelerationScaling, testPartialWrtAccelerationScaling, 1.0E-8 );
    }
}

BOOST_AUTO_TEST_CASE( testYarkovskyPartials )
{
    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Set current state of sun and earth.
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "Sun", "J2000", "NONE", 1.0E6 ) );
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "Sun", "J2000", "NONE", 1.0E6 ) );

    double yarkovskyParameter = 1.0E-6;
    // Create acceleration due to sun on earth.
    std::shared_ptr< YarkovskyAcceleration > yarkovskyAccelerationModel = std::dynamic_pointer_cast< YarkovskyAcceleration >(
            createAccelerationModel( earth, sun, yarkovskyAcceleration( yarkovskyParameter ), "Earth", "Sun" ) );

    // Create central gravity partial.
    std::shared_ptr< AccelerationPartial > yarkovskyPartial = createAnalyticalAccelerationPartial(
            yarkovskyAccelerationModel, std::make_pair( "Earth", earth ), std::make_pair( "Sun", sun ), bodies );

    // Create gravitational parameter object.
    std::shared_ptr< EstimatableParameter< double > > yarkovskyParameterParameter =
            std::make_shared< YarkovskyParameter >( yarkovskyAccelerationModel, "Earth", "Sun" );

    // Calculate analytical partials.
    yarkovskyPartial->update( 0.0 );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    yarkovskyPartial->wrtPositionOfAcceleratedBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    yarkovskyPartial->wrtVelocityOfAcceleratedBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    yarkovskyPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    yarkovskyPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::Vector3d partialWrtSunYarkovskyParameter = yarkovskyPartial->wrtParameter( yarkovskyParameterParameter );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtSunVelocity = Eigen::Matrix3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10000.0, 10000.0, 10000.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0E2, 1.0E-2, 1.0E-2;

    // Create state access/modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );
    std::function< Eigen::Vector6d( ) > sunStateGetFunction = std::bind( &Body::getState, sun );

    // Calculate numerical partials.
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, yarkovskyAccelerationModel, earth->getState( ), positionPerturbation, 0 );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, yarkovskyAccelerationModel, earth->getState( ), velocityPerturbation, 3 );
    testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, yarkovskyAccelerationModel, sun->getState( ), positionPerturbation, 0 );
    testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, yarkovskyAccelerationModel, sun->getState( ), velocityPerturbation, 3 );
    Eigen::Vector3d testPartialWrtSunYarkovskyParameter =
            calculateAccelerationWrtParameterPartials( yarkovskyParameterParameter, yarkovskyAccelerationModel, 1.0E-6 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0E-4 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, 1.0E-4 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunYarkovskyParameter, partialWrtSunYarkovskyParameter, 1.0E-8 );
}

BOOST_AUTO_TEST_CASE( testGravitationalParameterRatePartials )
{
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( earth, "Earth" );
    bodies.addBody( sun, "Sun" );

    spice_interface::loadStandardSpiceKernels( );
    sun->setState( getBodyCartesianStateAtEpoch( "Sun", "Sun", "J2000", "NONE", 1.0E6 ) );
    earth->setState( getBodyCartesianStateAtEpoch( "Earth", "Sun", "J2000", "NONE", 1.0E6 ) );
    std::shared_ptr< GravityFieldModel > sunGravityFieldModel =
            std::make_shared< GravityFieldModel >( getBodyGravitationalParameter( "Sun" ) );
    sun->setGravityFieldModel( sunGravityFieldModel );

    // Acceleration of the Earth due to the change of the solar gravitational parameter, 1E9 s after the reference epoch
    std::shared_ptr< GravitationalParameterRateAcceleration > rateAcceleration =
            std::dynamic_pointer_cast< GravitationalParameterRateAcceleration >(
                    createAccelerationModel( earth, sun, gravitationalParameterRateAcceleration( -1.0E-17, -1.0E9 ), "Earth", "Sun" ) );
    std::shared_ptr< AccelerationPartial > ratePartial =
            createAnalyticalAccelerationPartial( rateAcceleration, std::make_pair( "Earth", earth ), std::make_pair( "Sun", sun ), bodies );
    std::shared_ptr< EstimatableParameter< double > > rateParameter = std::make_shared< RelativeGravitationalParameterRate >(
            std::vector< std::shared_ptr< GravitationalParameterRateAcceleration > >( { rateAcceleration } ), "Sun" );
    std::shared_ptr< EstimatableParameter< double > > sunGravitationalParameterParameter =
            std::make_shared< GravitationalParameter >( sunGravityFieldModel, "Sun" );

    // Analytical partials
    ratePartial->update( 0.0 );
    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    ratePartial->wrtPositionOfAcceleratedBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    ratePartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::Vector3d partialWrtRate = ratePartial->wrtParameter( rateParameter );
    Eigen::Vector3d partialWrtSunGravitationalParameter = ratePartial->wrtParameter( sunGravitationalParameterParameter );

    // Numerical partials
    Eigen::Vector3d positionPerturbation = Eigen::Vector3d::Constant( 10000.0 );
    Eigen::Matrix3d testPartialWrtEarthPosition =
            calculateAccelerationWrtStatePartials( std::bind( &Body::setState, earth, std::placeholders::_1 ),
                                                   rateAcceleration,
                                                   earth->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   emptyFunction,
                                                   0.0 );
    Eigen::Matrix3d testPartialWrtSunPosition =
            calculateAccelerationWrtStatePartials( std::bind( &Body::setState, sun, std::placeholders::_1 ),
                                                   rateAcceleration,
                                                   sun->getState( ),
                                                   positionPerturbation,
                                                   0,
                                                   emptyFunction,
                                                   0.0 );
    Eigen::Vector3d testPartialWrtRate = calculateAccelerationWrtParameterPartials( rateParameter, rateAcceleration, 1.0E-19 );
    Eigen::Vector3d testPartialWrtSunGravitationalParameter =
            calculateAccelerationWrtParameterPartials( sunGravitationalParameterParameter, rateAcceleration, 1.0E12 );

    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRate, partialWrtRate, 1.0E-10 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunGravitationalParameter, partialWrtSunGravitationalParameter, 1.0E-6 );
}

BOOST_AUTO_TEST_CASE( testMarsdenPartials )
{
    // Create empty bodies, asteroid and sun.
    std::shared_ptr< Body > asteroid = std::make_shared< Body >( );
    std::shared_ptr< Body > sun = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( asteroid, "Asteroid" );
    bodies.addBody( sun, "Sun" );

    // Set current state of sun and asteroid (moderately elliptical, inclined orbit).
    const double sunGravitationalParameter = 1.32712440018E20;
    sun->setState( ( Eigen::Vector6d( ) << 1.0E9, -2.0E9, 3.0E8, 10.0, -5.0, 1.0 ).finished( ) );
    Eigen::Vector6d asteroidKeplerElements;
    asteroidKeplerElements << 2.5 * physical_constants::ASTRONOMICAL_UNIT, 0.3, convertDegreesToRadians( 12.0 ),
            convertDegreesToRadians( 75.0 ), convertDegreesToRadians( 140.0 ), convertDegreesToRadians( 30.0 );
    asteroid->setState( sun->getState( ) + convertKeplerianToCartesianElements( asteroidKeplerElements, sunGravitationalParameter ) );

    // Create Marsden acceleration due to sun on asteroid, with non-zero time offset.
    std::shared_ptr< MarsdenAcceleration > marsdenAccelerationModel =
            std::dynamic_pointer_cast< MarsdenAcceleration >( createAccelerationModel(
                    asteroid,
                    sun,
                    marsdenAcceleration( 2.0E-7, -5.0E-8, 1.0E-8, 0.1112620426, 2.808, 2.15, 5.093, 4.6142, 20.0 * 86400.0 ),
                    "Asteroid",
                    "Sun" ) );

    // Create Marsden acceleration partial.
    std::shared_ptr< AccelerationPartial > marsdenPartial = createAnalyticalAccelerationPartial(
            marsdenAccelerationModel, std::make_pair( "Asteroid", asteroid ), std::make_pair( "Sun", sun ), bodies );

    // Create parameter objects: all coefficients, subsets of the coefficients, and the time offset.
    std::vector< std::shared_ptr< MarsdenAcceleration > > marsdenAccelerationModelsList = { marsdenAccelerationModel };
    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > allCoefficientsParameter =
            std::make_shared< MarsdenAccelerationCoefficients >( marsdenAccelerationModelsList, "Asteroid", "Sun", true, true, true );
    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > subsetCoefficientsParameter =
            std::make_shared< MarsdenAccelerationCoefficients >( marsdenAccelerationModelsList, "Asteroid", "Sun", true, false, true );
    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > singleCoefficientParameter =
            std::make_shared< MarsdenAccelerationCoefficients >( marsdenAccelerationModelsList, "Asteroid", "Sun", false, true, false );
    std::shared_ptr< EstimatableParameter< double > > timeOffsetParameter =
            std::make_shared< MarsdenTimeOffsetParameter >( marsdenAccelerationModelsList, "Asteroid", "Sun" );

    // Calculate analytical partials.
    marsdenPartial->update( 0.0 );
    Eigen::MatrixXd partialWrtAsteroidPosition = Eigen::Matrix3d::Zero( );
    marsdenPartial->wrtPositionOfAcceleratedBody( partialWrtAsteroidPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtAsteroidVelocity = Eigen::Matrix3d::Zero( );
    marsdenPartial->wrtVelocityOfAcceleratedBody( partialWrtAsteroidVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtSunPosition = Eigen::Matrix3d::Zero( );
    marsdenPartial->wrtPositionOfAcceleratingBody( partialWrtSunPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtSunVelocity = Eigen::Matrix3d::Zero( );
    marsdenPartial->wrtVelocityOfAcceleratingBody( partialWrtSunVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );
    Eigen::MatrixXd partialWrtAllCoefficients = marsdenPartial->wrtParameter( allCoefficientsParameter );
    Eigen::MatrixXd partialWrtSubsetCoefficients = marsdenPartial->wrtParameter( subsetCoefficientsParameter );
    Eigen::MatrixXd partialWrtSingleCoefficient = marsdenPartial->wrtParameter( singleCoefficientParameter );
    Eigen::Vector3d partialWrtTimeOffset = marsdenPartial->wrtParameter( timeOffsetParameter );

    // Declare perturbations for numerical partials.
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 1.0E6, 1.0E6, 1.0E6;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 0.1, 0.1, 0.1;

    // Create state modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > asteroidStateSetFunction = std::bind( &Body::setState, asteroid, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > sunStateSetFunction = std::bind( &Body::setState, sun, std::placeholders::_1 );

    // Calculate numerical partials.
    Eigen::Matrix3d testPartialWrtAsteroidPosition = calculateAccelerationWrtStatePartials(
            asteroidStateSetFunction, marsdenAccelerationModel, asteroid->getState( ), positionPerturbation, 0 );
    Eigen::Matrix3d testPartialWrtAsteroidVelocity = calculateAccelerationWrtStatePartials(
            asteroidStateSetFunction, marsdenAccelerationModel, asteroid->getState( ), velocityPerturbation, 3 );
    Eigen::Matrix3d testPartialWrtSunPosition = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, marsdenAccelerationModel, sun->getState( ), positionPerturbation, 0 );
    Eigen::Matrix3d testPartialWrtSunVelocity = calculateAccelerationWrtStatePartials(
            sunStateSetFunction, marsdenAccelerationModel, sun->getState( ), velocityPerturbation, 3 );
    Eigen::MatrixXd testPartialWrtAllCoefficients = calculateAccelerationWrtParameterPartials(
            allCoefficientsParameter, marsdenAccelerationModel, Eigen::VectorXd::Constant( 3, 1.0E-7 ) );
    Eigen::MatrixXd testPartialWrtSubsetCoefficients = calculateAccelerationWrtParameterPartials(
            subsetCoefficientsParameter, marsdenAccelerationModel, Eigen::VectorXd::Constant( 2, 1.0E-7 ) );
    Eigen::Vector3d testPartialWrtTimeOffset =
            calculateAccelerationWrtParameterPartials( timeOffsetParameter, marsdenAccelerationModel, 100.0 );

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtAsteroidPosition, partialWrtAsteroidPosition, 1.0E-9 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtAsteroidVelocity, partialWrtAsteroidVelocity, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunPosition, partialWrtSunPosition, 1.0E-9 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSunVelocity, partialWrtSunVelocity, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtAllCoefficients, partialWrtAllCoefficients, 1.0E-14 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtSubsetCoefficients, partialWrtSubsetCoefficients, 1.0E-14 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtTimeOffset, partialWrtTimeOffset, 1.0E-9 );

    // Check that the subset partial consists of the A1 and A3 columns of the full partial.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtSubsetCoefficients.col( 0 ), partialWrtAllCoefficients.col( 0 ), 1.0E-15 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtSubsetCoefficients.col( 1 ), partialWrtAllCoefficients.col( 2 ), 1.0E-15 );

    // Check that the single-coefficient partial is the A2 column of the full partial.
    BOOST_CHECK_EQUAL( partialWrtSingleCoefficient.cols( ), 1 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialWrtSingleCoefficient.col( 0 ), partialWrtAllCoefficients.col( 1 ), 1.0E-15 );

    // Check that setting a subset of the coefficients leaves the other coefficients unchanged.
    const Eigen::Vector3d coefficientsBeforeReset = marsdenAccelerationModel->getCoefficients( );
    subsetCoefficientsParameter->setParameterValue( ( Eigen::VectorXd( 2 ) << 3.0E-7, 4.0E-8 ).finished( ) );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 0 ), 3.0E-7 );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 1 ), coefficientsBeforeReset( 1 ) );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 2 ), 4.0E-8 );
    singleCoefficientParameter->setParameterValue( ( Eigen::VectorXd( 1 ) << -6.0E-8 ).finished( ) );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 0 ), 3.0E-7 );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 1 ), -6.0E-8 );
    BOOST_CHECK_EQUAL( marsdenAccelerationModel->getCoefficients( )( 2 ), 4.0E-8 );
}

BOOST_AUTO_TEST_CASE( testRTGPartials )
{
    // untested: rtgForceVector factory function that is exposed to python

    // Create empty bodies, earth and sun.
    std::shared_ptr< Body > earth = std::make_shared< Body >( );
    std::shared_ptr< Body > vehicle = std::make_shared< Body >( );

    SystemOfBodies bodies;
    bodies.addBody( earth, "Earth" );
    bodies.addBody( vehicle, "Vehicle" );

    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    // Define Relevant Epochs
    double referenceEpoch = 0.0;
    double testTime = 0.5 * 24 * 60 * 60;

    // Define function describing rotational ephemeris of vehicle
    std::function< Eigen::Matrix3d( double ) > timeDependentRotationFunction = []( double epoch ) {
        double angleRad = 1 / 7. * epoch * mathematical_constants::PI / 180.0;
        return Eigen::AngleAxisd( angleRad, Eigen::Vector3d::UnitZ( ) ).toRotationMatrix( );
    };

    // Assign and update
    bodies.at( "Vehicle" )
            ->setRotationalEphemeris( createRotationModel(
                    std::make_shared< CustomRotationModelSettings >( "ECLIPJ2000", "VehicleFixed", timeDependentRotationFunction, 1.0 ),
                    "Vehicle",
                    bodies ) );
    bodies.at( "Vehicle" )->setCurrentRotationalStateToLocalFrameFromEphemeris( referenceEpoch );

    // Define function describing mass function of vehicle
    double initialVehicleMass = 5000;

    // Define vehicle mass function
    std::function< double( double ) > vehicleMassFunction = [ = ]( double epoch ) {
        // double delta_epoch = epoch - referenceEpoch;
        double delta_test = epoch - testTime;
        if( delta_test > -1000. && delta_test <= 1000. )
        {
            return initialVehicleMass - ( delta_test + 1000. );
        }
        else if( delta_test <= -1000. )
        {
            return initialVehicleMass;
        }
        else
        {
            return initialVehicleMass - 2000.;
        }
    };

    // Assign and Update
    bodies.at( "Vehicle" )->setBodyMassFunction( vehicleMassFunction );
    bodies.at( "Vehicle" )->updateMass( referenceEpoch );

    // Define settings for accelerations
    SelectedAccelerationMap accelerationSettingsMap;

    Eigen::Vector3d rtgForceVectorValues;
    rtgForceVectorValues << 0.5E-5, 0.5E-5, 0.5E-5;
    double decayScaleFactor = 1.6045073624072808e-05;  // corresponding to a half-life of half a day

    // Define origin of integration
    std::vector< std::string > bodiesToPropagate;
    std::vector< std::string > centralBodies;

    bodiesToPropagate.push_back( "Vehicle" );
    centralBodies.push_back( "Earth" );

    accelerationSettingsMap[ "Vehicle" ][ "Vehicle" ].push_back(
            std::make_shared< RTGAccelerationSettings >( rtgForceVectorValues, decayScaleFactor, referenceEpoch ) );

    // Create accelerations
    basic_astrodynamics::AccelerationMap accelerationsMap =
            createAccelerationModelsMap( bodies, accelerationSettingsMap, bodiesToPropagate, centralBodies );
    // std::shared_ptr< basic_astrodynamics::AccelerationModel3d > rtgAccelerationModel = accelerationsMap[ "Vehicle"] ["Vehicle"][ 0 ];
    std::shared_ptr< basic_astrodynamics::AccelerationModel3d > accelerationModel = accelerationsMap[ "Vehicle" ][ "Vehicle" ][ 0 ];

    // Dynamic cast acceleration settings to required type and check consistency.
    std::shared_ptr< system_models::RTGAccelerationModel > rtgAccelerationModel =
            std::dynamic_pointer_cast< system_models::RTGAccelerationModel >( accelerationModel );

    // Test Successful Construction
    BOOST_CHECK_EQUAL( rtgAccelerationModel != nullptr, true );

    // Set current state of vehicle and earth.
    earth->setState( Eigen::Vector6d::Zero( ) );
    Eigen::Vector6d vehicleInitialState = Eigen::Vector6d::Zero( );
    vehicleInitialState( 0 ) = 8.0E6;
    vehicleInitialState( 4 ) = 7.5E3;
    vehicle->setState( vehicleInitialState );

    // Create central gravity partial.
    std::shared_ptr< AccelerationPartial > rtgPartial = createAnalyticalAccelerationPartial(
            rtgAccelerationModel, std::make_pair( "Vehicle", vehicle ), std::make_pair( "Vehicle", vehicle ), bodies );

    // Make acceleration models input to list, which is normally handled by parameter settings
    std::vector< std::shared_ptr< system_models::RTGAccelerationModel > > rtgAccelerationModelsList = { rtgAccelerationModel };

    // Create force vector parameter object.
    std::shared_ptr< EstimatableParameter< Eigen::VectorXd > > rtgForceVectorParameter =
            std::make_shared< RTGForceVector >( rtgAccelerationModelsList, "Vehicle" );

    // Create force magnitude parameter object.
    std::shared_ptr< EstimatableParameter< double > > rtgForceMagnitudeParameter =
            std::make_shared< RTGForceVectorMagnitude >( rtgAccelerationModelsList, "Vehicle" );

    // Calculate analytical partials.
    double evalTime = testTime;

    // Reset environment dependencies
    bodies.at( "Vehicle" )->setCurrentRotationalStateToLocalFrameFromEphemeris( evalTime );
    bodies.at( "Vehicle" )->updateMass( evalTime );

    rtgPartial->update( evalTime );
    Eigen::MatrixXd partialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    rtgPartial->wrtPositionOfAcceleratedBody( partialWrtVehiclePosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    rtgPartial->wrtVelocityOfAcceleratedBody( partialWrtVehicleVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );

    Eigen::MatrixXd partialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    rtgPartial->wrtPositionOfAcceleratingBody( partialWrtEarthPosition.block( 0, 0, 3, 3 ) );
    Eigen::MatrixXd partialWrtEarthVelocity = Eigen::Matrix3d::Zero( );
    rtgPartial->wrtVelocityOfAcceleratingBody( partialWrtEarthVelocity.block( 0, 0, 3, 3 ), 1, 0, 0 );

    Eigen::MatrixXd partialWrtRTGForceVector = rtgPartial->wrtParameter( rtgForceVectorParameter );
    Eigen::MatrixXd partialWrtRTGForceMagnitude = rtgPartial->wrtParameter( rtgForceMagnitudeParameter );

    // Declare numerical partials.
    Eigen::Matrix3d testPartialWrtVehiclePosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtVehicleVelocity = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthPosition = Eigen::Matrix3d::Zero( );
    Eigen::Matrix3d testPartialWrtEarthVelocity = Eigen::Matrix3d::Zero( );

    // Declare perturbations in position for numerical partial/
    Eigen::Vector3d positionPerturbation;
    positionPerturbation << 10000.0, 10000.0, 10000.0;
    Eigen::Vector3d velocityPerturbation;
    velocityPerturbation << 1.0, 1.0, 1.0;

    // Create state access/modification functions for bodies.
    std::function< void( Eigen::Vector6d ) > vehicleStateSetFunction = std::bind( &Body::setState, vehicle, std::placeholders::_1 );
    std::function< void( Eigen::Vector6d ) > earthStateSetFunction = std::bind( &Body::setState, earth, std::placeholders::_1 );
    std::function< Eigen::Vector6d( ) > vehicleStateGetFunction = std::bind( &Body::getState, vehicle );
    std::function< Eigen::Vector6d( ) > earthStateGetFunction = std::bind( &Body::getState, earth );

    // Calculate numerical partials.
    testPartialWrtVehiclePosition = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, rtgAccelerationModel, vehicle->getState( ), positionPerturbation, 0, emptyFunction, evalTime );
    testPartialWrtVehicleVelocity = calculateAccelerationWrtStatePartials(
            vehicleStateSetFunction, rtgAccelerationModel, vehicle->getState( ), velocityPerturbation, 3, emptyFunction, evalTime );
    testPartialWrtEarthPosition = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, rtgAccelerationModel, earth->getState( ), positionPerturbation, 0, emptyFunction, evalTime );
    testPartialWrtEarthVelocity = calculateAccelerationWrtStatePartials(
            earthStateSetFunction, rtgAccelerationModel, earth->getState( ), velocityPerturbation, 3, emptyFunction, evalTime );
    Eigen::Matrix3d testPartialWrtRTGForceVector = calculateAccelerationWrtParameterPartials( rtgForceVectorParameter,
                                                                                              rtgAccelerationModel,
                                                                                              Eigen::Vector3d::Constant( 1.0e-7 ),
                                                                                              emptyFunction,
                                                                                              evalTime,
                                                                                              emptyTimeFunction );
    Eigen::Vector3d testPartialWrtRTGForceMagnitude = calculateAccelerationWrtParameterPartials(
            rtgForceMagnitudeParameter, rtgAccelerationModel, 1.0E-7, emptyFunction, evalTime, emptyTimeFunction );

    std::cout << "testPartialWrtRTGForceVector\n" << testPartialWrtRTGForceVector << std::endl;
    std::cout << "partialWrtRTGForceVector\n" << partialWrtRTGForceVector << std::endl;
    std::cout << "testPartialWrtRTGForceMagnitude\n" << testPartialWrtRTGForceMagnitude << std::endl;
    std::cout << "partialWrtRTGForceMagnitude\n" << partialWrtRTGForceMagnitude << std::endl;

    // Compare numerical and analytical results.
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthPosition, partialWrtEarthPosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtEarthVelocity, partialWrtEarthVelocity, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehiclePosition, partialWrtVehiclePosition, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtVehicleVelocity, partialWrtVehicleVelocity, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRTGForceVector, partialWrtRTGForceVector, 1.0E-8 );
    TUDAT_CHECK_MATRIX_CLOSE_FRACTION( testPartialWrtRTGForceMagnitude, partialWrtRTGForceMagnitude, 1.0E-8 );
}

//! Unit test to check if analytical atmosphere parameters (global and arc-wise) are computed correctly
BOOST_AUTO_TEST_CASE( test_ExponentialAtmosphereParameters )
{
    // Load spice kernels.
    spice_interface::loadStandardSpiceKernels( );

    using namespace tudat;
    // Create Titan object
    BodyListSettings defaultBodySettings = getDefaultBodySettings( { "Titan" } );
    defaultBodySettings.at( "Titan" )->ephemerisSettings = std::make_shared< ConstantEphemerisSettings >( Eigen::Vector6d::Zero( ) );
    SystemOfBodies bodies = createSystemOfBodies( defaultBodySettings );

    bodies.at( "Titan" )->setAtmosphereModel(
            createAtmosphereModel( std::make_shared< ExponentialAtmosphereSettings >( 7.58e04, 175, 3.0553447e-04 ), "Titan" ) );

    // Create vehicle objects.
    double vehicleMass = 2.0E3;
    bodies.createEmptyBody( "Vehicle" );
    bodies.at( "Vehicle" )->setConstantBodyMass( vehicleMass );

    // Create aerodynamic coefficient interface settings.
    double referenceArea = 22.0;
    double aerodynamicCoefficient = 1.2;
    std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings =
            std::make_shared< ConstantAerodynamicCoefficientSettings >(
                    referenceArea,
                    aerodynamicCoefficient * ( Eigen::Vector3d( ) << 1.2, -0.01, 0.1 ).finished( ),
                    negative_aerodynamic_frame_coefficients );

    bodies.at( "Vehicle" )
            ->setAerodynamicCoefficientInterface(
                    createAerodynamicCoefficientInterface( aerodynamicCoefficientSettings, "Vehicle", bodies ) );

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       CREATE ACCELERATION, DEFINE TEST STATES            //////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    std::shared_ptr< basic_astrodynamics::AccelerationModel3d > accelerationModel =
            simulation_setup::createAerodynamicAcceleratioModel( bodies.at( "Vehicle" ), bodies.at( "Titan" ), "Vehicle", "Titan" );

    std::vector< double > testTimes;
    std::vector< Eigen::Vector6d > testStates;

    // State 0: well outside the atmosphere (expecting zero partials)
    testTimes.push_back( 2.205694765899772644e+08 );
    testStates.push_back( Eigen::Vector6d{ -6.566106067480740137e+06,
                                           -6.894041365884457715e+06,
                                           1.398789723666163161e+07,
                                           3.329983483136099039e+03,
                                           2.298663138859752053e+03,
                                           -3.904458109255926956e+03 } );

    // State 1: inside the atmosphere (equivalent to conditions of T022 Cassini during peak dynamic pressure --> expecting non-zero
    // partials)
    testTimes.push_back( 2.205723865899772644e+08 );
    testStates.push_back( Eigen::Vector6d{ 3.142204805038403720e+06,
                                           -6.317878925963304937e+04,
                                           2.261319995938756503e+06,
                                           3.190984327192136789e+03,
                                           2.437742656628870009e+03,
                                           -4.367135216475068773e+03 } );

    // State 2: inside the atmosphere (equivalent to conditions of T068 Cassini during peak dynamic pressure --> expecting non-zero
    // partials)
    testTimes.push_back( 3.275979261739959717e+08 );
    testStates.push_back( Eigen::Vector6d{ -1.691630151542660315e+06,
                                           1.972704502105712891e+06,
                                           -3.004776720845708158e+06,
                                           4.710368198265113278e+03,
                                           3.497139953413709463e+03,
                                           -3.547699344472313783e+02 } );

    std::shared_ptr< acceleration_partials::AccelerationPartial > aerodynamicAccelerationPartial =
            createAnalyticalAccelerationPartial( accelerationModel,
                                                 std::make_pair( "Vehicle", bodies.at( "Vehicle" ) ),
                                                 std::make_pair( "Titan", bodies.at( "Titan" ) ),
                                                 bodies );

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       CREATE PARTIAL, PARAMETER OBJECTS (simple)        ///////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // atmosphere base density parameter
    std::shared_ptr< EstimatableParameter< double > > baseDensityAtmosphericParameter = std::make_shared< ExponentialAtmosphereParameter >(
            std::dynamic_pointer_cast< aerodynamics::ExponentialAtmosphere >( bodies.at( "Titan" )->getAtmosphereModel( ) ),
            estimatable_parameters::exponential_atmosphere_base_density,
            "Titan" );

    // atmosphere scale height parameter
    std::shared_ptr< EstimatableParameter< double > > scaleHeightAtmosphericParameter = std::make_shared< ExponentialAtmosphereParameter >(
            std::dynamic_pointer_cast< aerodynamics::ExponentialAtmosphere >( bodies.at( "Titan" )->getAtmosphereModel( ) ),
            estimatable_parameters::exponential_atmosphere_scale_height,
            "Titan" );

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       EVALUATE PARTIALS                                  //////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    std::vector< Eigen::Vector3d > partialsWrtBaseDensity;
    std::vector< Eigen::Vector3d > partialsWrtScaleHeight;

    std::vector< Eigen::Vector3d > testPartialsWrtBaseDensity;
    std::vector< Eigen::Vector3d > testPartialsWrtScaleHeight;

    std::function< void( ) > environmentUpdateFunction =
            std::bind( &updateFlightConditionsWithPerturbedState, bodies.at( "Vehicle" )->getFlightConditions( ), 0.0 );

    for( unsigned int i = 0; i < testTimes.size( ); i++ )
    {
        bodies.at( "Titan" )->setStateFromEphemeris( testTimes.at( i ) );
        bodies.at( "Titan" )->setCurrentRotationToLocalFrameFromEphemeris( testTimes.at( i ) );

        bodies.at( "Vehicle" )->setState( testStates.at( i ) );
        bodies.at( "Vehicle" )->getFlightConditions( )->updateConditions( testTimes.at( i ) );

        accelerationModel->updateMembers( testTimes.at( i ) );

        // Analytically
        aerodynamicAccelerationPartial->update( testTimes.at( i ) );
        partialsWrtBaseDensity.push_back( aerodynamicAccelerationPartial->wrtParameter( baseDensityAtmosphericParameter ) );
        partialsWrtScaleHeight.push_back( aerodynamicAccelerationPartial->wrtParameter( scaleHeightAtmosphericParameter ) );

        // Numerically
        testPartialsWrtBaseDensity.push_back( acceleration_partials::calculateAccelerationWrtParameterPartials(
                baseDensityAtmosphericParameter, accelerationModel, 1.0E-8, environmentUpdateFunction ) );
        testPartialsWrtScaleHeight.push_back( acceleration_partials::calculateAccelerationWrtParameterPartials(
                scaleHeightAtmosphericParameter, accelerationModel, 10, environmentUpdateFunction ) );
    }

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       TEST RESULTS OF SIMPLE PARAMETERS                    ////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    for( unsigned int i = 0; i < testTimes.size( ); i++ )
    {
        if( i == 0 )
        {
            BOOST_CHECK_SMALL( ( partialsWrtBaseDensity.at( i ) - testPartialsWrtBaseDensity.at( i ) ).norm( ), 1e-12 );
            BOOST_CHECK_SMALL( ( partialsWrtScaleHeight.at( i ) - testPartialsWrtScaleHeight.at( i ) ).norm( ), 1e-12 );
        }

        else
        {
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialsWrtBaseDensity.at( i ), testPartialsWrtBaseDensity.at( i ), 1.0E-8 );
            TUDAT_CHECK_MATRIX_CLOSE_FRACTION( partialsWrtScaleHeight.at( i ), testPartialsWrtScaleHeight.at( i ), 1.0E-6 );
        }
    }

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       CREATE PARAMETER OBJECTS (arc-wise)               ///////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    std::vector< double > arcStartTimes;
    for( unsigned int i = 1; i < testTimes.size( ); i++ )
    {
        arcStartTimes.push_back( testTimes.at( i ) - 60 * 60 );
    }

    // atmosphere base density parameter
    std::shared_ptr< ArcWiseExponentialAtmosphereParameter > arcwiseBaseDensityAtmosphericParameter =
            std::make_shared< ArcWiseExponentialAtmosphereParameter >(
                    std::dynamic_pointer_cast< aerodynamics::ExponentialAtmosphere >( bodies.at( "Titan" )->getAtmosphereModel( ) ),
                    estimatable_parameters::arc_wise_exponential_atmosphere_base_density,
                    arcStartTimes,
                    "Titan" );

    // atmosphere scale height parameter
    std::shared_ptr< ArcWiseExponentialAtmosphereParameter > arcwiseScaleHeightAtmosphericParameter =
            std::make_shared< ArcWiseExponentialAtmosphereParameter >(
                    std::dynamic_pointer_cast< aerodynamics::ExponentialAtmosphere >( bodies.at( "Titan" )->getAtmosphereModel( ) ),
                    estimatable_parameters::arc_wise_exponential_atmosphere_scale_height,
                    arcStartTimes,
                    "Titan" );

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////       EVALUATE PARTIALS                                  //////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    std::vector< Eigen::MatrixXd > partialsWrtArcWiseBaseDensity;
    std::vector< Eigen::MatrixXd > partialsWrtArcWiseScaleHeight;

    for( unsigned int i = 1; i < testTimes.size( ); i++ )
    {
        bodies.at( "Titan" )->setStateFromEphemeris( testTimes.at( i ) );
        bodies.at( "Titan" )->setCurrentRotationToLocalFrameFromEphemeris( testTimes.at( i ) );

        bodies.at( "Vehicle" )->setState( testStates.at( i ) );
        bodies.at( "Vehicle" )->getFlightConditions( )->updateConditions( testTimes.at( i ) );

        accelerationModel->updateMembers( testTimes.at( i ) );

        // Analytically
        aerodynamicAccelerationPartial->update( testTimes.at( i ) );
        partialsWrtArcWiseBaseDensity.push_back( aerodynamicAccelerationPartial->wrtParameter( arcwiseBaseDensityAtmosphericParameter ) );
        partialsWrtArcWiseScaleHeight.push_back( aerodynamicAccelerationPartial->wrtParameter( arcwiseScaleHeightAtmosphericParameter ) );
    }

    for( unsigned int i = 0; i < arcStartTimes.size( ); i++ )
    {
        for( int k = 0; k < 3; k++ )
        {
            BOOST_CHECK_CLOSE_FRACTION(
                    partialsWrtArcWiseBaseDensity.at( i ).col( i )( k ), testPartialsWrtBaseDensity.at( i + 1 )( k ), 1.0E-8 );
            BOOST_CHECK_CLOSE_FRACTION(
                    partialsWrtArcWiseScaleHeight.at( i ).col( i )( k ), testPartialsWrtScaleHeight.at( i + 1 )( k ), 1.0E-6 );
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
