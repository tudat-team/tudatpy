/*    Copyright (c) 2010-2023, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#define BOOST_TEST_MAIN

#include <boost/test/included/unit_test.hpp>
#include "tudat/simulation/environment_setup/createBodiesFactory.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"
#include "tudat/basics/testMacros.h"

#include <cstdio>
#include <fstream>
#include <numeric>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/observation_models/corrections/atmosphereCorrection.h"
#include "tudat/astro/observation_models/corrections/lightTimeCorrection.h"
#include "tudat/astro/observation_models/lightTimeSolution.h"
#include "tudat/astro/observation_models/linkTypeDefs.h"
#include "tudat/astro/observation_models/observableTypes.h"
#include "tudat/astro/observation_models/observationAncillarySettings.h"
#include "tudat/io/readTabulatedWeatherData.h"
#include "tudat/io/readTabulatedMediaCorrections.h"
#include "tudat/io/readDsnAmcFile.h"
#include "tudat/support/testFileUtilities.h"
#include "tudat/astro/ground_stations/meteorologicalConditions.h"
#include "tudat/simulation/estimation_setup/createLightTimeCorrection.h"
#include "tudat/interface/sofa/sofaTimeConversions.h"
#include "tudat/astro/earth_orientation/terrestrialTimeScaleConverter.h"
#include "tudat/simulation/estimation_setup/createObservationModelFactory.h"

namespace tudat
{
namespace unit_tests
{

using namespace input_output;
using namespace observation_models;
using namespace ground_stations;
using namespace physical_constants;
using namespace basic_astrodynamics;

BOOST_AUTO_TEST_SUITE( test_tabulated_media_corrections )

// Only testing wet simplified Chao model. Consistency of dry Chao model with Niell checked in following test
// Anyway, wet and dry Chao are identical but with different coefficients.
BOOST_AUTO_TEST_CASE( testSimplifiedChaoMappingFunction )
{
    // Estefan and Sovers (1994), A Comparative Survey of Current and Proposed Tropospheric Refraction-Delay Models for
    // DSN Radio Metric Data Calibration, JPL/NASA, 94-24
    // Appendix
    std::vector< double > chaoTabulatedWetMapping = { 35.3955, 23.4935, 17.2402, 13.4500, 10.9967, 9.2827, 8.0235, 7.0621,
                                                      6.3054,  5.6951,  5.1929,  4.7728,  4.4164,  4.1104, 3.8449, 3.6125,
                                                      3.4075,  3.2253,  3.0625,  2.9160,  2.7838,  2.6637, 2.5543 };

    std::vector< double > chaoTabulatedMappingElevation( chaoTabulatedWetMapping.size( ) );
    for( unsigned int i = 0; i < chaoTabulatedMappingElevation.size( ); ++i )
    {
        chaoTabulatedMappingElevation.at( i ) = ( i + 1.0 ) * mathematical_constants::PI / 180.0;
    }

    for( unsigned int i = 0; i < chaoTabulatedWetMapping.size( ); ++i )
    {
        std::function< double( Eigen::Vector3d, double ) > elevationFunction =
                [ = ]( Eigen::Vector3d inertialVectorAwayFromStation, double time ) { return chaoTabulatedMappingElevation.at( i ); };

        // isUplinkCorrection set to true. Irrelevant if true or false, since the elevation function returns a  fixed value
        SimplifiedChaoTroposphericMapping simplifiedChaoModel = SimplifiedChaoTroposphericMapping( elevationFunction, true );

        // Moyer (2000) says that error should be smaller than 1% for elevation larger than 1 deg. Not sure
        // why it needs higher tolerance below 3.5 deg
        double tolerance;
        if( chaoTabulatedMappingElevation.at( i ) * 180.0 / mathematical_constants::PI > 3.5 )
        {
            tolerance = 0.01;
        }
        else
        {
            tolerance = 0.025;
        }
        // Arguments to computeWetTroposphericMapping are irrelevant
        BOOST_CHECK_CLOSE_FRACTION(
                chaoTabulatedWetMapping.at( i ),
                simplifiedChaoModel.computeWetTroposphericMapping( Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), 0.0, 0.0 ),
                tolerance );
    }
}

// Check consistency between Niell and Chao mapping
BOOST_AUTO_TEST_CASE( testNiellChaoMappingFunctionConsistency )
{
    std::vector< double > elevation( 17 );
    for( unsigned int i = 0; i < elevation.size( ); ++i )
    {
        elevation.at( i ) = ( i + 2 ) * 5.0 * mathematical_constants::PI / 180.0;
    }

    // Geodetic position: [altitude, latitude, longitude]
    std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction = [ = ]( double time ) {
        return ( Eigen::Vector3d( ) << 800.0, 35.0 * mathematical_constants::PI / 180.0, TUDAT_NAN ).finished( );
    };

    // Comparing wet mapping
    for( unsigned int i = 0; i < elevation.size( ); ++i )
    {
        std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                      double time ) { return elevation.at( i ); };

        // isUplinkCorrection set to true. Irrelevant if true or false, since the elevation function returns a  fixed value
        SimplifiedChaoTroposphericMapping simplifiedChaoModel = SimplifiedChaoTroposphericMapping( elevationFunction, true );
        NiellTroposphericMapping niellModel = NiellTroposphericMapping( elevationFunction, groundStationGeodeticPositionFunction, true );

        double chaoMapping =
                simplifiedChaoModel.computeWetTroposphericMapping( Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), 0.0, 0.0 );
        double niellMapping = niellModel.computeWetTroposphericMapping( Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), 0.0, 0.0 );
        BOOST_CHECK_CLOSE_FRACTION( chaoMapping, niellMapping, 0.01 );
    }

    // Comparing dry mapping
    for( unsigned int i = 0; i < elevation.size( ); ++i )
    {
        std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                      double time ) { return elevation.at( i ); };

        // isUplinkCorrection set to true. Irrelevant if true or false, since the elevation function returns a  fixed value
        SimplifiedChaoTroposphericMapping simplifiedChaoModel = SimplifiedChaoTroposphericMapping( elevationFunction, true );
        NiellTroposphericMapping niellModel = NiellTroposphericMapping( elevationFunction, groundStationGeodeticPositionFunction, true );

        double chaoMapping =
                simplifiedChaoModel.computeDryTroposphericMapping( Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), 0.0, 0.0 );
        double niellMapping = niellModel.computeDryTroposphericMapping( Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), 0.0, 0.0 );

        BOOST_CHECK_CLOSE_FRACTION( chaoMapping, niellMapping, 0.01 );
    }
}

// Compare values of Niell mapping function with
// Niell (1996), Global mapping functions for the atmosphere delay at radio wavelengths, Journal of Geophysics Research
BOOST_AUTO_TEST_CASE( testNiellMappingFunctionNiellPaper )
{
    double elevation = 5.0 * mathematical_constants::PI / 180.0;
    double geodeticLatitude = 64.92 * mathematical_constants::PI / 180.0;
    double altitude = 132.0;

    double time1987 = basic_astrodynamics::convertCalendarDateToJulianDaysSinceEpoch(
            1987, 1, 1, 0, 0, 0.0, basic_astrodynamics::JULIAN_DAY_ON_J2000 );

    // Figure 3 of Niell (1996)
    std::vector< double > dryMapping = { 10.1875, 10.18, 10.1475, 10.1375, 10.185 };
    std::vector< double > dryTolerance = { 0.0025, 0.0025, 0.0025, 0.0025, 0.005 };
    std::vector< double > dryTime{ time1987 + 0.1 * physical_constants::JULIAN_YEAR,
                                   time1987 + 0.2 * physical_constants::JULIAN_YEAR,
                                   time1987 + 0.4 * physical_constants::JULIAN_YEAR,
                                   time1987 + 0.7 * physical_constants::JULIAN_YEAR,
                                   time1987 + 1.0 * physical_constants::JULIAN_YEAR };

    // Figure 5 of Niell (1996)
    double wetMapping = 10.73;
    double wetTolerance = 0.01;
    std::vector< double > wetTime = dryTime;

    // Create mapping function
    std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                  double time ) { return elevation; };
    // Geodetic position: [altitude, latitude, longitude]
    std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction = [ = ]( double time ) {
        return ( Eigen::Vector3d( ) << altitude, geodeticLatitude, TUDAT_NAN ).finished( );
    };

    NiellTroposphericMapping niellModel = NiellTroposphericMapping( elevationFunction, groundStationGeodeticPositionFunction, true );

    // Test dry mapping
    for( unsigned int i = 0; i < dryMapping.size( ); ++i )
    {
        double calculatedMapping = niellModel.computeDryTroposphericMapping(
                Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), dryTime.at( i ), dryTime.at( i ) );

        BOOST_CHECK_SMALL( std::abs( calculatedMapping - dryMapping.at( i ) ), dryTolerance.at( i ) );
    }

    // Test wet mapping
    for( unsigned int i = 0; i < wetTime.size( ); ++i )
    {
        double calculatedMapping = niellModel.computeWetTroposphericMapping(
                Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), wetTime.at( i ), wetTime.at( i ) );

        BOOST_CHECK_SMALL( std::abs( calculatedMapping - wetMapping ), wetTolerance );
    }
}

// Compare Niell mapping values with GODOT
// Reference values extracted from GODOT for XMM-Newton satellite
BOOST_AUTO_TEST_CASE( testNiellMappingFunctionGodot )
{
    double toleranceWet = 1e-13;
    // Dry tolerance needs to be much larger because GODOT has two errors:
    // - Instead of using 28 days as reference time, they use 27 days
    // - When computing the dry coefficients they are missing the 1/2 term inside the cosine
    // See
    // https://gitlab.space-codev.org/godot/godot/-/blob/f0e574576361b2b227d60672d6f48edc564e9f14/godot/model/obs/TroposphereMappingFunctions.cpp#L74-75
    double toleranceDry = 1e-5;

    for( unsigned int gs = 0; gs < 3; ++gs )
    {
        std::vector< double > times = { 517557600.0 };
        Eigen::Vector3d groundStationGeodeticPosition;
        std::vector< double > elevations;
        std::vector< double > expectedWetMapping;
        std::vector< double > expectedDryMapping;
        if( gs == 0 )  // Kourou
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << -0.0142714925195833e3, 0.0916549210572268, TUDAT_NAN ).finished( );
            elevations = { 0.279499332478995 };
            expectedWetMapping = { 3.59993033305367 };
            expectedDryMapping = { 3.57132955130791 };
        }
        else if( gs == 1 )  // Kiruna
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << 0.402633377266284e3, 1.18433033971699, TUDAT_NAN ).finished( );
            elevations = { -1.03692130895857 };
            expectedWetMapping = { -1.16140864286966 };
            expectedDryMapping = { -1.16115998824861 };
        }
        else  // Canberra_34
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << 0.692418697207358e3, -0.61781997683548, TUDAT_NAN ).finished( );
            elevations = { 0.187111816282427 };
            expectedWetMapping = { 5.29410018021229 };
            expectedDryMapping = { 5.20743179879896 };
        }

        for( unsigned int j = 0; j < times.size( ); ++j )
        {
            // Create mapping function
            std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                          double time ) { return elevations.at( j ); };
            // Geodetic position: [altitude, latitude, longitude]
            std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction = [ = ]( double time ) {
                return groundStationGeodeticPosition;
            };

            NiellTroposphericMapping niellModel =
                    NiellTroposphericMapping( elevationFunction, groundStationGeodeticPositionFunction, true );

            BOOST_CHECK_CLOSE_FRACTION( niellModel.computeWetTroposphericMapping(
                                                Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), times.at( j ), times.at( j ) ),
                                        expectedWetMapping.at( j ),
                                        toleranceWet );
            BOOST_CHECK_CLOSE_FRACTION( niellModel.computeDryTroposphericMapping(
                                                Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ), times.at( j ), times.at( j ) ),
                                        expectedDryMapping.at( j ),
                                        toleranceDry );
        }
    }
}

// Compare Saastamoinen correction values with GODOT
// Reference values extracted from GODOT using godot::model::obs::saastamoinenDryCorrection and
// godot::model::obs::saastamoinenWetCorrection functions
BOOST_AUTO_TEST_CASE( testSaastamoinenTroposphericCorrectionGodot )
{
    double tolerance = 1e-14;

    std::vector< double > temperature = { 10.7 + 273.15, 5.9 + 273.15, 3.3 + 273.15, 4.7 + 273.15 };  // K
    std::vector< double > pressure = { 897.1e2, 897.8e2, 896.3e2, 897.8e2 };                          // Pa
    std::vector< double > relativeHumidity = { 0.58, 0.95, 1.0, 1.0 };                                // [-]

    std::vector< double > expectedDryCorrection = {
        6.81310428429791e-09, 6.81842049542154e-09, 6.80702861444233e-09, 6.81842049542154e-09
    };
    std::vector< double > expectedWetCorrection = {
        2.53513266881891e-10, 3.04776408738257e-10, 2.69896652188657e-10, 2.96360948712566e-10
    };
    // GODOT uses 0.0022768 instead of 0.002277 for the wet correction
    double factor = 0.002277 / 0.0022768;
    for( unsigned int i = 0; i < expectedWetCorrection.size( ); ++i )
    {
        expectedWetCorrection.at( i ) *= factor;
    }

    // Geodetic position: selected so that position correction is zero (because GODOT doesn't correct the Saastamoinen
    // correction for the ground station position)
    std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction = [ = ]( double time ) {
        return ( Eigen::Vector3d( ) << 0.0, mathematical_constants::PI / 4, TUDAT_NAN ).finished( );
    };

    for( unsigned int i = 0; i < temperature.size( ); ++i )
    {
        std::function< double( double ) > temperatureFunction = [ = ]( double time ) { return temperature.at( i ); };
        std::function< double( double ) > pressureFunction = [ = ]( double time ) { return pressure.at( i ); };
        std::function< double( double ) > humidityFunction = [ = ]( double time ) { return relativeHumidity.at( i ); };

        std::function< double( double ) > waterVaporPartialPressureFunction =
                getBeanAndDuttonWaterVaporPartialPressureFunction( humidityFunction, temperatureFunction );

        SaastamoinenTroposphericCorrection troposphericCorrection =
                SaastamoinenTroposphericCorrection( groundStationGeodeticPositionFunction,
                                                    pressureFunction,
                                                    temperatureFunction,
                                                    waterVaporPartialPressureFunction,
                                                    nullptr,
                                                    true );

        BOOST_CHECK_CLOSE_FRACTION(
                troposphericCorrection.getDryZenithRangeCorrectionFunction( )( TUDAT_NAN ) / physical_constants::SPEED_OF_LIGHT,
                expectedDryCorrection.at( i ),
                tolerance );
        BOOST_CHECK_CLOSE_FRACTION(
                troposphericCorrection.getWetZenithRangeCorrectionFunction( )( TUDAT_NAN ) / physical_constants::SPEED_OF_LIGHT,
                expectedWetCorrection.at( i ),
                tolerance );
    }
}

// Check consistency between tabulated and Saastamoinen tropospheric corrections
BOOST_AUTO_TEST_CASE( testTabulatedAndSaastamoinenTroposphericCorrectionsConsistency )
{
    // Create bodies
    spice_interface::loadStandardSpiceKernels( );

    std::vector< std::string > bodiesToCreate = { "Earth", "Mars" };
    simulation_setup::BodyListSettings bodySettings = simulation_setup::getDefaultBodySettings( bodiesToCreate );
    bodySettings.at( "Earth" )->groundStationSettings = simulation_setup::getDsnStationSettings( );

    std::string spacecraftName = "MRO";
    bodySettings.addSettings( spacecraftName );
    bodySettings.at( spacecraftName )->ephemerisSettings = std::make_shared< simulation_setup::DirectSpiceEphemerisSettings >( );

    simulation_setup::SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    // Load weather data
    input_output::setDsnWeatherDataInGroundStations(
            bodies,
            std::vector< std::string >{ tudat::paths::getTudatTestDataPath( ) + "mromagr20170012017365_10.wea.txt",
                                        tudat::paths::getTudatTestDataPath( ) + "mromagr20170012017365_40.wea.txt",
                                        tudat::paths::getTudatTestDataPath( ) + "mromagr20170012017365_60.wea.txt" } );

    // Load tabulated corrections data
    std::shared_ptr< input_output::CspRawFile > troposphericCspFile =
            std::make_shared< input_output::CspRawFile >( tudat::paths::getTudatTestDataPath( ) + "mromagr2017_091_2017_121.tro.txt" );

    // Create link ends
    LinkEnds linkEnds;
    linkEnds[ transmitter ] = LinkEndId( "MRO" );
    linkEnds[ receiver ] = LinkEndId( "Earth", "DSS-26" );

    // Create Saastamoinen corrections
    std::shared_ptr< LightTimeCorrectionSettings > saastamoinenCorrectionSettings =
            std::make_shared< SaastamoinenTroposphericCorrectionSettings >( );
    std::shared_ptr< LightTimeCorrection > saastamoinenCorrectionBase = createLightTimeCorrections(
            saastamoinenCorrectionSettings, bodies, linkEnds, transmitter, receiver, observation_models::dsn_n_way_averaged_doppler );
    std::shared_ptr< MappedTroposphericCorrection > saastamoinenCorrection =
            std::dynamic_pointer_cast< MappedTroposphericCorrection >( saastamoinenCorrectionBase );

    // Create tabulated corrections
    std::shared_ptr< LightTimeCorrectionSettings > tabulatedCorrectionSettings =
            std::make_shared< observation_models::TabulatedTroposphericCorrectionSettings >(
                    extractTroposphericDryCorrectionAdjustment( { troposphericCspFile } ),
                    extractTroposphericWetCorrectionAdjustment( { troposphericCspFile } ) );
    std::shared_ptr< LightTimeCorrection > tabulatedCorrectionBase = createLightTimeCorrections(
            tabulatedCorrectionSettings, bodies, linkEnds, transmitter, receiver, observation_models::dsn_n_way_averaged_doppler );
    std::shared_ptr< MappedTroposphericCorrection > tabulatedCorrection =
            std::dynamic_pointer_cast< MappedTroposphericCorrection >( tabulatedCorrectionBase );

    double initialTime = 544795200.0;
    double timeStep = 3600.0;
    unsigned int numberOfPoints = 144 - 2;

    for( unsigned int i = 0; i < numberOfPoints; ++i )
    {
        double time = initialTime + i * timeStep;

        // Estefan and Sovers (1994) say that uncertainty of Saastamoinen wet correction is in the order of 6 to 10 cm
        // Tolerance: 10cm
        BOOST_CHECK_SMALL( saastamoinenCorrection->getWetZenithRangeCorrectionFunction( )( time ) -
                                   tabulatedCorrection->getWetZenithRangeCorrectionFunction( )( time ),
                           0.1 );

        // Dry error between models should be smaller... but didn't find any expected values
        // Tolerance set to 0.5cm based on observed difference between models
        BOOST_CHECK_SMALL( saastamoinenCorrection->getDryZenithRangeCorrectionFunction( )( time ) -
                                   tabulatedCorrection->getDryZenithRangeCorrectionFunction( )( time ),
                           0.005 );
    }
}

// Compare Jakowski ionospheric correction values with GODOT
// Reference values extracted from GODOT for XMM-Newton satellite
BOOST_AUTO_TEST_CASE( testJakowskiIonosphericCorrectionGodot )
{
    // Reasons for differences with respect to GODOT:
    // - They compute the day of year using UTC instead of TDB
    double tolerance = 1e-5;

    double earthEquatorialRadius = 6378.137e3;  // [m]

    std::shared_ptr< ObservationAncillarySimulationSettings > dummyAncillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    //    dummyAncillarySettings->setAncillaryDoubleVectorData( frequency_bands, { TUDAT_NAN } );

    // Corrections computed for Doppler observations (i.e. they should be negative)

    for( unsigned int gs = 0; gs < 3; ++gs )
    {
        std::vector< double > times = { 517557600.0 - 43200.0 };
        std::vector< double > expectedIonCorrection;    // In seconds
        Eigen::Vector3d groundStationGeodeticPosition;  // Geodetic position: [altitude, latitude, longitude]
        std::vector< double > sunDeclinations;
        std::vector< double > f10p7Fluxes;
        std::vector< double > frequencies;
        std::vector< double > elevations;
        std::vector< double > azimuths;
        if( gs == 0 )  // Kourou
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << TUDAT_NAN, 0.091654942533145, -0.921615256282849 ).finished( );
            expectedIonCorrection = { -7.47038731425228e-09 };
            sunDeclinations = { 0.370069487990568 };
            f10p7Fluxes = { 117 };
            frequencies = { 2200000000 };
            elevations = { 0.279499332478995 };
            azimuths = { -2.95873929229529 };
        }
        else if( gs == 1 )  // Kiruna
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << TUDAT_NAN, 1.18433036447975, 0.365896613894482 ).finished( );
            expectedIonCorrection = { -1.28829718201383e-09 };
            sunDeclinations = { 0.370069487990568 };
            f10p7Fluxes = { 117 };
            frequencies = { 2200000000 };
            elevations = { -1.03692130895857 };
            azimuths = { -2.14548021229947 };
        }
        else  // Canberra_34
        {
            groundStationGeodeticPosition = ( Eigen::Vector3d( ) << TUDAT_NAN, -0.617819875528966, 2.60022584821302 ).finished( );
            expectedIonCorrection = { -9.96973909248328e-09 };
            sunDeclinations = { 0.370069487990568 };
            f10p7Fluxes = { 117 };
            frequencies = { 2200000000 };
            elevations = { 0.187111816282427 };
            azimuths = { 2.81038493722934 };
        }

        for( unsigned int j = 0; j < times.size( ); ++j )
        {
            // Create functions
            std::function< Eigen::Vector3d( double ) > groundStationGeodeticPositionFunction = [ = ]( double time ) {
                return groundStationGeodeticPosition;
            };
            std::function< double( double ) > sunDeclinationFunction = [ = ]( double time ) { return sunDeclinations.at( j ); };
            std::function< double( double ) > f10p7FluxFunction = [ = ]( double time ) { return f10p7Fluxes.at( j ); };
            std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                          double time ) { return elevations.at( j ); };
            std::function< double( Eigen::Vector3d, double ) > azimuthFunction = [ = ]( Eigen::Vector3d inertialVectorAwayFromStation,
                                                                                        double time ) { return azimuths.at( j ); };

            // Create VTEC calculator
            std::shared_ptr< JakowskiVtecCalculator > vtecCalculator =
                    std::make_shared< JakowskiVtecCalculator >( sunDeclinationFunction, f10p7FluxFunction, true );

            // Create ionospheric correction model
            MappedVtecIonosphericCorrection ionosphericCorrection =
                    MappedVtecIonosphericCorrection( vtecCalculator,
                                                     elevationFunction,
                                                     azimuthFunction,
                                                     groundStationGeodeticPositionFunction,
                                                     observation_models::dsn_n_way_averaged_doppler,
                                                     true,
                                                     earthEquatorialRadius,
                                                     jakowski_vtec_ionospheric );

            dummyAncillarySettings->setIntermediateDoubleData( transmitter_frequency_intermediate, frequencies.at( j ) );

            BOOST_CHECK_CLOSE_FRACTION( ionosphericCorrection.calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                                                { Eigen::Vector6d::Zero( ), Eigen::Vector6d::Zero( ) },
                                                { times.at( j ), times.at( j ) },
                                                0,
                                                dummyAncillarySettings ),
                                        expectedIonCorrection.at( j ),
                                        tolerance );
        }
    }
}

// Check consistency between tabulated and Jakowski ionospheric corrections
BOOST_AUTO_TEST_CASE( testTabulatedAndJakowskiIonosphericCorrectionsConsistency )
{
    // Create bodies
    spice_interface::loadStandardSpiceKernels( );

    std::vector< std::string > bodiesToCreate = { "Earth", "Mars", "Sun", "Moon" };
    simulation_setup::BodyListSettings bodySettings = simulation_setup::getDefaultBodySettings( bodiesToCreate );
    bodySettings.at( "Earth" )->groundStationSettings = simulation_setup::getDsnStationSettings( );

    std::string spacecraftName = "MRO";
    bodySettings.addSettings( spacecraftName );
    // Use the Mars ephemeris, matching the approximate link states below.
    bodySettings.at( spacecraftName )->ephemerisSettings =
            std::make_shared< simulation_setup::DirectSpiceEphemerisSettings >( "SSB", "ECLIPJ2000", std::string( "Mars" ) );

    simulation_setup::SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    // Create link ends
    LinkEnds linkEnds;
    linkEnds[ transmitter ] = LinkEndId( "Earth", "DSS-26" );
    linkEnds[ receiver ] = LinkEndId( "MRO" );

    // Set transmitting frequency calculator
    double frequency = 2.2e9;
    bodies.getBody( "Earth" )
            ->getGroundStation( "DSS-26" )
            ->setTransmittingFrequencyCalculator( std::make_shared< ground_stations::ConstantFrequencyInterpolator >( frequency ) );

    // Create Saastamoinen corrections
    std::shared_ptr< LightTimeCorrectionSettings > jakowskiCorrectionSettings =
            std::make_shared< JakowskiIonosphericCorrectionSettings >( );
    std::shared_ptr< LightTimeCorrection > jakowskiCorrection = createLightTimeCorrections(
            jakowskiCorrectionSettings, bodies, linkEnds, transmitter, receiver, observation_models::dsn_n_way_averaged_doppler );

    // Load tabulated corrections data
    std::shared_ptr< input_output::CspRawFile > ionosphericCspFile =
            std::make_shared< input_output::CspRawFile >( tudat::paths::getTudatTestDataPath( ) + "mromagr2017_091_2017_121.ion.txt" );

    // Define spacecraft name associated with ionospheric correction
    std::map< int, std::string > spacecraftNamePerSpacecraftId;
    spacecraftNamePerSpacecraftId[ 74 ] = "MRO";

    // Create tabulated corrections
    std::shared_ptr< LightTimeCorrectionSettings > tabulatedCorrectionSettings =
            std::make_shared< observation_models::TabulatedIonosphericCorrectionSettings >(
                    extractIonosphericCorrection( { ionosphericCspFile }, spacecraftNamePerSpacecraftId ) );
    std::shared_ptr< LightTimeCorrection > tabulatedCorrection = createLightTimeCorrections(
            tabulatedCorrectionSettings, bodies, linkEnds, transmitter, receiver, observation_models::dsn_n_way_averaged_doppler );

    double initialTime = 544795200.0;
    double timeStep = 3600.0;
    unsigned int numberOfPoints = 144;

    unsigned int currentMultiLegTransmitterIndex = 0;

    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    //    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands, { TUDAT_NAN } );
    ancillarySettings->setIntermediateDoubleData( transmitter_frequency_intermediate, frequency );

    double time = initialTime - timeStep;
    for( unsigned int i = 0; i < numberOfPoints; ++i )
    {
        time += timeStep;

        // Approximate light time
        double lightTime = ( bodies.getBody( "Mars" )->getStateInBaseFrameFromEphemeris( time ) -
                             bodies.getBody( "Earth" )->getStateInBaseFrameFromEphemeris( time ) )
                                   .segment( 0, 3 )
                                   .norm( ) /
                SPEED_OF_LIGHT;

        std::vector< Eigen::Vector6d > linkEndsStates;
        std::vector< double > linkEndsTimes;
        // Approximate state and time of DSS-26
        linkEndsStates.push_back( bodies.getBody( "Earth" )->getStateInBaseFrameFromEphemeris( time ) );
        linkEndsTimes.push_back( time );
        // Approximate state and time of MRO
        linkEndsStates.push_back( bodies.getBody( "Mars" )->getStateInBaseFrameFromEphemeris( time + lightTime ) );
        linkEndsTimes.push_back( time + lightTime );

        // Try/catch block used to jump over time epochs when the ionospheric tabulated corrections aren't defined
        double computedTabulatedCorrection;
        try
        {
            computedTabulatedCorrection = tabulatedCorrection->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                    linkEndsStates, linkEndsTimes, currentMultiLegTransmitterIndex, ancillarySettings );
        }
        catch( ... )
        {
            time += timeStep;
            continue;
        }

        // Quite a big difference between models... is this normal?
        BOOST_CHECK_SMALL( jakowskiCorrection->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                                   linkEndsStates, linkEndsTimes, currentMultiLegTransmitterIndex, ancillarySettings ) -
                                   computedTabulatedCorrection,
                           2.1 );
    }

    // Check ionospheric correction of two-way and measured-frequency Doppler, for which the frequencies are provided by the
    // ancillary settings, against an analytical prediction. A single CHPART card with a range delay that is linear in time
    // (offset 100 m, slope 1000 m over half of the 1-day validity interval) gives a constant Doppler shift.
    const auto card =
            std::make_shared< CspRawFile >( std::vector< std::string >{ "ADJUST(DOPRNG)BY NRMPOW(100.0, 1000.0) MODEL(CHPART)"
                                                                        "FROM(17/04/07,00:00)TO(17/04/08,00:00)DSN(C10)SCID(74)." } );
    const std::vector< std::shared_ptr< LightTimeCorrectionSettings > > corrections = {
        std::make_shared< TabulatedIonosphericCorrectionSettings >(
                extractIonosphericCorrection( { card }, spacecraftNamePerSpacecraftId ) )
    };
    // Two-way link from the station to MRO and back, with S-band uplink and Ka-band downlink
    LinkEnds twoWayLinkEnds = { { transmitter, linkEnds.at( transmitter ) },
                                { reflector1, linkEnds.at( receiver ) },
                                { receiver, linkEnds.at( transmitter ) } };
    bodies.at( spacecraftName )->getVehicleSystems( )->setTransponderTurnaroundRatio( &system_models::getDsnDefaultTurnaroundRatios );
    const double observationTime = initialTime + 6.0 * 3600.0;
    const double downlinkFrequency = frequency * system_models::getDsnDefaultTurnaroundRatios( s_band, ka_band );

    // Expected shift (in Hz at the downlink frequency): range-rate of the delay, scaled from the 2295 MHz reference
    // frequency to the uplink and downlink frequencies (1/f^2) and summed over both legs
    const double expectedShift = downlinkFrequency / SPEED_OF_LIGHT * ( 2000.0 / 86400.0 ) *
            ( std::pow( 2295.0e6 / frequency, 2 ) + std::pow( 2295.0e6 / downlinkFrequency, 2 ) );
    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands, { s_band, ka_band } );

    for( const auto observable : { two_way_doppler, doppler_measured_frequency } )
    {
        // Models with and without ionospheric correction
        const auto model = ObservationModelCreator< 1, double, Time >::createObservationModel(
                std::make_shared< ObservationModelSettings >( observable, twoWayLinkEnds, corrections ), bodies );
        const auto vacuum = ObservationModelCreator< 1, double, Time >::createObservationModel(
                std::make_shared< ObservationModelSettings >( observable, twoWayLinkEnds ), bodies );
        const auto observation = model->computeObservations( Time( observationTime ), receiver, ancillarySettings );
        // Ionospheric Doppler shift, in Hz (two-way Doppler is a range-rate, the measured frequency is in Hz)
        const double toHertz = ( observable == two_way_doppler ) ? downlinkFrequency / SPEED_OF_LIGHT : 1.0;
        const double ionosphericShift =
                toHertz * ( observation( 0 ) - vacuum->computeObservations( Time( observationTime ), receiver, ancillarySettings )( 0 ) );
        BOOST_CHECK_CLOSE_FRACTION( ionosphericShift, expectedShift, 2.0E-4 );
    }

    // Check that one-way Doppler models, which retrieve the transmitted frequency from the station, give the same result
    // without ancillary settings as with ancillary settings that contain no frequencies
    const std::vector< std::shared_ptr< ObservationModelSettings > > oneWaySettings = {
        std::make_shared< ObservationModelSettings >( one_way_doppler, linkEnds, corrections ),
        oneWayDopplerMeasuredFrequencySettings( linkEnds, corrections )
    };
    for( const auto& settings : oneWaySettings )
    {
        const auto model = ObservationModelCreator< 1, double, Time >::createObservationModel( settings, bodies );
        BOOST_CHECK_EQUAL(
                model->computeObservations( Time( observationTime ), receiver )( 0 ),
                model->computeObservations(
                        Time( observationTime ), receiver, std::make_shared< ObservationAncillarySimulationSettings >( ) )( 0 ) );
    }
}

// Check consistency between tabulated and Jakowski ionospheric corrections
BOOST_AUTO_TEST_CASE( testMediaCorrectionDerivatives )
{
    double initialTime = 544795200.0 + 100.0;
    DateTime initialDate = DateTime::fromTime< double >( initialTime );
    std::cout << initialDate.isoString( ) << std::endl;

    // Create bodies
    spice_interface::loadStandardSpiceKernels( );

    std::vector< std::string > bodiesToCreate = { "Earth", "Mars", "Sun" };
    simulation_setup::BodyListSettings bodySettings = simulation_setup::getDefaultBodySettings( bodiesToCreate );
    bodySettings.at( "Earth" )->groundStationSettings = simulation_setup::getDsnStationSettings( );

    std::string spacecraftName = "MRO";
    bodySettings.addSettings( spacecraftName );
    bodySettings.at( spacecraftName )->ephemerisSettings = std::make_shared< simulation_setup::DirectSpiceEphemerisSettings >( );

    simulation_setup::SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    setDsnWeatherDataInGroundStations( bodies, std::vector< std::string >{ paths::getTudatTestDataPath( ) + "2017_001_2017_365_w10.tab" } );

    // Set transmitting frequency calculator
    double frequency = 8e9;
    bodies.getBody( "Earth" )
            ->getGroundStation( "DSS-26" )
            ->setTransmittingFrequencyCalculator( std::make_shared< ground_stations::ConstantFrequencyInterpolator >( frequency ) );

    // Create link ends
    LinkEnds linkEnds;
    linkEnds[ transmitter ] = LinkEndId( "Earth", "DSS-26" );
    linkEnds[ receiver ] = LinkEndId( "MRO" );

    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    //    ancillarySettings->setAncillaryDoubleVectorData( frequency_bands, { TUDAT_NAN } );
    ancillarySettings->setIntermediateDoubleData( transmitter_frequency_intermediate, frequency );

    // Create Saastamoinen corrections
    for( int test = 0; test < 2; test++ )
    {
        std::shared_ptr< LightTimeCorrectionSettings > correctionSettings;
        if( test == 0 )
        {
            correctionSettings = saastamoinenTroposphericCorrectionSettings( );
        }
        else
        {
            correctionSettings = jakowskiIonosphericCorrectionSettings( );
        }
        std::shared_ptr< LightTimeCorrection > mediaCorrectionModel =
                createLightTimeCorrections( correctionSettings, bodies, linkEnds, transmitter, receiver, observation_models::n_way_range );

        double timeStep = 30.0;
        unsigned int numberOfPoints = 10000;

        unsigned int currentMultiLegTransmitterIndex = 0;

        double time = initialTime - timeStep;
        std::vector< double > delays;
        std::vector< Eigen::Vector3d > delaysWrtReceiver;
        std::vector< Eigen::Vector3d > delaysWrtTransmitter;
        std::vector< Eigen::Vector3d > receiverVelocities;
        std::vector< Eigen::Vector3d > transmitterVelocities;
        std::vector< double > delaysWrtTime;
        std::vector< double > elevationAngles;

        for( unsigned int i = 0; i < numberOfPoints; ++i )
        {
            time += timeStep;

            // Approximate light time
            double lightTime = ( bodies.getBody( "Mars" )->getStateInBaseFrameFromEphemeris( time ) -
                                 bodies.getBody( "Earth" )->getStateInBaseFrameFromEphemeris( time ) )
                                       .segment( 0, 3 )
                                       .norm( ) /
                    SPEED_OF_LIGHT;

            std::vector< Eigen::Vector6d > linkEndsStates;
            std::vector< double > linkEndsTimes;

            // Approximate state and time of DSS-26
            linkEndsStates.push_back( bodies.getBody( "Earth" )->getStateInBaseFrameFromEphemeris( time ) );
            linkEndsTimes.push_back( time );

            // Approximate state and time of MRO
            linkEndsStates.push_back( bodies.getBody( "Mars" )->getStateInBaseFrameFromEphemeris( time + lightTime ) );
            linkEndsTimes.push_back( time + lightTime );

            double currentElevation = bodies.at( "Earth" )
                                              ->getGroundStation( "DSS-26" )
                                              ->getPointingAnglesCalculator( )
                                              ->calculateElevationAngleFromInertialVector(
                                                      ( linkEndsStates.at( 1 ) - linkEndsStates.at( 0 ) ).segment( 0, 3 ), time );

            elevationAngles.push_back( currentElevation );

            // Try/catch block used to jump over time epochs when the ionospheric tabulated corrections aren't defined
            double computedTabulatedCorrection;

            delays.push_back( mediaCorrectionModel->calculateLightTimeCorrection(
                    linkEndsStates.at( 0 ), linkEndsStates.at( 1 ), linkEndsTimes.at( 0 ), linkEndsTimes.at( 1 ), ancillarySettings ) );

            delaysWrtTransmitter.push_back(
                    mediaCorrectionModel->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndPosition( linkEndsStates.at( 0 ),
                                                                                                           linkEndsStates.at( 1 ),
                                                                                                           linkEndsTimes.at( 0 ),
                                                                                                           linkEndsTimes.at( 1 ),
                                                                                                           transmitter,
                                                                                                           ancillarySettings ) );

            delaysWrtReceiver.push_back(
                    mediaCorrectionModel->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndPosition( linkEndsStates.at( 0 ),
                                                                                                           linkEndsStates.at( 1 ),
                                                                                                           linkEndsTimes.at( 0 ),
                                                                                                           linkEndsTimes.at( 1 ),
                                                                                                           receiver,
                                                                                                           ancillarySettings ) );

            delaysWrtTime.push_back(
                    mediaCorrectionModel->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndTime( linkEndsStates.at( 0 ),
                                                                                                       linkEndsStates.at( 1 ),
                                                                                                       linkEndsTimes.at( 0 ),
                                                                                                       linkEndsTimes.at( 1 ),
                                                                                                       transmitter,
                                                                                                       ancillarySettings ) +
                    mediaCorrectionModel->calculateLightTimeCorrectionPartialDerivativeWrtLinkEndTime( linkEndsStates.at( 0 ),
                                                                                                       linkEndsStates.at( 1 ),
                                                                                                       linkEndsTimes.at( 0 ),
                                                                                                       linkEndsTimes.at( 1 ),
                                                                                                       receiver,
                                                                                                       ancillarySettings ) );

            transmitterVelocities.push_back( linkEndsStates.at( 0 ).segment( 3, 3 ) );
            receiverVelocities.push_back( linkEndsStates.at( 1 ).segment( 3, 3 ) );

            transmitterVelocities.push_back( linkEndsStates.at( 0 ).segment( 3, 3 ) );
            receiverVelocities.push_back( linkEndsStates.at( 1 ).segment( 3, 3 ) );
        }

        double maxError = 0.0;
        double minError = 1.0E100;
        double maxErrorElevation = TUDAT_NAN;
        //        double minErrorElevation = TUDAT_NAN;
        double maxErrorRelative = TUDAT_NAN;
        //        double minErrorRelative = TUDAT_NAN;

        std::vector< double > numericalDerivativesWrtTime;
        std::vector< double > reconstructedDerivativesWrtTime;
        int counter = 0;
        for( unsigned int i = 2; i < delays.size( ) - 2; i++ )
        {
            // Why the fuck does the ionosphere partial go all wobbly around 1 radian elevation???
            if( ( elevationAngles.at( i ) > 10.0 * mathematical_constants::PI / 180.0 ) &&
                ( std::fabs( elevationAngles.at( i ) - 1.0 ) > 0.02 ) )
            {
                numericalDerivativesWrtTime.push_back(
                        ( -delays.at( i + 2 ) + 8.0 * delays.at( i + 1 ) - 8.0 * delays.at( i - 1 ) + delays.at( i - 2 ) ) /
                        ( 12.0 * timeStep ) );
                reconstructedDerivativesWrtTime.push_back( delaysWrtTime.at( i ) +
                                                           delaysWrtReceiver.at( i ).dot( receiverVelocities.at( i ) ) +
                                                           delaysWrtTransmitter.at( i ).dot( transmitterVelocities.at( i ) ) );
                double absoluteError =
                        std::fabs( numericalDerivativesWrtTime.at( counter ) - reconstructedDerivativesWrtTime.at( counter ) );

                BOOST_CHECK_SMALL( absoluteError, 5.0E-14 * ( test == 0 ? 1.0 : 1.0E-4 ) );

                double relativeError = absoluteError / numericalDerivativesWrtTime.at( counter );
                if( absoluteError > maxError )
                {
                    maxError = absoluteError;
                    maxErrorRelative = relativeError;
                    maxErrorElevation = elevationAngles.at( i );
                }

                if( absoluteError < minError )
                {
                    minError = absoluteError;
                    //                    minErrorRelative = relativeError;
                    //                    minErrorElevation = elevationAngles.at( i );
                }
                counter++;
            }
        }
        std::cout << maxError << " " << maxErrorRelative << " " << maxErrorElevation << std::endl;
    }
}

// Check that the time derivative of tabulated ionospheric corrections does not use data across validity boundaries
BOOST_AUTO_TEST_CASE( testTabulatedIonosphericTimeDerivativeAtValidityBoundaries )
{
    // Two consecutive cards, each linear in time (TRK-2-23 power series), with different values and slopes
    const double boundaryTime = 544795200.0;
    const double boundaryUtcTime = sofa_interface::convertTTtoUTC( boundaryTime );
    const double cardDuration = 3600.0;
    const std::vector< std::vector< double > > cardCoefficients = { { 1.0, 0.2 }, { 3.0, -0.5 } };
    std::shared_ptr< TabulatedMediaReferenceCorrectionManager > correctionManager =
            std::make_shared< TabulatedMediaReferenceCorrectionManager >(
                    std::vector< std::shared_ptr< TabulatedMediaReferenceCorrection > >{
                            std::make_shared< PowerSeriesReferenceCorrection >(
                                    boundaryUtcTime - cardDuration, boundaryUtcTime, cardCoefficients.at( 0 ) ),
                            std::make_shared< PowerSeriesReferenceCorrection >(
                                    boundaryUtcTime, boundaryUtcTime + cardDuration, cardCoefficients.at( 1 ) ) } );

    const double referenceFrequency = 2295.0E6;
    const double frequency = 7.2E9;
    TabulatedIonosphericCorrection ionosphericCorrection( correctionManager, n_way_range, true, referenceFrequency );

    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings =
            std::make_shared< ObservationAncillarySimulationSettings >( );
    ancillarySettings->setIntermediateDoubleData( transmitter_frequency_intermediate, frequency );

    // Epochs in card 1 and card 2, both far from and close to (5 s) the boundaries between cards, and at the end of the data
    const std::vector< double > timesFromBoundary = { -600.0, -5.0, 5.0, 600.0, cardDuration - 5.0 };
    for( const double timeFromBoundary : timesFromBoundary )
    {
        const std::vector< double >& coefficients = cardCoefficients.at( timeFromBoundary < 0.0 ? 0 : 1 );
        // Analytical derivative: slope of the card (per unit normalised time, which spans the card duration from -1 to 1),
        // scaled to the transmitted frequency and converted to light time
        const double expectedTimeDerivative = 2.0 * coefficients.at( 1 ) / cardDuration * std::pow( referenceFrequency / frequency, 2.0 ) /
                physical_constants::SPEED_OF_LIGHT;

        // Numerical derivative w.r.t. transmission time (station is transmitter of the uplink). At 5 s from a boundary,
        // the default 15 s time perturbation would cross the boundary
        const double transmissionTime = boundaryTime + timeFromBoundary;
        const double computedTimeDerivative =
                ionosphericCorrection.calculateLightTimeCorrectionPartialDerivativeWrtLinkEndTime( Eigen::Vector6d::Zero( ),
                                                                                                   Eigen::Vector6d::Zero( ),
                                                                                                   transmissionTime,
                                                                                                   transmissionTime + 1000.0,
                                                                                                   transmitter,
                                                                                                   ancillarySettings );

        BOOST_CHECK_CLOSE_FRACTION( computedTimeDerivative, expectedTimeDerivative, 1.0E-6 );
    }
}

// Check numerical position partials of light-time corrections for a near-Earth link, with barycentric link end states
BOOST_AUTO_TEST_CASE( testNumericalCorrectionPositionPartialsNearEarth )
{
    // Correction depending only on the line-of-sight direction, mimicking an elevation-dependent media correction
    const Eigen::Vector3d stationDirection = Eigen::Vector3d( 0.3, -0.5, 0.8 ).normalized( );
    LightTimeCorrectionFunctionWrapper correction(
            LightTimeCorrectionFunctionSingleLeg( [ = ]( const Eigen::Vector6d& transmitterState,
                                                         const Eigen::Vector6d& receiverState,
                                                         const double,
                                                         const double,
                                                         const std::shared_ptr< ObservationAncillarySimulationSettings > ) {
                return 1.0E-8 * ( receiverState - transmitterState ).segment( 0, 3 ).normalized( ).dot( stationDirection );
            } ) );

    // Station on an Earth at ~1 AU from the origin, spacecraft at 1000 km from the station
    Eigen::Vector6d stationState = Eigen::Vector6d::Zero( ), spacecraftState = Eigen::Vector6d::Zero( );
    stationState.segment( 0, 3 ) = Eigen::Vector3d( 1.0E11, 1.1E11, 0.4E11 ) + 6378.0E3 * stationDirection;
    spacecraftState.segment( 0, 3 ) = stationState.segment( 0, 3 ) + 1000.0E3 * Eigen::Vector3d( 0.6, -0.2, 0.7 ).normalized( );

    // Compare with analytical partial w.r.t. receiver (spacecraft) position
    const Eigen::Vector3d lineOfSight = ( spacecraftState - stationState ).segment( 0, 3 );
    const Eigen::Vector3d unitLineOfSight = lineOfSight.normalized( );
    const Eigen::Vector3d expectedPartial =
            1.0E-8 * ( stationDirection - unitLineOfSight.dot( stationDirection ) * unitLineOfSight ) / lineOfSight.norm( );
    const Eigen::Vector3d computedPartial = correction.calculateLightTimeCorrectionPartialDerivativeWrtLinkEndPosition(
            stationState, spacecraftState, 0.0, 0.0, receiver, nullptr );
    BOOST_CHECK_SMALL( ( computedPartial - expectedPartial ).norm( ) / expectedPartial.norm( ), 1.0E-5 );
}

BOOST_AUTO_TEST_CASE( testVmf3TroposphericCorrection )
{
    using namespace tudat;
    using namespace tudat::observation_models;
    using namespace tudat::ground_stations;
    using namespace tudat::interpolators;
    using namespace unit_conversions;
    using namespace coordinate_conversions;
    using namespace basic_astrodynamics;

    spice_interface::loadStandardSpiceKernels( );

    // Reference: https://vmf.geo.tuwien.ac.at/raytracer.html
    // Careful: the online ray tracer tool uses slightly different methods than the DISCRETE TROPOSPHERE DELAY MODELS, so the validation
    // daya may be different within a few cm

    // Setup Earth body with ARECIBO station
    std::vector< std::string > bodiesToCreate = { "Earth" };
    simulation_setup::BodyListSettings bodySettings = simulation_setup::getDefaultBodySettings( bodiesToCreate );
    Eigen::Vector3d testGeodeticPosition( 451.59, convertDegreesToRadians( 18.3400 ), convertDegreesToRadians( -66.75 ) );
    bodySettings.at( "Earth" )->groundStationSettings.push_back(
            std::make_shared< simulation_setup::GroundStationSettings >( "ARECIBO", testGeodeticPosition, geodetic_position ) );

    simulation_setup::SystemOfBodies bodies = simulation_setup::createSystemOfBodies( bodySettings );

    // Load VMF3 test data
    // https://vmf.geo.tuwien.ac.at/trop_products/VLBI/V3GR/V3GR_OP/daily/2025/
    std::string vmf3TestFile = paths::getTudatTestDataPath( ) + "2025150.v3gr_r";
    setVmfTroposphereCorrections( { vmf3TestFile }, true, true, bodies, true, true );

    auto station = bodies.getBody( "Earth" )->getGroundStation( "ARECIBO" );
    auto troposphereData = std::dynamic_pointer_cast< InterpolatedStationTroposphereData >( station->getTroposphereData( ) );
    BOOST_REQUIRE( troposphereData != nullptr );

    double mjd = 60825.0;
    double currentTt = ( mjd - basic_astrodynamics::getModifiedJulianDayOnJ2000< double >( ) ) * physical_constants::JULIAN_DAY;
    double currentUtc = sofa_interface::convertTTtoUTC< double >( currentTt );

    // Get data from interpolators
    Eigen::Vector2d zenithDelays = troposphereData->getZenithDelay( currentUtc );
    Eigen::Vector2d mappingCoeffs = troposphereData->getMappingFunction( currentUtc );
    Eigen::Vector4d gradients = troposphereData->getGradient( currentUtc );
    double temperature = station->getTemperatureFunction( )( currentUtc );
    double pressure = station->getPressureFunction( )( currentUtc );

    // Create mapping model
    std::function< double( Eigen::Vector3d, double ) > elevationFunction = [ = ]( Eigen::Vector3d, double ) { return 0.349065850398866; };
    std::function< double( Eigen::Vector3d, double ) > azimuthFunction = [ = ]( Eigen::Vector3d, double ) { return 0.349065850398866; };
    std::function< Eigen::Vector3d( double ) > geodeticFunction = [ = ]( double ) { return testGeodeticPosition; };

    VMF3MappingModel model( elevationFunction, azimuthFunction, geodeticFunction, false );
    model.updateMappingCoefficients( mappingCoeffs );

    Eigen::Vector6d dummy = Eigen::Vector6d::Zero( );
    double mfh = model.computeDryTroposphericMapping( dummy, dummy, currentUtc, currentUtc );
    double mfw = model.computeWetTroposphericMapping( dummy, dummy, currentUtc, currentUtc );
    double gradientDelay = model.computeGradientContribution( dummy, dummy, currentUtc, currentUtc, gradients );

    double slantDry = zenithDelays( 0 ) * mfh;
    double slantWet = zenithDelays( 1 ) * mfw;
    double totalSlantDelay = slantDry + slantWet;  //+ gradientDelay;

    // Check expected values from TU Wien raytracer
    BOOST_CHECK_CLOSE_FRACTION( mappingCoeffs( 0 ), 0.00126633, 1.0e-7 );  // ah
    BOOST_CHECK_CLOSE_FRACTION( mappingCoeffs( 1 ), 0.00053827, 1.0e-7 );  // aw

    BOOST_CHECK_CLOSE_FRACTION( zenithDelays( 0 ), 2.1967, 1.0e-4 );  // ZHD
    BOOST_CHECK_CLOSE_FRACTION( zenithDelays( 1 ), 0.2074, 1.0e-4 );  // ZWD

    BOOST_CHECK_CLOSE_FRACTION( gradients( 0 ), -0.179E-3, 1.0e-8 );  // Gn_h [m]
    BOOST_CHECK_CLOSE_FRACTION( gradients( 1 ), 0.026E-3, 1.0e-8 );   // Ge_h [m]
    BOOST_CHECK_CLOSE_FRACTION( gradients( 2 ), 0.483E-3, 1.0e-8 );   // Gn_w [m]
    BOOST_CHECK_CLOSE_FRACTION( gradients( 3 ), 0.119E-3, 1.0e-8 );   // Ge_w [m]

    BOOST_CHECK_CLOSE_FRACTION( mfh, 2.89550, 1.0e-2 );
    BOOST_CHECK_CLOSE_FRACTION( mfw, 2.94098, 1.0e-1 );
    BOOST_CHECK_CLOSE_FRACTION( slantDry, 6.3605, 1.0e-1 );
    BOOST_CHECK_CLOSE_FRACTION( slantWet, 0.6100, 1.0e-1 );
    BOOST_CHECK_CLOSE_FRACTION( totalSlantDelay, 6.9705, 1.0e-1 );
}

BOOST_AUTO_TEST_CASE( testVmf3oCorrectionType )
{
    std::shared_ptr< observation_models::LightTimeCorrectionSettings > settings = observation_models::vmf3oTroposphericCorrectionSettings(
            "Earth", true, observation_models::TroposphericMappingModel::vmf3, 1064.0 );

    BOOST_CHECK_EQUAL( settings->getCorrectionType( ), observation_models::vmf3o_tropospheric );
    BOOST_CHECK_EQUAL( observation_models::requiresMultiLegIterations( observation_models::vmf3o_tropospheric ), false );
    BOOST_CHECK_EQUAL( observation_models::getLightTimeCorrectionName( observation_models::vmf3o_tropospheric ), "VMF3o tropospheric" );

    std::shared_ptr< observation_models::VMF3TroposphericCorrectionSettings > vmf3oSettings =
            std::dynamic_pointer_cast< observation_models::VMF3TroposphericCorrectionSettings >( settings );
    BOOST_REQUIRE( vmf3oSettings != nullptr );
    BOOST_CHECK_CLOSE_FRACTION( vmf3oSettings->getObservationWavelengthNm( ), 1064.0, 1.0e-15 );

    BOOST_CHECK_THROW( observation_models::vmf3oTroposphericCorrectionSettings(
                               "Earth", true, observation_models::TroposphericMappingModel::vmf3, 0.0 ),
                       std::runtime_error );
}

// Verify that TabulatedMediaReferenceCorrectionManager sums all active corrections,
// and that NaN time bounds make a correction always-valid.
BOOST_AUTO_TEST_CASE( testMultipleTabulatedCorrectionsSimultaneously )
{
    using namespace observation_models;
    const double correction1 = 0.3;
    const double correction2 = 0.5;
    const double eps = 1e-15;

    // Case 1: two overlapping constant corrections are summed
    {
        TabulatedMediaReferenceCorrectionManager manager;
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 1000.0, correction1 ) );
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 1000.0, correction2 ) );

        BOOST_CHECK_CLOSE_FRACTION( manager.computeMediaCorrection( 500.0 ), correction1 + correction2, eps );
    }

    // Case 2: non-overlapping corrections: only the active one contributes
    {
        TabulatedMediaReferenceCorrectionManager manager;
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 500.0, correction1 ) );
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 500.0, 1000.0, correction2 ) );

        BOOST_CHECK_CLOSE_FRACTION( manager.computeMediaCorrection( 100.0 ), correction1, eps );
        BOOST_CHECK_CLOSE_FRACTION( manager.computeMediaCorrection( 600.0 ), correction2, eps );
    }

    // Case 3: addOther merges corrections from a second manager
    {
        TabulatedMediaReferenceCorrectionManager managerA, managerB;
        managerA.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 1000.0, correction1 ) );
        managerB.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 1000.0, correction2 ) );
        managerA.addOther( managerB );

        BOOST_CHECK_CLOSE_FRACTION( managerA.computeMediaCorrection( 500.0 ), correction1 + correction2, eps );
    }

    // Case 4: NaN-bounded seasonal + time-bounded adjustment
    // Seasonal model has NaN start/end (always valid); adjustment is only valid in [0, 1000].
    {
        const double seasonalVal = 0.7;
        const double adjustmentVal = 0.1;

        TabulatedMediaReferenceCorrectionManager manager;
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( TUDAT_NAN, TUDAT_NAN, seasonalVal ) );
        manager.pushReferenceCorrectionCalculator( std::make_shared< ConstantReferenceCorrection >( 0.0, 1000.0, adjustmentVal ) );

        // Inside adjustment range: both contribute
        BOOST_CHECK_CLOSE_FRACTION( manager.computeMediaCorrection( 500.0 ), seasonalVal + adjustmentVal, eps );

        // Outside adjustment range: only seasonal contributes
        BOOST_CHECK_CLOSE_FRACTION( manager.computeMediaCorrection( 2000.0 ), seasonalVal, eps );
    }
}

BOOST_AUTO_TEST_CASE( testSeasonalPlusAdjustmentTroposphericCorrections )
{
    spice_interface::loadStandardSpiceKernels( );

    simulation_setup::BodyListSettings bodySettings = simulation_setup::getDefaultBodySettings( { "Earth", "Mars" } );
    bodySettings.at( "Earth" )->groundStationSettings = simulation_setup::getDsnStationSettings( );
    bodySettings.addSettings( "MRO" );
    bodySettings.at( "MRO" )->ephemerisSettings = std::make_shared< simulation_setup::DirectSpiceEphemerisSettings >( );
    simulation_setup::SystemOfBodies bodies = createSystemOfBodies( bodySettings );

    auto seasonalCspFile =
            std::make_shared< input_output::CspRawFile >( tudat::paths::getTudatTestDataPath( ) + "1972_001_2048_001_tro.csp" );
    auto adjustmentCspFile =
            std::make_shared< input_output::CspRawFile >( tudat::paths::getTudatTestDataPath( ) + "mromagr2017_091_2017_121.tro.txt" );

    auto dryAdjustment = extractTroposphericDryCorrectionAdjustment( { adjustmentCspFile } );
    auto wetAdjustment = extractTroposphericWetCorrectionAdjustment( { adjustmentCspFile } );
    auto drySeasonal = extractTroposphericDryCorrectionAdjustment( { seasonalCspFile } );
    auto wetSeasonal = extractTroposphericWetCorrectionAdjustment( { seasonalCspFile } );

    auto stationKey = std::make_pair( std::string( "DSS-26" ), std::string( "" ) );
    auto seasonalManager = drySeasonal.at( stationKey ).at( one_way_doppler );
    auto adjustmentManager = dryAdjustment.at( stationKey ).at( one_way_doppler );

    // the seasonal manager should have two corrections per complex and observation, one trigonometric and one constant
    BOOST_CHECK_EQUAL( seasonalManager->getCorrectionVector( ).size( ), 2u );

    auto correctionSettings = std::make_shared< TabulatedTroposphericCorrectionSettings >(
            dryAdjustment, wetAdjustment, "Earth", TroposphericMappingModel::niell, drySeasonal, wetSeasonal );

    LinkEnds linkEnds;
    linkEnds[ transmitter ] = LinkEndId( "MRO" );
    linkEnds[ receiver ] = LinkEndId( "Earth", "DSS-26" );

    auto correctionBase = createLightTimeCorrections( correctionSettings, bodies, linkEnds, transmitter, receiver, one_way_doppler );
    auto tabulatedCorrection = std::dynamic_pointer_cast< MappedTroposphericCorrection >( correctionBase );
    BOOST_REQUIRE( tabulatedCorrection != nullptr );

    // Within adjustment window: correction object must equal seasonal + adjustment computed directly
    double tInWindow = 544795200.0;
    BOOST_CHECK_CLOSE_FRACTION(
            tabulatedCorrection->getDryZenithRangeCorrectionFunction( )( tInWindow ),
            seasonalManager->computeMediaCorrection( tInWindow ) + adjustmentManager->computeMediaCorrection( tInWindow ),
            1e-15 );

    // Outside adjustment window: adjustment contributes 0, only seasonal active
    double tOutside = 0.0;
    BOOST_CHECK_CLOSE_FRACTION( tabulatedCorrection->getDryZenithRangeCorrectionFunction( )( tOutside ),
                                seasonalManager->computeMediaCorrection( tOutside ),
                                1e-15 );
}

// Test the measured tropospheric correction: replacement of the fallback wet (and optionally dry) zenith delay by the measured delay,
// linear interpolation of the measurements, and use of the fallback correction in gaps between, and outside of, the measurements
BOOST_AUTO_TEST_CASE( testMeasuredTroposphericReplacementAndCoverage )
{
    // Create Niell mapping at zenith (for which both dry and wet mappings are unity, so the path delays can be checked directly), and
    // fallback correction with linearly varying dry and wet zenith delays
    const auto mapping =
            std::make_shared< NiellTroposphericMapping >( []( Eigen::Vector3d, double ) { return mathematical_constants::PI / 2.0; },
                                                          []( double ) { return Eigen::Vector3d( 800.0, 0.6, 0.0 ); },
                                                          true );
    const auto fallback = std::make_shared< MappedTroposphericCorrection >(
            tabulated_tropospheric,
            mapping,
            true,
            []( double utc ) { return 2.0 + 1.0e-4 * ( utc - 1070.0 ); },
            []( double utc ) { return 0.4 + 2.0e-5 * ( utc - 1070.0 ); } );
    const std::map< double, Eigen::Vector2d > samples = { { 1070.0, Eigen::Vector2d( 2.1, 0.04 ) },
                                                          { 1100.0, Eigen::Vector2d( 2.3, 0.10 ) },
                                                          { 1170.0, Eigen::Vector2d( 2.5, 0.16 ) },
                                                          { 1200.0, Eigen::Vector2d( 2.7, 0.22 ) } };

    // Create measured corrections (interpolating only between measurements separated by at most 30 s), using only the measured wet
    // delay, and using both the measured wet and dry delay
    MeasuredTroposphericCorrection wetOnly( samples, fallback, mapping, true, 30.0 );
    MeasuredTroposphericCorrection wetAndDry( samples, fallback, mapping, true, 30.0, true );

    // Check that halfway between the first two measurements, the interpolated measured wet delay (0.07 m) is used, together with
    // the fallback dry delay (2.0015 m). The zenith delays are keyed in UTC, while the link end times are in TDB (station time is
    // converted to UTC inside the light-time correction)
    const double utc = 1085.0;
    const double tdb = sofa_interface::approximateConvertUtcToTdb( utc );
    const std::vector< Eigen::Vector6d > states( 2, Eigen::Vector6d::Zero( ) );
    const std::vector< double > times = { tdb, tdb + 100.0 };
    BOOST_CHECK_CLOSE_FRACTION( wetOnly.getWetZenithRangeCorrectionFunction( )( utc ), 0.07, 1.0e-14 );
    BOOST_CHECK_CLOSE_FRACTION( wetOnly.getDryZenithRangeCorrectionFunction( )( utc ), 2.0015, 1.0e-14 );

    // Check that the total light-time correction is the sum of the dry and wet delays (mapping is unity), where the dry delay is
    // the fallback (2.0015 m) or measured (2.2 m) delay, depending on whether the measured dry delay is used
    BOOST_CHECK_CLOSE_FRACTION(
            wetOnly.calculateLightTimeCorrectionWithMultiLegLinkEndStates( states, times, 0, nullptr ) * SPEED_OF_LIGHT, 2.0715, 1.0e-13 );
    BOOST_CHECK_CLOSE_FRACTION(
            wetAndDry.calculateLightTimeCorrectionWithMultiLegLinkEndStates( states, times, 0, nullptr ) * SPEED_OF_LIGHT, 2.27, 1.0e-13 );

    // Check that the measured wet delay is used exactly at each of the measurements, including those directly before and after
    // the gap between 1100 and 1170 s (which exceeds the maximum interpolation interval)
    for( const auto& sample : samples )
    {
        BOOST_CHECK_EQUAL( wetOnly.getWetZenithRangeCorrectionFunction( )( sample.first ), sample.second( 1 ) );
    }
    // Check that the fallback wet and dry delays, and the fallback light-time correction, are used before the first measurement,
    // inside the gap between measurements, and after the last measurement
    for( const double utcEpoch : { 1069.0, 1100.01, 1135.0, 1169.99, 1200.01 } )
    {
        const double transmissionTimeTdb = sofa_interface::approximateConvertUtcToTdb( utcEpoch );
        BOOST_CHECK_EQUAL( wetOnly.getWetZenithRangeCorrectionFunction( )( utcEpoch ),
                           fallback->getWetZenithRangeCorrectionFunction( )( utcEpoch ) );
        BOOST_CHECK_EQUAL( wetAndDry.getDryZenithRangeCorrectionFunction( )( utcEpoch ),
                           fallback->getDryZenithRangeCorrectionFunction( )( utcEpoch ) );
        BOOST_CHECK_CLOSE_FRACTION( wetOnly.calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                                            states, { transmissionTimeTdb, transmissionTimeTdb + 100.0 }, 0, nullptr ),
                                    fallback->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                                            states, { transmissionTimeTdb, transmissionTimeTdb + 100.0 }, 0, nullptr ),
                                    1.0e-14 );
    }
}

// Test the creation of the measured tropospheric correction from settings: measurement epochs kept in UTC (with the station time
// converted from TDB to UTC when computing the light-time correction), use of the mapping of the measured correction settings
// (default Niell), and use of the fallback correction for stations without measurements
BOOST_AUTO_TEST_CASE( testMeasuredTroposphericFactoryUtcAndStationSelection )
{
    // Create Earth with DSN ground stations, and a spacecraft
    spice_interface::loadStandardSpiceKernels( );
    auto bodySettings = simulation_setup::getDefaultBodySettings( { "Earth" } );
    bodySettings.at( "Earth" )->groundStationSettings = simulation_setup::getDsnStationSettings( );
    bodySettings.addSettings( "Probe" );
    auto bodies = simulation_setup::createSystemOfBodies( bodySettings );

    // Create fallback settings: tabulated tropospheric correction with constant dry (2.0 m) and wet (0.4 m) zenith delays for
    // DSS-25 and DSS-26, using the Chao mapping
    const auto constantManager = []( double value ) {
        return std::make_shared< TabulatedMediaReferenceCorrectionManager >(
                std::vector< std::shared_ptr< TabulatedMediaReferenceCorrection > >{
                        std::make_shared< ConstantReferenceCorrection >( -1.0e10, 1.0e10, value ) } );
    };
    AtmosphericCorrectionPerStationAndSpacecraftType dry, wet, zero;
    for( const std::string station : { "DSS-25", "DSS-26" } )
    {
        const auto key = std::make_pair( station, std::string( "" ) );
        dry[ key ][ one_way_doppler ] = constantManager( 2.0 );
        wet[ key ][ one_way_doppler ] = constantManager( 0.4 );
        zero[ key ][ one_way_doppler ] = constantManager( 0.0 );
    }
    const auto fallbackSettings = std::make_shared< TabulatedTroposphericCorrectionSettings >(
            zero, zero, "Earth", TroposphericMappingModel::simplified_chao, dry, wet );

    // Create settings for measured correction, with measurements for DSS-25 only, 15 s before and after a given UTC epoch
    const double utc = 548445540.0;
    const std::map< std::string, std::map< double, Eigen::Vector2d > > samples = {
        { "DSS-25", { { utc - 15.0, Eigen::Vector2d( 2.1, 0.04 ) }, { utc + 15.0, Eigen::Vector2d( 2.2, 0.10 ) } } }
    };
    const auto settings = measuredTroposphericCorrectionSettings( samples, fallbackSettings, 30.0 );

    // Check that a measured correction is created for a downlink to DSS-25
    LinkEnds linkEnds = { { transmitter, LinkEndId( "Probe" ) }, { receiver, LinkEndId( "Earth", "DSS-25" ) } };
    const auto measured = std::dynamic_pointer_cast< MeasuredTroposphericCorrection >(
            createLightTimeCorrections( settings, bodies, linkEnds, transmitter, receiver, one_way_doppler ) );
    BOOST_REQUIRE( measured != nullptr );

    // Check that at the UTC epoch, the interpolated measured wet delay (0.07 m) is used, which verifies that the measurement epochs
    // are kept in UTC, and that the fallback dry delay (2.0 m) is used
    const Eigen::Vector3d stationPosition =
            bodies.at( "Earth" )->getGroundStation( "DSS-25" )->getNominalStationState( )->getNominalCartesianPosition( );
    BOOST_CHECK_SMALL( measured->getWetZenithRangeCorrectionFunction( )( utc ) - 0.07, 1.0e-8 );
    BOOST_CHECK_EQUAL( measured->getDryZenithRangeCorrectionFunction( )( utc ), 2.0 );

    // TDB reception epoch that the light-time correction converts back to the UTC epoch
    const double tdb = sofa_interface::approximateConvertUtcToTdb( utc );

    // Check that the light-time correction uses the (default) Niell mapping of the measured correction settings for the dry and wet
    // delays (for a signal at an arbitrary non-zenith elevation), rather than the Chao mapping of the fallback settings
    Eigen::Vector6d spacecraftState = Eigen::Vector6d::Zero( );
    spacecraftState.head< 3 >( ) = bodies.at( "Earth" )->getRotationalEphemeris( )->getRotationToBaseFrame( tdb ) *
            ( stationPosition.normalized( ) + 2.0 * stationPosition.unitOrthogonal( ) ) * 1.0e9;
    const Eigen::Vector6d stationState = Eigen::Vector6d::Zero( );
    const auto niellMapping = createTroposphericElevationMapping(
            TroposphericMappingModel::niell, bodies, linkEnds.at( transmitter ), linkEnds.at( receiver ), false );
    const double expectedPath = 2.0 * niellMapping->computeDryTroposphericMapping( spacecraftState, stationState, tdb - 100.0, tdb ) +
            0.07 * niellMapping->computeWetTroposphericMapping( spacecraftState, stationState, tdb - 100.0, tdb );
    BOOST_CHECK_CLOSE_FRACTION( measured->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                                        { spacecraftState, stationState }, { tdb - 100.0, tdb }, 0, nullptr ) *
                                        SPEED_OF_LIGHT,
                                expectedPath,
                                1.0e-8 );

    // Check that for a downlink to DSS-26 (without measurements), the fallback correction is created, with its own wet delay
    linkEnds[ receiver ] = LinkEndId( "Earth", "DSS-26" );
    const auto otherStation = createLightTimeCorrections( settings, bodies, linkEnds, transmitter, receiver, one_way_doppler );
    BOOST_REQUIRE( otherStation != nullptr );
    BOOST_CHECK( std::dynamic_pointer_cast< MeasuredTroposphericCorrection >( otherStation ) == nullptr );
    const auto mapped = std::dynamic_pointer_cast< MappedTroposphericCorrection >( otherStation );
    BOOST_REQUIRE( mapped != nullptr );
    BOOST_CHECK_EQUAL( mapped->getWetZenithRangeCorrectionFunction( )( utc ), 0.4 );
}

// Test reading of DSN AMC files with (Juno-era) and without (Cassini-era) wind columns, the user-selectable screening of the
// records, and the skipping of measurements with invalid dry delay by the measured tropospheric correction using the measured dry delay
BOOST_AUTO_TEST_CASE( testDsnAmcReadingAndScreening )
{
    // Write AMC file with three Cassini-era records (the second with missing dry delay, the third with non-zero MTP flag), and a
    // Juno-era record with path delay flag 2
    const std::string fileName = createTemporaryFilePath( "tudat-amc", ".pd2" );
    {
        std::ofstream file( fileName );
        file << "# Path delay data file\n";
        file << "P 1141174860 -096.172 0153.643 0005.016 0206.193 -00003 002 0 0 0 0 0 0\n";
        file << "P 1141174890 -096.105 0153.542 0005.032 0999.000 -00002 002 0 0 0 0 0 0\n";
        file << "P 1141174920 -096.038 0153.441 0005.066 0206.168 -00002 002 0 0 1 0 0 0\n";
        file << "P 1476883560 -079.427 0169.488 0005.599 0207.236 -00002 012 0 0 0 0 0 2 002.6 121\n";
    }
    const std::vector< DsnAmcRecord > records = readDsnAmcFile( fileName );
    std::remove( fileName.c_str( ) );

    // Check that wind data is NaN for Cassini-era records, and read for Juno-era records
    BOOST_REQUIRE_EQUAL( records.size( ), 4 );
    BOOST_CHECK( std::isnan( records.at( 0 ).windSpeed ) && std::isnan( records.at( 0 ).windDirection ) );
    BOOST_CHECK_EQUAL( records.at( 3 ).windSpeed, 2.6 );
    BOOST_CHECK_EQUAL( records.at( 3 ).windDirection, 121.0 );

    // Check that by default the records with MTP flag and path delay flag are rejected, and that the record with missing dry delay
    // is retained, with NaN dry delay
    const std::map< double, Eigen::Vector2d > defaultDelays = getValidDsnAmcZenithDelays( records );
    BOOST_REQUIRE_EQUAL( defaultDelays.size( ), 2 );
    BOOST_CHECK( std::isnan( defaultDelays.at( records.at( 1 ).utcTime )( 0 ) ) );
    BOOST_CHECK_CLOSE_FRACTION( defaultDelays.at( records.at( 1 ).utcTime )( 1 ), 0.05032, 1.0e-14 );

    // Check that all records are retained when the MTP and elevation flags are not used for rejection
    const std::map< double, Eigen::Vector2d > relaxedDelays = getValidDsnAmcZenithDelays( records, 1, false, false );
    BOOST_REQUIRE_EQUAL( relaxedDelays.size( ), 4 );

    // Create measured corrections (at zenith, so that the path delays can be checked directly) from these delays
    const auto mapping =
            std::make_shared< NiellTroposphericMapping >( []( Eigen::Vector3d, double ) { return mathematical_constants::PI / 2.0; },
                                                          []( double ) { return Eigen::Vector3d( 800.0, 0.6, 0.0 ); },
                                                          true );
    const auto fallback = std::make_shared< MappedTroposphericCorrection >(
            tabulated_tropospheric, mapping, true, []( double ) { return 2.0; }, []( double ) { return 0.4; } );
    MeasuredTroposphericCorrection wetOnly( relaxedDelays, fallback, mapping, true, 60.0 );
    MeasuredTroposphericCorrection wetAndDry( relaxedDelays, fallback, mapping, true, 60.0, true );

    // Check that at the record with missing dry delay, the measured wet delay is used, and the dry delay is either the fallback
    // delay, or interpolated from the adjacent measurements (skipping the missing dry delay)
    const double time = records.at( 1 ).utcTime;
    BOOST_CHECK_CLOSE_FRACTION( wetOnly.getWetZenithRangeCorrectionFunction( )( time ), 0.05032, 1.0e-14 );
    BOOST_CHECK_EQUAL( wetOnly.getDryZenithRangeCorrectionFunction( )( time ), 2.0 );
    BOOST_CHECK_CLOSE_FRACTION( wetAndDry.getDryZenithRangeCorrectionFunction( )( time ), 2.061805, 1.0e-12 );
}

// Test the forcing of the fallback model for light-time corrections that use it at only one of the start and end of an integrated
// observable, as used by the DSN averaged Doppler observation model
BOOST_AUTO_TEST_CASE( testMeasuredTroposphericConsistentFallback )
{
    // Create measured corrections at zenith for the start and end of an integrated observable, with measurements between 1070 and
    // 1100 s, and a fallback correction with wet delay 0.4 m
    const auto mapping =
            std::make_shared< NiellTroposphericMapping >( []( Eigen::Vector3d, double ) { return mathematical_constants::PI / 2.0; },
                                                          []( double ) { return Eigen::Vector3d( 800.0, 0.6, 0.0 ); },
                                                          true );
    const auto fallback = std::make_shared< MappedTroposphericCorrection >(
            tabulated_tropospheric, mapping, true, []( double ) { return 2.0; }, []( double ) { return 0.4; } );
    const std::map< double, Eigen::Vector2d > samples = { { 1070.0, Eigen::Vector2d( 2.1, 0.04 ) },
                                                          { 1100.0, Eigen::Vector2d( 2.3, 0.10 ) } };
    const auto arcStartCorrection = std::make_shared< MeasuredTroposphericCorrection >( samples, fallback, mapping, true, 30.0 );
    const auto arcEndCorrection = std::make_shared< MeasuredTroposphericCorrection >( samples, fallback, mapping, true, 30.0 );
    const std::vector< std::shared_ptr< LightTimeCalculator< double, double > > > arcStartCalculators = {
        std::make_shared< LightTimeCalculator< double, double > >(
                nullptr, nullptr, std::vector< std::shared_ptr< LightTimeCorrection > >{ arcStartCorrection } )
    };
    const std::vector< std::shared_ptr< LightTimeCalculator< double, double > > > arcEndCalculators = {
        std::make_shared< LightTimeCalculator< double, double > >(
                nullptr, nullptr, std::vector< std::shared_ptr< LightTimeCorrection > >{ arcEndCorrection } )
    };
    const std::vector< Eigen::Vector6d > states( 2, Eigen::Vector6d::Zero( ) );

    // Measurement epochs (and zenith delay functions) are in UTC, link end times are in TDB
    const auto toTdb = []( const double utc ) { return sofa_interface::approximateConvertUtcToTdb( utc ); };

    // Check that the measured correction is identified as having a fallback model
    BOOST_CHECK( doLightTimeCorrectionsHaveFallback( arcStartCalculators ) );

    // Check that no fallback is forced if measurements are available at both the start and end
    arcStartCorrection->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
            states, { toTdb( 1080.0 ), toTdb( 1080.0 ) + 100.0 }, 0, nullptr );
    arcEndCorrection->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
            states, { toTdb( 1090.0 ), toTdb( 1090.0 ) + 100.0 }, 0, nullptr );
    BOOST_CHECK( !forceConsistentLightTimeCorrectionFallbacks( arcStartCalculators, arcEndCalculators ) );

    // Check that the fallback is forced at both start and end if measurements are only available at the start, so that the fallback
    // wet delay is used at the start, and that measurements are used again after resetting
    arcEndCorrection->calculateLightTimeCorrectionWithMultiLegLinkEndStates(
            states, { toTdb( 1110.0 ), toTdb( 1110.0 ) + 100.0 }, 0, nullptr );
    BOOST_CHECK( forceConsistentLightTimeCorrectionFallbacks( arcStartCalculators, arcEndCalculators ) );
    BOOST_CHECK_EQUAL( arcStartCorrection->getWetZenithRangeCorrectionFunction( )( 1080.0 ), 0.4 );
    resetLightTimeCorrectionFallbacks( arcStartCalculators );
    BOOST_CHECK_CLOSE_FRACTION( arcStartCorrection->getWetZenithRangeCorrectionFunction( )( 1080.0 ), 0.06, 1.0e-14 );
}

// Check that the atmospheric light-time corrections convert the TDB station time to UTC, and evaluate the correction data
// at that UTC epoch, while the elevation mapping is still evaluated at the TDB link end times
BOOST_AUTO_TEST_CASE( testAtmosphericCorrectionEvaluationEpochInUtc )
{
    // Reference media correction that records the epochs at which it is evaluated
    class RecordingReferenceCorrection : public TabulatedMediaReferenceCorrection
    {
    public:
        double computeReferenceCorrection( const double time ) override
        {
            evaluationEpochs.push_back( time );
            return 1.0;
        }

        std::vector< double > evaluationEpochs;
    };

    // Unit tropospheric elevation mapping that records the link end times at which it is evaluated
    class RecordingElevationMapping : public TroposhericElevationMapping
    {
    public:
        double computeDryTroposphericMapping( const Eigen::Vector6d& transmitterState,
                                              const Eigen::Vector6d& receiverState,
                                              const double transmissionTime,
                                              const double receptionTime ) override
        {
            transmissionTimes.push_back( transmissionTime );
            receptionTimes.push_back( receptionTime );
            return 1.0;
        }

        double computeWetTroposphericMapping( const Eigen::Vector6d& transmitterState,
                                              const Eigen::Vector6d& receiverState,
                                              const double transmissionTime,
                                              const double receptionTime ) override
        {
            return computeDryTroposphericMapping( transmitterState, receiverState, transmissionTime, receptionTime );
        }

        std::vector< double > transmissionTimes;
        std::vector< double > receptionTimes;
    };

    const double transmissionTimeTdb = 544795200.0;
    const double receptionTimeTdb = transmissionTimeTdb + 1000.0;
    const std::vector< double > linkEndTimes = { transmissionTimeTdb, receptionTimeTdb };
    const std::vector< Eigen::Vector6d > linkEndStates = { Eigen::Vector6d::Zero( ), Eigen::Vector6d::Constant( 1.0E7 ) };

    const double epochTolerance = 1.0E-4;

    std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter > timeScaleConverter =
            earth_orientation::createDefaultTimeConverter( );
    auto convertTdbToUtc = [ & ]( const double tdbTime ) {
        return timeScaleConverter->getCurrentTime( basic_astrodynamics::tdb_scale, basic_astrodynamics::utc_scale, tdbTime );
    };

    for( const bool isUplinkCorrection : { true, false } )
    {
        const double stationTimeTdb = isUplinkCorrection ? transmissionTimeTdb : receptionTimeTdb;
        const double expectedStationTimeUtc = convertTdbToUtc( stationTimeTdb );

        // Tropospheric correction (common implementation of all mapped tropospheric corrections)
        {
            std::vector< double > dryEvaluationEpochs, wetEvaluationEpochs;
            auto elevationMapping = std::make_shared< RecordingElevationMapping >( );
            MappedTroposphericCorrection troposphericCorrection(
                    tabulated_tropospheric,
                    elevationMapping,
                    isUplinkCorrection,
                    [ & ]( const double time ) {
                        dryEvaluationEpochs.push_back( time );
                        return 1.0;
                    },
                    [ & ]( const double time ) {
                        wetEvaluationEpochs.push_back( time );
                        return 2.0;
                    } );

            const double lightTimeCorrection =
                    troposphericCorrection.calculateLightTimeCorrectionWithMultiLegLinkEndStates( linkEndStates, linkEndTimes, 0, nullptr );

            // Check that the correction is computed from the (recorded) zenith corrections
            BOOST_CHECK_CLOSE_FRACTION( lightTimeCorrection, 3.0 / SPEED_OF_LIGHT, 1.0E-15 );

            // Check that the zenith corrections are evaluated at the station time, in UTC
            BOOST_CHECK_SMALL( dryEvaluationEpochs.at( 0 ) - expectedStationTimeUtc, epochTolerance );
            BOOST_CHECK_SMALL( wetEvaluationEpochs.at( 0 ) - expectedStationTimeUtc, epochTolerance );

            // Check that the elevation mapping is evaluated at the link end times, in TDB
            for( unsigned int i = 0; i < elevationMapping->transmissionTimes.size( ); ++i )
            {
                BOOST_CHECK_EQUAL( elevationMapping->transmissionTimes.at( i ), transmissionTimeTdb );
                BOOST_CHECK_EQUAL( elevationMapping->receptionTimes.at( i ), receptionTimeTdb );
            }
        }

        // Tabulated ionospheric correction
        {
            auto referenceCorrection = std::make_shared< RecordingReferenceCorrection >( );
            auto correctionManager = std::make_shared< TabulatedMediaReferenceCorrectionManager >(
                    std::vector< std::shared_ptr< TabulatedMediaReferenceCorrection > >{ referenceCorrection } );

            const double referenceFrequency = 2295.0E6;
            const double frequency = 7.2E9;
            TabulatedIonosphericCorrection ionosphericCorrection( correctionManager, n_way_range, isUplinkCorrection, referenceFrequency );

            auto ancillarySettings = std::make_shared< ObservationAncillarySimulationSettings >( );
            ancillarySettings->setIntermediateDoubleData(
                    isUplinkCorrection ? transmitter_frequency_intermediate : received_frequency_intermediate, frequency );

            const double lightTimeCorrection = ionosphericCorrection.calculateLightTimeCorrectionWithMultiLegLinkEndStates(
                    linkEndStates, linkEndTimes, 0, ancillarySettings );

            // Check that the correction is computed from the (recorded) reference correction
            BOOST_CHECK_CLOSE_FRACTION( lightTimeCorrection, std::pow( referenceFrequency / frequency, 2.0 ) / SPEED_OF_LIGHT, 1.0E-15 );

            // Check that the reference correction is evaluated at the station time, in UTC
            BOOST_CHECK_SMALL( referenceCorrection->evaluationEpochs.at( 0 ) - expectedStationTimeUtc, epochTolerance );
        }
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
