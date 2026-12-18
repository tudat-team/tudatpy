/*    Copyright (c) 2010-2023, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 */

#define BOOST_TEST_MAIN

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <boost/test/included/unit_test.hpp>

#include "tudat/basics/testMacros.h"

#include "tudat/io/basicInputOutput.h"
#include "tudat/interface/spice/spiceInterface.h"

#include "tudat/astro/earth_orientation/terrestrialTimeScaleConverter.h"
#include "tudat/astro/observation_models/dopplerMeasuredFrequencyObservationModel.h"
#include "tudat/astro/observation_models/dsnNWayAveragedDopplerObservationModel.h"
#include "tudat/io/preProcessOdfFile.h"
#include "tudat/simulation/estimation_setup/createObservationCollection.h"

#include "tudat/simulation/estimation_setup/createObservationModelFactory.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/constantRotationRate.h"
#include "tudat/simulation/estimation_setup/createObservationPartials.h"
#include "tudat/support/numericalObservationPartial.h"
#include "tudat/simulation/environment_setup/createGroundStations.h"
#include "tudat/simulation/environment_setup/defaultBodies.h"

#include "tudat/support/observationPartialTestFunctions.h"

namespace tudat
{
namespace unit_tests
{

using namespace tudat::gravitation;
using namespace tudat::ephemerides;
using namespace tudat::observation_models;
using namespace tudat::basic_astrodynamics;
using namespace tudat::simulation_setup;
using namespace tudat::spice_interface;
using namespace tudat::observation_partials;
using namespace tudat::estimatable_parameters;
using namespace tudat::input_output;

BOOST_AUTO_TEST_SUITE( test_dsn_n_way_averaged_doppler_observation_partials )

std::vector< double > getRetransmissionDelays( const double evaluationTime, const int numberOfRetransmitters )
{
    std::vector< double > retransmissionDelays;

    for( int i = 0; i < numberOfRetransmitters; i++ )
    {
        retransmissionDelays.push_back( evaluationTime * 5.0E-17 * static_cast< double >( i + 1 ) );
    }
    return retransmissionDelays;
}

//! Test partial derivatives of DSN N-way Doppler observable, using general test suite of observation partials.
BOOST_AUTO_TEST_CASE( testDsnNWayAveragedDopplerPartials )
{
    Eigen::VectorXd parameterPerturbationMultipliers = ( Eigen::VectorXd( 4 ) << 100.0, 100.0, 1.0, 100.0 ).finished( );

    // Define and create ground stations.
    std::vector< std::pair< std::string, std::string > > groundStations;
    groundStations.resize( 2 );
    groundStations[ 0 ] = std::make_pair( "Earth", "DSS-55" );
    groundStations[ 1 ] = std::make_pair( "Mars", "MSL" );

    double initialEphemerisTime = 544845633.0;
    double finalEphemerisTime = 544869060.0;
    double stateEvaluationTime = initialEphemerisTime + 8.0e3;

    // Odf file - used just for the automatic creation of ground station ramp frequency calculator
    std::string odfFile = tudat::paths::getTudatTestDataPath( ) + "mromagr2017_097_1335xmmmv1.odf";

    // Test partials with constant ephemerides (allows test of position partials)
    {
        // Create environment
        SystemOfBodies bodies = setupEnvironment( groundStations, initialEphemerisTime, finalEphemerisTime, stateEvaluationTime, true );

        // Load ODF file
        std::vector< std::shared_ptr< data::TrackingSupplementaryData > > supplementaryData =
                loadOdfFile( { odfFile }, "MSL", "Earth" ).second;
        // Create ground stations
        setTrackingSupplementaryDataInBodies( bodies, supplementaryData );
        // Set turnaround ratios in spacecraft (ground station)
        std::shared_ptr< system_models::VehicleSystems > vehicleSystems = std::make_shared< system_models::VehicleSystems >( );
        vehicleSystems->setTransponderTurnaroundRatio( &system_models::getDsnDefaultTurnaroundRatios );
        bodies.getBody( "Mars" )->getGroundStation( "MSL" )->setVehicleSystems( vehicleSystems );

        // Set link ends for observation model
        LinkEnds linkEnds;
        linkEnds[ transmitter ] = groundStations[ 0 ];
        linkEnds[ retransmitter ] = groundStations[ 1 ];
        linkEnds[ receiver ] = groundStations[ 0 ];

        // Generate DSN n-way averaged doppler model
        std::vector< std::string > perturbingBodies;
        perturbingBodies.push_back( "Earth" );
        std::vector< std::shared_ptr< LightTimeCorrectionSettings > > lightTimeCorrectionsList;
        lightTimeCorrectionsList.push_back( std::make_shared< FirstOrderRelativisticLightTimeCorrectionSettings >( perturbingBodies ) );

        std::shared_ptr< ObservationModel< 1, double, Time > > dsnNWayAveragedDopplerModel =
                observation_models::ObservationModelCreator< 1, double, Time >::createObservationModel(
                        std::make_shared< observation_models::DsnNWayAveragedDopplerObservationModelSettings >( linkEnds,
                                                                                                                lightTimeCorrectionsList ),
                        bodies );

        // Create parameter objects.
        std::shared_ptr< EstimatableParameterSet< double > > fullEstimatableParameterSet =
                createEstimatableParameters( bodies, stateEvaluationTime );

        testObservationPartials< 1 >(
                dsnNWayAveragedDopplerModel,
                bodies,
                fullEstimatableParameterSet,
                linkEnds,
                dsn_n_way_averaged_doppler,
                1.0E-4,
                true,
                true,
                1000.0,
                parameterPerturbationMultipliers,
                getDsnNWayAveragedDopplerAncillarySettings( std::vector< FrequencyBands >{ FrequencyBands::x_band, FrequencyBands::x_band },
                                                            FrequencyBands::x_band,
                                                            7.0e9,
                                                            60.0,
                                                            getRetransmissionDelays( initialEphemerisTime, 1 ) ),
                stateEvaluationTime );
    }

    // Test partials with real ephemerides (without test of position partials)
    {
        // Create environment
        SystemOfBodies bodies = setupEnvironment( groundStations, initialEphemerisTime, finalEphemerisTime, stateEvaluationTime, true );

        // Load ODF file
        std::vector< std::shared_ptr< data::TrackingSupplementaryData > > supplementaryData =
                loadOdfFile( { odfFile }, "MSL", "Earth" ).second;
        // Create ground stations
        setTrackingSupplementaryDataInBodies( bodies, supplementaryData );
        // Set turnaround ratios in spacecraft (ground station)
        std::shared_ptr< system_models::VehicleSystems > vehicleSystems = std::make_shared< system_models::VehicleSystems >( );
        vehicleSystems->setTransponderTurnaroundRatio( &system_models::getDsnDefaultTurnaroundRatios );
        bodies.getBody( "Mars" )->getGroundStation( "MSL" )->setVehicleSystems( vehicleSystems );

        // Set link ends for observation model
        LinkEnds linkEnds;
        linkEnds[ transmitter ] = groundStations[ 0 ];
        linkEnds[ retransmitter ] = groundStations[ 1 ];
        linkEnds[ receiver ] = groundStations[ 0 ];

        // Generate one-way range model
        std::vector< std::string > perturbingBodies;
        perturbingBodies.push_back( "Earth" );
        std::vector< std::shared_ptr< LightTimeCorrectionSettings > > lightTimeCorrectionsList;
        lightTimeCorrectionsList.push_back( std::make_shared< FirstOrderRelativisticLightTimeCorrectionSettings >( perturbingBodies ) );

        std::shared_ptr< ObservationModel< 1, double, Time > > dsnNWayAveragedDopplerModel =
                observation_models::ObservationModelCreator< 1, double, Time >::createObservationModel(
                        std::make_shared< observation_models::DsnNWayAveragedDopplerObservationModelSettings >( linkEnds,
                                                                                                                lightTimeCorrectionsList ),
                        bodies );

        // Create parameter objects.
        std::shared_ptr< EstimatableParameterSet< double > > fullEstimatableParameterSet =
                createEstimatableParameters( bodies, stateEvaluationTime );

        testObservationPartials< 1 >(
                dsnNWayAveragedDopplerModel,
                bodies,
                fullEstimatableParameterSet,
                linkEnds,
                dsn_n_way_averaged_doppler,
                1.0E-4,
                false,
                true,
                1000.0,
                parameterPerturbationMultipliers,
                getDsnNWayAveragedDopplerAncillarySettings( std::vector< FrequencyBands >{ FrequencyBands::x_band, FrequencyBands::x_band },
                                                            FrequencyBands::x_band,
                                                            7.0e9,
                                                            60.0,
                                                            getRetransmissionDelays( initialEphemerisTime, 1 ) ),
                stateEvaluationTime );
    }
}

//! Test that the frequency in the partials scaling factors is evaluated at the transmission time in UTC.
//! This tests the time conversion by recording the epochs at which the frequency function is evaluated, and checking that they are converted to UTC.
BOOST_AUTO_TEST_CASE( testDopplerPartialScalingFactorFrequencyEpoch )
{
    std::shared_ptr< earth_orientation::TerrestrialTimeScaleConverter > timeScaleConverter =
            earth_orientation::createDefaultTimeConverter( );
    auto convertTdbToUtc = [ & ]( const double tdbTime ) {
        return timeScaleConverter->getCurrentTime< double >( tdb_scale, utc_scale, tdbTime, Eigen::Vector3d::Zero( ) );
    };

    // Frequency function recording the epochs at which it is evaluated
    std::vector< double > lookupTimes;
    std::function< double( std::vector< FrequencyBands >, double ) > frequencyFunction = [ &lookupTimes ]( std::vector< FrequencyBands >,
                                                                                                           double time ) {
        lookupTimes.push_back( time );
        return 7.2E9;
    };

    // Link end times (TDB) of t1, t2, t3, t4 of start and end of the Doppler count interval
    std::vector< double > linkEndTimes( 8 );
    for( unsigned int i = 0; i < linkEndTimes.size( ); i++ )
    {
        linkEndTimes.at( i ) = 544845633.0 + 1000.0 * static_cast< double >( i );
    }
    std::vector< Eigen::Vector6d > linkEndStates( linkEndTimes.size( ), Eigen::Vector6d::Zero( ) );

    std::shared_ptr< ObservationAncillarySimulationSettings > ancillarySettings = getDsnNWayAveragedDopplerAncillarySettings(
            std::vector< FrequencyBands >{ FrequencyBands::x_band, FrequencyBands::x_band }, FrequencyBands::x_band, 7.0E9, 60.0 );

    const double epochTolerance = 1.0E-4;

    // DSN n-way averaged Doppler: frequency evaluated at transmission time of start (first partial) and end (second partial)
    // of the count interval
    {
        lookupTimes.clear( );
        getDsnNWayAveragedDopplerScalingFactor< double >(
                frequencyFunction, true, timeScaleConverter, receiver, linkEndStates, linkEndTimes, ancillarySettings, true );
        getDsnNWayAveragedDopplerScalingFactor< double >(
                frequencyFunction, true, timeScaleConverter, receiver, linkEndStates, linkEndTimes, ancillarySettings, false );

        BOOST_CHECK_EQUAL( lookupTimes.size( ), 2u );
        BOOST_CHECK_SMALL( lookupTimes.at( 0 ) - convertTdbToUtc( linkEndTimes.at( 0 ) ), epochTolerance );
        BOOST_CHECK_SMALL( lookupTimes.at( 1 ) - convertTdbToUtc( linkEndTimes.at( 4 ) ), epochTolerance );

        // Check that the epochs are converted and not evaluated in TDB
        BOOST_CHECK( std::fabs( lookupTimes.at( 0 ) - linkEndTimes.at( 0 ) ) > 60.0 );
        BOOST_CHECK( std::fabs( lookupTimes.at( 1 ) - linkEndTimes.at( 4 ) ) > 60.0 );
    }

    // Doppler measured frequency: frequency evaluated at transmission time
    {
        lookupTimes.clear( );
        getMeasuredFrequencyDopplerScalingFactor(
                frequencyFunction, timeScaleConverter, receiver, linkEndStates, linkEndTimes, ancillarySettings );

        BOOST_CHECK_EQUAL( lookupTimes.size( ), 1u );
        BOOST_CHECK_SMALL( lookupTimes.at( 0 ) - convertTdbToUtc( linkEndTimes.at( 0 ) ), epochTolerance );
    }
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests

}  // namespace tudat
