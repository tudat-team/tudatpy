/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/aerodynamics/nrlmsise00Atmosphere.h"
#include "tudat/astro/aerodynamics/gasProperties.h"
#include "tudat/astro/basic_astro/geodeticCoordinateConversions.h"
#include "tudat/math/basic/mathematicalConstants.h"
#include <iostream>
#include <stdexcept>

//! Tudat library namespace.
namespace tudat
{
namespace aerodynamics
{

void NRLMSISE00Atmosphere::setInputStruct( const double altitude, const double longitude, const double geodeticLatitude, const double time )
{
    // Retrieve input data.
    const NRLMSISE00Input inputData = nrlmsise00InputFunction_( altitude, longitude, geodeticLatitude, time );
    if( inputData.apVector.size( ) != 7 )
    {
        throw std::invalid_argument( "NRLMSISE00 Ap input must contain exactly seven entries: daily Ap followed by six history values." );
    }
    inputData_ = inputData;
    std::copy( inputData_.apVector.begin( ), inputData_.apVector.end( ), aph_.a );
    std::copy( inputData_.switches.begin( ), inputData_.switches.end( ), flags_.switches );

    input_.g_lat = geodeticLatitude * 180.0 / mathematical_constants::PI;  // rad to deg
    input_.g_long = longitude * 180.0 / mathematical_constants::PI;        // rad to deg
    input_.alt = altitude * 1.0E-3;                                        // m to km
    input_.year = inputData_.year;
    input_.doy = inputData_.dayOfTheYear;
    input_.sec = inputData_.secondOfTheDay;
    input_.lst = inputData_.localSolarTime;
    input_.f107 = inputData_.f107;
    input_.f107A = inputData_.f107a;
    input_.ap = inputData_.apDaily;
    input_.ap_a = &aph_;
}

void NRLMSISE00Atmosphere::computeProperties( const double altitude,
                                              const double longitude,
                                              const double geodeticLatitude,
                                              const double time )
{
    // If the inputs are the same as for the last computation, do nothing
    const std::array< double, 4 > inputs = { altitude, longitude, geodeticLatitude, time };
    if( inputs == currentInputs_ )
    {
        return;
    }
    setInputStruct( altitude, longitude, geodeticLatitude, time );
    // Rejected Ap inputs must not be cached, even when the next call uses the same coordinates and epoch.
    currentInputs_ = inputs;

    // Call NRLMSISE00 accounting for the contributions from anomalous oxygen
    if( useAnomalousOxygen_ )
    {
        gtd7d( &input_, &flags_, &output_ );
    }
    else
    {
        gtd7( &input_, &flags_, &output_ );
    }

    // Retrieve density and temperature
    density_ = output_.d[ 5 ] * 1000.0;  // GM/CM3 to kg/M3
    temperature_ = output_.t[ 1 ];

    // Get number densities
    numberDensities_.resize( 8 );
    numberDensities_[ 0 ] = output_.d[ 0 ] * 1.0E6;  // HE NUMBER DENSITY    (M-3)
    numberDensities_[ 1 ] = output_.d[ 1 ] * 1.0E6;  // O NUMBER DENSITY     (M-3)
    numberDensities_[ 2 ] = output_.d[ 2 ] * 1.0E6;  // N2 NUMBER DENSITY    (M-3)
    numberDensities_[ 3 ] = output_.d[ 3 ] * 1.0E6;  // O2 NUMBER DENSITY    (M-3)
    numberDensities_[ 4 ] = output_.d[ 4 ] * 1.0E6;  // AR NUMBER DENSITY    (M-3)
    numberDensities_[ 5 ] = output_.d[ 6 ] * 1.0E6;  // H NUMBER DENSITY     (M-3)
    numberDensities_[ 6 ] = output_.d[ 7 ] * 1.0E6;  // N NUMBER DENSITY     (M-3)
    numberDensities_[ 7 ] = output_.d[ 8 ] * 1.0E6;  // Anomalous oxygen NUMBER DENSITY  (M-3)

    // Get average number density
    double sumOfNumberDensity = 0.0;
    for( unsigned int i = 0; i < numberDensities_.size( ); i++ )
    {
        sumOfNumberDensity += numberDensities_[ i ];
    }

    // Anomalous oxygen is part of the mass density only with gtd7d, so the total number density, mean molar mass, ratio of
    // specific heats, collision diameter and mean free path include it only then
    const double anomalousOxygenNumberDensity = useAnomalousOxygen_ ? numberDensities_[ 7 ] : 0.0;
    if( !useAnomalousOxygen_ )
    {
        sumOfNumberDensity -= numberDensities_[ 7 ];
    }
    totalNumberDensity_ = sumOfNumberDensity;
    averageNumberDensity_ = sumOfNumberDensity / double( numberDensities_.size( ) );

    // Mean molar mass (Thermodynamics an Engineering Approach, Michael A. Boles)
    meanMolarMass_ = numberDensities_[ 0 ] * MOLAR_MASS_HELIUM;
    meanMolarMass_ += numberDensities_[ 1 ] * MOLAR_MASS_ATOMIC_OXYGEN;
    meanMolarMass_ += numberDensities_[ 2 ] * MOLAR_MASS_NITROGEN;
    meanMolarMass_ += numberDensities_[ 3 ] * MOLAR_MASS_OXYGEN;
    meanMolarMass_ += numberDensities_[ 4 ] * MOLAR_MASS_ARGON;
    meanMolarMass_ += numberDensities_[ 5 ] * MOLAR_MASS_ATOMIC_HYDROGEN;
    meanMolarMass_ += numberDensities_[ 6 ] * MOLAR_MASS_ATOMIC_NITROGEN;
    meanMolarMass_ += anomalousOxygenNumberDensity * MOLAR_MASS_ATOMIC_OXYGEN;
    meanMolarMass_ = meanMolarMass_ / sumOfNumberDensity;

    // Ratio of specific heats, gamma = 1 + 2 n / sum( n_i f_i ), with f_i the degrees of freedom of species i
    double sumOfDegreesOfFreedom = numberDensities_[ 0 ] * DEGREES_OF_FREEDOM_HELIUM;
    sumOfDegreesOfFreedom += numberDensities_[ 1 ] * DEGREES_OF_FREEDOM_ATOMIC_OXYGEN;
    sumOfDegreesOfFreedom += numberDensities_[ 2 ] * DEGREES_OF_FREEDOM_NITROGEN;
    sumOfDegreesOfFreedom += numberDensities_[ 3 ] * DEGREES_OF_FREEDOM_OXYGEN;
    sumOfDegreesOfFreedom += numberDensities_[ 4 ] * DEGREES_OF_FREEDOM_ARGON;
    sumOfDegreesOfFreedom += numberDensities_[ 5 ] * DEGREES_OF_FREEDOM_ATOMIC_HYDROGEN;
    sumOfDegreesOfFreedom += numberDensities_[ 6 ] * DEGREES_OF_FREEDOM_ATOMIC_NITROGEN;
    sumOfDegreesOfFreedom += anomalousOxygenNumberDensity * DEGREES_OF_FREEDOM_ATOMIC_OXYGEN;
    specificHeatRatio_ = 1.0 + 2.0 * sumOfNumberDensity / sumOfDegreesOfFreedom;

    // Speed of sound
    speedOfSound_ =
            aerodynamics::computeSpeedOfSound( temperature_, specificHeatRatio_, physical_constants::MOLAR_GAS_CONSTANT / meanMolarMass_ );

    // Collision diameter
    weightedAverageCollisionDiameter_ = numberDensities_[ 0 ] * DIAMETER_HELIUM;
    weightedAverageCollisionDiameter_ += numberDensities_[ 1 ] * DIAMETER_ATOMIC_OXYGEN;
    weightedAverageCollisionDiameter_ += numberDensities_[ 2 ] * DIAMETER_NITROGEN;
    weightedAverageCollisionDiameter_ += numberDensities_[ 3 ] * DIAMETER_OXYGEN;
    weightedAverageCollisionDiameter_ += numberDensities_[ 4 ] * DIAMETER_ARGON;
    weightedAverageCollisionDiameter_ += numberDensities_[ 5 ] * DIAMETER_ATOMIC_HYDROGEN;
    weightedAverageCollisionDiameter_ += numberDensities_[ 6 ] * DIAMETER_ATOMIC_NITROGEN;
    weightedAverageCollisionDiameter_ += anomalousOxygenNumberDensity * DIAMETER_ATOMIC_OXYGEN;
    weightedAverageCollisionDiameter_ = weightedAverageCollisionDiameter_ / sumOfNumberDensity;

    // Mean free path.
    meanFreePath_ = aerodynamics::computeMeanFreePath( weightedAverageCollisionDiameter_, averageNumberDensity_ );

    // Calculate pressure using ideal gas law (Thermodynamics an Engineering Approach, Michael A. Boles)
    if( useIdealGasLaw_ )
    {
        pressure_ = density_ * physical_constants::MOLAR_GAS_CONSTANT * temperature_ / meanMolarMass_;
    }
    else
    {
        pressure_ = TUDAT_NAN;
    }
}

double NRLMSISE00Atmosphere::getSpecificGasConstant( const double altitude,
                                                     const double longitude,
                                                     const double geodeticLatitude,
                                                     const double time )
{
    computeProperties( altitude, longitude, geodeticLatitude, time );
    return physical_constants::MOLAR_GAS_CONSTANT / meanMolarMass_;
}

double NRLMSISE00Atmosphere::getRatioOfSpecificHeats( const double altitude,
                                                      const double longitude,
                                                      const double geodeticLatitude,
                                                      const double time )
{
    computeProperties( altitude, longitude, geodeticLatitude, time );
    return specificHeatRatio_;
}

//! Overloaded ostream to print class information.
std::ostream& operator<<( std::ostream& stream, NRLMSISE00Input& nrlmsiseInput )
{
    stream << "This is a NRLMSISE Input data object." << std::endl;
    stream << "The input data is stored as: " << std::endl;

    stream << "Year              = " << nrlmsiseInput.year << std::endl;
    stream << "Day of the year   = " << nrlmsiseInput.dayOfTheYear << std::endl;
    stream << "Second of the day = " << nrlmsiseInput.secondOfTheDay << std::endl;
    stream << "Local solar time  = " << nrlmsiseInput.localSolarTime << std::endl;
    stream << "f107              = " << nrlmsiseInput.f107 << std::endl;
    stream << "f107a             = " << nrlmsiseInput.f107a << std::endl;
    stream << "apDaily           = " << nrlmsiseInput.apDaily << std::endl;

    for( unsigned int i = 0; i < nrlmsiseInput.apVector.size( ); i++ )
    {
        stream << "apVector[ " << i << " ]     = " << nrlmsiseInput.apVector[ i ] << std::endl;
    }

    for( unsigned int i = 0; i < nrlmsiseInput.switches.size( ); i++ )
    {
        stream << "switches[ " << i << " ]     = " << nrlmsiseInput.switches[ i ] << std::endl;
    }

    return stream;
}

//! Get the full model output
std::pair< std::vector< double >, std::vector< double > > NRLMSISE00Atmosphere::getFullOutput( const double altitude,
                                                                                               const double longitude,
                                                                                               const double geodeticLatitude,
                                                                                               const double time )
{
    // Compute the properties
    computeProperties( altitude, longitude, geodeticLatitude, time );
    std::pair< std::vector< double >, std::vector< double > > output;

    // Copy array members of struct to vectors on the pair.
    output.first = std::vector< double >( output_.d, output_.d + sizeof output_.d / sizeof output_.d[ 0 ] );
    output.second = std::vector< double >( output_.t, output_.t + sizeof output_.t / sizeof output_.t[ 0 ] );
    return output;
}

Eigen::VectorXd getNrlmsiseInputAsVector( const nrlmsise_input& input )
{
    static Eigen::VectorXd inputVector( 17 );
    inputVector( 0 ) = static_cast< double >( input.year );
    inputVector( 1 ) = static_cast< double >( input.doy );
    inputVector( 2 ) = input.sec;
    inputVector( 3 ) = input.alt;
    inputVector( 4 ) = input.g_lat;
    inputVector( 5 ) = input.g_long;
    inputVector( 6 ) = input.lst;
    inputVector( 7 ) = input.f107;
    inputVector( 8 ) = input.f107A;
    inputVector( 9 ) = input.ap;
    for( int i = 0; i < 7; i++ )
    {
        inputVector( 10 + i ) = input.ap_a->a[ i ];
    }
    return inputVector;
}

}  // namespace aerodynamics
}  // namespace tudat
