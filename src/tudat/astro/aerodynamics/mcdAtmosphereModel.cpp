/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */
#include "tudat/astro/aerodynamics/mcdAtmosphereModel.h"
#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/basic_astro/unitConversions.h"
#include "tudat/astro/basic_astro/timeConversions.h"
#include "tudat/basics/utilities.h"
#include "tudat/io/basicInputOutput.h"
#include <cmath>
#include <stdexcept>
#include <string>

namespace tudat
{
namespace aerodynamics
{

void McdAtmosphereModel::validateMcdVerticalCoordinateKey( ) const
{
    if( validateVerticalCoordinateKey_ && marsClimateDatabaseClimateModel_->getZkey( ) != static_cast< int >( verticalCoordinate_ ) )
    {
        throw std::runtime_error( "Error when querying MCD atmosphere: the shared MarsClimateDatabaseClimateModel has zkey=" +
                                  std::to_string( marsClimateDatabaseClimateModel_->getZkey( ) ) +
                                  ", but McdAtmosphereModel uses zkey=" + std::to_string( static_cast< int >( verticalCoordinate_ ) ) +
                                  ". "
                                  "Do not change the MCD climate model vertical-coordinate key after creating an MCD atmosphere model." );
    }
}

// Get density
double McdAtmosphereModel::getDensity( double altitude, double longitude, double latitude, double time )
{
    validateMcdVerticalCoordinateKey( );
    return marsClimateDatabaseClimateModel_->getCache( altitude, longitude, latitude, time )->density_;
}

// Get pressure
double McdAtmosphereModel::getPressure( double altitude, double longitude, double latitude, double time )
{
    validateMcdVerticalCoordinateKey( );
    return marsClimateDatabaseClimateModel_->getCache( altitude, longitude, latitude, time )->pressure_;
}

// Get temperature
double McdAtmosphereModel::getTemperature( double altitude, double longitude, double latitude, double time )
{
    validateMcdVerticalCoordinateKey( );
    return marsClimateDatabaseClimateModel_->getCache( altitude, longitude, latitude, time )->temperature_;
}

double McdAtmosphereModel::getZonalWind( double altitude, double longitude, double latitude, double time ) const
{
    validateMcdVerticalCoordinateKey( );
    return marsClimateDatabaseClimateModel_->getCache( altitude, longitude, latitude, time )->zonalWind_;
}

double McdAtmosphereModel::getMeridionalWind( double altitude, double longitude, double latitude, double time ) const
{
    validateMcdVerticalCoordinateKey( );
    return marsClimateDatabaseClimateModel_->getCache( altitude, longitude, latitude, time )->meridionalWind_;
}

// Get speed of sound
double McdAtmosphereModel::getSpeedOfSound( double altitude, double longitude, double latitude, double time )
{
    return std::sqrt( getRatioOfSpecificHeats( altitude, longitude, latitude, time ) *
                      getSpecificGasConstant( altitude, longitude, latitude, time ) *
                      getTemperature( altitude, longitude, latitude, time ) );
}

// Get specific gas constant
double McdAtmosphereModel::getSpecificGasConstant( double altitude, double longitude, double latitude, double time )
{
    validateMcdVerticalCoordinateKey( );
    double R = marsClimateDatabaseClimateModel_->getExtraVariable(
            mcd_interface::ExtVar::reduced_molecular_gas_constant, altitude, longitude, latitude, time );  // extvar(61): R (J/kg/K)

    // MCD leaves extvar(61) at 0 if not requested (the constructor requests it): Mars value for a mean molar mass of 43.3 g/mol
    return ( R > 0.0 ) ? R : 192.0;
}

// Get ratio of specific heats
double McdAtmosphereModel::getRatioOfSpecificHeats( double altitude, double longitude, double latitude, double time )
{
    validateMcdVerticalCoordinateKey( );
    double gamma = marsClimateDatabaseClimateModel_->getExtraVariable(
            mcd_interface::ExtVar::ratio_of_specific_heats, altitude, longitude, latitude, time );  // extvar(60): gamma

    // MCD leaves extvar(60) at 0 if not requested (the constructor requests it): value of CO2 at Martian temperatures
    return ( gamma > 0.0 ) ? gamma : 1.3;
}

}  // namespace aerodynamics
}  // namespace tudat
