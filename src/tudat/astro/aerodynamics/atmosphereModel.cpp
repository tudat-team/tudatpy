/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include <stdexcept>

#include "tudat/astro/aerodynamics/atmosphereModel.h"
#include "tudat/astro/basic_astro/physicalConstants.h"

namespace tudat
{

namespace aerodynamics
{

double AtmosphereModel::getSpecificGasConstant( const double, const double, const double, const double )
{
    throw std::runtime_error( "Error, atmosphere model does not provide the specific gas constant." );
}

double AtmosphereModel::getRatioOfSpecificHeats( const double, const double, const double, const double )
{
    throw std::runtime_error( "Error, atmosphere model does not provide the ratio of specific heats." );
}

double AtmosphereModel::getMeanMolarMass( const double altitude, const double longitude, const double latitude, const double time )
{
    return physical_constants::MOLAR_GAS_CONSTANT / getSpecificGasConstant( altitude, longitude, latitude, time );
}

double ScaledAtmosphereModel::getPressure( const double altitude, const double longitude, const double latitude, const double time )
{
    if( isScalingAbsolute_ )
    {
        return baseAtmosphere_->getPressure( altitude, longitude, latitude, time ) +
                densityScalingFunction_( time ) * baseAtmosphere_->getSpecificGasConstant( altitude, longitude, latitude, time ) *
                baseAtmosphere_->getTemperature( altitude, longitude, latitude, time );
    }
    else
    {
        return baseAtmosphere_->getPressure( altitude, longitude, latitude, time ) * densityScalingFunction_( time );
    }
}

double ScaledAtmosphereModel::getSpecificGasConstant( const double altitude,
                                                      const double longitude,
                                                      const double latitude,
                                                      const double time )
{
    return baseAtmosphere_->getSpecificGasConstant( altitude, longitude, latitude, time );
}

double ScaledAtmosphereModel::getRatioOfSpecificHeats( const double altitude,
                                                       const double longitude,
                                                       const double latitude,
                                                       const double time )
{
    return baseAtmosphere_->getRatioOfSpecificHeats( altitude, longitude, latitude, time );
}

double ScaledAtmosphereModel::getMeanMolarMass( const double altitude, const double longitude, const double latitude, const double time )
{
    return baseAtmosphere_->getMeanMolarMass( altitude, longitude, latitude, time );
}

}  // namespace aerodynamics

}  // namespace tudat
