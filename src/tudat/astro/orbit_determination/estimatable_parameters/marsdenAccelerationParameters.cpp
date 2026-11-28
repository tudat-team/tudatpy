/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/orbit_determination/estimatable_parameters/marsdenAccelerationParameters.h"

namespace tudat
{

namespace estimatable_parameters
{

MarsdenAccelerationCoefficients::MarsdenAccelerationCoefficients(
        const std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > marsdenAcceleration,
        const std::string& associatedBody,
        const std::string& centralBody,
        const bool useA1,
        const bool useA2,
        const bool useA3 ):
    EstimatableParameter< Eigen::VectorXd >( marsden_acceleration_coefficients, associatedBody, centralBody ),
    marsdenAcceleration_( marsdenAcceleration )
{
    if( centralBody == "" )
    {
        throw std::runtime_error( "Error when creating Marsden acceleration coefficients parameter; central body is empty." );
    }

    const std::vector< bool > useCoefficients = { useA1, useA2, useA3 };
    for( int i = 0; i < 3; i++ )
    {
        if( useCoefficients.at( i ) )
        {
            coefficientIndices_.push_back( i );
        }
    }

    if( coefficientIndices_.empty( ) )
    {
        throw std::runtime_error( "Error when creating Marsden acceleration coefficients parameter; no coefficients selected." );
    }
}

Eigen::VectorXd MarsdenAccelerationCoefficients::getParameterValue( )
{
    const Eigen::Vector3d coefficients = marsdenAcceleration_->getCoefficients( );
    Eigen::VectorXd parameterValue( coefficientIndices_.size( ) );
    for( unsigned int i = 0; i < coefficientIndices_.size( ); i++ )
    {
        parameterValue( i ) = coefficients( coefficientIndices_.at( i ) );
    }
    return parameterValue;
}

void MarsdenAccelerationCoefficients::setParameterValue( const Eigen::VectorXd parameterValue )
{
    if( parameterValue.size( ) != static_cast< int >( coefficientIndices_.size( ) ) )
    {
        throw std::runtime_error( "Error when resetting Marsden acceleration coefficients parameter; inconsistent size." );
    }

    Eigen::Vector3d coefficients = marsdenAcceleration_->getCoefficients( );
    for( unsigned int i = 0; i < coefficientIndices_.size( ); i++ )
    {
        coefficients( coefficientIndices_.at( i ) ) = parameterValue( i );
    }
    marsdenAcceleration_->resetCoefficients( coefficients );
}

MarsdenTimeOffsetParameter::MarsdenTimeOffsetParameter(
        const std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > marsdenAcceleration,
        const std::string& associatedBody,
        const std::string& centralBody ):
    EstimatableParameter< double >( marsden_time_offset, associatedBody, centralBody ), marsdenAcceleration_( marsdenAcceleration )
{
    if( centralBody == "" )
    {
        throw std::runtime_error( "Error when creating Marsden time offset parameter; central body is empty." );
    }
}

}  // namespace estimatable_parameters

}  // namespace tudat
