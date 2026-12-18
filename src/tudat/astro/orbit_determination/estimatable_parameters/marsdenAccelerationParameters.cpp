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
        const std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > >& marsdenAccelerations,
        const std::string& associatedBody,
        const std::string& centralBody,
        const bool useA1,
        const bool useA2,
        const bool useA3 ):
    EstimatableParameter< Eigen::VectorXd >( marsden_acceleration_coefficients, associatedBody, centralBody ),
    marsdenAccelerations_( marsdenAccelerations )
{
    if( centralBody == "" )
    {
        throw std::runtime_error( "Error when creating Marsden acceleration coefficients parameter; central body is empty." );
    }

    if( marsdenAccelerations_.empty( ) )
    {
        throw std::runtime_error( "Error when creating Marsden acceleration coefficients parameter; no acceleration models provided." );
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

    for( unsigned int i = 1; i < marsdenAccelerations_.size( ); i++ )
    {
        for( unsigned int j = 0; j < coefficientIndices_.size( ); j++ )
        {
            if( marsdenAccelerations_.at( i )->getCoefficients( )( coefficientIndices_.at( j ) ) !=
                marsdenAccelerations_.at( 0 )->getCoefficients( )( coefficientIndices_.at( j ) ) )
            {
                throw std::runtime_error( "Error when creating Marsden acceleration coefficients parameter of " + associatedBody +
                                          ", coefficients are different in the acceleration models." );
            }
        }
    }
}

Eigen::VectorXd MarsdenAccelerationCoefficients::getParameterValue( )
{
    const Eigen::Vector3d coefficients = marsdenAccelerations_.at( 0 )->getCoefficients( );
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

    for( unsigned int i = 0; i < marsdenAccelerations_.size( ); i++ )
    {
        Eigen::Vector3d coefficients = marsdenAccelerations_.at( i )->getCoefficients( );
        for( unsigned int j = 0; j < coefficientIndices_.size( ); j++ )
        {
            coefficients( coefficientIndices_.at( j ) ) = parameterValue( j );
        }
        marsdenAccelerations_.at( i )->resetCoefficients( coefficients );
    }
}

MarsdenTimeOffsetParameter::MarsdenTimeOffsetParameter(
        const std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > >& marsdenAccelerations,
        const std::string& associatedBody,
        const std::string& centralBody ):
    EstimatableParameter< double >( marsden_time_offset, associatedBody, centralBody ), marsdenAccelerations_( marsdenAccelerations )
{
    if( centralBody == "" )
    {
        throw std::runtime_error( "Error when creating Marsden time offset parameter; central body is empty." );
    }

    if( marsdenAccelerations_.empty( ) )
    {
        throw std::runtime_error( "Error when creating Marsden time offset parameter; no acceleration models provided." );
    }

    for( unsigned int i = 1; i < marsdenAccelerations_.size( ); i++ )
    {
        if( marsdenAccelerations_.at( i )->getTimeOffset( ) != marsdenAccelerations_.at( 0 )->getTimeOffset( ) )
        {
            throw std::runtime_error( "Error when creating Marsden time offset parameter of " + associatedBody +
                                      ", time offsets are different in the acceleration models." );
        }
    }
}

}  // namespace estimatable_parameters

}  // namespace tudat
