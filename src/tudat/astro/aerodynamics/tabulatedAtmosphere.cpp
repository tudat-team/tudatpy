/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 */

#include "tudat/astro/aerodynamics/tabulatedAtmosphere.h"

#include <cmath>
#include <iostream>

#include "tudat/io/matrixTextFileReader.h"

namespace tudat
{

namespace aerodynamics
{

using namespace interpolators;

//! Check uniqueness of input.
template< typename VariableType >
void checkVariableUniqueness( std::vector< VariableType > variables )
{
    // Sort variables
    std::sort( variables.begin( ), variables.end( ) );

    // Check uniqueness
    unsigned int numberOfUniqueElements = std::distance( variables.begin( ), std::unique( variables.begin( ), variables.end( ) ) );

    // Give error in case of non-unique variables
    if( numberOfUniqueElements != variables.size( ) )
    {
        throw std::runtime_error( "Error, in tabulated atmosphere. Duplicate entry in (in)dependent variables." );
    }
}

//! Function to create the interpolators based on the tabulated atmosphere files.
void TabulatedAtmosphere::createAtmosphereInterpolators( )
{
    // Check uniqueness
    checkVariableUniqueness< AtmosphereDependentVariables >( dependentVariables_ );
    checkVariableUniqueness< AtmosphereIndependentVariables >( independentVariables_ );

    // Retrieve number of dependent variables from user.
    unsigned int numberOfDependentVariables = dependentVariables_.size( );

    // Check that number of dependent variables does not exceed limit
    if( numberOfDependentVariables > dependentVariablesDependency_.size( ) )
    {
        throw std::runtime_error( "Error, in tabulated atmosphere. Number of dependent variables exceeds current limit." );
    }

    // Check input consistency
    if( independentVariables_.size( ) != 1 )
    {
        if( atmosphereTableFile_.size( ) != numberOfDependentVariables )
        {
            throw std::runtime_error(
                    "Error when creating tabulated atmosphere from file, "
                    "number of specified dependent variables differs from file." );
        }

        // Retrieve number of independent variables from file.
        numberOfIndependentVariables_ = input_output::getNumberOfIndependentVariablesInCoefficientFile( atmosphereTableFile_.at( 0 ) );

        // Check that number of independent variables does not exceed limit
        if( ( numberOfIndependentVariables_ < 1 ) || ( numberOfIndependentVariables_ > 4 ) )
        {
            throw std::runtime_error( "Error when reading tabulated atmosphere from file, found " +
                                      std::to_string( numberOfIndependentVariables_ ) +
                                      " independent variables, up to 4 currently supported." );
        }

        // Check input consistency
        if( independentVariables_.size( ) != numberOfIndependentVariables_ )
        {
            throw std::runtime_error(
                    "Error when creating tabulated atmosphere from file, "
                    "number of specified independent variables differs from file." );
        }
    }
    else
    {
        numberOfIndependentVariables_ = 1;  // if only one independent variable is specified, only one file will
                                            // be provided, and it cannot be opened with the same function
    }

    // Get order of dependent variables
    for( unsigned int i = 0; i < numberOfDependentVariables; i++ )
    {
        dependentVariablesDependency_.at( dependentVariables_.at( i ) ) = true;
        dependentVariableIndices_.at( dependentVariables_.at( i ) ) = i;
    }

    // Check that density, pressure and temperature are present
    if( !( dependentVariablesDependency_.at( 0 ) || dependentVariablesDependency_.at( 1 ) || dependentVariablesDependency_.at( 2 ) ) )
    {
        throw std::runtime_error(
                "Error, tabulated atmosphere must be initialized with at least "
                "density, pressure and temperature." );
    }

    // Use the constant specific gas constant only if it does not follow from the table (see getSpecificGasConstant)
    const bool isGasConstantFromTable = dependentVariablesDependency_.at( gas_constant_dependent_atmosphere ) ||
            dependentVariablesDependency_.at( molar_mass_dependent_atmosphere ) ||
            ( dependentVariablesDependency_.at( density_dependent_atmosphere ) &&
              dependentVariablesDependency_.at( pressure_dependent_atmosphere ) &&
              dependentVariablesDependency_.at( temperature_dependent_atmosphere ) );
    if( isGasConstantFromTable && !std::isnan( specificGasConstant_ ) )
    {
        std::cerr << "Warning when creating tabulated atmosphere, the specific gas constant follows from the table, so the provided "
                     "constant value of "
                  << specificGasConstant_ << " J/(kg K) is not used." << std::endl;
        specificGasConstant_ = TUDAT_NAN;
    }
    else if( !isGasConstantFromTable && std::isnan( specificGasConstant_ ) )
    {
        specificGasConstant_ = physical_constants::SPECIFIC_GAS_CONSTANT_AIR;
    }

    // Assign values to default boundary handling methods
    if( boundaryHandling_.empty( ) )
    {
        boundaryHandling_ = std::vector< BoundaryInterpolationType >( numberOfIndependentVariables_, use_boundary_value );
    }
    else
    {
        if( boundaryHandling_.size( ) != numberOfIndependentVariables_ )
        {
            throw std::runtime_error(
                    "Error, in tabulated atmosphere. Number of boundary handling methods provided does "
                    "not match number of independent variables." );
        }
    }

    // Assign values to default extrapolation values
    if( defaultExtrapolationValue_.empty( ) )
    {
        defaultExtrapolationValue_ = std::vector< std::vector< std::pair< double, double > > >(
                numberOfDependentVariables,
                std::vector< std::pair< double, double > >( numberOfIndependentVariables_,
                                                            std::make_pair( IdentityElement::getAdditionIdentity< double >( ),
                                                                            IdentityElement::getAdditionIdentity< double >( ) ) ) );
    }
    else
    {
        if( defaultExtrapolationValue_.size( ) != numberOfDependentVariables )
        {
            throw std::runtime_error(
                    "Error, in tabulated atmosphere. Number of default extrapolation values provided "
                    "does not match number of dependent variables." );
        }
    }

    // Create interpolators for variables requested by users, depending on the number of variables
    switch( numberOfIndependentVariables_ )
    {
        case 1: {
            // Call approriate file reading function for 1 independent variables
            Eigen::MatrixXd tabulatedAtmosphereData = input_output::readMatrixFromFile( atmosphereTableFile_.at( 0 ), " \t", "%" );

            // Extract information on file size
            unsigned int numberOfColumnsInFile = tabulatedAtmosphereData.cols( );
            unsigned int numberOfRowsInFile = tabulatedAtmosphereData.rows( );

            // Check whether data is present in the file.
            if( numberOfRowsInFile < 1 || numberOfColumnsInFile < 1 )
            {
                std::string errorMessage =
                        "Error, in tabulated atmosphere. The atmosphere table file " + atmosphereTableFile_.at( 0 ) + " is empty";
                throw std::runtime_error( errorMessage );
            }

            // Check whether number of dependent variables matches number of columns
            if( numberOfDependentVariables != ( numberOfColumnsInFile - 1 ) )
            {
                throw std::runtime_error(
                        "Error, in tabulated atmosphere. "
                        "Number of specified dependent variables does not match file." );
            }

            // Assign sizes to vectors
            independentVariablesData_.resize( numberOfIndependentVariables_ );
            std::vector< std::vector< double > > dependentVariablesData;
            dependentVariablesData.resize( numberOfDependentVariables );

            // Extract variables from file
            for( unsigned int i = 0; i < numberOfRowsInFile; i++ )
            {
                independentVariablesData_.at( 0 ).push_back( tabulatedAtmosphereData( i, 0 ) );
                for( unsigned int j = 0; j < dependentVariablesDependency_.size( ); j++ )
                {
                    if( dependentVariablesDependency_.at( j ) )
                    {
                        dependentVariablesData.at( dependentVariableIndices_.at( j ) )
                                .push_back( tabulatedAtmosphereData( i, dependentVariableIndices_.at( j ) + 1 ) );
                    }
                }
            }

            // Create interpolators for density, pressure and temperature
            interpolatorForDensity_ = std::make_shared< CubicSplineInterpolatorDouble >(
                    independentVariablesData_.at( 0 ),
                    dependentVariablesData.at( dependentVariableIndices_.at( 0 ) ),
                    huntingAlgorithm,
                    boundaryHandling_.at( 0 ),
                    defaultExtrapolationValue_.at( dependentVariableIndices_.at( 0 ) ).at( 0 ) );
            interpolatorForPressure_ = std::make_shared< CubicSplineInterpolatorDouble >(
                    independentVariablesData_.at( 0 ),
                    dependentVariablesData.at( dependentVariableIndices_.at( 1 ) ),
                    huntingAlgorithm,
                    boundaryHandling_.at( 0 ),
                    defaultExtrapolationValue_.at( dependentVariableIndices_.at( 1 ) ).at( 0 ) );
            interpolatorForTemperature_ = std::make_shared< CubicSplineInterpolatorDouble >(
                    independentVariablesData_.at( 0 ),
                    dependentVariablesData.at( dependentVariableIndices_.at( 2 ) ),
                    huntingAlgorithm,
                    boundaryHandling_.at( 0 ),
                    defaultExtrapolationValue_.at( dependentVariableIndices_.at( 2 ) ).at( 0 ) );

            // Create remaining interpolators, if requested by user
            if( dependentVariablesDependency_.at( 3 ) )
            {
                interpolatorForGasConstant_ = std::make_shared< CubicSplineInterpolatorDouble >(
                        independentVariablesData_.at( 0 ),
                        dependentVariablesData.at( dependentVariableIndices_.at( 3 ) ),
                        huntingAlgorithm,
                        boundaryHandling_.at( 0 ),
                        defaultExtrapolationValue_.at( dependentVariableIndices_.at( 3 ) ).at( 0 ) );
            }
            if( dependentVariablesDependency_.at( 4 ) )
            {
                interpolatorForSpecificHeatRatio_ = std::make_shared< CubicSplineInterpolatorDouble >(
                        independentVariablesData_.at( 0 ),
                        dependentVariablesData.at( dependentVariableIndices_.at( 4 ) ),
                        huntingAlgorithm,
                        boundaryHandling_.at( 0 ),
                        defaultExtrapolationValue_.at( dependentVariableIndices_.at( 4 ) ).at( 0 ) );
            }
            if( dependentVariablesDependency_.at( 5 ) )
            {
                interpolatorForMolarMass_ = std::make_shared< CubicSplineInterpolatorDouble >(
                        independentVariablesData_.at( 0 ),
                        dependentVariablesData.at( dependentVariableIndices_.at( 5 ) ),
                        huntingAlgorithm,
                        boundaryHandling_.at( 0 ),
                        defaultExtrapolationValue_.at( dependentVariableIndices_.at( 5 ) ).at( 0 ) );
            }
            break;
        }
        case 2: {
            createMultiDimensionalAtmosphereInterpolators< 2 >( );
            break;
        }
        case 3: {
            createMultiDimensionalAtmosphereInterpolators< 3 >( );
            break;
        }
        case 4: {
            createMultiDimensionalAtmosphereInterpolators< 4 >( );
            break;
        }
        default:
            throw std::runtime_error( "Error, multi-dimensional atmosphere with N>4 not yet implemented" );
    }
}

//! Create interpolators for specified dependent variables, taking into consideration the number
//! of independent variables (which is greater than one).
template< unsigned int NumberOfIndependentVariables >
void TabulatedAtmosphere::createMultiDimensionalAtmosphereInterpolators( )
{
    // Call approriate file reading function for N independent variables
    std::pair< std::vector< boost::multi_array< double, static_cast< size_t >( NumberOfIndependentVariables ) > >,
               std::vector< std::vector< double > > >
            tabulatedAtmosphereData;

    // Extract data
    tabulatedAtmosphereData = input_output::readTabulatedAtmosphere< NumberOfIndependentVariables >( atmosphereTableFile_ );

    // Assign independent variables
    independentVariablesData_ = tabulatedAtmosphereData.second;

    // Create interpolators for density, pressure and temperature
    interpolatorForDensity_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
            independentVariablesData_,
            tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 0 ) ),
            huntingAlgorithm,
            boundaryHandling_,
            defaultExtrapolationValue_.at( dependentVariableIndices_.at( 0 ) ) );
    interpolatorForPressure_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
            independentVariablesData_,
            tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 1 ) ),
            huntingAlgorithm,
            boundaryHandling_,
            defaultExtrapolationValue_.at( dependentVariableIndices_.at( 1 ) ) );
    interpolatorForTemperature_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
            independentVariablesData_,
            tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 2 ) ),
            huntingAlgorithm,
            boundaryHandling_,
            defaultExtrapolationValue_.at( dependentVariableIndices_.at( 2 ) ) );

    // Create remaining interpolators, if requested by user
    if( dependentVariablesDependency_.at( 3 ) )
    {
        interpolatorForGasConstant_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
                independentVariablesData_,
                tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 3 ) ),
                huntingAlgorithm,
                boundaryHandling_,
                defaultExtrapolationValue_.at( dependentVariableIndices_.at( 3 ) ) );
    }
    if( dependentVariablesDependency_.at( 4 ) )
    {
        interpolatorForSpecificHeatRatio_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
                independentVariablesData_,
                tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 4 ) ),
                huntingAlgorithm,
                boundaryHandling_,
                defaultExtrapolationValue_.at( dependentVariableIndices_.at( 4 ) ) );
    }
    if( dependentVariablesDependency_.at( 5 ) )
    {
        interpolatorForMolarMass_ = std::make_shared< MultiLinearInterpolator< double, double, NumberOfIndependentVariables > >(
                independentVariablesData_,
                tabulatedAtmosphereData.first.at( dependentVariableIndices_.at( 5 ) ),
                huntingAlgorithm,
                boundaryHandling_,
                defaultExtrapolationValue_.at( dependentVariableIndices_.at( 5 ) ) );
    }
}

double TabulatedAtmosphere::getSpecificGasConstant( const double altitude,
                                                    const double longitude,
                                                    const double latitude,
                                                    const double time )
{
    if( dependentVariablesDependency_.at( gas_constant_dependent_atmosphere ) )
    {
        // Get list of independent variables
        std::vector< double > independentVariableData;
        for( unsigned int i = 0; i < numberOfIndependentVariables_; i++ )
        {
            switch( independentVariables_.at( i ) )
            {
                case altitude_dependent_atmosphere:
                    independentVariableData.push_back( altitude );
                    break;
                case longitude_dependent_atmosphere:
                    independentVariableData.push_back( longitude );
                    break;
                case latitude_dependent_atmosphere:
                    independentVariableData.push_back( latitude );
                    break;
                case time_dependent_atmosphere:
                    independentVariableData.push_back( time );
                    break;
            }
        }

        // Give output

        try
        {
            return interpolatorForGasConstant_->interpolate( independentVariableData );
        }
        catch( std::runtime_error& caughtException )
        {
            throw std::runtime_error( "Error in tabulated gas constant.\nOriginal error: " + std::string( caughtException.what( ) ) );
        }
    }
    else if( dependentVariablesDependency_.at( molar_mass_dependent_atmosphere ) )
    {
        return physical_constants::MOLAR_GAS_CONSTANT / getMolarMass( altitude, longitude, latitude, time );
    }
    else if( dependentVariablesDependency_.at( density_dependent_atmosphere ) &&
             dependentVariablesDependency_.at( pressure_dependent_atmosphere ) &&
             dependentVariablesDependency_.at( temperature_dependent_atmosphere ) )
    {
        // Ideal gas law, p = rho R T, which does not define R at zero density (where there is no aerodynamic force), pressure or
        // temperature; the value for air is used there
        const double density = getDensity( altitude, longitude, latitude, time );
        const double pressure = getPressure( altitude, longitude, latitude, time );
        const double temperature = getTemperature( altitude, longitude, latitude, time );
        if( density > 0.0 && pressure > 0.0 && temperature > 0.0 )
        {
            return pressure / ( density * temperature );
        }
        else
        {
            if( !isGasConstantFallbackWarningPrinted_ )
            {
                std::cerr << "Warning, tabulated atmosphere density, pressure or temperature is not positive, so the specific gas "
                             "constant p / ( rho T ) is undefined there and the value for air is used. This warning is printed only once "
                             "for this atmosphere model."
                          << std::endl;
                isGasConstantFallbackWarningPrinted_ = true;
            }
            return physical_constants::SPECIFIC_GAS_CONSTANT_AIR;
        }
    }
    else
    {
        return specificGasConstant_;
    }
}

double TabulatedAtmosphere::replaceNegativeValueWithZero( const double value, bool& isWarningPrinted, const std::string& variableName )
{
    if( value < 0.0 )
    {
        if( !isWarningPrinted )
        {
            std::cerr << "Warning, tabulated atmosphere " << variableName
                      << " is negative, it is set to 0. This warning is printed only once for this variable of this atmosphere model."
                      << std::endl;
            isWarningPrinted = true;
        }
        return 0.0;
    }
    return value;
}

double TabulatedAtmosphere::getMeanMolarMass( const double altitude, const double longitude, const double latitude, const double time )
{
    if( dependentVariablesDependency_.at( molar_mass_dependent_atmosphere ) )
    {
        return getMolarMass( altitude, longitude, latitude, time );
    }
    else
    {
        return AtmosphereModel::getMeanMolarMass( altitude, longitude, latitude, time );
    }
}

}  // namespace aerodynamics

}  // namespace tudat
