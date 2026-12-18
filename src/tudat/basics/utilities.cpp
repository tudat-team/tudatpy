/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include <cmath>
#include <limits>
#include <locale>

#include "tudat/basics/utilities.h"

namespace tudat
{

namespace utilities
{

//! Get indices of pointer to single entry in multi-array (size 1) of doubles
std::array< boost::multi_array< double, 1 >::index, 1 > getMultiArrayIndexArray( const boost::multi_array< double, 1 >& multiArray,
                                                                                 const double* requestedElement )
{
    typedef boost::multi_array< double, 1 > NMultiArray;
    std::array< NMultiArray::index, 1 > currentIndices;

    for( unsigned int dir = 0; dir < 1; dir++ )
    {
        currentIndices[ dir ] = getMultiArrayIndex< 1 >( multiArray, requestedElement, dir );
    }

    return currentIndices;
}

//! Get indices of pointer to single entry in multi-array (size 2) of doubles
std::array< boost::multi_array< double, 2 >::index, 2 > getMultiArrayIndexArray( const boost::multi_array< double, 2 >& multiArray,
                                                                                 const double* requestedElement )
{
    typedef boost::multi_array< double, 2 > NMultiArray;
    std::array< NMultiArray::index, 2 > currentIndices;

    for( unsigned int dir = 0; dir < 2; dir++ )
    {
        currentIndices[ dir ] = getMultiArrayIndex< 2 >( multiArray, requestedElement, dir );
    }

    return currentIndices;
}

//! Get indices of pointer to single entry in multi-array (size 3) of doubles
std::array< boost::multi_array< double, 3 >::index, 3 > getMultiArrayIndexArray( const boost::multi_array< double, 3 >& multiArray,
                                                                                 const double* requestedElement )
{
    typedef boost::multi_array< double, 3 > NMultiArray;
    std::array< NMultiArray::index, 3 > currentIndices;

    for( unsigned int dir = 0; dir < 3; dir++ )
    {
        currentIndices[ dir ] = getMultiArrayIndex< 3 >( multiArray, requestedElement, dir );
    }

    return currentIndices;
}

/*!
 * Function to extract a map from string to 3d vector from a file. The first 4 columns are used and the rest is ignored if present
 * @param fileName path to file of interest
 * @param commentSymbol Lines starting with this character are ignored
 * @param separators String of characters that mark a new column
 * @return map with string to 3d vector
 */
template<>
std::map< std::string, Eigen::Vector3d > getMapFromFile< std::string, Eigen::Vector3d >( std::string fileName,
                                                                                         char commentSymbol,
                                                                                         std::string separators,
                                                                                         const int skipNumberOfEntries )
{
    std::ifstream file( fileName );
    if( !file.good( ) )
    {
        throw std::runtime_error( "Error when opening file: " + fileName + " could not be opened." );
    }
    std::string currentLine;
    std::vector< std::string > currentSplitLine;
    std::map< std::string, Eigen::Vector3d > namesAndPositions;
    while( std::getline( file, currentLine ) )
    {
        if( !currentLine.empty( ) && currentLine.at( 0 ) != commentSymbol )
        {
            boost::algorithm::trim( currentLine );
            boost::algorithm::split( currentSplitLine, currentLine, boost::is_any_of( separators ), boost::algorithm::token_compress_on );
            try
            {
                namesAndPositions[ currentSplitLine.at( 0 ) ] =
                        Eigen::Vector3d( utilities::stringToDouble( currentSplitLine.at( 1 + skipNumberOfEntries ) ),
                                         utilities::stringToDouble( currentSplitLine.at( 2 + skipNumberOfEntries ) ),
                                         utilities::stringToDouble( currentSplitLine.at( 3 + skipNumberOfEntries ) ) );
            }
            catch( ... )
            {
                continue;
            }  // Ignore lines that cannot be read

            if( namesAndPositions.empty( ) )
            {
                throw std::runtime_error( "Error when reading file: " + fileName + "has no lines in acceptable format." );
            }
        }
    }

    return namesAndPositions;
}

/*!
 * Function to extract a map from string to 3d vector from a file. The first 4 columns are used and the rest is ignored if present
 * @param fileName path to file of interest
 * @param commentSymbol Lines starting with this character are ignored
 * @param separators String of characters that mark a new column
 * @return map with string to 3d vector
 */
template<>
std::map< std::string, std::string > getMapFromFile< std::string, std::string >( std::string fileName,
                                                                                 char commentSymbol,
                                                                                 std::string separators,
                                                                                 const int skipNumberOfEntries )
{
    std::ifstream file( fileName );
    if( !file.good( ) )
    {
        throw std::runtime_error( "Error when opening file: " + fileName + " could not be opened." );
    }
    std::string currentLine;
    std::vector< std::string > currentSplitLine;
    std::map< std::string, std::string > namesAndPositions;
    while( std::getline( file, currentLine ) )
    {
        if( !currentLine.empty( ) && currentLine.at( 0 ) != commentSymbol )
        {
            boost::algorithm::trim( currentLine );
            boost::algorithm::split( currentSplitLine, currentLine, boost::is_any_of( separators ), boost::algorithm::token_compress_on );
            try
            {
                namesAndPositions[ currentSplitLine.at( 0 ) ] = currentSplitLine.at( 1 + skipNumberOfEntries );
            }
            catch( ... )
            {
                continue;
            }  // Ignore lines that cannot be read

            if( namesAndPositions.empty( ) )
            {
                throw std::runtime_error( "Error when reading file: " + fileName + "has no lines in acceptable format." );
            }
        }
    }

    return namesAndPositions;
}

//! Function to read a double from a string, always with a point as decimal separator
double stringToDouble( const std::string& text, std::size_t* position )
{
    // Infinity and NaN, which std::stod reads but a stream does not
    const std::size_t start = text.find_first_not_of( " \t\n\v\f\r" );
    if( start != std::string::npos )
    {
        const bool hasSign = ( text[ start ] == '+' || text[ start ] == '-' );
        const std::string word = text.substr( start + ( hasSign ? 1 : 0 ) );
        for( const std::string special : { "infinity", "inf", "nan" } )
        {
            if( boost::algorithm::istarts_with( word, special ) )
            {
                if( position != nullptr )
                {
                    *position = start + ( hasSign ? 1 : 0 ) + special.size( );
                }
                const double value =
                        ( special == "nan" ) ? std::numeric_limits< double >::quiet_NaN( ) : std::numeric_limits< double >::infinity( );
                return ( text[ start ] == '-' ) ? -value : value;
            }
        }
    }

    // A stream with the classic locale reads a point as decimal separator, whatever the C locale
    std::istringstream stream( text );
    stream.imbue( std::locale::classic( ) );
    double value = 0.0;
    stream >> value;
    if( stream.fail( ) )
    {
        // On overflow, the stream sets the largest value
        if( std::fabs( value ) == std::numeric_limits< double >::max( ) )
        {
            throw std::out_of_range( "Error, number in \"" + text + "\" is out of the range of a double" );
        }
        throw std::invalid_argument( "Error, could not read a number from \"" + text + "\"" );
    }

    if( position != nullptr )
    {
        *position = stream.eof( ) ? text.size( ) : static_cast< std::size_t >( stream.tellg( ) );
    }
    return value;
}

}  // namespace utilities

}  // namespace tudat
