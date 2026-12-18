/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/interface/spice/spiceInterface.h"
#include "tudat/astro/gravitation/timeDependentSphericalHarmonicsGravityField.h"
#include "tudat/astro/gravitation/triAxialEllipsoidGravity.h"
#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/environment_setup/createGravityField.h"
#include <boost/algorithm/string.hpp>

#include "tudat/io/ellipsoidalHarmonicsFileReader.h"
#include "tudat/io/basicInputOutput.h"
#include "tudat/math/basic/legendrePolynomials.h"
#include "tudat/astro/basic_astro/polyhedronFuntions.h"

namespace tudat
{

namespace simulation_setup
{

//! Get the path of the SH file for a SH model.
std::string getPathForSphericalHarmonicsModel( const SphericalHarmonicsModel sphericalHarmonicsModel )
{
    switch( sphericalHarmonicsModel )
    {
        case egm96:
            return paths::getGravityModelsPath( ) + "/Earth/egm96.txt";
        case ggm02c:
            return paths::getGravityModelsPath( ) + "/Earth/ggm02c.txt";
        case ggm02s:
            return paths::getGravityModelsPath( ) + "/Earth/ggm02s.txt";
        case goco05c:
            return paths::getGravityModelsPath( ) + "/Earth/GOCO05c.txt";
        case glgm3150:
            return paths::getGravityModelsPath( ) + "/Moon/glgm3150.txt";
        case gggrx1200:
            return paths::getGravityModelsPath( ) + "/Moon/gggrx_1200l_sha.tab";
        case lpe200:
            return paths::getGravityModelsPath( ) + "/Moon/lpe200.txt";
        case jgmro120d:
            return paths::getGravityModelsPath( ) + "/Mars/jgmro120d.txt";
        case jgmess160a:
            return paths::getGravityModelsPath( ) + "/Mercury/jgmess_160a_sha.tab";
        case shgj180u:
            return paths::getGravityModelsPath( ) + "/Venus/shgj180u.a01";
        default:
            std::cerr << "No path known for Spherical Harmonics Model " << sphericalHarmonicsModel << std::endl;
            throw;
    }
}

int getMaximumGravityFieldDegreeOrder( const SphericalHarmonicsModel sphericalHarmonicsModel )
{
    int maximumDegreeOrder = 0;
    switch( sphericalHarmonicsModel )
    {
        case egm96:
            maximumDegreeOrder = 200;
            break;
        case ggm02c:
            maximumDegreeOrder = 200;
            break;
        case ggm02s:
            maximumDegreeOrder = 160;
            break;
        case goco05c:
            maximumDegreeOrder = 719;
            break;
        case glgm3150:
            maximumDegreeOrder = 150;
            break;
        case gggrx1200:
            maximumDegreeOrder = 1199;
            break;
        case lpe200:
            maximumDegreeOrder = 200;
            break;
        case jgmro120d:
            maximumDegreeOrder = 120;
            break;
        case jgmess160a:
            maximumDegreeOrder = 160;
            break;
        case shgj180u:
            maximumDegreeOrder = 180;
            break;
        default:
            throw std::runtime_error( "No maximum degree known for Spherical Harmonics Model " +
                                      std::to_string( static_cast< int >( sphericalHarmonicsModel ) ) );
    }
    return maximumDegreeOrder;
}

//! Get the associated reference frame for a SH model.
std::string getReferenceFrameForSphericalHarmonicsModel( const SphericalHarmonicsModel sphericalHarmonicsModel )
{
    switch( sphericalHarmonicsModel )
    {
        case egm96:
        case ggm02c:
        case ggm02s:
        case goco05c:
            return "IAU_Earth";
        case glgm3150:
        case gggrx1200:
        case lpe200:
            return "IAU_Moon";
        case jgmro120d:
            return "IAU_Mars";
        case jgmess160a:
            return "IAU_Mercury";
        case shgj180u:
            return "IAU_Venus";
        default:
            std::cerr << "No reference frame known for Spherical Harmonics Model " << sphericalHarmonicsModel << std::endl;
            throw;
    }
}

//! Constructor with custom model.
FromFileSphericalHarmonicsGravityFieldSettings::FromFileSphericalHarmonicsGravityFieldSettings( const std::string& filePath,
                                                                                                const std::string& associatedReferenceFrame,
                                                                                                const int maximumDegree,
                                                                                                const int maximumOrder,
                                                                                                const int gravitationalParameterIndex,
                                                                                                const int referenceRadiusIndex,
                                                                                                const double gravitationalParameter,
                                                                                                const double referenceRadius ):
    SphericalHarmonicsGravityFieldSettings( gravitationalParameter,
                                            referenceRadius,
                                            Eigen::MatrixXd( ),
                                            Eigen::MatrixXd( ),
                                            associatedReferenceFrame ),
    filePath_( filePath ), maximumDegree_( maximumDegree ), maximumOrder_( maximumOrder ),
    gravitationalParameterIndex_( gravitationalParameterIndex ), referenceRadiusIndex_( referenceRadiusIndex )
{
    std::pair< Eigen::MatrixXd, Eigen::MatrixXd > coefficients;
    std::pair< double, double > referenceData =
            readGravityFieldFile( filePath, maximumDegree, maximumOrder, coefficients, gravitationalParameterIndex, referenceRadiusIndex );
    gravitationalParameter_ = gravitationalParameterIndex >= 0 ? referenceData.first : gravitationalParameter;
    referenceRadius_ = referenceRadiusIndex >= 0 ? referenceData.second : referenceRadius;
    cosineCoefficients_ = coefficients.first;
    sineCoefficients_ = coefficients.second;
}

//! Constructor with model included in Tudat.
FromFileSphericalHarmonicsGravityFieldSettings::FromFileSphericalHarmonicsGravityFieldSettings(
        const SphericalHarmonicsModel sphericalHarmonicsModel,
        const int maximumDegree ):
    FromFileSphericalHarmonicsGravityFieldSettings(
            getPathForSphericalHarmonicsModel( sphericalHarmonicsModel ),
            getReferenceFrameForSphericalHarmonicsModel( sphericalHarmonicsModel ),
            maximumDegree < 0 ? getMaximumGravityFieldDegreeOrder( sphericalHarmonicsModel ) : maximumDegree,
            maximumDegree < 0 ? getMaximumGravityFieldDegreeOrder( sphericalHarmonicsModel ) : maximumDegree,
            0,
            1 )
{
    sphericalHarmonicsModel_ = sphericalHarmonicsModel;
}

//! Function to read a gravity field file
std::pair< double, double > readGravityFieldFile( const std::string& fileName,
                                                  const int maximumDegree,
                                                  const int maximumOrder,
                                                  std::pair< Eigen::MatrixXd, Eigen::MatrixXd >& coefficients,
                                                  const int gravitationalParameterIndex,
                                                  const int referenceRadiusIndex,
                                                  const bool setZeroDegreeCosineCoefficientToOne )
{
    // Attempt to open gravity file.
    std::fstream stream( fileName.c_str( ), std::ios::in );
    if( stream.fail( ) )
    {
        throw std::runtime_error( "Pds gravity field data file could not be opened: " + fileName );
    }

    // Declare variables for reading file.
    std::vector< std::string > vectorOfIndividualStrings;
    vectorOfIndividualStrings.resize( 4 );
    std::string line;

    double gravitationalParameter = TUDAT_NAN;
    double referenceRadius = TUDAT_NAN;

    if( ( gravitationalParameterIndex >= 0 ) && ( referenceRadiusIndex >= 0 ) )
    {
        // Get first line of file.
        std::getline( stream, line );

        // Get reference radius and gravitational parameter from first line of file.
        boost::algorithm::trim( line );
        boost::algorithm::split(
                vectorOfIndividualStrings, line, boost::algorithm::is_any_of( "\t, " ), boost::algorithm::token_compress_on );
        if( gravitationalParameterIndex >= static_cast< int >( vectorOfIndividualStrings.size( ) ) ||
            referenceRadiusIndex >= static_cast< int >( vectorOfIndividualStrings.size( ) ) )
        {
            throw std::runtime_error( "Error when reading gravity field file, requested header index exceeds file contents" );
        }

        gravitationalParameter = std::stod( vectorOfIndividualStrings[ gravitationalParameterIndex ] );
        referenceRadius = std::stod( vectorOfIndividualStrings[ referenceRadiusIndex ] );
    }
    else if( ( !( gravitationalParameterIndex >= 0 ) && ( referenceRadiusIndex >= 0 ) ) ||
             ( ( gravitationalParameterIndex >= 0 ) && !( referenceRadiusIndex >= 0 ) ) )
    {
        throw std::runtime_error( "Error when reading gravity field file, must retrieve either both or neither of Re and mu" );
    }

    // Declare variables for reading in cosine and sine coefficients.
    int currentDegree = 0, currentOrder = 0;
    Eigen::MatrixXd cosineCoefficients = Eigen::MatrixXd( maximumDegree + 1, maximumOrder + 1 );
    cosineCoefficients.setZero( );
    Eigen::MatrixXd sineCoefficients = Eigen::MatrixXd( maximumDegree + 1, maximumOrder + 1 );
    sineCoefficients.setZero( );

    int counter = 0;
    std::string previousLine = "";
    // Read coefficients up to required maximum degree and order.
    while( !stream.fail( ) && !stream.eof( ) &&
           ( currentDegree < maximumDegree || ( currentDegree == maximumDegree && currentOrder < maximumOrder ) ) )
    {
        // Read current line
        std::getline( stream, line );
        bool isFirstLine = true;
        if( !line.empty( ) )
        {
            // Trim input string (removes all leading and trailing whitespaces).
            boost::algorithm::trim( line );

            // Split string into multiple strings, each containing one element from a line from the
            // data file.
            boost::algorithm::split(
                    vectorOfIndividualStrings, line, boost::algorithm::is_any_of( ", \t" ), boost::algorithm::token_compress_on );

            // Check current line for consistency
            if( vectorOfIndividualStrings.size( ) != 0 )
            {
                if( vectorOfIndividualStrings.size( ) < 4 &&
                    !( vectorOfIndividualStrings.size( ) == 1 && vectorOfIndividualStrings.at( 0 ).size( ) == 0 ) )
                {
                    std::string errorMessage = fileName + "; " + line + "; " + previousLine + "; " + std::to_string( counter ) +
                            "Error when reading pds gravity field file, number of fields is " +
                            std::to_string( vectorOfIndividualStrings.size( ) ) + "; full line is " + line + "; previouse line was " +
                            previousLine;
                    throw std::runtime_error( errorMessage );
                }
                else
                {
                    // Read current degree and orde from line.
                    currentDegree = static_cast< int >( std::round( std::stod( vectorOfIndividualStrings[ 0 ] ) ) );
                    currentOrder = static_cast< int >( std::round( std::stod( vectorOfIndividualStrings[ 1 ] ) ) );
                    // Set cosine and sine coefficients for current degree and order.
                    if( currentDegree <= maximumDegree && currentOrder <= maximumOrder )
                    {
                        if( isFirstLine )
                        {
                            for( char c : vectorOfIndividualStrings[ 2 ] )
                            {
                                if( c == 'd' || c == 'D' )
                                {
                                    throw std::runtime_error(
                                            "Error when reading spherical harmonic file, coefficients are provided with 'd' or 'D' to "
                                            "denote exponent. Use 'e' or 'E'." );
                                }
                            }
                            isFirstLine = false;
                        }
                        cosineCoefficients( currentDegree, currentOrder ) = std::stod( vectorOfIndividualStrings[ 2 ] );
                        sineCoefficients( currentDegree, currentOrder ) = std::stod( vectorOfIndividualStrings[ 3 ] );
                    }
                }
            }
        }
        previousLine = line;
        counter++;
    }

    // Set cosine coefficient at (0,0) to 1.
    if( setZeroDegreeCosineCoefficientToOne )
    {
        cosineCoefficients( 0, 0 ) = 1.0;
    }
    coefficients = std::make_pair( cosineCoefficients, sineCoefficients );

    return std::make_pair( gravitationalParameter, referenceRadius );
}

//! Function to read a spherical harmonics ASCII data record (SHADR) gravity field file
std::pair< double, double > readShadrGravityFieldFile( const std::string& fileName,
                                                       const int maximumDegree,
                                                       const int maximumOrder,
                                                       std::pair< Eigen::MatrixXd, Eigen::MatrixXd >& coefficients )
{
    // Read header record: reference radius (km), GM (km^3/s^2), GM uncertainty, degree, order, normalization state,
    // reference longitude, reference latitude
    std::ifstream stream( fileName );
    std::string line;
    std::getline( stream, line );
    std::vector< std::string > header;
    boost::algorithm::split(
            header, boost::algorithm::trim_copy( line ), boost::algorithm::is_any_of( ", \t" ), boost::algorithm::token_compress_on );
    if( header.size( ) < 6 )
    {
        throw std::runtime_error( "Error when reading SHADR gravity field file " + fileName + ", could not read header record." );
    }
    const int fileMaximumDegree = std::stoi( header.at( 3 ) );
    const int fileMaximumOrder = std::stoi( header.at( 4 ) );
    if( maximumDegree > fileMaximumDegree || maximumOrder > fileMaximumOrder )
    {
        throw std::runtime_error( "Error when reading SHADR gravity field file " + fileName + ", requested degree/order (" +
                                  std::to_string( maximumDegree ) + "/" + std::to_string( maximumOrder ) + ") exceeds that of the file (" +
                                  std::to_string( fileMaximumDegree ) + "/" + std::to_string( fileMaximumOrder ) + ")." );
    }

    // Normalization state 0 denotes unnormalized, and 1 normalized, coefficients
    const int normalizationState = std::stoi( header.at( 5 ) );
    if( normalizationState != 0 && normalizationState != 1 )
    {
        throw std::runtime_error( "Error when reading SHADR gravity field file " + fileName +
                                  ", only files with unnormalized (normalization state 0) or normalized (normalization state 1) "
                                  "coefficients are supported." );
    }

    // Read coefficient records (degree, order, C, S, C uncertainty, S uncertainty), which may be in any order. Covariance
    // records (with 8 fields) are skipped.
    Eigen::MatrixXd cosineCoefficients = Eigen::MatrixXd::Zero( maximumDegree + 1, maximumOrder + 1 );
    Eigen::MatrixXd sineCoefficients = Eigen::MatrixXd::Zero( maximumDegree + 1, maximumOrder + 1 );
    std::vector< std::string > fields;
    while( std::getline( stream, line ) )
    {
        boost::algorithm::split(
                fields, boost::algorithm::trim_copy( line ), boost::algorithm::is_any_of( ", \t" ), boost::algorithm::token_compress_on );
        if( fields.back( ).empty( ) )
        {
            fields.pop_back( );
        }
        if( fields.size( ) == 6 )
        {
            const int degree = std::stoi( fields.at( 0 ) );
            const int order = std::stoi( fields.at( 1 ) );
            if( degree <= maximumDegree && order <= maximumOrder )
            {
                cosineCoefficients( degree, order ) = std::stod( fields.at( 2 ) );
                sineCoefficients( degree, order ) = std::stod( fields.at( 3 ) );
            }
        }
    }
    cosineCoefficients( 0, 0 ) = 1.0;
    coefficients = std::make_pair( cosineCoefficients, sineCoefficients );
    if( normalizationState == 0 )
    {
        coefficients = basic_mathematics::convertUnnormalizedToGeodesyNormalizedCoefficients( coefficients.first, coefficients.second );
    }

    // Convert gravitational parameter and reference radius from km^3/s^2 and km to SI units
    return std::make_pair( std::stod( header.at( 1 ) ) * 1.0E9, std::stod( header.at( 0 ) ) * 1.0E3 );
}

//! Function to create a gravity field model.
std::shared_ptr< gravitation::GravityFieldModel > createGravityFieldModel(
        const std::shared_ptr< GravityFieldSettings > gravityFieldSettings,
        const std::string& body,
        const std::vector< std::shared_ptr< GravityFieldVariationSettings > >& gravityFieldVariationSettings )
{
    return createGravityFieldModel( gravityFieldSettings, body, SystemOfBodies( ), gravityFieldVariationSettings );
}

std::shared_ptr< gravitation::GravityFieldModel > createGravityFieldModel(
        const std::shared_ptr< GravityFieldSettings > gravityFieldSettings,
        const std::string& body,
        const SystemOfBodies& bodies,
        const std::vector< std::shared_ptr< GravityFieldVariationSettings > >& gravityFieldVariationSettings )
{
    using namespace tudat::gravitation;

    // Declare return object.
    std::shared_ptr< GravityFieldModel > gravityFieldModel;

    // Check which type of gravity field model is to be created.
    switch( gravityFieldSettings->getGravityFieldType( ) )
    {
        case central: {
            // Check whether settings for point mass gravity field model are consistent with its type.
            std::shared_ptr< CentralGravityFieldSettings > centralFieldSettings =
                    std::dynamic_pointer_cast< CentralGravityFieldSettings >( gravityFieldSettings );
            if( centralFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error, expected central field settings when making gravity field model for body " + body );
            }
            else if( gravityFieldVariationSettings.size( ) != 0 )
            {
                throw std::runtime_error( "Error, requested central gravity field, but field variations settings are not empty." );
            }
            else
            {
                // Create and initialize point mass gravity field model.
                gravityFieldModel = std::make_shared< GravityFieldModel >( centralFieldSettings->getGravitationalParameter( ) );
            }
            break;
        }
        case central_spice: {
            if( gravityFieldVariationSettings.size( ) != 0 )
            {
                throw std::runtime_error( "Error, requested central gravity field, but field variations settings are not empty." );
            }
            else
            {
                std::shared_ptr< SpiceCentralGravityFieldSettings > spiceGravityFieldSettings =
                        std::dynamic_pointer_cast< SpiceCentralGravityFieldSettings >( gravityFieldSettings );

                std::string bodyNameToUse = body;
                if( spiceGravityFieldSettings != nullptr )
                {
                    if( spiceGravityFieldSettings->getBodyOverrideName( ) != "" )
                    {
                        bodyNameToUse = spiceGravityFieldSettings->getBodyOverrideName( );
                    }
                }
                // Create and initialize point mass gravity field model from Spice.
                gravityFieldModel =
                        std::make_shared< GravityFieldModel >( spice_interface::getBodyGravitationalParameter( bodyNameToUse ) );
            }

            break;
        }
        case spherical_harmonic: {
            // Check whether settings for spherical harmonic gravity field model are consistent with
            // its type.
            std::shared_ptr< SphericalHarmonicsGravityFieldSettings > sphericalHarmonicFieldSettings =
                    std::dynamic_pointer_cast< SphericalHarmonicsGravityFieldSettings >( gravityFieldSettings );

            if( sphericalHarmonicFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error, expected spherical harmonic field settings when making gravity field model of " + body );
            }
            else
            {
                // Check consistency of cosine and sine coefficients.
                if( ( sphericalHarmonicFieldSettings->getCosineCoefficients( ).rows( ) !=
                      sphericalHarmonicFieldSettings->getSineCoefficients( ).rows( ) ) ||
                    ( sphericalHarmonicFieldSettings->getCosineCoefficients( ).cols( ) !=
                      sphericalHarmonicFieldSettings->getSineCoefficients( ).cols( ) ) )
                {
                    throw std::runtime_error( std::string( "Error when making spherical harmonic field, sine and " ) +
                                              std::string( "cosine matrix  sizes are not equal for body " ) + body );
                }
                else
                {
                    std::string associatedReferenceFrame = sphericalHarmonicFieldSettings->getAssociatedReferenceFrame( );
                    if( associatedReferenceFrame == "" )
                    {
                        std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris =
                                bodies.at( body )->getRotationalEphemeris( );
                        if( rotationalEphemeris == nullptr )
                        {
                            throw std::runtime_error( "Error when creating spherical harmonic gravity field for body " + body +
                                                      ", neither a frame ID nor a rotational model for the body have been defined" );
                        }
                        else
                        {
                            associatedReferenceFrame = rotationalEphemeris->getTargetFrameOrientation( );
                        }
                    }

                    if( gravityFieldVariationSettings.size( ) == 0 && sphericalHarmonicFieldSettings->getCreateTimeDependentField( ) == 0 )
                    {
                        // Create and initialize spherical harmonic gravity field model.
                        gravityFieldModel = std::make_shared< SphericalHarmonicsGravityField >(
                                sphericalHarmonicFieldSettings->getGravitationalParameter( ),
                                sphericalHarmonicFieldSettings->getReferenceRadius( ),
                                sphericalHarmonicFieldSettings->getCosineCoefficients( ),
                                sphericalHarmonicFieldSettings->getSineCoefficients( ),
                                associatedReferenceFrame );
                    }
                    else
                    {
                        if( bodies.at( body )->getGravityFieldModel( ) != nullptr )
                        {
                            std::string errorMessage = "Warning when making time-dependent gravity field model for body " + body +
                                    " existing gravity field is not empty but overwritten in Body! ";
                            throw std::runtime_error( errorMessage );
                        }

                        // Create preliminary TimeDependentSphericalHarmonicsGravityField, without actual variation settings.
                        gravityFieldModel = std::make_shared< TimeDependentSphericalHarmonicsGravityField >(
                                sphericalHarmonicFieldSettings->getGravitationalParameter( ),
                                sphericalHarmonicFieldSettings->getReferenceRadius( ),
                                sphericalHarmonicFieldSettings->getCosineCoefficients( ),
                                sphericalHarmonicFieldSettings->getSineCoefficients( ),
                                associatedReferenceFrame );
                    }
                }
            }
            break;
        }
        case polyhedron: {
            // Check whether settings for polyhedron gravity field model are consistent with its type.
            std::shared_ptr< PolyhedronGravityFieldSettings > polyhedronFieldSettings =
                    std::dynamic_pointer_cast< PolyhedronGravityFieldSettings >( gravityFieldSettings );

            if( polyhedronFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error, expected polyhedron settings when making gravity field model for body " + body );
            }
            else if( gravityFieldVariationSettings.size( ) != 0 )
            {
                throw std::runtime_error( "Error, requested polyhedron gravity field, but field variations settings are not empty." );
            }
            else
            {
                std::string associatedReferenceFrame = polyhedronFieldSettings->getAssociatedReferenceFrame( );
                if( associatedReferenceFrame == "" )
                {
                    std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris = bodies.at( body )->getRotationalEphemeris( );
                    if( rotationalEphemeris == nullptr )
                    {
                        throw std::runtime_error( "Error when creating polyhedron gravity field for body " + body +
                                                  ", neither a frame ID nor a rotational model for the body have been defined" );
                    }
                    else
                    {
                        associatedReferenceFrame = rotationalEphemeris->getTargetFrameOrientation( );
                    }
                }

                // Create and initialize polyhedron gravity field model.
                gravityFieldModel = std::make_shared< PolyhedronGravityField >( polyhedronFieldSettings->getGravitationalParameter( ),
                                                                                polyhedronFieldSettings->getVerticesCoordinates( ),
                                                                                polyhedronFieldSettings->getVerticesDefiningEachFacet( ),
                                                                                associatedReferenceFrame );
            }
            break;
        }
        case one_dimensional_ring: {
            // Check whether settings for ring gravity field model are consistent with its type.
            std::shared_ptr< RingGravityFieldSettings > ringFieldSettings =
                    std::dynamic_pointer_cast< RingGravityFieldSettings >( gravityFieldSettings );

            if( ringFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error, expected ring gravity settings when making gravity field model for body " + body );
            }
            else if( gravityFieldVariationSettings.size( ) != 0 )
            {
                throw std::runtime_error( "Error, requested ring gravity field, but field variations settings are not empty." );
            }
            else
            {
                std::string associatedReferenceFrame = ringFieldSettings->getAssociatedReferenceFrame( );
                if( associatedReferenceFrame == "" )
                {
                    std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris = bodies.at( body )->getRotationalEphemeris( );
                    if( rotationalEphemeris == nullptr )
                    {
                        throw std::runtime_error( "Error when creating ring gravity field for body " + body +
                                                  ", neither a frame ID nor a rotational model for the body have been defined" );
                    }
                    else
                    {
                        associatedReferenceFrame = rotationalEphemeris->getTargetFrameOrientation( );
                    }
                }

                // Create and initialize ring gravity field model.
                gravityFieldModel = std::make_shared< RingGravityField >( ringFieldSettings->getGravitationalParameter( ),
                                                                          ringFieldSettings->getRingRadius( ),
                                                                          ringFieldSettings->getEllipticIntegralSFromDAndB( ),
                                                                          associatedReferenceFrame );
            }

            break;
        }
        case ellipsoidal_harmonic: {
            // Check whether settings for ellipsoidal harmonics gravity field model are consistent with its type.
            std::shared_ptr< EllipsoidalHarmonicsGravityFieldSettings > ellipsoidalHarmonicsFieldSettings =
                    std::dynamic_pointer_cast< EllipsoidalHarmonicsGravityFieldSettings >( gravityFieldSettings );

            if( ellipsoidalHarmonicsFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error when making gravity field model for body " + body +
                                          ", expected ellipsoidal harmonics gravity settings." );
            }
            else if( gravityFieldVariationSettings.size( ) != 0 )
            {
                throw std::runtime_error( "Error when making ellipsoidal harmonics gravity field for body " + body +
                                          ", field variations are not supported." );
            }
            else
            {
                std::string associatedReferenceFrame = ellipsoidalHarmonicsFieldSettings->getAssociatedReferenceFrame( );
                if( associatedReferenceFrame == "" )
                {
                    std::shared_ptr< ephemerides::RotationalEphemeris > rotationalEphemeris = bodies.at( body )->getRotationalEphemeris( );
                    if( rotationalEphemeris == nullptr )
                    {
                        throw std::runtime_error( "Error when creating ellipsoidal harmonics gravity field for body " + body +
                                                  ", neither a frame ID nor a rotational model for the body have been defined" );
                    }
                    else
                    {
                        associatedReferenceFrame = rotationalEphemeris->getTargetFrameOrientation( );
                    }
                }

                // Create and initialize ellipsoidal harmonics gravity field model.
                gravityFieldModel = std::make_shared< EllipsoidalHarmonicsGravityField >(
                        ellipsoidalHarmonicsFieldSettings->getReferenceEllipsoidSemiAxes( ),
                        ellipsoidalHarmonicsFieldSettings->getCoefficients( ),
                        ellipsoidalHarmonicsFieldSettings->getLameFunctionCoefficients( ),
                        ellipsoidalHarmonicsFieldSettings->getTransformFactors( ),
                        ellipsoidalHarmonicsFieldSettings->getQuadratureOrder( ),
                        ellipsoidalHarmonicsFieldSettings->getRadialTableGridPoints( ),
                        ellipsoidalHarmonicsFieldSettings->getRadialTableLargestRadius( ),
                        associatedReferenceFrame );
            }

            break;
        }
        default:
            throw std::runtime_error( "Error, did not recognize gravity field model settings type " +
                                      std::to_string( gravityFieldSettings->getGravityFieldType( ) ) );
    }

    return gravityFieldModel;
}

//! Function to create gravity field settings for a homogeneous triaxial ellipsoid
std::shared_ptr< SphericalHarmonicsGravityFieldSettings > createHomogeneousTriAxialEllipsoidGravitySettings(
        const double axisA,
        const double axisB,
        const double axisC,
        const double ellipsoidDensity,
        const int maximumDegree,
        const int maximumOrder,
        const std::string& associatedReferenceFrame,
        const double gravitationalConstant )
{
    // Compute reference quantities
    double ellipsoidGravitationalParameter =
            gravitation::calculateTriAxialEllipsoidVolume( axisA, axisB, axisC ) * ellipsoidDensity * gravitationalConstant;
    double ellipsoidReferenceRadius = gravitation::calculateTriAxialEllipsoidReferenceRadius( axisA, axisB, axisC );

    // Compute coefficients
    std::pair< Eigen::MatrixXd, Eigen::MatrixXd > coefficients =
            gravitation::createTriAxialEllipsoidNormalizedSphericalHarmonicCoefficients( axisA, axisB, axisC, maximumDegree, maximumOrder );

    return std::make_shared< SphericalHarmonicsGravityFieldSettings >(
            ellipsoidGravitationalParameter, ellipsoidReferenceRadius, coefficients.first, coefficients.second, associatedReferenceFrame );
}

//! Function to create gravity field settings for a homogeneous triaxial ellipsoid
std::shared_ptr< SphericalHarmonicsGravityFieldSettings > createHomogeneousTriAxialEllipsoidGravitySettings(
        const double axisA,
        const double axisB,
        const double axisC,
        const int maximumDegree,
        const int maximumOrder,
        const std::string& associatedReferenceFrame,
        const double ellipsoidGravitationalParameter )
{
    // Compute reference quantities
    double ellipsoidReferenceRadius = gravitation::calculateTriAxialEllipsoidReferenceRadius( axisA, axisB, axisC );

    // Compute coefficients
    std::pair< Eigen::MatrixXd, Eigen::MatrixXd > coefficients =
            gravitation::createTriAxialEllipsoidNormalizedSphericalHarmonicCoefficients( axisA, axisB, axisC, maximumDegree, maximumOrder );

    return std::make_shared< SphericalHarmonicsGravityFieldSettings >(
            ellipsoidGravitationalParameter, ellipsoidReferenceRadius, coefficients.first, coefficients.second, associatedReferenceFrame );
}

std::shared_ptr< RigidBodyProperties > createRigidBodyProperties(
        const std::shared_ptr< RigidBodyPropertiesSettings > massPropertiesSettings,
        const std::string& body,
        const SystemOfBodies& bodies )
{
    using namespace simulation_setup;

    std::shared_ptr< RigidBodyProperties > rigidBodyProperties;
    switch( massPropertiesSettings->getRigidBodyPropertiesType( ) )
    {
        case constant_rigid_body_properties: {
            std::shared_ptr< ConstantRigidBodyPropertiesSettings > constantRigidBodyPropertiesSettings =
                    std::dynamic_pointer_cast< ConstantRigidBodyPropertiesSettings >( massPropertiesSettings );
            if( constantRigidBodyPropertiesSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating constant_rigid_body_properties, input type is incompatible" );
            }

            rigidBodyProperties =
                    std::make_shared< TimeDependentRigidBodyProperties >( constantRigidBodyPropertiesSettings->getMass( ),
                                                                          constantRigidBodyPropertiesSettings->getCenterOfMass( ),
                                                                          constantRigidBodyPropertiesSettings->getInertiaTensor( ) );
            break;
        }
        case from_function_rigid_body_properties: {
            std::shared_ptr< FromFunctionRigidBodyPropertiesSettings > fromFunctionRigidBodyPropertiesSettings =
                    std::dynamic_pointer_cast< FromFunctionRigidBodyPropertiesSettings >( massPropertiesSettings );
            if( fromFunctionRigidBodyPropertiesSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating from_function_rigid_body_properties, input type is incompatible" );
            }

            rigidBodyProperties = std::make_shared< TimeDependentRigidBodyProperties >(
                    fromFunctionRigidBodyPropertiesSettings->getMassFunction( ),
                    fromFunctionRigidBodyPropertiesSettings->getCenterOfMassFunction( ),
                    fromFunctionRigidBodyPropertiesSettings->getInertiaTensorFunction( ),
                    fromFunctionRigidBodyPropertiesSettings->getInertiaTensorDerivativeFunction( ) );
            break;
        }
        case from_gravity_field_rigid_body_properties: {
            const std::shared_ptr< FromGravityFieldRigidBodyPropertiesSettings > fromGravityFieldSettings =
                    std::dynamic_pointer_cast< FromGravityFieldRigidBodyPropertiesSettings >( massPropertiesSettings );
            if( fromGravityFieldSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating gravity-derived rigid-body properties: settings type is incompatible." );
            }
            if( bodies.at( body )->getGravityFieldModel( ) == nullptr )
            {
                throw std::runtime_error( "Error when creating gravity-derived rigid-body properties for " + body +
                                          ": no gravity field exists." );
            }
            rigidBodyProperties = std::make_shared< FromGravityFieldRigidBodyProperties >(
                    bodies.at( body )->getGravityFieldModel( ), fromGravityFieldSettings->getScaledMeanMomentOfInertia( ) );
            break;
        }
        case mass_dependent_rigid_body_properties: {
            std::shared_ptr< MassDependentMassDistributionSettings > massDependentMassDistributionSettings =
                    std::dynamic_pointer_cast< MassDependentMassDistributionSettings >( massPropertiesSettings );
            if( massDependentMassDistributionSettings == nullptr )
            {
                throw std::runtime_error( "Error when creating mass_dependent_rigid_body_properties, input type is incompatible" );
            }

            rigidBodyProperties = std::make_shared< MassDependentRigidBodyProperties >(
                    massDependentMassDistributionSettings->getCurrentMass( ),
                    massDependentMassDistributionSettings->getCenterOfMassFunction( ),
                    massDependentMassDistributionSettings->getInertiaTensorFunction( ),
                    massDependentMassDistributionSettings->getInertiaTensorDerivativeFunction( ) );
            break;
        }
        default:
            throw std::runtime_error( "Error when creating body mass properties, did not recognize type " +
                                      std::to_string( massPropertiesSettings->getRigidBodyPropertiesType( ) ) );
    }
    return rigidBodyProperties;
}
std::shared_ptr< GravityFieldSettings > ellipsoidalHarmonicsGravitySettingsFromFiles( const Eigen::Vector3d& referenceEllipsoidSemiAxes,
                                                                                      const std::string& coefficientFile,
                                                                                      const std::string& lameFunctionCoefficientFile,
                                                                                      const std::string& transformFactorFile,
                                                                                      const int maximumDegree,
                                                                                      const int quadratureOrder,
                                                                                      const int radialTableGridPoints,
                                                                                      const double radialTableLargestRadius,
                                                                                      const std::string& associatedReferenceFrame )
{
    return std::make_shared< EllipsoidalHarmonicsGravityFieldSettings >(
            referenceEllipsoidSemiAxes,
            input_output::readEllipsoidalHarmonicCoefficients( coefficientFile, maximumDegree ),
            input_output::readLameFunctionCoefficients( lameFunctionCoefficientFile, maximumDegree ),
            input_output::readEllipsoidalHarmonicTransformFactors( transformFactorFile, maximumDegree ),
            quadratureOrder,
            radialTableGridPoints,
            radialTableLargestRadius,
            associatedReferenceFrame );
}

}  // namespace simulation_setup

}  // namespace tudat
