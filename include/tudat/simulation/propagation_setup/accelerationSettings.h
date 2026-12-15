/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_ACCELERATIONSETTINGS_H
#define TUDAT_ACCELERATIONSETTINGS_H

#include <algorithm>
#include <functional>
#include <iostream>
#include <memory>

#include <map>
#include <string>
#include <tuple>
#include <vector>

#include <Eigen/Core>

#include "tudat/basics/basicTypedefs.h"
#include "tudat/math/basic/mathematicalConstants.h"
#include "tudat/astro/basic_astro/accelerationModelTypes.h"
#include "tudat/simulation/environment_setup/createRadiationPressureTargetModel.h"
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/tuple.hpp>
#include <cereal/types/vector.hpp>
#include "tudat/io/serialization/file_io_declarations.h"

// #include "tudat/math/interpolators/createInterpolator.h"

#include "tudat/basics/parallelFor.h"

namespace tudat
{

namespace simulation_setup
{

// Class for providing settings for acceleration model.
/*
 *  Class for providing settings for acceleration model. This class is a functional (base) class for
 *  settings of acceleration models that  require no information in addition to their type.
 *  Classes defining settings for acceleration models requiring additional information must be
 *  derived from this class.
 *  Bodies exerting and undergong acceleration are set externally from this class.
 *  This class can be used for the easy setup of acceleration models
 *  (see createAccelerationModels.h), but users may also chose to do so manually.
 *  (Derived) Class members are all public, for ease of access and modification.
 */
//! @get_docstring(AccelerationSettings.__docstring__)
class AccelerationSettings
{
public:
    // Constructor
    AccelerationSettings( const basic_astrodynamics::AvailableAcceleration accelerationType ): accelerationType_( accelerationType ) {}

    virtual ~AccelerationSettings( ) = default;

    // Type of acceleration
    basic_astrodynamics::AvailableAcceleration accelerationType_;

    // Used for serialization testing
    bool operator==( const AccelerationSettings& rhs ) const
    {
        return equals( rhs );
    }

    bool operator!=( const AccelerationSettings& rhs ) const
    {
        return !equals( rhs );
    }

    //! Save acceleration settings to a JSON file
    TUDAT_DECLARE_FILE_IO_POLYMORPHIC( AccelerationSettings )

protected:
    // Default constructor for serialization
    AccelerationSettings( ): accelerationType_( basic_astrodynamics::undefined_acceleration ) {}

    // Each derived class should implement this function such that it returns true if a deserialized object is
    // equal to the original object.
    virtual bool equals( const AccelerationSettings& rhs ) const
    {
        return accelerationType_ == rhs.accelerationType_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( CEREAL_NVP( accelerationType_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( CEREAL_NVP( accelerationType_ ) );
    }
};

class RadiationPressureAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor, sets type of acceleration.
    /*
     *  Constructor, sets type of acceleration.
     *  \param accelerationType Type of acceleration from AvailableAcceleration enum.
     */
    RadiationPressureAccelerationSettings( const RadiationPressureTargetModelType targetModelType = undefined_target ):
        AccelerationSettings( basic_astrodynamics::radiation_pressure ), targetModelType_( targetModelType )
    {
        if( targetModelType_ == multi_type_target )
        {
            throw std::runtime_error( "Error when creating radiation pressure acceleration settings, cannot select multi-type target" );
        }
    }

    // Destructor.
    virtual ~RadiationPressureAccelerationSettings( ) {}

    RadiationPressureTargetModelType targetModelType_;

protected:
    // Default constructor for serialization
    RadiationPressureAccelerationSettings( int ): targetModelType_( undefined_target ) {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const RadiationPressureAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && targetModelType_ == rhs->targetModelType_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( targetModelType_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( targetModelType_ ) );
    }
};

//! Settings for the three-coefficient radiation-pressure acceleration of McMahon and Scheeres (2015).
/*!
 * The three coefficients are effective areas, in square metres, resolved in the model's source/reference-body UVW
 * frame. If no reference body is specified, the propagation central body is used.
 */
class ThreeCoefficientRadiationPressureAccelerationSettings : public AccelerationSettings
{
public:
    explicit ThreeCoefficientRadiationPressureAccelerationSettings( const Eigen::Vector3d& coefficients,
                                                                    const std::string& referenceBody = "" ):
        AccelerationSettings( basic_astrodynamics::three_coefficient_radiation_pressure ), coefficients_( coefficients ),
        referenceBody_( referenceBody )
    {}

    Eigen::Vector3d coefficients_;

    //! Reference body defining the source-centred UVW frame; empty selects the propagation central body.
    std::string referenceBody_;
};

inline std::shared_ptr< AccelerationSettings > acceleration( basic_astrodynamics::AvailableAcceleration accelerationType )
{
    return std::make_shared< AccelerationSettings >( accelerationType );
}

//! @get_docstring(pointMassGravityAcceleration)
inline std::shared_ptr< AccelerationSettings > pointMassGravityAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::point_mass_gravity );
}

inline std::shared_ptr< AccelerationSettings > einsteinInfledHoffmannGravityAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::einstein_infeld_hoffmann_acceleration );
}

//! @get_docstring(aerodynamicAcceleration)
inline std::shared_ptr< AccelerationSettings > aerodynamicAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::aerodynamic );
}

inline std::shared_ptr< AccelerationSettings > radiationPressureAcceleration(
        const RadiationPressureTargetModelType targetModelType = undefined_target )
{
    return std::make_shared< RadiationPressureAccelerationSettings >( targetModelType );
}

//! Create settings for three-coefficient radiation pressure, with coefficients in square metres.
inline std::shared_ptr< AccelerationSettings > threeCoefficientRadiationPressureAcceleration( const Eigen::Vector3d& coefficients,
                                                                                              const std::string& referenceBody = "" )
{
    return std::make_shared< ThreeCoefficientRadiationPressureAccelerationSettings >( coefficients, referenceBody );
}

// Class for providing settings for spherical harmonics acceleration model.
/*
 *  Class for providing settings for spherical harmonics acceleration model,
 *  specifically the maximum degree and order up to which the field is to be expanded. Note that
 *  the minimum degree and order are currently always set to zero.
 */
//! @get_docstring(SphericalHarmonicAccelerationSettings.__docstring__)
class SphericalHarmonicAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor to set maximum degree and order that is to be taken into account.
    /*
     *  Constructor to set maximum degree and order that is to be taken into account.
     *  \param maximumDegree Maximum degree
     *  \param maximumOrder Maximum order
     */
    SphericalHarmonicAccelerationSettings( const int maximumDegree,
                                           const int maximumOrder,
                                           const bool removePointMass = false,
                                           const int numberOfThreads = 1 ):
        AccelerationSettings( basic_astrodynamics::spherical_harmonic_gravity ), maximumDegree_( maximumDegree ),
        maximumOrder_( maximumOrder ), removePointMass_( removePointMass ), numberOfThreads_( numberOfThreads )
    {
        utilities::validateNumberOfThreads( numberOfThreads );
    }

    // Maximum degree that is to be used for spherical harmonic acceleration
    int maximumDegree_;

    // Maximum order that is to be used for spherical harmonic acceleration
    int maximumOrder_;

    bool removePointMass_;

    // Number of parallel threads used to evaluate the acceleration
    int numberOfThreads_ = 1;

protected:
    // Default constructor for serialization
    SphericalHarmonicAccelerationSettings( ): maximumDegree_( 0 ), maximumOrder_( 0 ), removePointMass_( false ) {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const SphericalHarmonicAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && maximumDegree_ == rhs->maximumDegree_ && maximumOrder_ == rhs->maximumOrder_ &&
                removePointMass_ == rhs->removePointMass_ && numberOfThreads_ == rhs->numberOfThreads_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( maximumDegree_ ) );
        ar( CEREAL_NVP( maximumOrder_ ) );
        ar( CEREAL_NVP( removePointMass_ ) );
        ar( CEREAL_NVP( numberOfThreads_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( maximumDegree_ ) );
        ar( CEREAL_NVP( maximumOrder_ ) );
        ar( CEREAL_NVP( removePointMass_ ) );
        ar( CEREAL_NVP( numberOfThreads_ ) );
    }
};

//! @get_docstring(sphericalHarmonicAcceleration)
inline std::shared_ptr< AccelerationSettings > sphericalHarmonicAcceleration( const int maximumDegree,
                                                                              const int maximumOrder,
                                                                              const bool removePointMass = false,
                                                                              const int numberOfThreads = 1 )
{
    return std::make_shared< SphericalHarmonicAccelerationSettings >( maximumDegree, maximumOrder, removePointMass, numberOfThreads );
}

// Class for providing acceleration settings for mutual spherical harmonics acceleration model.
/*
 *  Class for providing acceleration settings for mutual spherical harmonics acceleration model,
 *  specifically the maximum degree and order up to which the fields of the bodies are be expanded.
 *  Please note that the minimum degrees and orders are currently always set to zero.
 */
//! @get_docstring(MutualSphericalHarmonicAccelerationSettings.__docstring__)
class MutualSphericalHarmonicAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor to set maximum degrees and orders that are to be taken into account.
    /*
     * Constructor to set maximum degrees and orders that are to be taken into account.
     * \param maximumDegreeOfBodyExertingAcceleration Maximum degree of body exerting acceleration.
     * \param maximumOrderOfBodyExertingAcceleration Maximum order of body exerting acceleration.
     * \param maximumDegreeOfBodyUndergoingAcceleration Maximum degree of body undergoing acceleration.
     * \param maximumOrderOfBodyUndergoingAcceleration Maximum order of body undergoing acceleration.
     * \param maximumDegreeOfCentralBody Maximum degree of central body (only relevant for 3rd body acceleration).
     * \param maximumOrderOfCentralBody Maximum order of central body (only relevant for 3rd body acceleration).
     */
    MutualSphericalHarmonicAccelerationSettings( const int maximumDegreeOfBodyExertingAcceleration,
                                                 const int maximumOrderOfBodyExertingAcceleration,
                                                 const int maximumDegreeOfBodyUndergoingAcceleration,
                                                 const int maximumOrderOfBodyUndergoingAcceleration,
                                                 const int maximumDegreeOfCentralBody = 0,
                                                 const int maximumOrderOfCentralBody = 0,
                                                 const bool removePointMassOfBodyExertingAcceleration = false ):
        AccelerationSettings( basic_astrodynamics::mutual_spherical_harmonic_gravity ),
        maximumDegreeOfBodyExertingAcceleration_( maximumDegreeOfBodyExertingAcceleration ),
        maximumOrderOfBodyExertingAcceleration_( maximumOrderOfBodyExertingAcceleration ),
        maximumDegreeOfBodyUndergoingAcceleration_( maximumDegreeOfBodyUndergoingAcceleration ),
        maximumOrderOfBodyUndergoingAcceleration_( maximumOrderOfBodyUndergoingAcceleration ),
        maximumDegreeOfCentralBody_( maximumDegreeOfCentralBody ), maximumOrderOfCentralBody_( maximumOrderOfCentralBody ),
        removePointMassOfBodyExertingAcceleration_( removePointMassOfBodyExertingAcceleration )
    {}

    // Maximum degree of body exerting acceleration.
    int maximumDegreeOfBodyExertingAcceleration_;

    // Maximum order of body exerting acceleration.
    int maximumOrderOfBodyExertingAcceleration_;

    // Maximum degree of body undergoing acceleration.
    int maximumDegreeOfBodyUndergoingAcceleration_;

    // Maximum order of body undergoing acceleration.
    int maximumOrderOfBodyUndergoingAcceleration_;

    // Maximum degree of central body (only releveant for 3rd body acceleration).
    int maximumDegreeOfCentralBody_;

    // Maximum order of central body (only releveant for 3rd body acceleration).
    int maximumOrderOfCentralBody_;

    // Whether the central term of the field of the body exerting the acceleration is excluded (e.g. when its point mass is part
    // of another acceleration model); that of the body undergoing the acceleration is always excluded.
    bool removePointMassOfBodyExertingAcceleration_ = false;

protected:
    // Default constructor for serialization
    MutualSphericalHarmonicAccelerationSettings( ):
        maximumDegreeOfBodyExertingAcceleration_( 0 ), maximumOrderOfBodyExertingAcceleration_( 0 ),
        maximumDegreeOfBodyUndergoingAcceleration_( 0 ), maximumOrderOfBodyUndergoingAcceleration_( 0 ), maximumDegreeOfCentralBody_( 0 ),
        maximumOrderOfCentralBody_( 0 )
    {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const MutualSphericalHarmonicAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) &&
                maximumDegreeOfBodyExertingAcceleration_ == rhs->maximumDegreeOfBodyExertingAcceleration_ &&
                maximumOrderOfBodyExertingAcceleration_ == rhs->maximumOrderOfBodyExertingAcceleration_ &&
                maximumDegreeOfBodyUndergoingAcceleration_ == rhs->maximumDegreeOfBodyUndergoingAcceleration_ &&
                maximumOrderOfBodyUndergoingAcceleration_ == rhs->maximumOrderOfBodyUndergoingAcceleration_ &&
                maximumDegreeOfCentralBody_ == rhs->maximumDegreeOfCentralBody_ &&
                maximumOrderOfCentralBody_ == rhs->maximumOrderOfCentralBody_ &&
                removePointMassOfBodyExertingAcceleration_ == rhs->removePointMassOfBodyExertingAcceleration_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( maximumDegreeOfBodyExertingAcceleration_ ) );
        ar( CEREAL_NVP( maximumOrderOfBodyExertingAcceleration_ ) );
        ar( CEREAL_NVP( maximumDegreeOfBodyUndergoingAcceleration_ ) );
        ar( CEREAL_NVP( maximumOrderOfBodyUndergoingAcceleration_ ) );
        ar( CEREAL_NVP( maximumDegreeOfCentralBody_ ) );
        ar( CEREAL_NVP( maximumOrderOfCentralBody_ ) );
        ar( CEREAL_NVP( removePointMassOfBodyExertingAcceleration_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( maximumDegreeOfBodyExertingAcceleration_ ) );
        ar( CEREAL_NVP( maximumOrderOfBodyExertingAcceleration_ ) );
        ar( CEREAL_NVP( maximumDegreeOfBodyUndergoingAcceleration_ ) );
        ar( CEREAL_NVP( maximumOrderOfBodyUndergoingAcceleration_ ) );
        ar( CEREAL_NVP( maximumDegreeOfCentralBody_ ) );
        ar( CEREAL_NVP( maximumOrderOfCentralBody_ ) );
        ar( CEREAL_NVP( removePointMassOfBodyExertingAcceleration_ ) );
    }
};

//! @get_docstring(mutualSphericalHarmonicAcceleration)
inline std::shared_ptr< AccelerationSettings > mutualSphericalHarmonicAcceleration(
        const int maximumDegreeOfBodyExertingAcceleration,
        const int maximumOrderOfBodyExertingAcceleration,
        const int maximumDegreeOfBodyUndergoingAcceleration,
        const int maximumOrderOfBodyUndergoingAcceleration,
        const int maximumDegreeOfCentralBody = 0,
        const int maximumOrderOfCentralBody = 0,
        const bool removePointMassOfBodyExertingAcceleration = false )
{
    return std::make_shared< MutualSphericalHarmonicAccelerationSettings >( maximumDegreeOfBodyExertingAcceleration,
                                                                            maximumOrderOfBodyExertingAcceleration,
                                                                            maximumDegreeOfBodyUndergoingAcceleration,
                                                                            maximumOrderOfBodyUndergoingAcceleration,
                                                                            maximumDegreeOfCentralBody,
                                                                            maximumOrderOfCentralBody,
                                                                            removePointMassOfBodyExertingAcceleration );
}

std::vector< std::tuple< unsigned int, unsigned int, unsigned int, unsigned int > > getExtendedSinglePointMassInteractions(
        const int maximumDegreeOfBodyUndergoingAcceleration,
        const int maximumOrderOfBodyUndergoingAcceleration,
        const int maximumDegreeOfBodyExertingAcceleration,
        const int maximumOrderOfBodyExertingAcceleration );

class FullTwoBodySphericalHarmonicAccelerationSettings : public AccelerationSettings
{
public:
    FullTwoBodySphericalHarmonicAccelerationSettings( const int maximumDegreeOfBodyUndergoingAcceleration,
                                                      const int maximumOrderOfBodyUndergoingAcceleration,
                                                      const int maximumDegreeOfBodyExertingAcceleration,
                                                      const int maximumOrderOfBodyExertingAcceleration,
                                                      const int maximumDegreeOfCentralBody = 0,
                                                      const int maximumOrderOfCentralBody = 0 ):
        AccelerationSettings( basic_astrodynamics::full_two_body_spherical_harmonic_gravity ),
        maximumDegreeOfBody1_( maximumDegreeOfBodyUndergoingAcceleration ),
        maximumDegreeOfBody2_( maximumDegreeOfBodyExertingAcceleration ), maximumDegreeOfCentralBody_( maximumDegreeOfCentralBody )
    {
        for( int i = 0; i <= maximumDegreeOfBodyUndergoingAcceleration; i++ )
        {
            for( int j = 0; ( j <= maximumOrderOfBodyUndergoingAcceleration && j <= i ); j++ )
            {
                for( int k = 0; k <= maximumDegreeOfBodyExertingAcceleration; k++ )
                {
                    for( int l = 0; ( l <= maximumOrderOfBodyExertingAcceleration && l <= k ); l++ )
                    {
                        coefficientCombinationsToUse_.push_back( std::make_tuple( i, j, k, l ) );
                    }
                }
            }
        }

        for( int i = 0; i <= maximumDegreeOfCentralBody; i++ )
        {
            for( int j = 0; ( j <= maximumOrderOfCentralBody && j <= i ); j++ )
            {
                for( int k = 0; k <= maximumDegreeOfBodyExertingAcceleration; k++ )
                {
                    for( int l = 0; ( l <= maximumOrderOfBodyExertingAcceleration && l <= k ); l++ )
                    {
                        coefficientCombinationsToUseForCentralBody_.push_back( std::make_tuple( i, j, k, l ) );
                    }
                }
            }
        }
    }

    FullTwoBodySphericalHarmonicAccelerationSettings(
            const std::vector< std::tuple< unsigned int, unsigned int, unsigned int, unsigned int > >& coefficientCombinationsToUse ):
        AccelerationSettings( basic_astrodynamics::full_two_body_spherical_harmonic_gravity ),
        coefficientCombinationsToUse_( coefficientCombinationsToUse ), maximumDegreeOfBody1_( 0 ), maximumDegreeOfBody2_( 0 ),
        maximumDegreeOfCentralBody_( 0 )
    {
        for( const auto& coefficientCombination : coefficientCombinationsToUse_ )
        {
            maximumDegreeOfBody1_ = std::max( maximumDegreeOfBody1_, static_cast< int >( std::get< 0 >( coefficientCombination ) ) );
            maximumDegreeOfBody2_ = std::max( maximumDegreeOfBody2_, static_cast< int >( std::get< 2 >( coefficientCombination ) ) );
        }
        coefficientCombinationsToUseForCentralBody_ = coefficientCombinationsToUse_;
        maximumDegreeOfCentralBody_ = maximumDegreeOfBody1_;
    }

    std::vector< std::tuple< unsigned int, unsigned int, unsigned int, unsigned int > > coefficientCombinationsToUse_;
    std::vector< std::tuple< unsigned int, unsigned int, unsigned int, unsigned int > > coefficientCombinationsToUseForCentralBody_;

    int maximumDegreeOfBody1_;

    int maximumDegreeOfBody2_;

    int maximumDegreeOfCentralBody_;

protected:
    // Default constructor for serialization
    FullTwoBodySphericalHarmonicAccelerationSettings( ):
        maximumDegreeOfBody1_( 0 ), maximumDegreeOfBody2_( 0 ), maximumDegreeOfCentralBody_( 0 )
    {}

    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const FullTwoBodySphericalHarmonicAccelerationSettings* >( &other );
        return rhs != nullptr && AccelerationSettings::equals( other ) &&
                coefficientCombinationsToUse_ == rhs->coefficientCombinationsToUse_ &&
                coefficientCombinationsToUseForCentralBody_ == rhs->coefficientCombinationsToUseForCentralBody_ &&
                maximumDegreeOfBody1_ == rhs->maximumDegreeOfBody1_ && maximumDegreeOfBody2_ == rhs->maximumDegreeOfBody2_ &&
                maximumDegreeOfCentralBody_ == rhs->maximumDegreeOfCentralBody_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( coefficientCombinationsToUse_ ),
            CEREAL_NVP( coefficientCombinationsToUseForCentralBody_ ),
            CEREAL_NVP( maximumDegreeOfBody1_ ),
            CEREAL_NVP( maximumDegreeOfBody2_ ),
            CEREAL_NVP( maximumDegreeOfCentralBody_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( coefficientCombinationsToUse_ ),
            CEREAL_NVP( coefficientCombinationsToUseForCentralBody_ ),
            CEREAL_NVP( maximumDegreeOfBody1_ ),
            CEREAL_NVP( maximumDegreeOfBody2_ ),
            CEREAL_NVP( maximumDegreeOfCentralBody_ ) );
    }
};

inline std::shared_ptr< AccelerationSettings > fullTwoBodySphericalHarmonicAcceleration(
        const int maximumDegreeOfBodyUndergoingAcceleration,
        const int maximumOrderOfBodyUndergoingAcceleration,
        const int maximumDegreeOfBodyExertingAcceleration,
        const int maximumOrderOfBodyExertingAcceleration,
        const int maximumDegreeOfCentralBody = 0,
        const int maximumOrderOfCentralBody = 0 )
{
    return std::make_shared< FullTwoBodySphericalHarmonicAccelerationSettings >( maximumDegreeOfBodyUndergoingAcceleration,
                                                                                 maximumOrderOfBodyUndergoingAcceleration,
                                                                                 maximumDegreeOfBodyExertingAcceleration,
                                                                                 maximumOrderOfBodyExertingAcceleration,
                                                                                 maximumDegreeOfCentralBody,
                                                                                 maximumOrderOfCentralBody );
}

inline std::shared_ptr< AccelerationSettings > polyhedronAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::polyhedron_gravity );
}

inline std::shared_ptr< AccelerationSettings > ringAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::ring_gravity );
}

//! Settings for an acceleration from a gravity field described by ellipsoidal harmonics.
inline std::shared_ptr< AccelerationSettings > ellipsoidalHarmonicsAcceleration( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::ellipsoidal_harmonic_gravity );
}

// Class to provide settings for typical relativistic corrections to the dynamics of an orbiter.
/*
 *  Class to provide settings for typical relativistic corrections to the dynamics of an orbiter: the
 *  Schwarzschild, Lense-Thirring and de Sitter terms. An excellent introduction to
 *  these models is given in 'General relativity and Space Geodesy' by L. Combrinck (2012).
 */
//! @get_docstring(RelativisticAccelerationCorrectionSettings.__docstring__)
class RelativisticAccelerationCorrectionSettings : public AccelerationSettings
{
public:
    // Constructor
    /*
     * Constructor
     * \param calculateSchwarzschildCorrection Boolean denoting whether the Schwarzschild term is used.
     * \param calculateLenseThirringCorrection Boolean denoting whether the Lense-Thirring term is used.
     * \param calculateDeSitterCorrection Boolean denoting whether the de Sitter term is used.
     * \param primaryBody Name of primary body (e.g. Sun for acceleration acting on an Earth-orbiting satellite)
     * \param centralBodyAngularMomentum Constant angular momentum of central body. NOTE: Passing angular momentum through this
     * function is temporary: in the future this will be done consistently with rotation/gravity field.
     */
    RelativisticAccelerationCorrectionSettings( const bool calculateSchwarzschildCorrection = true,
                                                const bool calculateLenseThirringCorrection = false,
                                                const bool calculateDeSitterCorrection = false,
                                                const std::string primaryBody = "",
                                                const Eigen::Vector3d centralBodyAngularMomentum = Eigen::Vector3d::Zero( ) ):
        AccelerationSettings( basic_astrodynamics::relativistic_correction_acceleration ),
        calculateSchwarzschildCorrection_( calculateSchwarzschildCorrection ),
        calculateLenseThirringCorrection_( calculateLenseThirringCorrection ), calculateDeSitterCorrection_( calculateDeSitterCorrection ),
        primaryBody_( primaryBody ), centralBodyAngularMomentum_( centralBodyAngularMomentum )
    {
        if( calculateDeSitterCorrection_ && primaryBody_ == "" )
        {
            throw std::runtime_error(
                    "Error when making relativistic acceleration correction, deSitter acceleration requested without primary body" );
        }
    }

    // Boolean denoting wheter the Schwarzschild term is used.
    bool calculateSchwarzschildCorrection_;

    // Boolean denoting wheter the Lense-Thirring term is used.
    bool calculateLenseThirringCorrection_;

    // Boolean denoting wheter the de Sitter term is used.
    bool calculateDeSitterCorrection_;

    // Name of primary body (e.g. Sun for acceleration acting on an Earth-orbiting satellite)
    std::string primaryBody_;

    // Constant angular momentum of central body
    Eigen::Vector3d centralBodyAngularMomentum_;

protected:
    // Default constructor for serialization
    RelativisticAccelerationCorrectionSettings( int ):
        calculateSchwarzschildCorrection_( false ), calculateLenseThirringCorrection_( false ), calculateDeSitterCorrection_( false ),
        centralBodyAngularMomentum_( Eigen::Vector3d::Zero( ) )
    {}
    //! Zero-arg default constructor for cereal
    // (constructor with default parameters above is already default-constructible)

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const RelativisticAccelerationCorrectionSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && calculateSchwarzschildCorrection_ == rhs->calculateSchwarzschildCorrection_ &&
                calculateLenseThirringCorrection_ == rhs->calculateLenseThirringCorrection_ &&
                calculateDeSitterCorrection_ == rhs->calculateDeSitterCorrection_ && primaryBody_ == rhs->primaryBody_ &&
                centralBodyAngularMomentum_ == rhs->centralBodyAngularMomentum_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( calculateSchwarzschildCorrection_ ) );
        ar( CEREAL_NVP( calculateLenseThirringCorrection_ ) );
        ar( CEREAL_NVP( calculateDeSitterCorrection_ ) );
        ar( CEREAL_NVP( primaryBody_ ) );
        ar( CEREAL_NVP( centralBodyAngularMomentum_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( calculateSchwarzschildCorrection_ ) );
        ar( CEREAL_NVP( calculateLenseThirringCorrection_ ) );
        ar( CEREAL_NVP( calculateDeSitterCorrection_ ) );
        ar( CEREAL_NVP( primaryBody_ ) );
        ar( CEREAL_NVP( centralBodyAngularMomentum_ ) );
    }
};

//! @get_docstring(relativisticAccelerationCorrection)
inline std::shared_ptr< AccelerationSettings > relativisticAccelerationCorrection(
        const bool calculateSchwarzschildCorrection = true,
        const bool calculateLenseThirringCorrection = false,
        const bool calculateDeSitterCorrection = false,
        const std::string primaryBody = "",
        const Eigen::Vector3d centralBodyAngularMomentum = Eigen::Vector3d::Zero( ) )
{
    return std::make_shared< RelativisticAccelerationCorrectionSettings >( calculateSchwarzschildCorrection,
                                                                           calculateLenseThirringCorrection,
                                                                           calculateDeSitterCorrection,
                                                                           primaryBody,
                                                                           centralBodyAngularMomentum );
}

inline std::shared_ptr< AccelerationSettings > relativisticAccelerationFromMetric( )
{
    return std::make_shared< AccelerationSettings >( basic_astrodynamics::relativistic_acceleration_from_metric );
}

// Class to define settings for empirical accelerations
//! @get_docstring(EmpiricalAccelerationSettings.__docstring__)
class EmpiricalAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor
    /*
     * Constructor
     * \param constantAcceleration Acceleration (in RSW frame) that is constant
     * \param sineAcceleration Acceleration (in RSW frame) that scales with sine of true anomaly
     * \param cosineAcceleration Acceleration (in RSW frame) that scales with cosine of true anomaly
     */
    EmpiricalAccelerationSettings( const Eigen::Vector3d& constantAcceleration = Eigen::Vector3d::Zero( ),
                                   const Eigen::Vector3d& sineAcceleration = Eigen::Vector3d::Zero( ),
                                   const Eigen::Vector3d& cosineAcceleration = Eigen::Vector3d::Zero( ) ):
        AccelerationSettings( basic_astrodynamics::empirical_acceleration ), constantAcceleration_( constantAcceleration ),
        sineAcceleration_( sineAcceleration ), cosineAcceleration_( cosineAcceleration )
    {}

    // Acceleration (in RSW frame) that is constant
    Eigen::Vector3d constantAcceleration_;

    // Acceleration (in RSW frame) that scales with sine of true anomaly
    Eigen::Vector3d sineAcceleration_;

    // Acceleration (in RSW frame) that scales with cosine of true anomaly
    Eigen::Vector3d cosineAcceleration_;

protected:
    // Default constructor for serialization
    EmpiricalAccelerationSettings( int ):
        constantAcceleration_( Eigen::Vector3d::Zero( ) ), sineAcceleration_( Eigen::Vector3d::Zero( ) ),
        cosineAcceleration_( Eigen::Vector3d::Zero( ) )
    {}
    //! Zero-arg default constructor for cereal
    // (constructor with default parameters above is already default-constructible)

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const EmpiricalAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && constantAcceleration_ == rhs->constantAcceleration_ &&
                sineAcceleration_ == rhs->sineAcceleration_ && cosineAcceleration_ == rhs->cosineAcceleration_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( constantAcceleration_ ) );
        ar( CEREAL_NVP( sineAcceleration_ ) );
        ar( CEREAL_NVP( cosineAcceleration_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( constantAcceleration_ ) );
        ar( CEREAL_NVP( sineAcceleration_ ) );
        ar( CEREAL_NVP( cosineAcceleration_ ) );
    }
};

//! @get_docstring(empiricalAcceleration)
inline std::shared_ptr< AccelerationSettings > empiricalAcceleration(
        const Eigen::Vector3d& constantAcceleration = Eigen::Vector3d::Zero( ),
        const Eigen::Vector3d& sineAcceleration = Eigen::Vector3d::Zero( ),
        const Eigen::Vector3d& cosineAcceleration = Eigen::Vector3d::Zero( ) )
{
    return std::make_shared< EmpiricalAccelerationSettings >( constantAcceleration, sineAcceleration, cosineAcceleration );
}

// Class to define settings for yarkovsky accelerations
//! @get_docstring(YarkovskyAccelerationSettings.__docstring__)
class YarkovskyAccelerationSettings : public AccelerationSettings
{
    // Constructor
    /*
     * Constructor
     * \param yarkovskyParameter (A2) au d^{-1}
     */
public:
    YarkovskyAccelerationSettings( const double yarkovskyParameter = 0.0 ):
        AccelerationSettings( basic_astrodynamics::yarkovsky_acceleration ), yarkovskyParameter_( yarkovskyParameter )
    {}

    // Yarkovsky parameter (A2) au d^{-1}
    double yarkovskyParameter_;

protected:
    // Default constructor for serialization
    YarkovskyAccelerationSettings( int ): yarkovskyParameter_( 0.0 ) {}
    //! Zero-arg default constructor for cereal
    // (constructor with default parameter above is already default-constructible)

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const YarkovskyAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && yarkovskyParameter_ == rhs->yarkovskyParameter_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( yarkovskyParameter_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( yarkovskyParameter_ ) );
    }
};

//! @get_docstring(yarkovskyAcceleration)
inline std::shared_ptr< AccelerationSettings > yarkovskyAcceleration( const double yarkovskyParameter )
{
    return std::make_shared< YarkovskyAccelerationSettings >( yarkovskyParameter );
}

// Class to define settings for the point-mass acceleration due to a linear variation of the gravitational parameter of the
// exerting body (see GravitationalParameterRateAcceleration)
//! @get_docstring(GravitationalParameterRateAccelerationSettings.__docstring__)
class GravitationalParameterRateAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor
    /*
     * Constructor
     * \param relativeGravitationalParameterRate Relative rate (d mu / dt) / mu of the gravitational parameter [1/s]
     * \param referenceEpoch Epoch at which the gravitational parameter equals that of the gravity field of the exerting body
     */
    GravitationalParameterRateAccelerationSettings( const double relativeGravitationalParameterRate = 0.0,
                                                    const double referenceEpoch = 0.0 ):
        AccelerationSettings( basic_astrodynamics::gravitational_parameter_rate_acceleration ),
        relativeGravitationalParameterRate_( relativeGravitationalParameterRate ), referenceEpoch_( referenceEpoch )
    {}

    // Relative rate (d mu / dt) / mu of the gravitational parameter [1/s]
    double relativeGravitationalParameterRate_;

    // Epoch at which the gravitational parameter equals that of the gravity field of the exerting body
    double referenceEpoch_;

protected:
    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const GravitationalParameterRateAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && relativeGravitationalParameterRate_ == rhs->relativeGravitationalParameterRate_ &&
                referenceEpoch_ == rhs->referenceEpoch_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( relativeGravitationalParameterRate_ ), CEREAL_NVP( referenceEpoch_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( relativeGravitationalParameterRate_ ), CEREAL_NVP( referenceEpoch_ ) );
    }
};

//! @get_docstring(gravitationalParameterRateAcceleration)
inline std::shared_ptr< AccelerationSettings > gravitationalParameterRateAcceleration( const double relativeGravitationalParameterRate,
                                                                                       const double referenceEpoch = 0.0 )
{
    return std::make_shared< GravitationalParameterRateAccelerationSettings >( relativeGravitationalParameterRate, referenceEpoch );
}

// Interface class that allows single interpolator to be used for thrust direction and magnitude (which are separated in
// thrust implementation)
// TODO: not exposed
class FullThrustInterpolationInterface
{
public:
    // Constructor
    /*
     * Constructor
     * \param thrustInterpolator Object that returns the total thrust vector, expressed in some reference frame B
     * \param rotationFunction Function that returns the rotation matrix from the frame B to the frame in which the
     * propagation is performed.
     */
    FullThrustInterpolationInterface(
            const std::function< Eigen::Vector3d( const double ) > thrustForceFunction,
            const std::function< Eigen::Matrix3d( ) > rotationFunction = []( ) { return Eigen::Matrix3d::Identity( ); } ):
        thrustForceFunction_( thrustForceFunction ), rotationFunction_( rotationFunction ),
        currentThrust_( Eigen::Vector3d::Constant( TUDAT_NAN ) ), currentTime_( TUDAT_NAN )
    {}

    // Function to retrieve the current thrust magnitude
    /*
     * Function to retrieve the current thrust magnitude, updates thrust to current time if needed.
     * \param time Time at which thrust must be evaluated.
     * \return  Current thrust magnitude.
     */
    double getThrustMagnitude( const double time )
    {
        updateThrust( time );

        return currentThrust_.norm( );
    }

    // Function to retrieve the current thrust direction (in the propagation frame).
    /*
     * Function to retrieve the current thrust direction (in the propagation frame)., updates thrust to current time if
     * needed.
     * \param time Time at which thrust must be evaluated.
     * \return Current thrust direction in propagation frame..
     */
    Eigen::Vector3d getThrustDirection( const double time )
    {
        updateThrust( time );
        return currentThrust_.normalized( );
    }

    // Function to reset the function to rotate to propation frame
    /*
     *  Function to reset the function to rotate to propation frame
     *  \param rotationFunction New function that returns the rotation matrix from the frame B to the frame in which the
     *  propagation is performed.
     */
    void resetRotationFunction( const std::function< Eigen::Matrix3d( ) > rotationFunction )
    {
        rotationFunction_ = rotationFunction;
    }

    void resetCurrentTime( const double currentTime = TUDAT_NAN )
    {
        currentTime_ = currentTime;
    }

    // Function to retrieve the thrust interpolator.
    /*
     * Function to retrieve the thrust interpolator.
     */
    std::function< Eigen::Vector3d( const double ) > getThrustForceFunction( )
    {
        return thrustForceFunction_;
    }

private:
    // Function to update the thrust vector to the current time
    /*
     * Function to update the thrust vector to the current time
     * \param time Time at which thrust must be evaluated.
     */
    void updateThrust( const double time )
    {
        if( !( time == currentTime_ ) )
        {
            currentThrust_ = rotationFunction_( ) * thrustForceFunction_( time );
            currentTime_ = time;
        }
    }

    // Object that returns the total thrust vector, expressed in some reference frame B
    std::function< Eigen::Vector3d( const double ) > thrustForceFunction_;

    // Function that returns the rotation matrix from the frame B to the frame in which the propagation is performed.
    std::function< Eigen::Matrix3d( ) > rotationFunction_;

    // Total thrust vector (in propagation frame) computed by last call to updateThrust function.
    Eigen::Vector3d currentThrust_;

    // Time at which the last call to updateThrust was made (e.g. time associated with current thrust).
    double currentTime_;
};

// Class for providing acceleration settings for a thrust acceleration model
/*
 *  Class for providing acceleration settings for a thrust acceleration model. Settings for the direction and magnitude
 *  guidance of the thrust are provided/
 */
//! @get_docstring(ThrustAccelerationSettings.__docstring__)
class ThrustAccelerationSettings : public AccelerationSettings
{
public:
    ThrustAccelerationSettings( const std::string& engineId ): AccelerationSettings( basic_astrodynamics::thrust_acceleration )
    {
        engineIds_.push_back( engineId );
        useAllEngines_ = false;
    }

    ThrustAccelerationSettings( const std::vector< std::string >& engineIds ):
        AccelerationSettings( basic_astrodynamics::thrust_acceleration ), engineIds_( engineIds )
    {
        useAllEngines_ = false;
    }

    ThrustAccelerationSettings( ): AccelerationSettings( basic_astrodynamics::thrust_acceleration )
    {
        engineIds_ = std::vector< std::string >( );
        useAllEngines_ = true;
    }

    // Destructor.
    ~ThrustAccelerationSettings( ) {}

    std::vector< std::string > engineIds_;

    bool useAllEngines_;

protected:
    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const ThrustAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && engineIds_ == rhs->engineIds_ && useAllEngines_ == rhs->useAllEngines_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( engineIds_ ) );
        ar( CEREAL_NVP( useAllEngines_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( engineIds_ ) );
        ar( CEREAL_NVP( useAllEngines_ ) );
    }
};

inline Eigen::Vector3d applyAccelerationScalingFunction( const std::function< Eigen::Vector3d( const double ) > accelerationFunction,
                                                         const std::function< double( const double ) > scalingFunction,
                                                         const double time )
{
    return accelerationFunction( time ) * scalingFunction( time );
}

//! @get_docstring(thrustAcceleration, 1)
inline std::shared_ptr< AccelerationSettings > thrustAcceleration( const std::vector< std::string >& engineIds )
{
    return std::make_shared< ThrustAccelerationSettings >( engineIds );
}

inline std::shared_ptr< AccelerationSettings > thrustAccelerationFromSingleEngine( const std::string& engineId )
{
    return std::make_shared< ThrustAccelerationSettings >( std::vector< std::string >( { engineId } ) );
}

inline std::shared_ptr< AccelerationSettings > thrustAccelerationFromAllEngines( )
{
    return std::make_shared< ThrustAccelerationSettings >( );
}

//// TODO: not exposed
//// Retrieve acceleration model (thrust).
// inline std::shared_ptr< simulation_setup::ThrustAccelerationSettings > getLowThrustLegAccelerationSettings(
//         const std::shared_ptr< low_thrust_trajectories::LowThrustLeg > lowThrustLeg,
//         const simulation_setup::SystemOfBodies& bodies,
//         const std::string& bodyToPropagate,
//         const std::function< double( const double ) > specificImpulseFunction,
//         const double lowThrustLegInitialTime )
//{
//     using namespace low_thrust_trajectories;

//    std::shared_ptr< simulation_setup::Body > vehicle = bodies.at( bodyToPropagate );

//    // Define thrust magnitude function from the shaped trajectory.
//    std::function< double( const double ) > thrustForceMagnitudeFunction;
//    if( lowThrustLeg->getLegModelIsForceBased( ) )
//    {
//        thrustForceMagnitudeFunction =
//                std::bind( &LowThrustLeg::getForceBasedThrustMagnitude, lowThrustLeg,
//                           std::placeholders::_1, lowThrustLegInitialTime );
//    }
//    else
//    {
//        std::function< double( const double, const double ) > thrustAccelerationMagnitudeFunction =
//                std::bind( &LowThrustLeg::getAccelerationBasedThrustMagnitude, lowThrustLeg,
//                           std::placeholders::_1, lowThrustLegInitialTime, std::placeholders::_2 );
//        std::function< double( ) > bodyMassFunction =
//                std::bind( &Body::getBodyMass, vehicle );
//        thrustForceMagnitudeFunction = [=](const double currentTime ){
//            return thrustAccelerationMagnitudeFunction( currentTime, bodyMassFunction( ) ); };
//    }

//    // Define thrust magnitude settings from thrust magnitude function.
//    std::shared_ptr< simulation_setup::FromFunctionThrustMagnitudeSettings > thrustMagnitudeSettings =
//            std::make_shared< simulation_setup::FromFunctionThrustMagnitudeSettings >(
//                thrustForceMagnitudeFunction, specificImpulseFunction );

//    // Define thrust direction function from the shaped trajectory.
//    std::function< Eigen::Vector3d( const double ) > thrustDirectionFunction =
//            std::bind( &LowThrustLeg::getThrustDirection, lowThrustLeg,
//                       std::placeholders::_1, lowThrustLegInitialTime );

//    // Define thrust direction settings from the direction of thrust acceleration retrieved from the shaping method.
//    std::shared_ptr< simulation_setup::CustomThrustDirectionSettings > thrustDirectionSettings =
//            std::make_shared< simulation_setup::CustomThrustDirectionSettings >( thrustDirectionFunction );

//    // Define thrust acceleration settings.
//    std::shared_ptr< simulation_setup::ThrustAccelerationSettings > thrustAccelerationSettings =
//            std::make_shared< simulation_setup::ThrustAccelerationSettings >(
//                thrustDirectionSettings, thrustMagnitudeSettings );

//    return thrustAccelerationSettings;
//}

//! @get_docstring(CustomAccelerationSettings.__docstring__)
class CustomAccelerationSettings : public AccelerationSettings
{
public:
    CustomAccelerationSettings( const std::function< Eigen::Vector3d( const double ) > accelerationFunction ):
        AccelerationSettings( basic_astrodynamics::custom_acceleration ), accelerationFunction_( accelerationFunction )
    {}

    CustomAccelerationSettings( const std::function< Eigen::Vector3d( const double ) > accelerationFunction,
                                const std::function< double( const double ) > scalingFunction ):
        AccelerationSettings( basic_astrodynamics::custom_acceleration ),
        accelerationFunction_(
                std::bind( &applyAccelerationScalingFunction, accelerationFunction, scalingFunction, std::placeholders::_1 ) )
    {}

    std::function< Eigen::Vector3d( const double ) > accelerationFunction_;

protected:
    // Default constructor for serialization
    CustomAccelerationSettings( int ): accelerationFunction_( nullptr ) {}
    //! Zero-arg default constructor for cereal
    CustomAccelerationSettings( ): accelerationFunction_( nullptr ) {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const CustomAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        // std::function does not support equality comparison.
        // Check that both are either null or both non-null.
        return AccelerationSettings::equals( other ) &&
                ( ( !accelerationFunction_ && !rhs->accelerationFunction_ ) || ( accelerationFunction_ && rhs->accelerationFunction_ ) );
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        static_cast< void >( ar );
        throw std::runtime_error(
                "CustomAccelerationSettings cannot be serialized: std::function member 'accelerationFunction_' is not serializable." );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        static_cast< void >( ar );
        throw std::runtime_error(
                "CustomAccelerationSettings cannot be serialized: std::function member 'accelerationFunction_' is not serializable." );
    }
};

//! @get_docstring(customAccelerationSettings)
inline std::shared_ptr< AccelerationSettings > customAccelerationSettings(
        const std::function< Eigen::Vector3d( const double ) > accelerationFunction,
        const std::function< double( const double ) > scalingFunction = nullptr )
{
    if( scalingFunction == nullptr )
    {
        return std::make_shared< CustomAccelerationSettings >( accelerationFunction );
    }
    else
    {
        return std::make_shared< CustomAccelerationSettings >( accelerationFunction, scalingFunction );
    }
}

//! @get_docstring(RTGAccelerationSettings.__docstring__)
class RTGAccelerationSettings : public AccelerationSettings
{
public:
    RTGAccelerationSettings( const Eigen::Vector3d& bodyFixedForceVectorAtReferenceEpoch,
                             const double decayScaleFactor,
                             const double referenceEpoch ):
        AccelerationSettings( basic_astrodynamics::rtg_acceleration ),
        bodyFixedForceVectorAtReferenceEpoch_( bodyFixedForceVectorAtReferenceEpoch ), decayScaleFactor_( decayScaleFactor ),
        referenceEpoch_( referenceEpoch )
    {}

    Eigen::Vector3d bodyFixedForceVectorAtReferenceEpoch_;
    double decayScaleFactor_;
    double referenceEpoch_;

protected:
    // Default constructor for serialization
    RTGAccelerationSettings( int ):
        bodyFixedForceVectorAtReferenceEpoch_( Eigen::Vector3d::Zero( ) ), decayScaleFactor_( 0.0 ), referenceEpoch_( 0.0 )
    {}
    //! Zero-arg default constructor for cereal
    RTGAccelerationSettings( ):
        bodyFixedForceVectorAtReferenceEpoch_( Eigen::Vector3d::Zero( ) ), decayScaleFactor_( 0.0 ), referenceEpoch_( 0.0 )
    {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const RTGAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) &&
                bodyFixedForceVectorAtReferenceEpoch_ == rhs->bodyFixedForceVectorAtReferenceEpoch_ &&
                decayScaleFactor_ == rhs->decayScaleFactor_ && referenceEpoch_ == rhs->referenceEpoch_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( bodyFixedForceVectorAtReferenceEpoch_ ) );
        ar( CEREAL_NVP( decayScaleFactor_ ) );
        ar( CEREAL_NVP( referenceEpoch_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( bodyFixedForceVectorAtReferenceEpoch_ ) );
        ar( CEREAL_NVP( decayScaleFactor_ ) );
        ar( CEREAL_NVP( referenceEpoch_ ) );
    }
};

//! @get_docstring(rtgAcceleration)
inline std::shared_ptr< AccelerationSettings > rtgAcceleration( const Eigen::Vector3d& bodyFixedForceVectorAtReferenceEpoch,
                                                                const double decayScaleFactor,
                                                                const double referenceEpoch )
{
    return std::make_shared< RTGAccelerationSettings >( bodyFixedForceVectorAtReferenceEpoch, decayScaleFactor, referenceEpoch );
}

// Class for providing settings for a direct tidal acceleration model, with approach of Lainey et al. (2007, 2009, ..)
/*
 *  Class for providing settings for a direct tidal acceleration model, with approach of Lainey et al. (2007, 2009, ..).
 *  Using this approach does includes the effect of tides raised by/on a planetary satelltie on the orbit of the satellite by
 *  a dedicated acceleration model, instead of modifying the gravity field coefficients of the satellite/host planet/
 */
//! @get_docstring(DirectTidalDissipationAccelerationSettings.__docstring__)
class DirectTidalDissipationAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor
    /*
     * Constructor
     * \param k2LoveNumber Static k2 Love number of the satellite
     * \param timeLag Time lag of tidal bulge on satellite
     * \param includeDirectRadialComponent  True if term independent of time lag is to be included, false otherwise
     * \param useTideRaisedOnPlanet True if acceleration model is to model tide raised on planet by satellite, false if vice
     * versa
     */
    DirectTidalDissipationAccelerationSettings( const double k2LoveNumber,
                                                const double timeLag,
                                                const bool includeDirectRadialComponent = true,
                                                const bool useTideRaisedOnPlanet = true,
                                                const bool explicitLibraionalTideOnSatellite = false ):
        AccelerationSettings( ( useTideRaisedOnPlanet ? basic_astrodynamics::direct_tidal_dissipation_in_central_body_acceleration
                                                      : basic_astrodynamics::direct_tidal_dissipation_in_orbiting_body_acceleration ) ),
        k2LoveNumber_( k2LoveNumber ), timeLag_( timeLag ), inverseTidalQualityFactor_( TUDAT_NAN ), tidalPeriod_( TUDAT_NAN ),
        includeDirectRadialComponent_( includeDirectRadialComponent ), useTideRaisedOnPlanet_( useTideRaisedOnPlanet ),
        explicitLibraionalTideOnSatellite_( explicitLibraionalTideOnSatellite )
    {
        if( explicitLibraionalTideOnSatellite_ && useTideRaisedOnPlanet_ )
        {
            throw std::runtime_error(
                    "Error when creating tidal dissipation acceleration model, cannot use tide on planet and librational tide on satellite "
                    "in same model" );
        }
    }

    // Constructor
    /*
     * Constructor
     * \param k2LoveNumber Static k2 Love number of the satellite
     * \param inverseTidalQualityFactor Inverse of tidal quality factor Q
     * \param period Tidal period to be considered to compute the tidal time lag
     * \param includeDirectRadialComponent  True if term independent of time lag is to be included, false otherwise
     * \param useTideRaisedOnPlanet True if acceleration model is to model tide raised on planet by satellite, false if vice
     * versa
     */
    DirectTidalDissipationAccelerationSettings( const double k2LoveNumber,
                                                const double inverseTidalQualityFactor,
                                                const double period,
                                                const bool includeDirectRadialComponent = true,
                                                const bool useTideRaisedOnPlanet = true,
                                                const bool explicitLibraionalTideOnSatellite = false ):
        AccelerationSettings( ( useTideRaisedOnPlanet ? basic_astrodynamics::direct_tidal_dissipation_in_central_body_acceleration
                                                      : basic_astrodynamics::direct_tidal_dissipation_in_orbiting_body_acceleration ) ),
        k2LoveNumber_( k2LoveNumber ), timeLag_( period * std::atan( inverseTidalQualityFactor ) / ( 2.0 * mathematical_constants::PI ) ),
        inverseTidalQualityFactor_( inverseTidalQualityFactor ), tidalPeriod_( period ),
        includeDirectRadialComponent_( includeDirectRadialComponent ), useTideRaisedOnPlanet_( useTideRaisedOnPlanet ),
        explicitLibraionalTideOnSatellite_( explicitLibraionalTideOnSatellite )
    {}

    // Static k2 Love number of the satellite
    double k2LoveNumber_;

    // Time lag of tidal bulge on satellite
    double timeLag_;

    // Inverse of tidal quality factor of the satellite (set to NaN if tidal lag is a direct input of the model)
    double inverseTidalQualityFactor_;

    // Period to be consider for the tides (set to Nan if tidal lag is a direct input of the model)
    double tidalPeriod_;

    // True if term independent of time lag is to be included, false otherwise
    bool includeDirectRadialComponent_;

    // True if acceleration model is to model tide raised on planet by satellite, false if vice versa
    bool useTideRaisedOnPlanet_;

    bool explicitLibraionalTideOnSatellite_;

protected:
    // Default constructor for serialization
    DirectTidalDissipationAccelerationSettings( int ):
        k2LoveNumber_( 0.0 ), timeLag_( 0.0 ), inverseTidalQualityFactor_( TUDAT_NAN ), tidalPeriod_( TUDAT_NAN ),
        includeDirectRadialComponent_( false ), useTideRaisedOnPlanet_( false ), explicitLibraionalTideOnSatellite_( false )
    {}
    //! Zero-arg default constructor for cereal
    DirectTidalDissipationAccelerationSettings( ):
        k2LoveNumber_( 0.0 ), timeLag_( 0.0 ), inverseTidalQualityFactor_( TUDAT_NAN ), tidalPeriod_( TUDAT_NAN ),
        includeDirectRadialComponent_( false ), useTideRaisedOnPlanet_( false ), explicitLibraionalTideOnSatellite_( false )
    {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const DirectTidalDissipationAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        if( !AccelerationSettings::equals( other ) ) return false;

        // IEEE 754: NaN != NaN, so we must treat (NaN, NaN) as equal to correctly
        // round-trip representation A (where these fields are intentionally NaN).
        auto nanAwareEqual = []( double a, double b ) { return ( std::isnan( a ) && std::isnan( b ) ) || a == b; };

        return k2LoveNumber_ == rhs->k2LoveNumber_ && nanAwareEqual( timeLag_, rhs->timeLag_ ) &&
                nanAwareEqual( inverseTidalQualityFactor_, rhs->inverseTidalQualityFactor_ ) &&
                nanAwareEqual( tidalPeriod_, rhs->tidalPeriod_ ) && includeDirectRadialComponent_ == rhs->includeDirectRadialComponent_ &&
                useTideRaisedOnPlanet_ == rhs->useTideRaisedOnPlanet_ &&
                explicitLibraionalTideOnSatellite_ == rhs->explicitLibraionalTideOnSatellite_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( k2LoveNumber_ ) );
        ar( CEREAL_NVP( timeLag_ ) );
        ar( CEREAL_NVP( inverseTidalQualityFactor_ ) );
        ar( CEREAL_NVP( tidalPeriod_ ) );
        ar( CEREAL_NVP( includeDirectRadialComponent_ ) );
        ar( CEREAL_NVP( useTideRaisedOnPlanet_ ) );
        ar( CEREAL_NVP( explicitLibraionalTideOnSatellite_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( k2LoveNumber_ ) );
        ar( CEREAL_NVP( timeLag_ ) );
        ar( CEREAL_NVP( inverseTidalQualityFactor_ ) );
        ar( CEREAL_NVP( tidalPeriod_ ) );
        ar( CEREAL_NVP( includeDirectRadialComponent_ ) );
        ar( CEREAL_NVP( useTideRaisedOnPlanet_ ) );
        ar( CEREAL_NVP( explicitLibraionalTideOnSatellite_ ) );
    }
};

//! @get_docstring(directTidalDissipationAcceleration)
inline std::shared_ptr< AccelerationSettings > directTidalDissipationAcceleration( const double k2LoveNumber,
                                                                                   const double timeLag,
                                                                                   const bool includeDirectRadialComponent = true,
                                                                                   const bool useTideRaisedOnPlanet = true,
                                                                                   const bool explicitLibraionalTideOnSatellite = false )
{
    return std::make_shared< DirectTidalDissipationAccelerationSettings >(
            k2LoveNumber, timeLag, includeDirectRadialComponent, useTideRaisedOnPlanet, explicitLibraionalTideOnSatellite );
}

//! @get_docstring(directTidalDissipationAccelerationFromInvQ)
inline std::shared_ptr< AccelerationSettings > directTidalDissipationAccelerationFromInvQ(
        const double k2LoveNumber,
        const double inverseTidalQualityFactor,
        const double tidalPeriod,
        const bool includeDirectRadialComponent = true,
        const bool useTideRaisedOnPlanet = true,
        const bool explicitLibraionalTideOnSatellite = false )
{
    return std::make_shared< DirectTidalDissipationAccelerationSettings >( k2LoveNumber,
                                                                           inverseTidalQualityFactor,
                                                                           tidalPeriod,
                                                                           includeDirectRadialComponent,
                                                                           useTideRaisedOnPlanet,
                                                                           explicitLibraionalTideOnSatellite );
}

// Class for providing acceleration settings for a momentum wheel desaturation acceleration model.
/*
 *  Class for providing acceleration settings for a momentum wheel desaturation acceleration model.
 *  The deltaV values for each of the desaturation maneuvers are provided by the user.
 */
//! @get_docstring(MomentumWheelDesaturationAccelerationSettings.__docstring__)
class MomentumWheelDesaturationAccelerationSettings : public AccelerationSettings
{
public:
    // Constructor.
    /*
     * Constructor.
     * \param thrustMidTimes Vector containing the midtime of each desaturation maneuver.
     * \param deltaVValues Vector containing the deltaV values of the desaturation maneuvers.
     * \param totalManeuverTime Total duration of the desaturation maneuvers.
     * \param maneuverRiseTime Rise time of the desaturation maneuvers.
     */
    MomentumWheelDesaturationAccelerationSettings( const std::vector< double > thrustMidTimes,
                                                   const std::vector< Eigen::Vector3d > deltaVValues,
                                                   const double totalManeuverTime,
                                                   const double maneuverRiseTime ):
        AccelerationSettings( basic_astrodynamics::momentum_wheel_desaturation_acceleration ), thrustMidTimes_( thrustMidTimes ),
        deltaVValues_( deltaVValues ), totalManeuverTime_( totalManeuverTime ), maneuverRiseTime_( maneuverRiseTime )
    {}

    // Vector containing the midtime of each desaturation maneuver.
    std::vector< double > thrustMidTimes_;

    // Vector containing the deltaV values of the momentum wheel desaturation maneuvers.
    std::vector< Eigen::Vector3d > deltaVValues_;

    // Total desaturation maneuver time.
    double totalManeuverTime_;

    // Desaturation maneuvers rise time.
    double maneuverRiseTime_;

protected:
    // Default constructor for serialization
    MomentumWheelDesaturationAccelerationSettings( int ): totalManeuverTime_( 0.0 ), maneuverRiseTime_( 0.0 ) {}
    //! Zero-arg default constructor for cereal
    MomentumWheelDesaturationAccelerationSettings( ): totalManeuverTime_( 0.0 ), maneuverRiseTime_( 0.0 ) {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const MomentumWheelDesaturationAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && thrustMidTimes_ == rhs->thrustMidTimes_ && deltaVValues_ == rhs->deltaVValues_ &&
                totalManeuverTime_ == rhs->totalManeuverTime_ && maneuverRiseTime_ == rhs->maneuverRiseTime_;
    }

private:
    friend class cereal::access;

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( thrustMidTimes_ ) );
        ar( CEREAL_NVP( deltaVValues_ ) );
        ar( CEREAL_NVP( totalManeuverTime_ ) );
        ar( CEREAL_NVP( maneuverRiseTime_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( thrustMidTimes_ ) );
        ar( CEREAL_NVP( deltaVValues_ ) );
        ar( CEREAL_NVP( totalManeuverTime_ ) );
        ar( CEREAL_NVP( maneuverRiseTime_ ) );
    }
};

//! @get_docstring(momentumWheelDesaturationAcceleration)
inline std::shared_ptr< AccelerationSettings > momentumWheelDesaturationAcceleration( const std::vector< double > thrustMidTimes,
                                                                                      const std::vector< Eigen::Vector3d > deltaVValues,
                                                                                      const double totalManeuverTime,
                                                                                      const double maneuverRiseTime )
{
    return std::make_shared< MomentumWheelDesaturationAccelerationSettings >(
            thrustMidTimes, deltaVValues, totalManeuverTime, maneuverRiseTime );
}

// Class to define settings for Marsden (non-gravitational) accelerations
// @get_docstring(MarsdenAccelerationSettings.__docstring__)
class MarsdenAccelerationSettings : public AccelerationSettings
{
    // Constructor
    /*
     * Constructor
     * \param A1 Radial acceleration coefficient [m s^{-2}]
     * \param A2 Transverse acceleration coefficient [m s^{-2}]
     * \param A3 Normal acceleration coefficient [m s^{-2}]
     * \param normalizationConstant Normalization constant of g(r) (default: standard Marsden value)
     * \param scaleDistance Scale distance of g(r) [au] (default: standard Marsden value)
     * \param exponentM Exponent m of g(r) (default: standard Marsden value)
     * \param exponentN Exponent n of g(r) (default: standard Marsden value)
     * \param exponentK Exponent k of g(r) (default: standard Marsden value)
     * \param timeOffset Time offset between perihelion and peak activity [s] (default: 0)
     */
public:
    MarsdenAccelerationSettings( const double A1 = 0.0,
                                 const double A2 = 0.0,
                                 const double A3 = 0.0,
                                 const double normalizationConstant = 0.1112620426,
                                 const double scaleDistance = 2.808,
                                 const double exponentM = 2.15,
                                 const double exponentN = 5.093,
                                 const double exponentK = 4.6142,
                                 const double timeOffset = 0.0 ):
        AccelerationSettings( basic_astrodynamics::marsden_acceleration ), A1_( A1 ), A2_( A2 ), A3_( A3 ),
        normalizationConstant_( normalizationConstant ), scaleDistance_( scaleDistance ), exponentM_( exponentM ), exponentN_( exponentN ),
        exponentK_( exponentK ), timeOffset_( timeOffset )
    {}

    // declaration of the type of the stored parameters
    double A1_;
    double A2_;
    double A3_;
    double normalizationConstant_;
    double scaleDistance_;  // [au]
    double exponentM_;
    double exponentN_;
    double exponentK_;
    double timeOffset_;

protected:
    // Default constructor for serialization
    MarsdenAccelerationSettings( int ):
        A1_( 0.0 ), A2_( 0.0 ), A3_( 0.0 ), normalizationConstant_( 0.1112620426 ), scaleDistance_( 2.808 ), exponentM_( 2.15 ),
        exponentN_( 5.093 ), exponentK_( 4.6142 ), timeOffset_( 0.0 )
    {}

    // Used for serialization testing
    bool equals( const AccelerationSettings& other ) const override
    {
        const auto* rhs = dynamic_cast< const MarsdenAccelerationSettings* >( &other );
        if( !rhs )
        {
            return false;
        }
        return AccelerationSettings::equals( other ) && A1_ == rhs->A1_ && A2_ == rhs->A2_ && A3_ == rhs->A3_ &&
                normalizationConstant_ == rhs->normalizationConstant_ && scaleDistance_ == rhs->scaleDistance_ &&
                exponentM_ == rhs->exponentM_ && exponentN_ == rhs->exponentN_ && exponentK_ == rhs->exponentK_ &&
                timeOffset_ == rhs->timeOffset_;
    }

private:
    friend class cereal::access;  // serialization library

    template< class Archive >
    void save( Archive& ar ) const
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( A1_ ) );
        ar( CEREAL_NVP( A2_ ) );
        ar( CEREAL_NVP( A3_ ) );
        ar( CEREAL_NVP( normalizationConstant_ ) );
        ar( CEREAL_NVP( scaleDistance_ ) );
        ar( CEREAL_NVP( exponentM_ ) );
        ar( CEREAL_NVP( exponentN_ ) );
        ar( CEREAL_NVP( exponentK_ ) );
        ar( CEREAL_NVP( timeOffset_ ) );
    }

    template< class Archive >
    void load( Archive& ar )
    {
        ar( cereal::base_class< AccelerationSettings >( this ) );
        ar( CEREAL_NVP( A1_ ) );
        ar( CEREAL_NVP( A2_ ) );
        ar( CEREAL_NVP( A3_ ) );
        ar( CEREAL_NVP( normalizationConstant_ ) );
        ar( CEREAL_NVP( scaleDistance_ ) );
        ar( CEREAL_NVP( exponentM_ ) );
        ar( CEREAL_NVP( exponentN_ ) );
        ar( CEREAL_NVP( exponentK_ ) );
        ar( CEREAL_NVP( timeOffset_ ) );
    }
};

//! @get_docstring(marsdenAcceleration)
inline std::shared_ptr< AccelerationSettings > marsdenAcceleration( const double A1,
                                                                    const double A2,
                                                                    const double A3,
                                                                    const double normalizationConstant = 0.1112620426,
                                                                    const double scaleDistance = 2.808,
                                                                    const double exponentM = 2.15,
                                                                    const double exponentN = 5.093,
                                                                    const double exponentK = 4.6142,
                                                                    const double timeOffset = 0.0 )
{
    return std::make_shared< MarsdenAccelerationSettings >(
            A1, A2, A3, normalizationConstant, scaleDistance, exponentM, exponentN, exponentK, timeOffset );
}

// Typedef defining a list of acceleration settings, set up in the same manner as the
// AccelerationMap typedef.
typedef std::map< std::string, std::map< std::string, std::vector< std::shared_ptr< AccelerationSettings > > > > SelectedAccelerationMap;

typedef std::map< std::string, std::vector< std::pair< std::string, std::shared_ptr< AccelerationSettings > > > > SelectedAccelerationList;

}  // namespace simulation_setup

}  // namespace tudat

#endif  // TUDAT_ACCELERATIONSETTINGS_H
