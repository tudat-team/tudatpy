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

#include "tudat/astro/basic_astro/accelerationModelTypes.h"

#include "tudat/astro/aerodynamics/aerodynamicAcceleration.h"
#include "tudat/astro/basic_astro/customAccelerationModel.h"
#include "tudat/astro/basic_astro/empiricalAcceleration.h"
#include "tudat/astro/basic_astro/marsdenAcceleration.h"
#include "tudat/astro/basic_astro/massRateModel.h"
#include "tudat/astro/electromagnetism/radiationPressureAcceleration.h"
#include "tudat/astro/electromagnetism/threeCoefficientRadiationPressureAcceleration.h"
#include "tudat/astro/electromagnetism/yarkovskyAcceleration.h"
#include "tudat/astro/gravitation/centralGravityModel.h"
#include "tudat/astro/gravitation/directTidalDissipationAcceleration.h"
#include "tudat/astro/gravitation/fullTwoBodySphericalHarmonicAcceleration.h"
#include "tudat/astro/gravitation/gravitationalParameterRateAcceleration.h"
#include "tudat/astro/gravitation/mutualSphericalHarmonicGravityModel.h"
#include "tudat/astro/gravitation/polyhedronGravityModel.h"
#include "tudat/astro/gravitation/ringGravityModel.h"
#include "tudat/astro/gravitation/sphericalHarmonicsGravityModel.h"
#include "tudat/astro/gravitation/thirdBodyPerturbation.h"
#include "tudat/astro/propulsion/massRateFromThrust.h"
#include "tudat/astro/propulsion/thrustAccelerationModel.h"
#include "tudat/astro/relativity/einsteinInfeldHoffmannAcceleration.h"
#include "tudat/astro/relativity/relativisticAccelerationCorrection.h"
#include "tudat/astro/relativity/relativisticEquationsOfMotion.h"
#include "tudat/astro/system_models/rtgAccelerationModel.h"
#include "tudat/astro/basic_astro/marsdenAcceleration.h"

#include <stdexcept>

namespace tudat
{

namespace basic_astrodynamics
{

//! Function to get a string representing a 'named identification' of an acceleration type
std::string getAccelerationModelName( const AvailableAcceleration accelerationType )
{
    std::string accelerationName;
    switch( accelerationType )
    {
        case point_mass_gravity:
            accelerationName = "central gravity ";
            break;
        case aerodynamic:
            accelerationName = "aerodynamic ";
            break;
        case spherical_harmonic_gravity:
            accelerationName = "spherical harmonic gravity ";
            break;
        case mutual_spherical_harmonic_gravity:
            accelerationName = "mutual spherical harmonic gravity ";
            break;
        case full_two_body_spherical_harmonic_gravity:
            accelerationName = "full two-body spherical harmonic gravity ";
            break;
        case polyhedron_gravity:
            accelerationName = "polyhedron gravity ";
            break;
        case ring_gravity:
            accelerationName = "ring gravity ";
            break;
        case ellipsoidal_harmonic_gravity:
            accelerationName = "ellipsoidal harmonic gravity ";
            break;
        case third_body_point_mass_gravity:
            accelerationName = "third-body central gravity ";
            break;
        case third_body_spherical_harmonic_gravity:
            accelerationName = "third-body spherical harmonic gravity ";
            break;
        case third_body_mutual_spherical_harmonic_gravity:
            accelerationName = "third-body mutual spherical harmonic gravity ";
            break;
        case third_body_full_two_body_spherical_harmonic_gravity:
            accelerationName = "third-body full two-body spherical harmonic gravity ";
            break;
        case third_body_polyhedron_gravity:
            accelerationName = "third-body polyhedron gravity ";
            break;
        case third_body_ring_gravity:
            accelerationName = "third-body ring gravity ";
            break;
        case third_body_ellipsoidal_harmonic_gravity:
            accelerationName = "third-body ellipsoidal harmonic gravity ";
            break;
        case thrust_acceleration:
            accelerationName = "thrust ";
            break;
        case relativistic_correction_acceleration:
            accelerationName = "relativistic correction ";
            break;
        case empirical_acceleration:
            accelerationName = "empirical correction ";
            break;
        case direct_tidal_dissipation_in_central_body_acceleration:
            accelerationName = "direct tidal dissipation in central body ";
            break;
        case direct_tidal_dissipation_in_orbiting_body_acceleration:
            accelerationName = "direct tidal dissipation in orbiting body ";
            break;
        case radiation_pressure:
            accelerationName = "radiation pressure acceleration";
            break;
        case three_coefficient_radiation_pressure:
            accelerationName = "three-coefficient radiation pressure acceleration";
            break;
        case momentum_wheel_desaturation_acceleration:
            accelerationName = "momentum wheen desaturation acceleration ";
            break;
        case yarkovsky_acceleration:
            accelerationName = "yarkovsky acceleration";
            break;
        case rtg_acceleration:
            accelerationName = "rtg anisotropic radiation acceleration";
            break;
        case relativistic_acceleration_from_metric:
            accelerationName = "direct relativistic acceleration from metric";
            break;
        case custom_acceleration:
            accelerationName = "custom acceleration";
            break;
        case gravitational_parameter_rate_acceleration:
            accelerationName = "gravitational parameter rate acceleration";
            break;
        case marsden_acceleration:
            accelerationName = "Marsden acceleration";
            break;
        default:
            std::string errorMessage =
                    "Error, acceleration type " + std::to_string( accelerationType ) + "not found when retrieving acceleration name ";
            throw std::runtime_error( errorMessage );
    }
    return accelerationName;
}

//! Function to identify the derived class type of an acceleration model.
AvailableAcceleration getAccelerationModelType(
        const std::shared_ptr< basic_astrodynamics::AccelerationModel< Eigen::Vector3d > > accelerationModel )
{
    using namespace tudat::aerodynamics;
    using namespace tudat::electromagnetism;
    using namespace tudat::gravitation;

    // Nominal type is undefined
    AvailableAcceleration accelerationType = undefined_acceleration;

    // Check for each accelerarion mdoel type implemented as AvailableAcceleration.
    if( std::dynamic_pointer_cast< CentralGravitationalAccelerationModel3d >( accelerationModel ) != nullptr )
    {
        accelerationType = point_mass_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyCentralGravityAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_point_mass_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodySphericalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyMutualSphericalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_mutual_spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyFullTwoBodySphericalHarmonicsGravitationalAccelerationModel >( accelerationModel ) !=
             nullptr )
    {
        accelerationType = third_body_full_two_body_spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyPolyhedronGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_polyhedron_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyRingGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_ring_gravity;
    }
    else if( std::dynamic_pointer_cast< ThirdBodyEllipsoidalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = third_body_ellipsoidal_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< SphericalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< MutualSphericalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = mutual_spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< FullTwoBodySphericalHarmonicAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = full_two_body_spherical_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< PolyhedronGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = polyhedron_gravity;
    }
    else if( std::dynamic_pointer_cast< RingGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = ring_gravity;
    }
    else if( std::dynamic_pointer_cast< EllipsoidalHarmonicsGravitationalAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = ellipsoidal_harmonic_gravity;
    }
    else if( std::dynamic_pointer_cast< AerodynamicAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = aerodynamic;
    }
    else if( std::dynamic_pointer_cast< propulsion::ThrustAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = thrust_acceleration;
    }
    else if( std::dynamic_pointer_cast< propulsion::MomentumWheelDesaturationThrustAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = momentum_wheel_desaturation_acceleration;
    }
    else if( std::dynamic_pointer_cast< relativity::RelativisticAccelerationCorrection >( accelerationModel ) != nullptr )
    {
        accelerationType = relativistic_correction_acceleration;
    }
    else if( std::dynamic_pointer_cast< relativity::DirectRelativisticAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = relativistic_acceleration_from_metric;
    }
    else if( std::dynamic_pointer_cast< basic_astrodynamics::EmpiricalAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = empirical_acceleration;
    }
    else if( std::dynamic_pointer_cast< gravitation::DirectTidalDissipationAcceleration >( accelerationModel ) != nullptr )
    {
        std::shared_ptr< gravitation::DirectTidalDissipationAcceleration > dissipationAcceleration =
                std::dynamic_pointer_cast< gravitation::DirectTidalDissipationAcceleration >( accelerationModel );
        if( dissipationAcceleration->getModelTideOnPlanet( ) )
        {
            accelerationType = direct_tidal_dissipation_in_central_body_acceleration;
        }
        else
        {
            accelerationType = direct_tidal_dissipation_in_orbiting_body_acceleration;
        }
    }
    else if( std::dynamic_pointer_cast< ThreeCoefficientRadiationPressureAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = three_coefficient_radiation_pressure;
    }
    else if( std::dynamic_pointer_cast< RadiationPressureAcceleration >( accelerationModel ) != NULL )
    {
        accelerationType = radiation_pressure;
    }
    else if( std::dynamic_pointer_cast< YarkovskyAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = yarkovsky_acceleration;
    }
    else if( std::dynamic_pointer_cast< CustomAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = custom_acceleration;
    }
    else if( std::dynamic_pointer_cast< GravitationalParameterRateAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = gravitational_parameter_rate_acceleration;
    }
    else if( std::dynamic_pointer_cast< relativity::EinsteinInfeldHoffmannAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = einstein_infeld_hoffmann_acceleration;
    }
    else if( std::dynamic_pointer_cast< system_models::RTGAccelerationModel >( accelerationModel ) != nullptr )
    {
        accelerationType = rtg_acceleration;
    }
    else if( std::dynamic_pointer_cast< basic_astrodynamics::MarsdenAcceleration >( accelerationModel ) != nullptr )
    {
        accelerationType = marsden_acceleration;
    }

    else
    {
        throw std::runtime_error( "Error, acceleration model not identified when getting acceleration type." );
    }

    // Return identified type.
    return accelerationType;
}

bool isAccelerationModelTypeAreaToMassRatioDependent( const AvailableAcceleration modelType )
{
    switch( modelType )
    {
        case point_mass_gravity:
        case spherical_harmonic_gravity:
        case mutual_spherical_harmonic_gravity:
        case full_two_body_spherical_harmonic_gravity:
        case polyhedron_gravity:
        case ring_gravity:
        case ellipsoidal_harmonic_gravity:
        case third_body_point_mass_gravity:
        case third_body_spherical_harmonic_gravity:
        case third_body_mutual_spherical_harmonic_gravity:
        case third_body_full_two_body_spherical_harmonic_gravity:
        case third_body_polyhedron_gravity:
        case third_body_ring_gravity:
        case third_body_ellipsoidal_harmonic_gravity:
        case thrust_acceleration:
        case relativistic_correction_acceleration:
        case empirical_acceleration:
        case direct_tidal_dissipation_in_central_body_acceleration:
        case direct_tidal_dissipation_in_orbiting_body_acceleration:
        case momentum_wheel_desaturation_acceleration:
        case custom_acceleration:
        case einstein_infeld_hoffmann_acceleration:
        case yarkovsky_acceleration:
        case rtg_acceleration:
        case relativistic_acceleration_from_metric:
        case gravitational_parameter_rate_acceleration:
        case marsden_acceleration:
            return false;
        case aerodynamic:
        case radiation_pressure:
        case three_coefficient_radiation_pressure:
            return true;
        default:
            throw std::runtime_error( "Error when determining if parameter is area-to-mass dependent, acceleration " +
                                      std::to_string( static_cast< int >( modelType ) ) + " nor recognized" );
    }
}

//! Function to identify the type of a mass rate model.
AvailableMassRateModels getMassRateModelType( const std::shared_ptr< MassRateModel > massRateModel )
{
    // Nominal type is undefined
    AvailableMassRateModels massRateType = undefined_mass_rate_model;

    // Check for each mass rate mdoel type implemented as AvailableMassRateModels.
    if( std::dynamic_pointer_cast< basic_astrodynamics::CustomMassRateModel >( massRateModel ) != nullptr )
    {
        massRateType = custom_mass_rate_model;
    }
    else if( std::dynamic_pointer_cast< propulsion::FromThrustMassRateModel >( massRateModel ) != nullptr )
    {
        massRateType = from_thrust_mass_rate_model;
    }
    else
    {
        throw std::runtime_error( "Error, mass rate model not identified when getting mass rate model type." );
    }
    return massRateType;
}

//! Function to get all acceleration models of a given type from a list of models
std::vector< std::shared_ptr< AccelerationModel< Eigen::Vector3d > > > getAccelerationModelsOfType(
        const std::vector< std::shared_ptr< AccelerationModel< Eigen::Vector3d > > >& fullList,
        const AvailableAcceleration modelType )
{
    std::vector< std::shared_ptr< AccelerationModel< Eigen::Vector3d > > > accelerationList;
    for( unsigned int i = 0; i < fullList.size( ); i++ )
    {
        if( getAccelerationModelType( fullList.at( i ) ) == modelType )
        {
            accelerationList.push_back( fullList.at( i ) );
        }
    }
    return accelerationList;
}

//! Function to check whether an acceleration type is a direct gravitational acceleration
bool isAccelerationDirectGravitational( const AvailableAcceleration accelerationType )
{
    bool accelerationIsDirectGravity = 0;
    if( accelerationType == point_mass_gravity || accelerationType == spherical_harmonic_gravity ||
        accelerationType == mutual_spherical_harmonic_gravity || accelerationType == full_two_body_spherical_harmonic_gravity ||
        accelerationType == polyhedron_gravity || accelerationType == ring_gravity || accelerationType == ellipsoidal_harmonic_gravity )
    {
        accelerationIsDirectGravity = 1;
    }

    return accelerationIsDirectGravity;
}

//! Function to check whether an acceleration type is a third-body gravitational acceleration
bool isAccelerationFromThirdBody( const AvailableAcceleration accelerationType )
{
    bool accelerationIsFromThirdBody = false;
    if( accelerationType == third_body_point_mass_gravity || accelerationType == third_body_spherical_harmonic_gravity ||
        accelerationType == third_body_mutual_spherical_harmonic_gravity ||
        accelerationType == third_body_full_two_body_spherical_harmonic_gravity || accelerationType == third_body_polyhedron_gravity ||
        accelerationType == third_body_ring_gravity || accelerationType == third_body_ellipsoidal_harmonic_gravity )
    {
        accelerationIsFromThirdBody = true;
    }

    return accelerationIsFromThirdBody;
}

//! Function to get the third-body counterpart of a direct gravitational acceleration type
AvailableAcceleration getAssociatedThirdBodyAcceleration( const AvailableAcceleration accelerationType )
{
    AvailableAcceleration thirdBodyAccelerationType;
    if( !isAccelerationDirectGravitational( accelerationType ) )
    {
        std::string errorMessage = "Error when getting third-body gravity type, requested type: " + std::to_string( accelerationType ) +
                " is not a direct gravity acceleration";
        throw std::runtime_error( errorMessage );
    }
    else if( accelerationType == point_mass_gravity )
    {
        thirdBodyAccelerationType = third_body_point_mass_gravity;
    }
    else if( accelerationType == spherical_harmonic_gravity )
    {
        thirdBodyAccelerationType = third_body_spherical_harmonic_gravity;
    }
    else if( accelerationType == mutual_spherical_harmonic_gravity )
    {
        thirdBodyAccelerationType = third_body_mutual_spherical_harmonic_gravity;
    }
    else if( accelerationType == full_two_body_spherical_harmonic_gravity )
    {
        thirdBodyAccelerationType = third_body_full_two_body_spherical_harmonic_gravity;
    }
    else if( accelerationType == polyhedron_gravity )
    {
        thirdBodyAccelerationType = third_body_polyhedron_gravity;
    }
    else if( accelerationType == ring_gravity )
    {
        thirdBodyAccelerationType = third_body_ring_gravity;
    }
    else if( accelerationType == ellipsoidal_harmonic_gravity )
    {
        thirdBodyAccelerationType = third_body_ellipsoidal_harmonic_gravity;
    }
    else
    {
        std::string errorMessage =
                "Error when getting thirdbody gravity type, requested type: " + std::to_string( accelerationType ) + " is not recognized.";
        throw std::runtime_error( errorMessage );
    }
    return thirdBodyAccelerationType;
}

}  // namespace basic_astrodynamics

}  // namespace tudat
