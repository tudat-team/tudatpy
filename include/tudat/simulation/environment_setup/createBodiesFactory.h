/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_CREATEBODIESFACTORY_H
#define TUDAT_CREATEBODIESFACTORY_H

#include <cmath>

#include "tudat/astro/ephemerides/ephemeris.h"
#include "tudat/astro/basic_astro/accelerationModel.h"

#include "tudat/simulation/environment_setup/body.h"
#include "tudat/simulation/environment_setup/createBodiesSettings.h"
#include "tudat/simulation/environment_setup/createAerodynamicCoefficientInterface.h"
#include "tudat/simulation/environment_setup/createEphemeris.h"
#include "tudat/simulation/environment_setup/createAtmosphereModel.h"
#include "tudat/simulation/environment_setup/createBodyShapeModel.h"
#include "tudat/simulation/environment_setup/createClimateModel.h"
#include "tudat/simulation/environment_setup/createBodyDeformationModel.h"
#include "tudat/simulation/environment_setup/createGravityField.h"
#include "tudat/simulation/environment_setup/createGroundStations.h"
#include "tudat/simulation/environment_setup/createRotationModel.h"
#include "tudat/simulation/environment_setup/createRadiationSourceModel.h"
#include "tudat/simulation/environment_setup/createRadiationPressureTargetModel.h"
#include "tudat/simulation/environment_setup/createFlightConditions.h"
#include "tudat/simulation/environment_setup/createSystemModel.h"
#include "tudat/simulation/environment_setup/createMetric.h"

namespace tudat
{

namespace simulation_setup
{

void addAerodynamicCoefficientInterface( const SystemOfBodies& bodies,
                                         const std::string bodyName,
                                         const std::shared_ptr< AerodynamicCoefficientSettings > aerodynamicCoefficientSettings );

void addRadiationPressureTargetModel( const SystemOfBodies& bodies,
                                      const std::string bodyName,
                                      const std::shared_ptr< RadiationPressureTargetModelSettings > radiationPressureSettings );

void addRotationModel( const SystemOfBodies& bodies,
                       const std::string bodyName,
                       const std::shared_ptr< RotationModelSettings > rotationModelSettings );

void addGravityFieldModel( const SystemOfBodies& bodies,
                           const std::string bodyName,
                           const std::shared_ptr< GravityFieldSettings > gravityFieldSettings,
                           const std::vector< std::shared_ptr< GravityFieldVariationSettings > >& gravityFieldVariationSettings =
                                   std::vector< std::shared_ptr< GravityFieldVariationSettings > >( ) );

void addRigidBodyProperties( const SystemOfBodies& bodies,
                             const std::string bodyName,
                             const std::shared_ptr< RigidBodyPropertiesSettings > rigidBodyProperties );

void setSimpleRotationSettingsFromSpice( const BodyListSettings& bodySettings, const std::string& bodyName, const double spiceEvaluation );

//! Function that determines the order in which bodies are to be created
/*!
 * Function that determines the order in which bodies are to be created, to ensure that any dependency between body models are
 * correctly handled. Currently, no dependencies exist that force any particular creation order.
 * \param bodySettings Map of body settings (with map key the body name)
 * \return List of pairs: name and body settings of that body
 */
std::vector< std::pair< std::string, std::shared_ptr< BodySettings > > > determineBodyCreationOrder(
        const std::map< std::string, std::shared_ptr< BodySettings > >& bodySettings );

//! Function to determine the settings from which the rigid body properties of a body are to be created
/*!
 * Function to determine the settings from which the rigid body properties of a body are to be created, translating the deprecated
 * scaled mean moment of inertia of spherical harmonic gravity field settings. The body settings are not modified. The returned
 * settings are:
 *  - The rigid body properties settings of the body settings (which may be nullptr), if no gravity field settings are defined.
 *  - nullptr, if gravity field settings but no rigid body properties settings are defined. The existing rigid body properties are
 *    then retained: those derived from the gravity field (created when setting the gravity field), or those created from the
 *    constant mass of the body settings, if defined. The exception is a deprecated scaled mean moment of inertia without a
 *    constant mass, for which new gravity-derived settings with this scaled mean moment of inertia are returned.
 *  - New gravity-derived settings, if gravity field settings and gravity-derived rigid body properties settings are defined. Their
 *    scaled mean moment of inertia is that of the rigid body properties settings, if defined (not NaN), and the deprecated one
 *    of the gravity field settings otherwise.
 *  - The rigid body properties settings of the body settings, if both these and gravity field settings are defined, and the
 *    rigid body properties settings are not gravity-derived. These then override the gravity-derived properties.
 * \param bodySettings Settings of the body for which the rigid body properties settings are to be determined
 * \return Settings from which the rigid body properties are to be created (nullptr if existing properties are to be retained)
 */
std::shared_ptr< RigidBodyPropertiesSettings > resolveRigidBodyPropertiesSettings( const std::shared_ptr< BodySettings >& bodySettings );

//! Function to create a map of bodies objects.
/*!
 *  Function to create a map of body objects based on model-specific settings for the bodies,
 *  containing settings for each relevant environment model.
 *  \param bodySettings List of settings for the bodies that are to be created, defined as a map of
 *  pointers to an object of class BodySettings
 *  \return List of bodies created according to settings in bodySettings.
 */
template< typename StateScalarType = double, typename TimeType = double >
SystemOfBodies createSystemOfBodies( const BodyListSettings& bodySettings )
{
    std::vector< std::pair< std::string, std::shared_ptr< BodySettings > > > orderedBodySettings =
            determineBodyCreationOrder( bodySettings.getMap( ) );

    // Declare map of bodies that is to be returned.
    SystemOfBodies bodyList = SystemOfBodies( bodySettings.getFrameOrigin( ), bodySettings.getFrameOrientation( ) );
    std::shared_ptr< SpaceTimeProperties > spaceTimeProperties = std::make_shared< SpaceTimeProperties >( );
    std::shared_ptr< SpaceTimePropertiesSettings > spaceTimePropertiesSettings = bodySettings.getSpaceTimeSettings( );
    if( spaceTimePropertiesSettings != nullptr )
    {
        std::shared_ptr< relativity::PPNParameterSet > ppnParameterSet = spaceTimePropertiesSettings->getPpnParameterSet( );
        if( ppnParameterSet != nullptr )
        {
            spaceTimeProperties->setPpnParameterSet( ppnParameterSet );
        }
        spaceTimeProperties->setEquivalencePrincipleLpiViolationParameter(
                spaceTimePropertiesSettings->getEquivalencePrincipleLpiViolationParameter( ) );
    }
    bodyList.setSpaceTimeProperties( spaceTimeProperties );

    // Create empty body objects.
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        bodyList.createEmptyBody< StateScalarType, TimeType >( orderedBodySettings.at( i ).first, false );
    }

    // Define constant mass for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        const double constantMass = orderedBodySettings.at( i ).second->constantMass;
        if( constantMass == constantMass )
        {
            bodyList.at( orderedBodySettings.at( i ).first )->setConstantBodyMass( constantMass );
        }
    }

    // Create ephemeris objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->ephemerisSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setEphemeris( createBodyEphemeris< StateScalarType, TimeType >( orderedBodySettings.at( i ).second->ephemerisSettings,
                                                                                      orderedBodySettings.at( i ).first ) );
        }
    }

    // Create climate model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->climateModelSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setClimateModel( createClimateModel( orderedBodySettings.at( i ).second->climateModelSettings,
                                                           bodyList.at( orderedBodySettings.at( i ).first ) ) );
        }
    }

    // Create atmosphere model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->atmosphereSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setAtmosphereModel( createAtmosphereModel(
                            orderedBodySettings.at( i ).second->atmosphereSettings, orderedBodySettings.at( i ).first, bodyList ) );
        }
    }

    // Create body shape model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->shapeModelSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setShapeModel( createBodyShapeModel( orderedBodySettings.at( i ).second->shapeModelSettings,
                                                           orderedBodySettings.at( i ).first ) );
        }
    }

    // Create rotation model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->rotationModelSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setRotationalEphemeris( createRotationModel(
                            orderedBodySettings.at( i ).second->rotationModelSettings, orderedBodySettings.at( i ).first, bodyList ) );
        }
    }

    // Create rotation model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->bodyExteriorPanelSettings_ != nullptr )
        {
            addBodyExteriorPanelledShape(
                    orderedBodySettings.at( i ).second->bodyExteriorPanelSettings_, orderedBodySettings.at( i ).first, bodyList );
        }
    }
    std::vector< std::shared_ptr< BodyPanelSettings > > bodyExteriorPanelSettings_;

    // Create gravity field model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->gravityFieldSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setGravityFieldModel( createGravityFieldModel( orderedBodySettings.at( i ).second->gravityFieldSettings,
                                                                     orderedBodySettings.at( i ).first,
                                                                     bodyList,
                                                                     orderedBodySettings.at( i ).second->gravityFieldVariationSettings ) );
        }
    }

    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->gravityFieldVariationSettings.size( ) > 0 )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setGravityFieldVariationSet(
                            createGravityFieldModelVariationsSet( orderedBodySettings.at( i ).first,
                                                                  bodyList,
                                                                  orderedBodySettings.at( i ).second->gravityFieldVariationSettings ) );
        }
    }

    // Create rigid-body properties for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        const std::shared_ptr< RigidBodyPropertiesSettings > rigidBodySettings =
                resolveRigidBodyPropertiesSettings( orderedBodySettings.at( i ).second );
        if( rigidBodySettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setMassProperties( createRigidBodyProperties( rigidBodySettings, orderedBodySettings.at( i ).first, bodyList ) );
        }
    }

    // Create aerodynamic coefficient interface objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->aerodynamicCoefficientSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setAerodynamicCoefficientInterface(
                            createAerodynamicCoefficientInterface( orderedBodySettings.at( i ).second->aerodynamicCoefficientSettings,
                                                                   orderedBodySettings.at( i ).first,
                                                                   bodyList ) );
        }
    }

    // Create radiation source model objects for each body (if required).
    // Point sources are created first since paneled sources may depend on them as original sources
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        auto radiationSourceModelSettings = orderedBodySettings.at( i ).second->radiationSourceModelSettings;
        if( radiationSourceModelSettings != nullptr &&
            radiationSourceModelSettings->getRadiationSourceModelType( ) == RadiationSourceModelType::isotropic_point_source )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setRadiationSourceModel( createRadiationSourceModel( orderedBodySettings.at( i ).second->radiationSourceModelSettings,
                                                                           orderedBodySettings.at( i ).first,
                                                                           bodyList ) );
        }
    }
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        auto radiationSourceModelSettings = orderedBodySettings.at( i ).second->radiationSourceModelSettings;
        if( radiationSourceModelSettings != nullptr &&
            radiationSourceModelSettings->getRadiationSourceModelType( ) == RadiationSourceModelType::extended_source )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setRadiationSourceModel( createRadiationSourceModel( orderedBodySettings.at( i ).second->radiationSourceModelSettings,
                                                                           orderedBodySettings.at( i ).first,
                                                                           bodyList ) );
        }
    }

    // Create radiation pressure target model objects for each body (if required).
    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->radiationPressureTargetModelSettings != nullptr )
        {
            bodyList.at( orderedBodySettings.at( i ).first )
                    ->setRadiationPressureTargetModels(
                            createRadiationPressureTargetModel( orderedBodySettings.at( i ).second->radiationPressureTargetModelSettings,
                                                                orderedBodySettings.at( i ).first,
                                                                bodyList ) );
        }
    }

    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        if( orderedBodySettings.at( i ).second->bodyDeformationSettings.size( ) > 0 )
        {
            for( unsigned int j = 0; j < orderedBodySettings.at( i ).second->bodyDeformationSettings.size( ); j++ )
            {
                bodyList.at( orderedBodySettings.at( i ).first )
                        ->addBodyDeformationModel(
                                createBodyDeformationModel( orderedBodySettings.at( i ).second->bodyDeformationSettings.at( j ),
                                                            orderedBodySettings.at( i ).first,
                                                            bodyList ) );
            }
        }
    }

    for( unsigned int i = 0; i < orderedBodySettings.size( ); i++ )
    {
        for( unsigned int j = 0; j < orderedBodySettings.at( i ).second->groundStationSettings.size( ); j++ )
        {
            createGroundStation( bodyList.at( orderedBodySettings.at( i ).first ),
                                 orderedBodySettings.at( i ).second->groundStationSettings.at( j ),
                                 bodyList );
        }

        for( unsigned int j = 0; j < orderedBodySettings.at( i ).second->cameraSettings.size( ); j++ )
        {
            createCamera( bodyList.at( orderedBodySettings.at( i ).first ), orderedBodySettings.at( i ).second->cameraSettings.at( j ) );
        }

        if( !orderedBodySettings.at( i ).second->transponderTurnaroundRatios.empty( ) )
        {
            std::shared_ptr< Body > body = bodyList.at( orderedBodySettings.at( i ).first );
            if( body->getVehicleSystems( ) == nullptr )
            {
                body->setVehicleSystems( std::make_shared< system_models::VehicleSystems >( ) );
            }
            body->getVehicleSystems( )->setTransponderTurnaroundRatio( orderedBodySettings.at( i ).second->transponderTurnaroundRatios );
        }
    }

    bodyList.processBodyFrameDefinitions< StateScalarType, TimeType >( );

    if( spaceTimePropertiesSettings != nullptr && spaceTimePropertiesSettings->getMetricSettings( ) != nullptr )
    {
        createBaseMetric( spaceTimePropertiesSettings->getMetricSettings( ), bodyList );
    }

    return bodyList;
}

//! Function to create a simplified system of bodies
/*!
 * Bodies created: Sun, all planets of solar system, Pluto
 * All bodies with Gtop ephemerides and point mass gravity
 * Earth with spherical shape model and simple rotation model
 * @param secondsSinceJ2000 Initial time of the simulation, expressed in seconds since J2000
 * @return List of bodies created
 */
simulation_setup::SystemOfBodies createSimplifiedSystemOfBodies( const double secondsSinceJ2000 = 0 );

#if TUDAT_BUILD_TESTS_WITH_EXPLICIT_INSTANTIATIONS
extern template SystemOfBodies createSystemOfBodies< double, double >( const BodyListSettings& bodySettings );
#endif

}  // namespace simulation_setup

}  // namespace tudat

#endif  // TUDAT_CREATEBODIESFACTORY_H
