/*    Copyright (c) 2010-2022, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/astro/electromagnetism/radiationPressureTargetModel.h"

#include <Eigen/Core>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/system_models/selfShadowing.h"

namespace tudat
{
namespace electromagnetism
{

void RadiationPressureTargetModel::updateMembers( const double currentTime )
{
    if( currentTime_ != currentTime )
    {
        currentTime_ = currentTime;
        updateMembers_( currentTime );
    }
}

void CannonballRadiationPressureTargetModel::updateRadiationPressureForcing( double sourceIrradiance,
                                                                             const Eigen::Vector3d& sourceToTargetDirection,
                                                                             const bool resetForces,
                                                                             const std::string sourceName )
{
    if( resetForces )
    {
        resetComputations( sourceName );
    }

    // From Montenbruck (2000), Sec. 3.4
    double radiationPressure = sourceIrradiance / physical_constants::SPEED_OF_LIGHT;
    this->currentRadiationPressureForce_[ sourceName ] += currentCoefficient_ * area_ * radiationPressure * sourceToTargetDirection;
    if( computeTorques_ )
    {
        this->currentRadiationPressureTorque_[ sourceName ] +=
                -centerOfMassFunction_( ).cross( this->currentRadiationPressureForce_.at( sourceName ) );
    }
}

void PaneledRadiationPressureTargetModel::updateRadiationPressureForcing( double sourceIrradiance,
                                                                          const Eigen::Vector3d& sourceToTargetDirectionLocalFrame,
                                                                          const bool resetForces,
                                                                          const std::string sourceName )
{
    double radiationPressure = sourceIrradiance / physical_constants::SPEED_OF_LIGHT;

    if( resetForces )
    {
        resetComputations( sourceName );
    }

    Eigen::Vector3d currentCenterOfMass = Eigen::Vector3d::Constant( TUDAT_NAN );
    if( computeTorques_ )
    {
        currentCenterOfMass = centerOfMassFunction_( );
    }
    Eigen::Vector3d currentPanelForce = Eigen::Vector3d::Zero( );
    Eigen::Vector3d currentPanelTorque = Eigen::Vector3d::Zero( );

    if( selfShadowingPerSource_.count( sourceName ) == 0 || selfShadowingPerSource_.at( sourceName )->getMaximumNumberOfPixels( ) == 0 )
    {
        // SSH off
        illuminatedPanelFractions_ = unityIlluminationFraction_;
    }
    else
    {
        // SSH on
        selfShadowingPerSource_.at( sourceName )->updateIlluminatedPanelFractions( sourceToTargetDirectionLocalFrame );
        illuminatedPanelFractions_ = selfShadowingPerSource_.at( sourceName )->getIlluminatedPanelFractions( );
    }
    // common logic
    double surfacePanelCosine;
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        surfaceNormals_[ i ] = this->allPanels_.at( i )->getBodyFixedSurfaceNormal( )( );
        surfacePanelCosine = ( -sourceToTargetDirectionLocalFrame ).dot( surfaceNormals_[ i ] );
        surfacePanelCosines_[ i ] = surfacePanelCosine > 0 ? surfacePanelCosine : 0.0;
        if( computeTorques_ )
        {
            panelCentroidMomentArms_[ i ] = this->allPanels_.at( i )->getBodyFixedPositionVector( )( ) - currentCenterOfMass;
        }
        if( surfacePanelCosines_[ i ] > 0 )
        {
            currentPanelForce = radiationPressure * illuminatedPanelFractions_[ i ] * this->allPanels_.at( i )->getPanelArea( ) *
                    surfacePanelCosines_[ i ] *
                    this->allPanels_.at( i )->getReflectionLaw( )->evaluateReactionVector( surfaceNormals_[ i ],
                                                                                           sourceToTargetDirectionLocalFrame );
            this->currentRadiationPressureForce_[ sourceName ] += currentPanelForce;
            if( computeTorques_ )
            {
                currentPanelTorque = panelCentroidMomentArms_[ i ].cross( currentPanelForce );
                this->currentRadiationPressureTorque_[ sourceName ] += currentPanelTorque;
            }
        }
        else
        {
            currentPanelForce.setZero( );
            if( computeTorques_ )
            {
                currentPanelTorque.setZero( );
            }
            illuminatedPanelFractions_[ i ] = 0.0;
        }
        panelForces_[ i ] += currentPanelForce;

        if( computeTorques_ )
        {
            panelTorques_[ i ] += currentPanelTorque;
        }
    }
}

void PaneledRadiationPressureTargetModel::saveLocalComputations( const std::string sourceName, const bool saveCosines )
{
    if( saveCosines )
    {
        surfacePanelCosinesPerSource_[ sourceName ] = surfacePanelCosines_;
    }
    if( this->panelGeometryDefined_ )
    {
        illuminatedPanelFractionsPerSource_[ sourceName ] = illuminatedPanelFractions_;
    }
    panelForcesPerSource_[ sourceName ] = panelForces_;
    panelTorquesPerSource_[ sourceName ] = panelTorques_;
}

Eigen::Vector3d PaneledRadiationPressureTargetModel::evaluateRadiationPressureForcePartialWrtDiffuseReflectivity(
        double sourceIrradiance,
        const Eigen::Vector3d& sourceToTargetDirectionLocalFrame,
        const std::string& panelTypeId )
{
    Eigen::Vector3d forcePartialWrtDiffuseReflectivity = Eigen::Vector3d::Zero( );

    double radiationPressure = sourceIrradiance / physical_constants::SPEED_OF_LIGHT;

    // The body-fixed surface normals of all panels (also of those on a vehicle part) include the rotation of the part to the
    // body-fixed frame, as used in updateRadiationPressureForcing
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        if( allPanels_.at( i )->getPanelTypeId( ) == panelTypeId )
        {
            const Eigen::Vector3d surfaceNormal = allPanels_.at( i )->getBodyFixedSurfaceNormal( )( );
            const double surfacePanelCosine = ( -sourceToTargetDirectionLocalFrame ).dot( surfaceNormal );
            if( surfacePanelCosine > 0 )
            {
                Eigen::Vector3d panelForce = radiationPressure * allPanels_.at( i )->getPanelArea( ) * surfacePanelCosine *
                        allPanels_.at( i )->getReflectionLaw( )->evaluateReactionVectorPartialWrtDiffuseReflectivity(
                                surfaceNormal, sourceToTargetDirectionLocalFrame );
                forcePartialWrtDiffuseReflectivity += panelForce;
            }
        }
    }
    return forcePartialWrtDiffuseReflectivity;
}

Eigen::Vector3d PaneledRadiationPressureTargetModel::evaluateRadiationPressureForcePartialWrtSpecularReflectivity(
        double sourceIrradiance,
        const Eigen::Vector3d& sourceToTargetDirectionLocalFrame,
        const std::string& panelTypeId )
{
    Eigen::Vector3d forcePartialWrtSpecularReflectivity = Eigen::Vector3d::Zero( );

    double radiationPressure = sourceIrradiance / physical_constants::SPEED_OF_LIGHT;

    // The body-fixed surface normals of all panels (also of those on a vehicle part) include the rotation of the part to the
    // body-fixed frame, as used in updateRadiationPressureForcing
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        if( allPanels_.at( i )->getPanelTypeId( ) == panelTypeId )
        {
            const Eigen::Vector3d surfaceNormal = allPanels_.at( i )->getBodyFixedSurfaceNormal( )( );
            const double surfacePanelCosine = ( -sourceToTargetDirectionLocalFrame ).dot( surfaceNormal );
            if( surfacePanelCosine > 0 )
            {
                Eigen::Vector3d panelForce = radiationPressure * allPanels_.at( i )->getPanelArea( ) * surfacePanelCosine *
                        allPanels_.at( i )->getReflectionLaw( )->evaluateReactionVectorPartialWrtSpecularReflectivity(
                                surfaceNormal, sourceToTargetDirectionLocalFrame );
                forcePartialWrtSpecularReflectivity += panelForce;
            }
        }
    }
    return forcePartialWrtSpecularReflectivity;
}

void PaneledRadiationPressureTargetModel::updateMembers_( double currentTime ) {}

}  // namespace electromagnetism
}  // namespace tudat
