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
#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <Eigen/Core>
#include "tudat/astro/system_models/selfShadowing.h"
#include "tudat/astro/aerodynamics/gasSurfaceInteractionModel.h"

namespace tudat
{
namespace aerodynamics
{

void GasSurfaceInteractionModel::updateMembers( )
{
    if( maximumNumberOfPixels_ == 0 )
    {
        // SSH off
        illuminatedPanelFractions_ = unityIlluminationFraction_;
    }
    else
    {
        // SSH on
        aerodynamicSelfShadowing_->reset( );
        aerodynamicSelfShadowing_->updateIlluminatedPanelFractions( incomingDirection_ );
        illuminatedPanelFractions_ = aerodynamicSelfShadowing_->getIlluminatedPanelFractions( );
    }
}

Eigen::Vector3d ConstantInteractionModel::computeAerodynamicCoefficients( )
{
    updateMembers( );

    double cosineDelta;
    double actualCrossSectionArea = 0.0;
    Eigen::Vector3d panelNormal;

    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        surfacePanelCosines_[ i ] = cosineDelta;
        if( cosineDelta == 0.0 )
        {
            illuminatedPanelFractions_[ i ] = 0.0;
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        actualCrossSectionArea += allPanels_[ i ]->getPanelArea( ) * cosineDelta * illuminatedPanelFractions_[ i ];
    }
    referenceArea_ = actualCrossSectionArea;
    return constantAerodynamicCoefficients_;
}

Eigen::Vector3d NewtonGasSurfaceInteractionModel::computeAerodynamicCoefficients( )
{
    updateMembers( );

    double cosineDelta;
    double Cp, panelArea;
    Eigen::Vector3d currentForceCoefficientsBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;

    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        surfacePanelCosines_[ i ] = cosineDelta;
        if( cosineDelta == 0.0 )
        {
            illuminatedPanelFractions_[ i ] = 0.0;
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // Cp
        Cp = 2.0 * cosineDelta * cosineDelta;
        // add panel contribution to the force coefficient vector (pre-multiplied by the surface
        // of the panel, which will be removed later)
        currentForceCoefficientsBodyFrame += -Cp * panelNormal * panelArea;
    }
    // divide by total reference area to obtain true aerodynamic coefficients
    currentForceCoefficientsBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        currentForceCoefficientsBodyFrame = incomingDirection_ * ( currentForceCoefficientsBodyFrame.dot( incomingDirection_ ) );
    }
    return currentForceCoefficientsBodyFrame;
}

Eigen::Vector3d StorchGasSurfaceInteractionModel::computeAerodynamicCoefficients( )
{
    updateMembers( );
    double cosineDelta, sineDelta;
    double Cp, Ct, panelArea;
    Eigen::Vector3d currentForceCoefficientsBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        surfacePanelCosines_[ i ] = cosineDelta;
        if( cosineDelta == 0.0 )
        {
            illuminatedPanelFractions_[ i ] = 0.0;
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        sineDelta = std::sqrt( std::max( 0.0, 1.0 - cosineDelta * cosineDelta ) );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // Cp
        Cp = 2.0 * cosineDelta *
                ( allPanels_[ i ]->getNormalAccomodationCoefficient( ) * allPanels_[ i ]->getNormalVelocityAtWallRatio( ) +
                  ( 2.0 - allPanels_[ i ]->getNormalAccomodationCoefficient( ) ) * cosineDelta );
        // Ct
        Ct = 2.0 * allPanels_[ i ]->getTangentialAccomodationCoefficient( ) * sineDelta * cosineDelta;
        // add panel contribution to the force coefficient vector (pre-multiplied by the surface
        // of the panel, which will be removed later)
        currentForceCoefficientsBodyFrame +=
                ( -Cp * panelNormal - Ct * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    // divide by total reference area to obtain true aerodynamic coefficients
    currentForceCoefficientsBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        currentForceCoefficientsBodyFrame = incomingDirection_ * ( currentForceCoefficientsBodyFrame.dot( incomingDirection_ ) );
    }
    return currentForceCoefficientsBodyFrame;
}

Eigen::Vector3d StorchGasSurfaceInteractionModel::computeAerodynamicCoefficientsPartial( const PanelMaterialPropertyType propertyType,
                                                                                         const std::string& panelGroupId )
{
    // Replays the loop of computeAerodynamicCoefficients( ), accumulating the derivative of the per-panel Cp, Ct w.r.t. the
    // selected material property for the panels belonging to panelGroupId. Incidence cosines are recomputed from the current
    // incoming direction and panel normals; cached illumination fractions and the configured reference area are reused.
    double cosineDelta, sineDelta;
    double dCp, dCt, panelArea;
    Eigen::Vector3d coefficientPartialBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        if( allPanels_[ i ]->getPanelTypeId( ) != panelGroupId )
        {
            continue;
        }
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        if( cosineDelta == 0.0 )
        {
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        sineDelta = std::sqrt( std::max( 0.0, 1.0 - cosineDelta * cosineDelta ) );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        dCp = 0.0;
        dCt = 0.0;
        switch( propertyType )
        {
            case normal_accommodation_property:
                // Cp = 2 cosD ( sigma_n V_w + (2 - sigma_n) cosD ) -> dCp/dsigma_n = 2 cosD ( V_w - cosD )
                dCp = 2.0 * cosineDelta * ( allPanels_[ i ]->getNormalVelocityAtWallRatio( ) - cosineDelta );
                break;
            case normal_velocity_ratio_property:
                // dCp/dV_w = 2 cosD sigma_n
                dCp = 2.0 * cosineDelta * allPanels_[ i ]->getNormalAccomodationCoefficient( );
                break;
            case tangential_accommodation_property:
                // Ct = 2 sigma_t sinD cosD -> dCt/dsigma_t = 2 sinD cosD
                dCt = 2.0 * sineDelta * cosineDelta;
                break;
            default:
                // Energy accommodation does not enter the Storch model: partial is exactly zero.
                break;
        }
        coefficientPartialBodyFrame +=
                ( -dCp * panelNormal - dCt * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    coefficientPartialBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        coefficientPartialBodyFrame = incomingDirection_ * ( coefficientPartialBodyFrame.dot( incomingDirection_ ) );
    }
    return coefficientPartialBodyFrame;
}

Eigen::Vector3d SentmanGasSurfaceInteractionModel::computeAerodynamicCoefficients( )
{
    updateMembers( );
    speedRatio_ = airSpeed_ / std::sqrt( 2.0 * specificGasConstant_ * freeStreamTemperature_ );
    double cosineDelta, sineDelta;
    double Cp, Ct, panelArea, reflectedSpeedRatio;
    double erf, exp;
    double sqrtPi = std::sqrt( mathematical_constants::PI );
    Eigen::Vector3d currentForceCoefficientsBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;

    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        surfacePanelCosines_[ i ] = cosineDelta;
        if( cosineDelta == 0.0 )
        {
            illuminatedPanelFractions_[ i ] = 0.0;
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        erf = std::erf( speedRatio_ * cosineDelta );
        exp = std::exp( -speedRatio_ * speedRatio_ * cosineDelta * cosineDelta );
        sineDelta = std::sqrt( std::max( 0.0, 1.0 - cosineDelta * cosineDelta ) );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // Ratio of reflected to incoming molecule speed, with the energy accommodation of Koppenwallner (2009), as in ADBSat
        // toolbox/fmf_eq/coeff_sentman.m. See Tuttas et al. (2024), arXiv:2411.11597, Sec. 2.3.
        reflectedSpeedRatio = 0.5 *
                ( 1.0 +
                  allPanels_[ i ]->getEnergyAccomodationCoefficient( ) *
                          ( 4.0 * specificGasConstant_ * allPanels_[ i ]->getPanelTemperature( ) / ( airSpeed_ * airSpeed_ ) - 1.0 ) );
        if( !( reflectedSpeedRatio > 0.0 ) )
        {
            throw std::runtime_error( "Error in Sentman model, reflected molecule energy is not positive for panel type " +
                                      allPanels_[ i ]->getPanelTypeId( ) + ", energy accommodation coefficient " +
                                      std::to_string( allPanels_[ i ]->getEnergyAccomodationCoefficient( ) ) );
        }
        reflectedSpeedRatio = std::sqrt( reflectedSpeedRatio );
        // Cp, as in the ADBSat paper (eq. 6) and toolbox/fmf_eq/coeff_sentman.m
        Cp = ( cosineDelta * cosineDelta + 1.0 / ( 2.0 * speedRatio_ * speedRatio_ ) ) * ( 1.0 + erf ) +
                cosineDelta / ( speedRatio_ * sqrtPi ) * exp +
                0.5 * reflectedSpeedRatio * ( sqrtPi * cosineDelta * ( 1.0 + erf ) + 1.0 / speedRatio_ * exp );
        // Ct
        Ct = sineDelta * cosineDelta * ( 1.0 + erf ) + sineDelta / ( speedRatio_ * sqrtPi ) * exp;
        // add panel contribution to the force coefficient vector (pre-multiplied by the surface
        // of the panel, which will be removed later)
        currentForceCoefficientsBodyFrame +=
                ( -Cp * panelNormal - Ct * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    // divide by total reference area to obtain true aerodynamic coefficients
    currentForceCoefficientsBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        currentForceCoefficientsBodyFrame = incomingDirection_ * ( currentForceCoefficientsBodyFrame.dot( incomingDirection_ ) );
    }
    return currentForceCoefficientsBodyFrame;
}

Eigen::Vector3d SentmanGasSurfaceInteractionModel::computeAerodynamicCoefficientsPartial( const PanelMaterialPropertyType propertyType,
                                                                                          const std::string& panelGroupId )
{
    // Only the energy accommodation coefficient enters the Sentman model; the partial w.r.t. the other properties is zero.
    if( propertyType != energy_accommodation_property )
    {
        return Eigen::Vector3d::Zero( );
    }

    speedRatio_ = airSpeed_ / std::sqrt( 2.0 * specificGasConstant_ * freeStreamTemperature_ );
    double sqrtPi = std::sqrt( mathematical_constants::PI );
    double cosineDelta;
    double dCp, dCt, panelArea;
    double erf, exp;
    Eigen::Vector3d coefficientPartialBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        if( allPanels_[ i ]->getPanelTypeId( ) != panelGroupId )
        {
            continue;
        }
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        if( cosineDelta == 0.0 )
        {
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        erf = std::erf( speedRatio_ * cosineDelta );
        exp = std::exp( -speedRatio_ * speedRatio_ * cosineDelta * cosineDelta );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // Cp = ... + 0.5 sqrt(B) ( sqrtPi cosD (1+erf) + (1/S) exp ), with B = 1/2 ( 1 + alpha_e ( 4 R Tp / V^2 - 1 ) ).
        // d sqrt(B)/d alpha_e = ( dB/d alpha_e ) / ( 2 sqrt(B) ), dB/d alpha_e = 1/2 ( 4 R Tp / V^2 - 1 ).
        double wallEnergyTerm = 4.0 * specificGasConstant_ * allPanels_[ i ]->getPanelTemperature( ) / ( airSpeed_ * airSpeed_ ) - 1.0;
        double bTerm = 0.5 * ( 1.0 + allPanels_[ i ]->getEnergyAccomodationCoefficient( ) * wallEnergyTerm );
        double bTermDerivative = 0.5 * wallEnergyTerm;
        dCp = 0.5 * bTermDerivative / ( 2.0 * std::sqrt( bTerm ) ) * ( sqrtPi * cosineDelta * ( 1.0 + erf ) + 1.0 / speedRatio_ * exp );
        // Ct is independent of the energy accommodation coefficient.
        dCt = 0.0;
        coefficientPartialBodyFrame +=
                ( -dCp * panelNormal - dCt * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    coefficientPartialBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        coefficientPartialBodyFrame = incomingDirection_ * ( coefficientPartialBodyFrame.dot( incomingDirection_ ) );
    }
    return coefficientPartialBodyFrame;
}

Eigen::Vector3d CookGasSurfaceInteractionModel::computeAerodynamicCoefficients( )
{
    updateMembers( );
    double cosineDelta, sineDelta;
    double Cd, Cl, Cp, Ct, panelArea;
    double sqrt;
    // Kinetic temperature of the incoming flow, Ti = V^2 / ( 3 R ), as in ADBSat toolbox/fmf_eq/coeff_cook.m
    incidentTemperature_ = airSpeed_ * airSpeed_ / ( 3.0 * specificGasConstant_ );
    Eigen::Vector3d currentForceCoefficientsBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;

    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        surfacePanelCosines_[ i ] = cosineDelta;
        if( cosineDelta == 0.0 )
        {
            illuminatedPanelFractions_[ i ] = 0.0;
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        sineDelta = std::sqrt( std::max( 0.0, 1.0 - cosineDelta * cosineDelta ) );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // Energy accommodation term alpha ( Tw / Ti - 1 ), as in ADBSat toolbox/fmf_eq/coeff_cook.m
        sqrt = 1.0 +
                allPanels_[ i ]->getEnergyAccomodationCoefficient( ) *
                        ( allPanels_[ i ]->getPanelTemperature( ) / incidentTemperature_ - 1.0 );
        if( !( sqrt > 0.0 ) )
        {
            throw std::runtime_error( "Error in Cook model, reflected molecule energy is not positive for panel type " +
                                      allPanels_[ i ]->getPanelTypeId( ) + ", energy accommodation coefficient " +
                                      std::to_string( allPanels_[ i ]->getEnergyAccomodationCoefficient( ) ) );
        }
        sqrt = std::sqrt( sqrt );
        // Cd
        Cd = 2.0 * cosineDelta * ( 1.0 + 2.0 / 3.0 * cosineDelta * sqrt );
        // Cl
        Cl = 4.0 / 3.0 * sineDelta * cosineDelta * sqrt;
        // convert cd, cd to cp, ct
        Cp = cosineDelta * Cd + sineDelta * Cl;
        Ct = sineDelta * Cd - cosineDelta * Cl;
        // add panel contribution to the force coefficient vector (pre-multiplied by the surface
        // of the panel, which will be removed later)
        currentForceCoefficientsBodyFrame +=
                ( -Cp * panelNormal - Ct * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    // divide by total reference area to obtain true aerodynamic coefficients
    currentForceCoefficientsBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        currentForceCoefficientsBodyFrame = incomingDirection_ * ( currentForceCoefficientsBodyFrame.dot( incomingDirection_ ) );
    }
    return currentForceCoefficientsBodyFrame;
}

Eigen::Vector3d CookGasSurfaceInteractionModel::computeAerodynamicCoefficientsPartial( const PanelMaterialPropertyType propertyType,
                                                                                       const std::string& panelGroupId )
{
    // Only the energy accommodation coefficient enters the Cook model; the partial w.r.t. the other properties is zero.
    if( propertyType != energy_accommodation_property )
    {
        return Eigen::Vector3d::Zero( );
    }

    incidentTemperature_ = airSpeed_ * airSpeed_ / ( 3.0 * specificGasConstant_ );
    double cosineDelta, sineDelta;
    double dCd, dCl, dCp, dCt, panelArea;
    Eigen::Vector3d coefficientPartialBodyFrame = Eigen::Vector3d::Zero( );
    Eigen::Vector3d panelNormal;
    for( int i = 0; i < totalNumberOfPanels_; i++ )
    {
        if( allPanels_[ i ]->getPanelTypeId( ) != panelGroupId )
        {
            continue;
        }
        panelNormal = allPanels_[ i ]->getBodyFixedSurfaceNormal( )( );
        cosineDelta = panelNormal.dot( -incomingDirection_ );
        cosineDelta = cosineDelta > 0.0 ? cosineDelta : 0.0;
        if( cosineDelta == 0.0 )
        {
            continue;
        }
        if( illuminatedPanelFractions_[ i ] == 0.0 )
        {
            continue;
        }
        sineDelta = std::sqrt( std::max( 0.0, 1.0 - cosineDelta * cosineDelta ) );
        panelArea = allPanels_[ i ]->getPanelArea( ) * illuminatedPanelFractions_[ i ];
        // sqrtTerm = sqrt( 1 + alpha_e ( Tp / Ti - 1 ) ); d sqrtTerm/d alpha_e = ( Tp / Ti - 1 ) / ( 2 sqrtTerm ).
        double wallTemperatureTerm = allPanels_[ i ]->getPanelTemperature( ) / incidentTemperature_ - 1.0;
        double sqrtTerm = std::sqrt( 1.0 + allPanels_[ i ]->getEnergyAccomodationCoefficient( ) * wallTemperatureTerm );
        double sqrtTermDerivative = wallTemperatureTerm / ( 2.0 * sqrtTerm );
        // Cd = 2 cosD ( 1 + 2/3 cosD sqrtTerm ), Cl = 4/3 sinD cosD sqrtTerm.
        dCd = 4.0 / 3.0 * cosineDelta * cosineDelta * sqrtTermDerivative;
        dCl = 4.0 / 3.0 * sineDelta * cosineDelta * sqrtTermDerivative;
        // Cp = cosD Cd + sinD Cl, Ct = sinD Cd - cosD Cl.
        dCp = cosineDelta * dCd + sineDelta * dCl;
        dCt = sineDelta * dCd - cosineDelta * dCl;
        coefficientPartialBodyFrame +=
                ( -dCp * panelNormal - dCt * ( incomingDirection_.cross( panelNormal ) ).cross( panelNormal ).normalized( ) ) * panelArea;
    }
    coefficientPartialBodyFrame /= referenceArea_;
    if( onlyDrag_ )
    {
        coefficientPartialBodyFrame = incomingDirection_ * ( coefficientPartialBodyFrame.dot( incomingDirection_ ) );
    }
    return coefficientPartialBodyFrame;
}

}  // namespace aerodynamics

}  // namespace tudat
