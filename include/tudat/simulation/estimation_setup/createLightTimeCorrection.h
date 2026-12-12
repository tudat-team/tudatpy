/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_CREATELIGHTTIMECORRECTION_H
#define TUDAT_CREATELIGHTTIMECORRECTION_H

#include <Eigen/Core>

#include <memory>
#include <functional>

#include "tudat/astro/basic_astro/physicalConstants.h"
#include "tudat/astro/observation_models/linkTypeDefs.h"
#include "tudat/astro/observation_models/corrections/lightTimeCorrection.h"
#include "tudat/astro/observation_models/corrections/atmosphereCorrection.h"
#include "tudat/simulation/estimation_setup/createAtmosphericLightTimeCorrection.h"
#include "tudat/io/solarActivityData.h"

namespace tudat
{

namespace simulation_setup
{

class SystemOfBodies;

}  // namespace simulation_setup

namespace observation_models
{

//! Typedef for function calculating light-time correction in light-time calculation loop.
typedef std::function< double( const Eigen::Vector6d&, const Eigen::Vector6d&, const double, const double ) > LightTimeCorrectionFunction;

//! Base class for light-time correction settings.
/*!
 *  Base class for light-time correction settings. This class is not used for calculations of corrections,
 *  but is used for the purpose of defining the light time correction properties.
 *  The createLightTimeCorrections function produces the classes that calculate the actual corrections, based on settings
 *  in instances of derived LightTimeCorrectionSettings classes.
 */
class LightTimeCorrectionSettings
{
public:
    //! Constructor, takes light-time correction type.
    /*!
     *  \param correctionType Type of light-time correction that is to be created
     */
    LightTimeCorrectionSettings( const LightTimeCorrectionType correctionType ): correctionType_( correctionType ) {}

    //! Default destructor.
    virtual ~LightTimeCorrectionSettings( ) {}

    //! Function returning the type of light-time correction that is to be created
    /*!
     *  Function returning the type of light-time correction that is to be created
     *  \return Type of light-time correction that is to be created
     */
    LightTimeCorrectionType getCorrectionType( )
    {
        return correctionType_;
    }

protected:
    //! Type of light-time correction that is to be created
    LightTimeCorrectionType correctionType_;
};

//! Typedef for a list of list time correction settings per link end
typedef std::map< LinkEnds, std::vector< std::shared_ptr< LightTimeCorrectionSettings > > > LightTimeCorrectionSettingsMap;

//! Class to defining settings for first-order relativistic light time correction (Shapiro time delay)  due to a
//! set of point masses
class FirstOrderRelativisticLightTimeCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    //! Constructor
    /*!
     * Constructor
     * \param perturbingBodies List of bodies for which the point masses are used to compute the light-time correction.
     * \param useBending Boolean flag to determine if light bending should be included, default is true.
     * \param computeMassiveBodyAtClosestApproach Boolean denoting whether the perturbing body states are evaluated at their
     * closest approach to the signal path (instead of the link end or light-time midpoint)
     */
    FirstOrderRelativisticLightTimeCorrectionSettings( const std::vector< std::string >& perturbingBodies,
                                                       const bool useBending = false,
                                                       const bool computeMassiveBodyAtClosestApproach = false ):
        LightTimeCorrectionSettings( first_order_relativistic ), perturbingBodies_( perturbingBodies ), useBending_( useBending ),
        computeMassiveBodyAtClosestApproach_( computeMassiveBodyAtClosestApproach )
    {}

    //! Destructor
    ~FirstOrderRelativisticLightTimeCorrectionSettings( ) {}

    //! Function returning the list of bodies for which the point masses are used to compute the light-time correction.
    /*!
     *  Function returning the list of bodies for which the point masses are used to compute the light-time correction.
     *  \return List of bodies for which the point masses are used to compute the light-time correction.
     */
    std::vector< std::string > getPerturbingBodies( )
    {
        return perturbingBodies_;
    }

    //! Function returning the bending flag that determines if light bending should be included.
    /*!
     *  Function returning the bending flag that determines if light bending should be included.
     *  \return Boolean flag for light bending inclusion.
     */
    bool getBendingFlag( )
    {
        return useBending_;
    }

    //! Function returning whether the perturbing body states are evaluated at their closest approach to the signal path
    bool getComputeMassiveBodyAtClosestApproach( )
    {
        return computeMassiveBodyAtClosestApproach_;
    }

private:
    //! List of bodies for which the point masses are used to compute the light-time correction.
    std::vector< std::string > perturbingBodies_;

    //! Boolean flag to determine if light bending should be included.
    bool useBending_;

    //! Boolean denoting whether the perturbing body states are evaluated at their closest approach to the signal path
    bool computeMassiveBodyAtClosestApproach_;
};

// Class defining  settings for tabulated tropospheric corrections
class TabulatedTroposphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    TabulatedTroposphericCorrectionSettings(
            const AtmosphericCorrectionPerStationAndSpacecraftType& troposphericDryCorrectionAdjustment,
            const AtmosphericCorrectionPerStationAndSpacecraftType& troposphericWetCorrectionAdjustment,
            const std::string& bodyWithAtmosphere = "Earth",
            const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
            const AtmosphericCorrectionPerStationAndSpacecraftType& troposphericDryCorrection = extractDefaultTroposphericDryCorrection( ),
            const AtmosphericCorrectionPerStationAndSpacecraftType& troposphericWetCorrection =
                    extractDefaultTroposphericWetCorrection( ) ):
        LightTimeCorrectionSettings( tabulated_tropospheric ), troposphericDryCorrectionAdjustment_( troposphericDryCorrectionAdjustment ),
        troposphericWetCorrectionAdjustment_( troposphericWetCorrectionAdjustment ),
        troposphericDryCorrection_( troposphericDryCorrection ), troposphericWetCorrection_( troposphericWetCorrection ),
        bodyWithAtmosphere_( bodyWithAtmosphere ), troposphericMappingModelType_( troposphericMappingModel )
    {}

    AtmosphericCorrectionPerStationAndSpacecraftType getTroposphericDryCorrectionAdjustment( )
    {
        return troposphericDryCorrectionAdjustment_;
    }

    AtmosphericCorrectionPerStationAndSpacecraftType getTroposphericWetCorrectionAdjustment( )
    {
        return troposphericWetCorrectionAdjustment_;
    }

    AtmosphericCorrectionPerStationAndSpacecraftType getTroposphericDryCorrection( )
    {
        return troposphericDryCorrection_;
    }

    AtmosphericCorrectionPerStationAndSpacecraftType getTroposphericWetCorrection( )
    {
        return troposphericWetCorrection_;
    }

    TroposphericMappingModel getTroposphericMappingModelType( )
    {
        return troposphericMappingModelType_;
    }

    std::string getBodyWithAtmosphere( )
    {
        return bodyWithAtmosphere_;
    }

private:
    AtmosphericCorrectionPerStationAndSpacecraftType troposphericDryCorrectionAdjustment_;

    AtmosphericCorrectionPerStationAndSpacecraftType troposphericWetCorrectionAdjustment_;

    AtmosphericCorrectionPerStationAndSpacecraftType troposphericDryCorrection_;

    AtmosphericCorrectionPerStationAndSpacecraftType troposphericWetCorrection_;

    std::string bodyWithAtmosphere_;

    TroposphericMappingModel troposphericMappingModelType_;
};

//! Settings for tropospheric correction from measured zenith path delays per ground station, with a fallback (mapped tropospheric
//! correction) outside of the measurements
class MeasuredTroposphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    MeasuredTroposphericCorrectionSettings(
            const std::map< std::string, std::map< double, Eigen::Vector2d > >& zenithDelaysPerStation,
            const std::shared_ptr< LightTimeCorrectionSettings >& fallbackSettings,
            const double maximumInterpolationGap,
            const bool useMeasuredDryDelay = false,
            const std::string& bodyWithAtmosphere = "Earth",
            const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
            const std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings = interpolators::linearInterpolation( ) ):
        LightTimeCorrectionSettings( measured_tropospheric ), zenithDelaysPerStation_( zenithDelaysPerStation ),
        fallbackSettings_( fallbackSettings ), maximumInterpolationGap_( maximumInterpolationGap ),
        useMeasuredDryDelay_( useMeasuredDryDelay ), bodyWithAtmosphere_( bodyWithAtmosphere ),
        troposphericMappingModelType_( troposphericMappingModel ), interpolatorSettings_( interpolatorSettings )
    {}

    const std::map< std::string, std::map< double, Eigen::Vector2d > >& getZenithDelaysPerStation( ) const
    {
        return zenithDelaysPerStation_;
    }
    std::shared_ptr< LightTimeCorrectionSettings > getFallbackSettings( ) const
    {
        return fallbackSettings_;
    }
    double getMaximumInterpolationGap( ) const
    {
        return maximumInterpolationGap_;
    }
    bool getUseMeasuredDryDelay( ) const
    {
        return useMeasuredDryDelay_;
    }
    std::string getBodyWithAtmosphere( ) const
    {
        return bodyWithAtmosphere_;
    }
    TroposphericMappingModel getTroposphericMappingModelType( ) const
    {
        return troposphericMappingModelType_;
    }
    std::shared_ptr< interpolators::InterpolatorSettings > getInterpolatorSettings( ) const
    {
        return interpolatorSettings_;
    }

private:
    std::map< std::string, std::map< double, Eigen::Vector2d > > zenithDelaysPerStation_;
    std::shared_ptr< LightTimeCorrectionSettings > fallbackSettings_;
    double maximumInterpolationGap_;
    bool useMeasuredDryDelay_;
    std::string bodyWithAtmosphere_;
    TroposphericMappingModel troposphericMappingModelType_;
    std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings_;
};

//! Function to create settings for tropospheric correction from measured zenith path delays per ground station
inline std::shared_ptr< LightTimeCorrectionSettings > measuredTroposphericCorrectionSettings(
        const std::map< std::string, std::map< double, Eigen::Vector2d > >& zenithDelaysPerStation,
        const std::shared_ptr< LightTimeCorrectionSettings >& fallbackSettings,
        const double maximumInterpolationGap,
        const bool useMeasuredDryDelay = false,
        const std::string& bodyWithAtmosphere = "Earth",
        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
        const std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings = interpolators::linearInterpolation( ) )
{
    return std::make_shared< MeasuredTroposphericCorrectionSettings >( zenithDelaysPerStation,
                                                                       fallbackSettings,
                                                                       maximumInterpolationGap,
                                                                       useMeasuredDryDelay,
                                                                       bodyWithAtmosphere,
                                                                       troposphericMappingModel,
                                                                       interpolatorSettings );
}

class SaastamoinenTroposphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    SaastamoinenTroposphericCorrectionSettings( const std::string& bodyWithAtmosphere = "Earth",
                                                const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
                                                const WaterVaporPartialPressureModel waterVaporPartialPressureModel = tabulated ):
        LightTimeCorrectionSettings( saastamoinen_tropospheric ), bodyWithAtmosphere_( bodyWithAtmosphere ),
        troposphericMappingModelType_( troposphericMappingModel ), waterVaporPartialPressureModelType_( waterVaporPartialPressureModel )
    {}

    std::string getBodyWithAtmosphere( )
    {
        return bodyWithAtmosphere_;
    }

    TroposphericMappingModel getTroposphericMappingModelType( )
    {
        return troposphericMappingModelType_;
    }

    WaterVaporPartialPressureModel getWaterVaporPartialPressureModelType( )
    {
        return waterVaporPartialPressureModelType_;
    }

private:
    std::string bodyWithAtmosphere_;

    TroposphericMappingModel troposphericMappingModelType_;

    WaterVaporPartialPressureModel waterVaporPartialPressureModelType_;
};

class VMF3TroposphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    //! Constructor
    /*!
     * \param bodyWithAtmosphere Name of the body with an atmosphere (default = "Earth")
     * \param useGradientCorrection Whether gradient terms are present in the VMF3 data
     * \param troposphericMappingModel Placeholder mapping model type (ignored, handled externally)
     */
    VMF3TroposphericCorrectionSettings( const std::string& bodyWithAtmosphere = "Earth",
                                        const bool useGradientCorrection = true,
                                        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::vmf3,
                                        const LightTimeCorrectionType correctionType = vmf3_tropospheric,
                                        const double observationWavelengthNm = 532.0 ):
        LightTimeCorrectionSettings( correctionType ), bodyWithAtmosphere_( bodyWithAtmosphere ),
        useGradientCorrection_( useGradientCorrection ), troposphericMappingModelType_( troposphericMappingModel ),
        observationWavelengthNm_( observationWavelengthNm )
    {
        if( correctionType == vmf3o_tropospheric && observationWavelengthNm_ <= 0.0 )
        {
            throw std::runtime_error( "Error when creating VMF3o correction settings: wavelength must be positive." );
        }
    }

    //! Get the body with atmosphere
    std::string getBodyWithAtmosphere( ) const
    {
        return bodyWithAtmosphere_;
    }

    //! Check whether gradient correction is used
    bool getUseGradientCorrection( ) const
    {
        return useGradientCorrection_;
    }

    //! Get the (placeholder) mapping model type
    TroposphericMappingModel getTroposphericMappingModelType( ) const
    {
        return troposphericMappingModelType_;
    }

    double getObservationWavelengthNm( ) const
    {
        return observationWavelengthNm_;
    }

private:
    std::string bodyWithAtmosphere_;
    bool useGradientCorrection_;
    TroposphericMappingModel troposphericMappingModelType_;
    double observationWavelengthNm_;
};

// Class defining settings for tabulated ionospheric corrections
class TabulatedIonosphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    TabulatedIonosphericCorrectionSettings( const AtmosphericCorrectionPerStationAndSpacecraftType& referenceRangeCorrection,
                                            const double referenceFrequency = 2295e6,
                                            const std::string& bodyWithAtmosphere = "Earth" ):
        LightTimeCorrectionSettings( tabulated_ionospheric ), referenceRangeCorrection_( referenceRangeCorrection ),
        referenceFrequency_( referenceFrequency ), bodyWithAtmosphere_( bodyWithAtmosphere )
    {}

    AtmosphericCorrectionPerStationAndSpacecraftType getReferenceRangeCorrection( )
    {
        return referenceRangeCorrection_;
    }

    double getReferenceFrequency( )
    {
        return referenceFrequency_;
    }

    std::string getBodyWithAtmosphere( )
    {
        return bodyWithAtmosphere_;
    }

private:
    AtmosphericCorrectionPerStationAndSpacecraftType referenceRangeCorrection_;

    double referenceFrequency_;

    std::string bodyWithAtmosphere_;
};

// Class defining settings for Jakowski ionospheric corrections
class JakowskiIonosphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    JakowskiIonosphericCorrectionSettings( const double ionosphereHeight = 400.0e3,
                                           const double firstOrderDelayCoefficient = 40.3,
                                           const std::string solarActivityDataPath = paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt",
                                           const double geomagneticPoleLatitude = unit_conversions::convertDegreesToRadians( 80.9 ),
                                           const double geomagneticPoleLongitude = unit_conversions::convertDegreesToRadians( -72.6 ),
                                           const bool useUtcTimeForLocalTimeComputation = false,
                                           const std::string& bodyWithAtmosphere = "Earth" ):
        LightTimeCorrectionSettings( jakowski_vtec_ionospheric ), ionosphereHeight_( ionosphereHeight ),
        firstOrderDelayCoefficient_( firstOrderDelayCoefficient ),
        solarActivityData_( input_output::solar_activity::readSolarActivityData( solarActivityDataPath ) ),
        geomagneticPoleLatitude_( geomagneticPoleLatitude ), geomagneticPoleLongitude_( geomagneticPoleLongitude ),
        useUtcTimeForLocalTime_( useUtcTimeForLocalTimeComputation ), bodyWithAtmosphere_( bodyWithAtmosphere )
    {}

    double getIonosphereHeight( )
    {
        return ionosphereHeight_;
    }

    double getFirstOrderDelayCoefficient( )
    {
        return firstOrderDelayCoefficient_;
    }

    input_output::solar_activity::SolarActivityDataMap getSolarActivityData( )
    {
        return solarActivityData_;
    }

    double getGeomagneticPoleLatitude( )
    {
        return geomagneticPoleLatitude_;
    }

    double getGeomagneticPoleLongitude( )
    {
        return geomagneticPoleLongitude_;
    }

    bool getUseUtcTimeForLocalTime( )
    {
        return useUtcTimeForLocalTime_;
    }

    std::string getBodyWithAtmosphere( )
    {
        return bodyWithAtmosphere_;
    }

private:
    const double ionosphereHeight_;

    const double firstOrderDelayCoefficient_;

    input_output::solar_activity::SolarActivityDataMap solarActivityData_;

    const double geomagneticPoleLatitude_;

    const double geomagneticPoleLongitude_;

    const bool useUtcTimeForLocalTime_;

    const std::string bodyWithAtmosphere_;
};

//! Settings for global model ionospheric correction (e.g., IONEX)
class IonexIonosphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    //! Constructor
    IonexIonosphericCorrectionSettings( const std::string& bodyWithIonosphere,
                                        const double ionosphereHeight,
                                        const double firstOrderDelayCoefficient = 40.3 ):
        LightTimeCorrectionSettings( ionex_vtec_ionospheric ), bodyWithIonosphere_( bodyWithIonosphere ),
        ionosphereHeight_( ionosphereHeight ), firstOrderDelayCoefficient_( firstOrderDelayCoefficient )
    {
        if( ionosphereHeight <= 0.0 )
        {
            throw std::runtime_error( "IonexIonosphericCorrectionSettings: ionosphereHeight must be positive." );
        }
    }

    //! Body for which this ionospheric model applies
    std::string getBodyWithIonosphere( ) const
    {
        return bodyWithIonosphere_;
    }

    //! Height of ionospheric shell (from model)
    double getIonosphereHeight( ) const
    {
        return ionosphereHeight_;
    }

    //! First-order delay coefficient (default = 40.3)
    double getFirstOrderDelayCoefficient( ) const
    {
        return firstOrderDelayCoefficient_;
    }

private:
    const std::string bodyWithIonosphere_;
    const double ionosphereHeight_;
    const double firstOrderDelayCoefficient_;
};

//! Settings for NeQuick-2 path-integrated ionospheric correction
class NeQuick2IonosphericCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    NeQuick2IonosphericCorrectionSettings( const std::string& bodyWithIonosphere = "Earth",
                                           bool useIonexRescaling = true,
                                           double firstOrderDelayCoefficient = 40.3,
                                           int quadratureOrder = 50,
                                           const std::string& ccirDataPath = "",
                                           const std::string& solarActivityDataPath = "",
                                           double ionexRmsBiasTecu = 0.0 ):
        LightTimeCorrectionSettings( nequick2_ionospheric ), bodyWithIonosphere_( bodyWithIonosphere ),
        useIonexRescaling_( useIonexRescaling ), firstOrderDelayCoefficient_( firstOrderDelayCoefficient ),
        quadratureOrder_( quadratureOrder ), ccirDataPath_( ccirDataPath ), solarActivityDataPath_( solarActivityDataPath ),
        ionexRmsBiasTecu_( ionexRmsBiasTecu )
    {}

    std::string getBodyWithIonosphere( ) const
    {
        return bodyWithIonosphere_;
    }
    bool getUseIonexRescaling( ) const
    {
        return useIonexRescaling_;
    }
    double getFirstOrderDelayCoefficient( ) const
    {
        return firstOrderDelayCoefficient_;
    }
    int getQuadratureOrder( ) const
    {
        return quadratureOrder_;
    }
    std::string getCcirDataPath( ) const
    {
        return ccirDataPath_;
    }
    std::string getSolarActivityDataPath( ) const
    {
        return solarActivityDataPath_;
    }
    double getIonexRmsBiasTecu( ) const
    {
        return ionexRmsBiasTecu_;
    }

private:
    std::string bodyWithIonosphere_;
    bool useIonexRescaling_;
    double firstOrderDelayCoefficient_;
    int quadratureOrder_;
    std::string ccirDataPath_;
    std::string solarActivityDataPath_;
    double ionexRmsBiasTecu_;
};

// Class defining settings for tabulated ionospheric corrections
class InversePowerSeriesSolarCoronaCorrectionSettings : public LightTimeCorrectionSettings
{
public:
    InversePowerSeriesSolarCoronaCorrectionSettings( const std::vector< double >& coefficients = { 0.12e14, 0.41e12 },
                                                     const std::vector< double >& positiveExponents = { 6.0, 2.0 },
                                                     const double criticalPlasmaDensityDelayCoefficient = 40.3,
                                                     const std::string& sunBodyName = "Sun" ):
        LightTimeCorrectionSettings( inverse_power_series_solar_corona ), coefficients_( coefficients ),
        positiveExponents_( positiveExponents ), criticalPlasmaDensityDelayCoefficient_( criticalPlasmaDensityDelayCoefficient ),
        sunBodyName_( sunBodyName )
    {}

    std::vector< double > getCoefficients( )
    {
        return coefficients_;
    }

    std::vector< double > getPositiveExponents( )
    {
        return positiveExponents_;
    }

    double getCriticalPlasmaDensityDelayCoefficient( )
    {
        return criticalPlasmaDensityDelayCoefficient_;
    }

    std::string getSunBodyName( )
    {
        return sunBodyName_;
    }

private:
    const std::vector< double > coefficients_;

    const std::vector< double > positiveExponents_;

    const double criticalPlasmaDensityDelayCoefficient_;

    const std::string sunBodyName_;
};

inline std::shared_ptr< LightTimeCorrectionSettings > firstOrderRelativisticLightTimeCorrectionSettings(
        const std::vector< std::string >& perturbingBodies,
        const bool useBending = false,
        const bool computeMassiveBodyAtClosestApproach = false )
{
    return std::make_shared< FirstOrderRelativisticLightTimeCorrectionSettings >(
            perturbingBodies, useBending, computeMassiveBodyAtClosestApproach );
}

inline std::shared_ptr< LightTimeCorrectionSettings > tabulatedTroposphericCorrectionSettings(
        const std::vector< std::string >& troposphericCorrectionFileNames,
        const std::string& bodyWithAtmosphere = "Earth",
        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
        const std::string& seasonalCorrectionFileName = "" )
{
    std::vector< std::shared_ptr< input_output::CspRawFile > > troposphericCspFiles;
    for( const std::string& cspFile : troposphericCorrectionFileNames )
    {
        troposphericCspFiles.push_back( std::make_shared< input_output::CspRawFile >( cspFile ) );
    }

    AtmosphericCorrectionPerStationAndSpacecraftType dryCorrection;
    AtmosphericCorrectionPerStationAndSpacecraftType wetCorrection;
    if( seasonalCorrectionFileName.empty( ) )
    {
        dryCorrection = extractDefaultTroposphericDryCorrection( );
        wetCorrection = extractDefaultTroposphericWetCorrection( );
    }
    else
    {
        auto seasonalCspFile = std::make_shared< input_output::CspRawFile >( seasonalCorrectionFileName );
        dryCorrection = extractTroposphericDryCorrectionAdjustment( { seasonalCspFile } );
        wetCorrection = extractTroposphericWetCorrectionAdjustment( { seasonalCspFile } );
    }

    return std::make_shared< TabulatedTroposphericCorrectionSettings >( extractTroposphericDryCorrectionAdjustment( troposphericCspFiles ),
                                                                        extractTroposphericWetCorrectionAdjustment( troposphericCspFiles ),
                                                                        bodyWithAtmosphere,
                                                                        troposphericMappingModel,
                                                                        dryCorrection,
                                                                        wetCorrection );
}

inline std::shared_ptr< LightTimeCorrectionSettings > saastamoinenTroposphericCorrectionSettings(
        const std::string& bodyWithAtmosphere = "Earth",
        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::niell,
        const WaterVaporPartialPressureModel waterVaporPartialPressureModel = tabulated )
{
    return std::make_shared< SaastamoinenTroposphericCorrectionSettings >(
            bodyWithAtmosphere, troposphericMappingModel, waterVaporPartialPressureModel );
}

inline std::shared_ptr< LightTimeCorrectionSettings > tabulatedIonosphericCorrectionSettings(
        const std::vector< std::string >& ionosphericCorrectionFileNames,
        const std::map< int, std::string >& spacecraftNamePerSpacecraftId = std::map< int, std::string >( ),
        const std::map< int, std::string >& quasarNamePerQuasarId = std::map< int, std::string >( ),
        const double referenceFrequency = 2295e6,
        const std::string& bodyWithAtmosphere = "Earth" )
{
    std::vector< std::shared_ptr< input_output::CspRawFile > > ionosphericCspFiles;
    for( const std::string& cspFile : ionosphericCorrectionFileNames )
    {
        ionosphericCspFiles.push_back( std::make_shared< input_output::CspRawFile >( cspFile ) );
    }

    return std::make_shared< TabulatedIonosphericCorrectionSettings >(
            extractIonosphericCorrection( ionosphericCspFiles, spacecraftNamePerSpacecraftId, quasarNamePerQuasarId ),
            referenceFrequency,
            bodyWithAtmosphere );
}

inline std::shared_ptr< LightTimeCorrectionSettings > jakowskiIonosphericCorrectionSettings(
        const double ionosphereHeight = 400.0e3,
        const double firstOrderDelayCoefficient = 40.3,
        const std::string solarActivityDataPath = paths::getSpaceWeatherDataPath( ) + "/sw19571001.txt",
        const double geomagneticPoleLatitude = unit_conversions::convertDegreesToRadians( 80.9 ),
        const double geomagneticPoleLongitude = unit_conversions::convertDegreesToRadians( -72.6 ),
        const bool useUtcTimeForLocalTimeComputation = false,
        const std::string& bodyWithAtmosphere = "Earth" )
{
    return std::make_shared< JakowskiIonosphericCorrectionSettings >( ionosphereHeight,
                                                                      firstOrderDelayCoefficient,
                                                                      solarActivityDataPath,
                                                                      geomagneticPoleLatitude,
                                                                      geomagneticPoleLongitude,
                                                                      useUtcTimeForLocalTimeComputation,
                                                                      bodyWithAtmosphere );
}

inline std::shared_ptr< LightTimeCorrectionSettings > ionexIonosphericCorrectionSettings( const std::string& bodyWithIonosphere,
                                                                                          const double ionosphereHeight,
                                                                                          const double firstOrderDelayCoefficient = 40.3 )
{
    return std::make_shared< IonexIonosphericCorrectionSettings >( bodyWithIonosphere, ionosphereHeight, firstOrderDelayCoefficient );
}

inline std::shared_ptr< LightTimeCorrectionSettings > nequick2IonosphericCorrectionSettings(
        const std::string& bodyWithIonosphere = "Earth",
        bool useIonexRescaling = true,
        double firstOrderDelayCoefficient = 40.3,
        int quadratureOrder = 50,
        const std::string& ccirDataPath = "",
        const std::string& solarActivityDataPath = "",
        double ionexRmsBiasTecu = 0.0 )
{
    return std::make_shared< NeQuick2IonosphericCorrectionSettings >( bodyWithIonosphere,
                                                                      useIonexRescaling,
                                                                      firstOrderDelayCoefficient,
                                                                      quadratureOrder,
                                                                      ccirDataPath,
                                                                      solarActivityDataPath,
                                                                      ionexRmsBiasTecu );
}

inline std::shared_ptr< LightTimeCorrectionSettings > vmf3TroposphericCorrectionSettings(
        const std::string& bodyWithAtmosphere = "Earth",
        const bool useGradientCorrection = true,
        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::vmf3 )
{
    return std::make_shared< VMF3TroposphericCorrectionSettings >(
            bodyWithAtmosphere, useGradientCorrection, troposphericMappingModel, vmf3_tropospheric, 532.0 );
}

inline std::shared_ptr< LightTimeCorrectionSettings > vmf3oTroposphericCorrectionSettings(
        const std::string& bodyWithAtmosphere = "Earth",
        const bool useGradientCorrection = true,
        const TroposphericMappingModel troposphericMappingModel = TroposphericMappingModel::vmf3,
        const double observationWavelengthNm = 532.0 )
{
    return std::make_shared< VMF3TroposphericCorrectionSettings >(
            bodyWithAtmosphere, useGradientCorrection, troposphericMappingModel, vmf3o_tropospheric, observationWavelengthNm );
}

inline std::shared_ptr< LightTimeCorrectionSettings > inversePowerSeriesSolarCoronaCorrectionSettings(
        const std::vector< double >& coefficients = { 0.12e14, 0.41e12 },
        const std::vector< double >& positiveExponents = { 6.0, 2.0 },
        const double criticalPlasmaDensityDelayCoefficient = 40.3,
        const std::string& sunBodyName = "Sun" )
{
    return std::make_shared< InversePowerSeriesSolarCoronaCorrectionSettings >(
            coefficients, positiveExponents, criticalPlasmaDensityDelayCoefficient, sunBodyName );
}

//! Published inverse power series models of the solar-corona electron density
enum SolarCoronaModel {
    morley_budnik_2007_solar_corona,
    de102_esoc_solar_corona,
    muhleman_1977_solar_corona,
    aksim_pavlov_2022_solar_corona
};

//! Coefficients [m^-3] and positive exponents (of the distance in solar radii) of a published solar-corona electron density
//! model, as input for inversePowerSeriesSolarCoronaCorrectionSettings
inline std::pair< std::vector< double >, std::vector< double > > getSolarCoronaModelCoefficients( const SolarCoronaModel model )
{
    switch( model )
    {
        // Rosetta 2006 solar conjunction (8.9 cm^-3 at 1 AU)
        case morley_budnik_2007_solar_corona:
            return { { 0.12e14, 0.41e12 }, { 6.0, 2.0 } };
        // 10.8 cm^-3 at 1 AU
        case de102_esoc_solar_corona:
            return { { 1.3e14, 0.5e12 }, { 6.0, 2.0 } };
        // Mariner 7
        case muhleman_1977_solar_corona:
            return { { 1.3e14, 0.66e12 }, { 6.0, 2.08 } };
        // C N_0 (1 AU / R_sun)^2 with N_0 = 5.97 cm^-3 and C = 1.31 (7.8 cm^-3 at 1 AU)
        case aksim_pavlov_2022_solar_corona:
            return { { 1.31 * 5.97e6 * std::pow( physical_constants::ASTRONOMICAL_UNIT / 696.0e6, 2.0 ) }, { 2.0 } };
        default:
            throw std::runtime_error( "Error, solar corona model " + std::to_string( model ) + " not recognized." );
    }
}

//! Function to create object that computes a single (type of) correction to the light-time
/*!
 * Function to create object that computes a single (type of) correction to the light-time. Returns nullptr if the
 * selected corrections aren't applicable to the specified pair of transmitter and receiver.
 * \param correctionSettings User-defined settings for the light-time correction that is to be created
 * \param bodies List of body objects that constitutes the environment
 * \param transmitter Id of transmitting body/reference point (first/second)
 * \param receiver Id of receiving body/reference point (first/second)
 * \return Object for computing required light-time correction
 */
std::shared_ptr< LightTimeCorrection > createLightTimeCorrections( const std::shared_ptr< LightTimeCorrectionSettings > correctionSettings,
                                                                   const simulation_setup::SystemOfBodies& bodies,
                                                                   const LinkEnds& linkEnds,
                                                                   const LinkEndType& transmittingLinkEndType,
                                                                   const LinkEndType& receivingLinkEndType,
                                                                   const ObservableType observableType = undefined_observation_model );

/*!
 * Function to create the object the zenith troposheric correction to the desired elevation.
 *
 * @param troposphericMappingModelType Type of the tropospheric mapping model.
 * @param bodies List of body objects that constitutes the environment
 * @param transmitter Id of transmitting body/reference point (first/second)
 * @param receiver Id of receiving body/reference point (first/second)
 * @param isUplinkCorrection Boolean indicating whether the desired correction is for uplink (ground station as transmitter,
 *      spacecraft as receiver) or for downlik (spacecraft as transmitter, ground station as receiver)
 * @return Object for mapping the zenith tropospheric correction.
 */
std::shared_ptr< TroposhericElevationMapping > createTroposphericElevationMapping(
        const TroposphericMappingModel troposphericMappingModelType,
        const simulation_setup::SystemOfBodies& bodies,
        const LinkEndId& transmitter,
        const LinkEndId& receiver,
        const bool isUplinkCorrection,
        const LightTimeCorrectionType vmfCorrectionType = vmf3_tropospheric );

void setVmfTroposphereCorrections(
        const std::vector< std::string >& dataFiles,
        const bool fileHasMeteo,
        const bool fileHasGradient,
        const simulation_setup::SystemOfBodies& bodies,
        const bool setTropospherData = true,
        const bool setMeteoData = true,
        const std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings = interpolators::cubicSplineInterpolation( ),
        const bool retrieveMappingInternally = false );

void setIonosphereModelFromIonex( const std::vector< std::string >& dataFiles,
                                  const simulation_setup::SystemOfBodies& bodies,
                                  std::shared_ptr< interpolators::InterpolatorSettings > interpolatorSettings = nullptr,
                                  const std::vector< std::pair< std::string, std::string > >& stationSubset = {},
                                  double subsetPaddingDeg = 30.0,
                                  const bool useRotatedMapInterpolation = false );

/*!
 * Creates a function that returns the frequency at a given link, as a function of the frequency band used in each link
 * and of the time at which the signal was transmitted at the transmitter (of the first link).
 *
 * @param bodies List of body objects that constitutes the environment
 * @param linkEnds
 * @param transmittingLinkEndType Type of the transmitting link end (for this link).
 * @param receivingLinkEndType Type of the receiving link end (for this link).
 * @return Function that returns the frequency at the selected link.
 */
std::function< double( std::vector< basic_astrodynamics::FrequencyBands > frequencyBands, double transmissionTime ) >
createLinkFrequencyFunction( const simulation_setup::SystemOfBodies& bodies,
                             const LinkEnds& linkEnds,
                             const LinkEndType& transmittingLinkEndType,
                             const LinkEndType& receivingLinkEndType );

}  // namespace observation_models

}  // namespace tudat

#endif  // TUDAT_CREATELIGHTTIMECORRECTION_H
