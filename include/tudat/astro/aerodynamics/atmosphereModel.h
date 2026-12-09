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

#ifndef TUDAT_ATMOSPHERE_MODEL_H
#define TUDAT_ATMOSPHERE_MODEL_H

#include <memory>

#include "tudat/math/basic/mathematicalConstants.h"
#include "tudat/astro/aerodynamics/windModel.h"

namespace tudat
{

namespace aerodynamics
{

//! Enum of all the possible independent variables on which the atmosphere can depend.
/*!
 * Enum of all the possible independent variables on which the atmosphere can depend.
 */
enum AtmosphereIndependentVariables {
    altitude_dependent_atmosphere = 0,
    longitude_dependent_atmosphere = 1,
    latitude_dependent_atmosphere = 2,
    time_dependent_atmosphere = 3
};

//! Enum of all the possible dependent variables that an atmosphere can describe.
/*!
 * Enum of all the possible dependent variables that an atmosphere can describe.
 */
enum AtmosphereDependentVariables {
    density_dependent_atmosphere = 0,
    pressure_dependent_atmosphere = 1,
    temperature_dependent_atmosphere = 2,
    gas_constant_dependent_atmosphere = 3,
    specific_heat_ratio_dependent_atmosphere = 4,
    molar_mass_dependent_atmosphere = 5
};

//! Enum of all the possible species that an atmosphere can describe.
/*!
 * Enum of all the possible species that an atmosphere can describe.
 */
enum AtmosphericCompositionSpecies { he_species, o_species, n2_species, o2_species, ar_species, h_species, n_species, anomalous_o_species };

//! Atmosphere model class.
/*!
 * Base class for all atmosphere models.
 * To keep the function generic for both reference atmospheres and standard
 * atmospheres, altitude, longitude, latitude, and time are inputs for all functions.
 */
class AtmosphereModel
{
public:
    AtmosphereModel( const bool useGeodeticLatitude = false, const bool useUtc = false, const bool useRadius = false ):
        useGeodeticLatitude_( useGeodeticLatitude ), useUtc_( useUtc ), useRadius_( useRadius ), requiresClimateModel_( false )
    {}

    //! Default destructor.
    /*!
     * Default destructor.
     */
    virtual ~AtmosphereModel( ) {}

    //! Get local density.
    /*!
     * Returns the local density parameter of the atmosphere in kg per meter^3.
     * \param altitude Altitude.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Atmospheric density.
     */
    virtual double getDensity( const double altitude, const double longitude, const double latitude, const double time ) = 0;

    //! Get local pressure.
    /*!
     * Returns the local pressure of the atmosphere parameter in Newton per meter^2.
     * \param altitude Altitude.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Atmospheric pressure.
     */
    virtual double getPressure( const double altitude, const double longitude, const double latitude, const double time ) = 0;

    //! Get local temperature.
    /*!
     * Returns the local temperature of the atmosphere parameter in Kelvin.
     * \param altitude Altitude.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Atmospheric temperature.
     */
    virtual double getTemperature( const double altitude, const double longitude, const double latitude, const double time ) = 0;

    //! Get local speed of sound.
    /*!
     * Returns the local speed of sound of the atmosphere in m/s.
     * \param altitude Altitude.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Atmospheric speed of sound.
     */
    virtual double getSpeedOfSound( const double altitude, const double longitude, const double latitude, const double time ) = 0;

    //! Get local specific gas constant.
    /*!
     * Returns the local specific gas constant R of the atmosphere in J/(kg K), if supported by the atmosphere model. The
     * density, pressure and temperature of the model follow the ideal gas law, p = rho R T, with this value, unless they are
     * independent input data (e.g. a table that also contains the specific gas constant or molar mass).
     * \param altitude Altitude, or radius for atmosphere models that use radial distance as input.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Specific gas constant.
     */
    virtual double getSpecificGasConstant( const double altitude, const double longitude, const double latitude, const double time );

    //! Get local ratio of specific heats.
    /*!
     * Returns the local ratio of the specific heats at constant pressure and constant volume of the atmosphere, if supported
     * by the atmosphere model. The speed of sound of the model is sqrt( gamma R T ), with this value gamma.
     * \param altitude Altitude, or radius for atmosphere models that use radial distance as input.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Ratio of specific heats.
     */
    virtual double getRatioOfSpecificHeats( const double altitude, const double longitude, const double latitude, const double time );

    //! Get local mean molar mass.
    /*!
     * Returns the local mean molar mass of the atmosphere in kg/mol, if supported by the atmosphere model. Unless the model
     * overrides it, it is computed from the specific gas constant, M = R_u / R, with R_u the molar gas constant.
     * \param altitude Altitude, or radius for atmosphere models that use radial distance as input.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Mean molar mass.
     */
    virtual double getMeanMolarMass( const double altitude, const double longitude, const double latitude, const double time );

    //! Get total number density.
    /*!
     * Returns the total number density of the atmosphere in m^-3, if supported by the atmosphere model.
     * \param altitude Altitude, or radius for atmosphere models that use radial distance as input.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Total number density.
     */
    virtual double getTotalNumberDensity( const double altitude, const double longitude, const double latitude, const double time )
    {
        static_cast< void >( altitude );
        static_cast< void >( longitude );
        static_cast< void >( latitude );
        static_cast< void >( time );
        throw std::runtime_error( "Error, atmosphere model does not provide total number density." );
    }

    //! Get number density.
    /*!
     * Returns the number density of a requested species in m^-3, if the selected atmosphere model supports it.
     * \param species species (has to be described in the AtmosphericCompositionSpecies enum).
     * \param altitude Altitude.
     * \param longitude Longitude.
     * \param latitude Latitude.
     * \param time Time.
     * \return Number density of requested species.
     */
    virtual double getNumberDensity( const AtmosphericCompositionSpecies species,
                                     const double altitude,
                                     const double longitude,
                                     const double latitude,
                                     const double time )
    {
        if( doesModelDefineSpeciesNumberDensity( species ) )
        {
            throw std::runtime_error( "Error, atmospehere model has number density for " + std::to_string( species ) +
                                      " defined, but no function to extract it" );
        }
        throw std::runtime_error( "Error, atmospehere model has no dependency on species " + std::to_string( species ) );
    }

    virtual bool doesModelDefineSpeciesNumberDensity( const AtmosphericCompositionSpecies species )
    {
        return false;
    }

    //! Function to retrieve the model describing the wind velocity vector of the atmosphere
    /*!
     * Function to retrieve the model describing the wind velocity vector of the atmosphere
     * \return Model describing the wind velocity vector of the atmosphere
     */
    std::shared_ptr< WindModel > getWindModel( )
    {
        return windModel_;
    }

    //! Function to set the model describing the wind velocity vector of the atmosphere
    /*!
     * Function to set the model describing the wind velocity vector of the atmosphere
     * \param windModel New model describing the wind velocity vector of the atmosphere
     */
    void setWindModel( const std::shared_ptr< WindModel > windModel )
    {
        windModel_ = windModel;
    }

    /*!
     * Setter for useGeodeticLatitude
     * \param useGeodeticLatitude Boolean indicating whether geodetic latitude is used for density computation instead of geocentric
     * latitude
     */
    void setUseGeodeticLatitude( const bool useGeodeticLatitude )
    {
        useGeodeticLatitude_ = useGeodeticLatitude;
    }

    /*!
     * Setter for useUtc
     * \param useUtc Boolean indicating whether UTC time is used for density computation instead of seconds since J2000
     */
    void setUseUtc( const bool useUtc )
    {
        useUtc_ = useUtc;
    }

    /*!
     * Setter for useRadius
     * \param useRadius Boolean indicating whether radius is used for density computation instead of altitude
     */
    void setUseRadius( const bool useRadius )
    {
        useRadius_ = useRadius;
    }

    bool getUseGeodeticLatitude( )
    {
        return useGeodeticLatitude_;
    }

    bool getUseUtc( )
    {
        return useUtc_;
    }

    void setRequiresClimateModel( )
    {
        requiresClimateModel_ = true;
    }

    bool getRequiresClimateModel( ) const
    {
        return requiresClimateModel_;
    }

    bool getUseRadius( )
    {
        return useRadius_;
    }

protected:
    //! Model describing the wind velocity vector of the atmosphere
    std::shared_ptr< WindModel > windModel_;

    bool useGeodeticLatitude_;

    bool useUtc_;

    bool useRadius_;

    bool requiresClimateModel_;

private:
};

class ScaledAtmosphereModel : public AtmosphereModel
{
public:
    ScaledAtmosphereModel( const std::shared_ptr< AtmosphereModel > baseAtmosphere,
                           const std::function< double( const double ) > densityScalingFunction,
                           const bool isScalingAbsolute = true ):
        AtmosphereModel( ), baseAtmosphere_( baseAtmosphere ), densityScalingFunction_( densityScalingFunction ),
        isScalingAbsolute_( isScalingAbsolute )
    {}

    double getDensity( const double altitude, const double longitude, const double latitude, const double time ) override
    {
        if( isScalingAbsolute_ )
        {
            return baseAtmosphere_->getDensity( altitude, longitude, latitude, time ) + densityScalingFunction_( time );
        }
        else
        {
            return baseAtmosphere_->getDensity( altitude, longitude, latitude, time ) * densityScalingFunction_( time );
        }
    }

    // Same temperature and composition as the base atmosphere, so the pressure scales with the density (p = rho R T)
    double getPressure( const double altitude, const double longitude, const double latitude, const double time ) override;

    double getTemperature( const double altitude, const double longitude, const double latitude, const double time ) override
    {
        return baseAtmosphere_->getTemperature( altitude, longitude, latitude, time );
    }

    double getSpeedOfSound( const double altitude, const double longitude, const double latitude, const double time ) override
    {
        return baseAtmosphere_->getSpeedOfSound( altitude, longitude, latitude, time );
    }

    double getSpecificGasConstant( const double altitude, const double longitude, const double latitude, const double time ) override;

    double getRatioOfSpecificHeats( const double altitude, const double longitude, const double latitude, const double time ) override;

    double getMeanMolarMass( const double altitude, const double longitude, const double latitude, const double time ) override;

    double getTotalNumberDensity( const double altitude, const double longitude, const double latitude, const double time ) override
    {
        if( isScalingAbsolute_ )
        {
            throw std::runtime_error( "Error, total number density is not available for an absolute-scaled atmosphere." );
        }
        return baseAtmosphere_->getTotalNumberDensity( altitude, longitude, latitude, time ) * densityScalingFunction_( time );
    }

private:
    std::shared_ptr< AtmosphereModel > baseAtmosphere_;

    std::function< double( const double ) > densityScalingFunction_;

    bool isScalingAbsolute_;
};

//! Typedef for shared-pointer to AtmosphereModel object.
typedef std::shared_ptr< AtmosphereModel > AtmosphereModelPointer;

}  // namespace aerodynamics

}  // namespace tudat

#endif  // TUDAT_ATMOSPHERE_MODEL_H
