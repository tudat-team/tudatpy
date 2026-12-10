/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_MCD_ATMOSPHERE_MODEL_H
#define TUDAT_MCD_ATMOSPHERE_MODEL_H

#include <iostream>
#include <vector>
#include <map>
#include "tudat/astro/aerodynamics/atmosphereModel.h"
#include "tudat/astro/basic_astro/timeConversions.h"
#include "tudat/astro/basic_astro/dateTime.h"
#include "tudat/interface/mcd/marsClimateDatabaseClimateModel.h"

namespace tudat
{
namespace aerodynamics
{

//! Vertical coordinate with which positions are passed to the Mars Climate Database (MCD argument zkey)
enum McdVerticalCoordinate { mcd_radius_from_centre = 1, mcd_height_above_areoid = 2, mcd_height_above_surface = 3 };

//! MCD Atmosphere Model class
/*!
 * Class for Mars Climate Database atmosphere model.
 *
 * THREAD SAFETY:
 * --------------
 * This class is NOT thread-safe due to cached internal state.
 * Each thread should use its own instance.
 */
class McdAtmosphereModel : public AtmosphereModel
{
public:
    McdAtmosphereModel( const std::shared_ptr< mcd_interface::MarsClimateDatabaseClimateModel > marsClimateDatabaseClimateModel,
                        const McdVerticalCoordinate verticalCoordinate = mcd_radius_from_centre ):
        AtmosphereModel( false, false, verticalCoordinate == mcd_radius_from_centre ),
        marsClimateDatabaseClimateModel_( marsClimateDatabaseClimateModel ), verticalCoordinate_( verticalCoordinate ),
        validateVerticalCoordinateKey_( true )
    {
        requiredExtVar_ = { mcd_interface::ExtVar::ratio_of_specific_heats, mcd_interface::ExtVar::reduced_molecular_gas_constant };

        requiresClimateModel_ = true;

        marsClimateDatabaseClimateModel_->addExtraVariableKeys( requiredExtVar_ );
        marsClimateDatabaseClimateModel_->setZkey( static_cast< int >( verticalCoordinate_ ) );
    }

    //! Destructor
    virtual ~McdAtmosphereModel( ) {}

    double getDensity( double, double, double, double ) override;

    double getPressure( double, double, double, double ) override;

    double getTemperature( double, double, double, double ) override;

    double getSpeedOfSound( double, double, double, double ) override;

    //! Specific gas constant from MCD extvar(61). If MCD does not provide it (value not positive, which only happens if the
    //! extra variable is not requested), 192.0 J/(kg K) is returned (Mars mean molar mass of about 43.3 g/mol).
    double getSpecificGasConstant( double, double, double, double ) override;

    //! Ratio of specific heats from MCD extvar(60). If MCD does not provide it (value not positive, which only happens if the
    //! extra variable is not requested), 1.3 is returned (CO2 at Martian atmospheric temperatures).
    double getRatioOfSpecificHeats( double, double, double, double ) override;

    double getZonalWind( double, double, double, double ) const;

    double getMeridionalWind( double, double, double, double ) const;

    void setValidateVerticalCoordinateKey( const bool validateVerticalCoordinateKey )
    {
        validateVerticalCoordinateKey_ = validateVerticalCoordinateKey;
    }

    bool getValidateVerticalCoordinateKey( ) const
    {
        return validateVerticalCoordinateKey_;
    }

    McdVerticalCoordinate getVerticalCoordinate( ) const
    {
        return verticalCoordinate_;
    }

protected:
    void validateMcdVerticalCoordinateKey( ) const;

    std::shared_ptr< mcd_interface::MarsClimateDatabaseClimateModel > marsClimateDatabaseClimateModel_;

    std::vector< mcd_interface::ExtVar > requiredExtVar_;

    McdVerticalCoordinate verticalCoordinate_;

    bool validateVerticalCoordinateKey_;
};

}  // namespace aerodynamics
}  // namespace tudat

#endif  // TUDAT_MCD_ATMOSPHERE_MODEL_H
