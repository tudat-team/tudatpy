/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    References
 *      Schaer, S., Gurtner, W., Feltens, J. (1998). IONEX: The IONosphere Map EXchange Format Version 1. Proceedings of the
 *      IGS AC Workshop, Darmstadt, Germany, February 9-11, 1998.
 */

#include <algorithm>
#include <cmath>

#include "tudat/astro/basic_astro/ionosphereModel.h"

namespace tudat
{
namespace environment
{

TabulatedIonosphereModel::TabulatedIonosphereModel(
        const std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > >& interpolator,
        const double referenceIonosphereHeight,
        const double baseRadius,
        const std::vector< double >& mapTimes,
        const bool useRotatedMapInterpolation ):
    tecInterpolator_( interpolator ), referenceIonosphereHeight_( referenceIonosphereHeight ), baseRadius_( baseRadius ),
    mapTimes_( mapTimes ), useRotatedMapInterpolation_( useRotatedMapInterpolation )
{
    if( useRotatedMapInterpolation_ && mapTimes_.size( ) < 2 )
    {
        throw std::runtime_error(
                "Error when creating tabulated ionosphere model, rotated-map interpolation requires at least two map "
                "epochs." );
    }
}

double TabulatedIonosphereModel::getVerticalTotalElectronContent( const double latitude, const double longitude, const double time )
{
    lastQuery_ = { time, latitude, longitude };
    try
    {
        if( !useRotatedMapInterpolation_ )
        {
            return tecInterpolator_->interpolate( lastQuery_ );
        }

        // Maps bracketing the requested time (first or last pair outside the map times)
        std::size_t lowerIndex =
                static_cast< std::size_t >( std::upper_bound( mapTimes_.begin( ), mapTimes_.end( ), time ) - mapTimes_.begin( ) );
        lowerIndex = std::min( std::max( lowerIndex, std::size_t( 1 ) ), mapTimes_.size( ) - 1 ) - 1;
        const double lowerTime = mapTimes_.at( lowerIndex );
        const double upperTime = mapTimes_.at( lowerIndex + 1 );
        const double upperWeight = std::min( std::max( ( time - lowerTime ) / ( upperTime - lowerTime ), 0.0 ), 1.0 );

        // Each map is rotated by the rotation of the Earth w.r.t. the Sun since its epoch (Schaer et al., 1998, Eq. 3),
        // since the ionosphere is approximately fixed w.r.t. the Sun
        const double rotationRateDegreesPerSecond = 360.0 / 86400.0;
        const double lowerMapLongitude = std::remainder( longitude + rotationRateDegreesPerSecond * ( time - lowerTime ), 360.0 );
        const double upperMapLongitude = std::remainder( longitude + rotationRateDegreesPerSecond * ( time - upperTime ), 360.0 );

        return ( 1.0 - upperWeight ) * tecInterpolator_->interpolate( { lowerTime, latitude, lowerMapLongitude } ) +
                upperWeight * tecInterpolator_->interpolate( { upperTime, latitude, upperMapLongitude } );
    }
    catch( std::runtime_error& caughtException )
    {
        throw std::runtime_error( "Error in TEC interpolator.\nOriginal error: " + std::string( caughtException.what( ) ) );
    }
}

}  // namespace environment
}  // namespace tudat
