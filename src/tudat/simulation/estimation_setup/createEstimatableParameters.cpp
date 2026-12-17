/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#include "tudat/simulation/estimation_setup/estimatableParameterSettings.h"

namespace tudat
{

namespace estimatable_parameters
{

//! Function to create settings to estimate the initial states of all propagated bodies, as defined by the propagator settings
std::shared_ptr< EstimatableParameterSettings > initialStatesFromPropagatorSettings( )
{
    return std::make_shared< PropagatedInitialStatesParameterSettings >( );
}

//! Function to retrieve the degree/order of the zonal spherical harmonic coefficients for a given range of degrees
std::vector< std::pair< int, int > > getZonalBlockIndices( const int minimumDegree,
                                                           const int maximumDegree,
                                                           const std::vector< std::pair< int, int > >& additionalIndices )
{
    std::vector< std::pair< int, int > > blockIndices = getSphericalHarmonicBlockIndices( minimumDegree, 0, maximumDegree, 0 );
    blockIndices.insert( blockIndices.end( ), additionalIndices.begin( ), additionalIndices.end( ) );
    return blockIndices;
}

}  // namespace estimatable_parameters

}  // namespace tudat
