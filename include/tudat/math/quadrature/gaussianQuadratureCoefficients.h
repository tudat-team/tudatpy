/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_GAUSSIAN_QUADRATURE_COEFFICIENTS_H
#define TUDAT_GAUSSIAN_QUADRATURE_COEFFICIENTS_H

#include <map>
#include <vector>

namespace tudat
{

namespace numerical_quadrature
{

//! Get the tabulated unique Gauss-Legendre nodes.
/*!
 *  The nodes are defined on [-1, 1]. Map key is the number of nodes n (2...64), map value the floor(n/2) positive nodes.
 *  Node 0 is implied for odd n. The values are stored as long double, and cast to the required floating-point
 *  type when used.
 *  \return Map with unique nodes per number of nodes.
 */
const std::map< unsigned int, std::vector< long double > >& getGaussianQuadratureUniqueNodes( );

//! Get the tabulated unique Gauss-Legendre weights.
/*!
 *  Map key is the number of nodes n (2...64), map value the ceil(n/2) unique weights. For odd n, the first entry is the
 *  weight of node 0, the remaining entries correspond to the nodes of getGaussianQuadratureUniqueNodes( ), in the
 *  same order.
 *  \return Map with unique weights per number of nodes.
 */
const std::map< unsigned int, std::vector< long double > >& getGaussianQuadratureUniqueWeights( );

}  // namespace numerical_quadrature

}  // namespace tudat

#endif  // TUDAT_GAUSSIAN_QUADRATURE_COEFFICIENTS_H
