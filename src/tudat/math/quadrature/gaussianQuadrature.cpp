#include "tudat/math/quadrature/gaussianQuadrature.h"

namespace tudat
{

namespace numerical_quadrature
{

//! Function to create Gauss quadrature node/weight container
template< typename IndependentVariableType >
std::shared_ptr< GaussQuadratureNodesAndWeights< IndependentVariableType > > getGaussQuadratureNodesAndWeights( )
{
    return std::make_shared< GaussQuadratureNodesAndWeights< IndependentVariableType > >( );
}

//! Function to create Gauss quadrature node/weight container with long double precision.
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< long double > > getGaussQuadratureNodesAndWeights( )
{
    // Created on first use (thread-safe), and shared by all subsequent Gaussian quadratures of this type
    static const auto nodesAndWeights = std::make_shared< GaussQuadratureNodesAndWeights< long double > >( );
    return nodesAndWeights;
}

//! Function to create Gauss quadrature node/weight container with double precision.
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< double > > getGaussQuadratureNodesAndWeights( )
{
    // Created on first use (thread-safe), and shared by all subsequent Gaussian quadratures of this type
    static const auto nodesAndWeights = std::make_shared< GaussQuadratureNodesAndWeights< double > >( );
    return nodesAndWeights;
}

//! Function to create Gauss quadrature node/weight container with float precision.
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< float > > getGaussQuadratureNodesAndWeights( )
{
    // Created on first use (thread-safe), and shared by all subsequent Gaussian quadratures of this type
    static const auto nodesAndWeights = std::make_shared< GaussQuadratureNodesAndWeights< float > >( );
    return nodesAndWeights;
}

}  // namespace numerical_quadrature

}  // namespace tudat
