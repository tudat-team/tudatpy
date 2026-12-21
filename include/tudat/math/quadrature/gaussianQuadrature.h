/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_GAUSSIAN_QUADRATURE_H
#define TUDAT_GAUSSIAN_QUADRATURE_H

#include <map>
#include <string>
#include <stdexcept>

#include <functional>
#include <memory>

#include <Eigen/Core>

#include "tudat/math/quadrature/numericalQuadrature.h"
#include "tudat/math/quadrature/gaussianQuadratureCoefficients.h"

namespace tudat
{

namespace numerical_quadrature
{

//! Container object for Gauss quadrature nodes and weights (templated by data variable type, e.g. float, double, long double)
template< typename IndependentVariableType >
struct GaussQuadratureNodesAndWeights {
    //! Typedef for vector of IndependentVariableType scalar type
    using IndependentVariableArray = Eigen::Array< IndependentVariableType, Eigen::Dynamic, 1 >;

    //! Constructor, sets the tabulated nodes and weights
    GaussQuadratureNodesAndWeights( )
    {
        for( const auto& [ numberOfNodes, nodes ] : getGaussianQuadratureUniqueNodes( ) )
        {
            uniqueNodes_[ numberOfNodes ] =
                    Eigen::Map< const Eigen::Array< long double, Eigen::Dynamic, 1 > >( nodes.data( ), nodes.size( ) )
                            .template cast< IndependentVariableType >( );
        }
        for( const auto& [ order, weights ] : getGaussianQuadratureUniqueWeights( ) )
        {
            uniqueWeights_[ order ] = Eigen::Map< const Eigen::Array< long double, Eigen::Dynamic, 1 > >( weights.data( ), weights.size( ) )
                                              .template cast< IndependentVariableType >( );
        }
    }

    //! Get the unique nodes for a specified order `n`.
    /*!
     * \param numberOfNodes The number of nodes or weight factors.
     * \return `uniqueNodes_[n]`.
     */
    IndependentVariableArray getUniqueNodes( const unsigned int numberOfNodes )
    {
        if( uniqueNodes_.count( numberOfNodes ) == 0 )
        {
            std::string errorMessage = "Error in Gaussian quadrature, nodes not available for n=" + std::to_string( numberOfNodes );
            throw std::runtime_error( errorMessage );
        }
        return uniqueNodes_.at( numberOfNodes );
    }

    //! Get the unique weight factors for a specified order.
    /*!
     * Get the unique weight factors for a specified order.
     * \param order The number of nodes or weight factors.
     * \return `uniqueWeights_ at entry order`.
     */
    IndependentVariableArray getUniqueWeights( const unsigned int order )
    {
        if( uniqueWeights_.count( order ) == 0 )
        {
            std::string errorMessage = "Error in Gaussian quadrature, weights not available for n=" + std::to_string( order );
            throw std::runtime_error( errorMessage );
        }
        return uniqueWeights_.at( order );
    }

    //! Get all the nodes at given order from uniqueNodes_
    /*!
     * Get all the nodes at given order from uniqueNodes_
     * \param order The number of nodes or weight factors.
     * \return All nodes for the given order.
     */
    IndependentVariableArray getNodes( const unsigned int order )
    {
        if( nodes_.count( order ) == 0 )
        {
            IndependentVariableArray newNodes( order );

            // Include node 0.0 if order is odd
            unsigned int i = 0;
            if( order % 2 == 1 )
            {
                newNodes.row( i++ ) = 0.0;
            }

            // Include ± nodes
            IndependentVariableArray uniqueNodes_ = getUniqueNodes( order );
            for( int j = 0; j < uniqueNodes_.size( ); j++ )
            {
                newNodes.row( i++ ) = -uniqueNodes_[ j ];
                newNodes.row( i++ ) = uniqueNodes_[ j ];
            }

            nodes_[ order ] = newNodes;
        }

        return nodes_.at( order );
    }

    //! Get all the weight factors (i.e. n weight factors for nth order) from uniqueWeights_
    IndependentVariableArray getWeights( const unsigned int n )
    {
        if( weights_.count( n ) == 0 )
        {
            IndependentVariableArray newWeights( n );
            IndependentVariableArray orderNWeights = getUniqueWeights( n );

            // Include non-repeated weight factor if n is odd
            unsigned int i = 0;
            int j = 0;
            if( n % 2 == 1 )
            {
                newWeights.row( i++ ) = orderNWeights[ j++ ];
            }

            // Include repeated weight factors
            for( ; j < orderNWeights.size( ); j++ )
            {
                newWeights.row( i++ ) = orderNWeights[ j ];
                newWeights.row( i++ ) = orderNWeights[ j ];
            }

            weights_[ n ] = newWeights;
        }

        return weights_.at( n );
    }

    //! Map containing the nodes (currently up to `n = 64`).
    //! The following relation holds: `size( uniqueNodes_[n] ) = floor( n / 2 )`
    //! For the actual nodes, the following must hold: `size( nodes[n] ) = n`
    //! The actual nodes are generated from `uniqueNodes_` by `getNodes()`
    std::map< unsigned int, IndependentVariableArray > uniqueNodes_;
    std::map< unsigned int, IndependentVariableArray > nodes_;

    //! Map containing the weight factors (currently up to `n = 64`).
    //! The following relation holds: `size( uniqueWeights_[n] ) = ceil( n / 2 )`
    //! For the actual weight factors, the following must hold: `size( uniqueWeights_[n] ) = n`
    //! The actual weight factors are generated from `uniqueWeights_` by `getWeights()`
    std::map< unsigned int, IndependentVariableArray > uniqueWeights_;
    std::map< unsigned int, IndependentVariableArray > weights_;
};

//! Function to create Gauss quadrature node/weight container
/*!
 *  Function to create Gauss quadrature node/weight container, templated by independent variable type
 *  \return Gauss quadrature node/weight container
 */
template< typename IndependentVariableType >
std::shared_ptr< GaussQuadratureNodesAndWeights< IndependentVariableType > > getGaussQuadratureNodesAndWeights( );

//! Function to create Gauss quadrature node/weight container with long double precision.
/*!
 *  Function to create Gauss quadrature node/weight container with long double precision.
 *  \return Gauss quadrature node/weight container
 */
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< long double > > getGaussQuadratureNodesAndWeights( );

//! Function to create Gauss quadrature node/weight container with double precision.
/*!
 *  Function to create Gauss quadrature node/weight container with double precision.
 *  \return Gauss quadrature node/weight container
 */
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< double > > getGaussQuadratureNodesAndWeights( );

//! Function to create Gauss quadrature node/weight container with float precision.
/*!
 *  Function to create Gauss quadrature node/weight container with float precision.
 *  \return Gauss quadrature node/weight container
 */
template<>
std::shared_ptr< GaussQuadratureNodesAndWeights< float > > getGaussQuadratureNodesAndWeights( );

//! Gaussian numerical quadrature wrapper class.
/*!
 * Numerical method that uses the Gaussian nodes and weight factors to compute definite integrals of a function.
 * The Gaussian nodes and weight factors are not calculated, but tabulated in the source code (see
 * gaussianQuadratureCoefficients.h). The number of nodes (or weight factors) has to be at least n = 2. Tabulated values
 * are available up to n = 64.
 */
template< typename IndependentVariableType, typename DependentVariableType >
class GaussianQuadrature : public NumericalQuadrature< IndependentVariableType, DependentVariableType >
{
public:
    using DependentVariableArray = Eigen::Array< DependentVariableType, Eigen::Dynamic, 1 >;
    using IndependentVariableArray = Eigen::Array< IndependentVariableType, Eigen::Dynamic, 1 >;

    //! Constructor.
    /*!
     * Constructor
     * \param integrand Function to be integrated numerically.
     * \param lowerLimit Lower limit for the integral.
     * \param upperLimit Upper limit for the integral.
     * \param numberOfNodes Number of nodes (i.e. nodes) at which the integrand will be evaluated.
     * Must be an integer value between 2 and 64.
     */
    GaussianQuadrature( const std::function< DependentVariableType( IndependentVariableType ) > integrand,
                        const IndependentVariableType lowerLimit,
                        const IndependentVariableType upperLimit,
                        const unsigned int numberOfNodes ):
        integrand_( integrand ), lowerLimit_( lowerLimit ), upperLimit_( upperLimit ), numberOfNodes_( numberOfNodes ),
        quadratureHasBeenPerformed_( false )
    {
        gaussQuadratureNodesAndWeights_ = getGaussQuadratureNodesAndWeights< IndependentVariableType >( );
    }

    //! Reset the current Gaussian quadrature.
    /*!
     * The nodes and weights are not read/computed again if they had already been used previously.
     * \param integrand Function to be integrated numerically.
     * \param lowerLimit Lower limit for the integral.
     * \param upperLimit Upper limit for the integral.
     * \param numberOfNodes Number of nodes (i.e. nodes) at which the integrand will be evaluated.
     * Must be an integer value between 2 and 64.
     */
    void reset( const std::function< DependentVariableType( IndependentVariableType ) > integrand,
                const IndependentVariableType lowerLimit,
                const IndependentVariableType upperLimit,
                const unsigned int numberOfNodes )
    {
        integrand_ = integrand;
        lowerLimit_ = lowerLimit;
        upperLimit_ = upperLimit;
        numberOfNodes_ = numberOfNodes;
        quadratureHasBeenPerformed_ = false;
    }

    //! Function to return computed value of the quadrature.
    /*!
     *  Function to return computed value of the quadrature, as computed by last call to performQuadrature.
     *  \return Function to return computed value of the quadrature, as computed by last call to performQuadrature.
     */
    DependentVariableType getQuadrature( )
    {
        if( !quadratureHasBeenPerformed_ )
        {
            if( integrand_ == nullptr )
            {
                throw std::runtime_error( "The integrand for the Gaussian quadrature has not been set." );
            }

            if( lowerLimit_ > upperLimit_ )
            {
                throw std::runtime_error( "The lower limit for the Gaussian quadrature is larger than the upper limit." );
            }

            if( numberOfNodes_ < 2 || numberOfNodes_ > 64 )
            {
                throw std::runtime_error( "The number of nodes for the Gaussian quadrature must be between 2 and 64." );
            }

            performQuadrature( );
            quadratureHasBeenPerformed_ = true;
        }

        return quadratureResult_;
    }

protected:
    //! Function that is called to perform the numerical quadrature
    /*!
     * Function that is called to perform the numerical quadrature. Sets the result in the quadratureResult local
     * variable.
     */
    void performQuadrature( )
    {
        // Determine the values of the auxiliary independent variable (nodes)
        const IndependentVariableArray nodes = gaussQuadratureNodesAndWeights_->getNodes( numberOfNodes_ );

        // Determine the values of the weight factors
        const IndependentVariableArray weights = gaussQuadratureNodesAndWeights_->getWeights( numberOfNodes_ );

        // Change of variable -> from range [-1, 1] to range [lowerLimit, upperLimit]
        const IndependentVariableArray independentVariables = 0.5 * ( ( upperLimit_ - lowerLimit_ ) * nodes + upperLimit_ + lowerLimit_ );

        // Determine the value of the dependent variable
        DependentVariableArray weighedIntegrands( numberOfNodes_ );
        for( unsigned int i = 0; i < numberOfNodes_; i++ )
        {
            weighedIntegrands( i ) = weights( i ) * integrand_( independentVariables( i ) );
        }

        quadratureResult_ = 0.5 * ( upperLimit_ - lowerLimit_ ) * weighedIntegrands.sum( );
    }

private:
    //! Function returning the integrand.
    std::function< DependentVariableType( IndependentVariableType ) > integrand_;

    //! Lower limit for the integral.
    IndependentVariableType lowerLimit_;

    //! Upper limit for the integral.
    IndependentVariableType upperLimit_;

    //! Number of nodes.
    unsigned int numberOfNodes_;

    //! Whether quadratureResult has been set for the current integrand, lowerLimit, upperLimit and numberOfNodes.
    bool quadratureHasBeenPerformed_;

    //! Computed value of the quadrature, as computed by last call to performQuadrature.
    DependentVariableType quadratureResult_;

    std::shared_ptr< GaussQuadratureNodesAndWeights< IndependentVariableType > > gaussQuadratureNodesAndWeights_;
};

}  // namespace numerical_quadrature

}  // namespace tudat

#endif  // TUDAT_GAUSSIAN_QUADRATURE_H
