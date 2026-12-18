/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_ELLIPSOIDALHARMONICCOEFFICIENTBLOCK_H
#define TUDAT_ELLIPSOIDALHARMONICCOEFFICIENTBLOCK_H

#include <string>
#include <utility>
#include <vector>

#include "tudat/astro/gravitation/ellipsoidalHarmonicsGravityField.h"
#include "tudat/astro/orbit_determination/estimatable_parameters/estimatableParameter.h"

namespace tudat
{

namespace estimatable_parameters
{

//! Interface class for the estimation of a block of cosine or sine ellipsoidal harmonic gravity field coefficients.
/*!
 * Each entry is a coefficient divided by the degree zero coefficient, as returned by
 * EllipsoidalHarmonicsGravityField::getScaledCoefficient. Like spherical harmonic coefficients, these do not
 * change with the gravitational parameter.
 */
class EllipsoidalHarmonicCoefficientBlock : public EstimatableParameter< Eigen::VectorXd >
{
public:
    //! Constructor
    /*!
     * \param gravityField Ellipsoidal harmonics gravity field holding the coefficients.
     * \param blockIndices Degree and order of each estimated coefficient, as in the coefficient file.
     * \param parameterType Either ellipsoidal_harmonics_cosine_coefficient_block or
     *      ellipsoidal_harmonics_sine_coefficient_block.
     * \param associatedBody Name of the body the gravity field belongs to.
     */
    EllipsoidalHarmonicCoefficientBlock( const std::shared_ptr< gravitation::EllipsoidalHarmonicsGravityField > gravityField,
                                         const std::vector< std::pair< int, int > >& blockIndices,
                                         const EstimatebleParametersEnum parameterType,
                                         const std::string& associatedBody ):
        EstimatableParameter< Eigen::VectorXd >( parameterType, associatedBody ), gravityField_( gravityField )
    {
        // Same layout as readEllipsoidalHarmonicCoefficients: within a degree, the cosine term of order m is
        // term degree-m+1 and the sine term is term degree+m+1.
        const bool isCosine = ( parameterType == ellipsoidal_harmonics_cosine_coefficient_block );
        for( const std::pair< int, int >& index : blockIndices )
        {
            termIndices_.push_back(
                    std::make_pair( index.first, isCosine ? index.first - index.second + 1 : index.first + index.second + 1 ) );
        }
    }

    //! Function to retrieve the current values of the estimated coefficients, in the order of the block indices.
    Eigen::VectorXd getParameterValue( )
    {
        Eigen::VectorXd parameterValue( termIndices_.size( ) );
        for( unsigned int i = 0; i < termIndices_.size( ); i++ )
        {
            parameterValue( i ) = gravityField_->getScaledCoefficient( termIndices_.at( i ).first, termIndices_.at( i ).second );
        }
        return parameterValue;
    }

    //! Function to reset the estimated coefficients, in the order of the block indices.
    void setParameterValue( const Eigen::VectorXd parameterValue )
    {
        for( unsigned int i = 0; i < termIndices_.size( ); i++ )
        {
            gravityField_->setScaledCoefficient( termIndices_.at( i ).first, termIndices_.at( i ).second, parameterValue( i ) );
        }
    }

    //! Function to retrieve the number of estimated coefficients.
    int getParameterSize( )
    {
        return termIndices_.size( );
    }

    //! Function to retrieve the degree and the position within that degree, from 1 to 2*degree+1, of each coefficient.
    std::vector< std::pair< int, int > > getTermIndices( )
    {
        return termIndices_;
    }

private:
    //! Ellipsoidal harmonics gravity field holding the coefficients.
    std::shared_ptr< gravitation::EllipsoidalHarmonicsGravityField > gravityField_;

    //! Degree and position within that degree of each estimated coefficient.
    std::vector< std::pair< int, int > > termIndices_;
};

}  // namespace estimatable_parameters

}  // namespace tudat

#endif  // TUDAT_ELLIPSOIDALHARMONICCOEFFICIENTBLOCK_H
