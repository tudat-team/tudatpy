/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_MARSDENACCELERATIONPARAMETERS_H
#define TUDAT_MARSDENACCELERATIONPARAMETERS_H

#include "tudat/astro/orbit_determination/estimatable_parameters/estimatableParameter.h"
#include "tudat/astro/basic_astro/marsdenAcceleration.h"

namespace tudat
{

namespace estimatable_parameters
{

//! Interface class for the estimation of (a subset of) the Marsden acceleration coefficients A1, A2, A3
class MarsdenAccelerationCoefficients : public EstimatableParameter< Eigen::VectorXd >
{
public:
    //! Constructor
    /*!
     * \param marsdenAccelerations Marsden acceleration models (e.g. one per arc) of which the coefficients are estimated
     * \param associatedBody Body undergoing the Marsden acceleration
     * \param centralBody Body exerting the Marsden acceleration
     * \param useA1 Whether the radial coefficient A1 is estimated
     * \param useA2 Whether the transverse coefficient A2 is estimated
     * \param useA3 Whether the normal coefficient A3 is estimated
     */
    MarsdenAccelerationCoefficients( const std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > >& marsdenAccelerations,
                                     const std::string& associatedBody,
                                     const std::string& centralBody,
                                     const bool useA1,
                                     const bool useA2,
                                     const bool useA3 );

    //! Function to get the current values of the estimated coefficients (in order A1, A2, A3, skipping those not estimated)
    Eigen::VectorXd getParameterValue( ) override;

    //! Function to reset the values of the estimated coefficients (in order A1, A2, A3, skipping those not estimated)
    void setParameterValue( const Eigen::VectorXd parameterValue ) override;

    int getParameterSize( ) override
    {
        return coefficientIndices_.size( );
    }

    //! Indices (0: A1, 1: A2, 2: A3) of the estimated coefficients
    std::vector< int > getCoefficientIndices( ) const
    {
        return coefficientIndices_;
    }

private:
    std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > > marsdenAccelerations_;

    std::vector< int > coefficientIndices_;
};

//! Interface class for the estimation of the Marsden acceleration time offset
class MarsdenTimeOffsetParameter : public EstimatableParameter< double >
{
public:
    //! Constructor
    /*!
     * \param marsdenAccelerations Marsden acceleration models (e.g. one per arc) of which the time offset is estimated
     * \param associatedBody Body undergoing the Marsden acceleration
     * \param centralBody Body exerting the Marsden acceleration
     */
    MarsdenTimeOffsetParameter( const std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > >& marsdenAccelerations,
                                const std::string& associatedBody,
                                const std::string& centralBody );

    double getParameterValue( ) override
    {
        return marsdenAccelerations_.at( 0 )->getTimeOffset( );
    }

    void setParameterValue( double parameterValue ) override
    {
        for( unsigned int i = 0; i < marsdenAccelerations_.size( ); i++ )
        {
            marsdenAccelerations_.at( i )->resetTimeOffset( parameterValue );
        }
    }

    int getParameterSize( ) override
    {
        return 1;
    }

private:
    std::vector< std::shared_ptr< basic_astrodynamics::MarsdenAcceleration > > marsdenAccelerations_;
};

}  // namespace estimatable_parameters

}  // namespace tudat

#endif  // TUDAT_MARSDENACCELERATIONPARAMETERS_H
