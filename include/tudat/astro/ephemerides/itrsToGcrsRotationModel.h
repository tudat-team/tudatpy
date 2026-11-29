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

#ifndef TUDAT_GCRSTOITRSROTATIONMODEL_H
#define TUDAT_GCRSTOITRSROTATIONMODEL_H

#include "tudat/math/basic/linearAlgebra.h"
#include "tudat/math/interpolators/interpolator.h"
#include "tudat/astro/ephemerides/rotationalEphemeris.h"
#include "tudat/astro/earth_orientation/earthOrientationCalculator.h"
#include "tudat/interface/spice/spiceInterface.h"

namespace tudat
{

namespace ephemerides
{

//! Intermediate frames in the IERS Earth-orientation rotation chain.
enum class EarthOrientationIntermediateFrame { itrs, tirs, cirs, icrs };

//! Class for rotation from ITRS to GCRS, according to IERS 2010 models.
/*!
 *  Class for rotation from ITRS to GCRS, according to IERS 2010 models and rotation angle corrections. Angles may be provided by an
 * interpolator to prevent this cllass becoming a computational bottleneck.
 */
class GcrsToItrsRotationModel : public RotationalEphemeris
{
public:
    //    //! Constructor taking interpolator providing the earth orientation angles.
    //    /*!
    //     *  Constructor taking interpolator providing the earth orientation angles.
    //     *  \param anglesInterpolator Interpolator providing the earth orientation angles (dependent variable) as a function of time
    //     (independent
    //     *  variable) The return vector of the interpolator provides the values for X-nutation correction, Y-nutation correction,
    //     *  CIO-locator, earth orientation angle, x-component polar motion, y-component polar motion.
    //     */
    //    GcrsToItrsRotationModel( const std::shared_ptr< interpolators::OneDimensionalInterpolator< double, Eigen::Vector6d > >
    //                        anglesInterpolator,
    //                        const basic_astrodynamics::TimeScales inputTimeScale  = basic_astrodynamics::tdb_scale ):
    //        RotationalEphemeris( "GCRS", "ITRS" ), anglesCalculator_( nullptr ), inputTimeScale_( inputTimeScale )
    //    {
    //        using namespace interpolators;

    //        // Set function binding to interpolator.
    //        functionToGetRotationAngles = std::bind(
    //                    static_cast< Eigen::Vector6d(
    //                        interpolators::OneDimensionalInterpolator< double, Eigen::Vector6d >::* )( const double )>
    //                    ( &interpolators::OneDimensionalInterpolator< double, Eigen::Vector6d >::interpolate ), anglesInterpolator,
    //                    std::placeholders::_1 );
    //    }

    //! Constructor taking class calculating earth orientation angles directly
    /*!
     *  Constructor taking class calculating earth orientation angles directly
     *  \param anglesCalculator Class performing calculation to obtain earth orientation angle.
     *  \param timeScale Time scale in which input to this class (in getRotationToBaseFrame, getDerivativeOfRotationToBaseFrame) is
     * provided, needed for correct input to EarthOrientationAnglesCalculator::getRotationAnglesFromItrsToGcrs.
     *  \param derivativeAnglesCalculator Class calculating the angles before and after the current time, from which the
     *  precession-nutation, polar motion and UT1 rates in getDerivativeOfRotationToBaseFrameFromExtendedTime are computed (nullptr:
     *  anglesCalculator is used). Using a different precession-nutation theory here makes the derivative inconsistent with the rotation.
     */
    GcrsToItrsRotationModel( const std::shared_ptr< earth_orientation::EarthOrientationAnglesCalculator > anglesCalculator,
                             const basic_astrodynamics::TimeScales inputTimeScale = basic_astrodynamics::tdb_scale,
                             const std::string& baseFrame = "GCRS",
                             const std::shared_ptr< earth_orientation::EarthOrientationAnglesCalculator > derivativeAnglesCalculator = nullptr ):
        RotationalEphemeris( baseFrame, "ITRS" ), anglesCalculator_( anglesCalculator ),
        derivativeAnglesCalculator_( derivativeAnglesCalculator != nullptr ? derivativeAnglesCalculator : anglesCalculator ),
        inputTimeScale_( inputTimeScale ), frameBias_( Eigen::Matrix3d::Identity( ) )

    {
        if( baseFrame == "J2000" )
        {
            frameBias_ = sofa_interface::getFrameBias(
                    0.0, anglesCalculator->getPrecessionNutationCalculator( )->getPrecessionNutationTheory( ) );
        }
        else if( baseFrame == "ECLIPJ2000" )
        {
            frameBias_ = spice_interface::getRotationFromJ2000ToEclipJ2000( ) *
                    sofa_interface::getFrameBias( 0.0,
                                                  anglesCalculator->getPrecessionNutationCalculator( )->getPrecessionNutationTheory( ) );
        }
        else if( baseFrame != "J2000" && baseFrame != "ECLIPJ2000" && baseFrame != "GCRS" )
        {
            throw std::runtime_error( "Error in GCRS<->ITRS model, base frame not recognized" );
        }
    }

    //! Function to calculate the rotation quaternion from ITRS to base frame
    /*!
     *  Function to calculate the rotation quaternion from ITRS to base frame at specified time.
     *  \param ephemerisTime Time at which rotation is to be calculated.
     *  \return Rotation quaternion from ITRS to base frame at specified time.
     */
    Eigen::Quaterniond getRotationToBaseFrame( const double ephemerisTime )
    {
        return Eigen::Quaterniond( frameBias_ ) *
                earth_orientation::calculateRotationFromItrsToGcrs< double >(
                        anglesCalculator_->getRotationAnglesFromItrsToGcrs< double >( ephemerisTime, inputTimeScale_ ), ephemerisTime );
    }

    //! Function to calculate the rotation quaternion from ITRS to base frame
    /*!
     *  Function to calculate the rotation quaternion from ITRS to base frame at specified time, in extended (e.g. Time class)
     *  format.
     *  \param ephemerisTime Time at which rotation is to be calculated.
     *  \return Rotation quaternion from ITRS to base frame at specified time.
     */
    Eigen::Quaterniond getRotationToBaseFrameFromExtendedTime( const Time ephemerisTime )
    {
        return Eigen::Quaterniond( frameBias_ ) *
                earth_orientation::calculateRotationFromItrsToGcrs< Time >(
                        anglesCalculator_->getRotationAnglesFromItrsToGcrs< Time >( ephemerisTime, inputTimeScale_ ), ephemerisTime );
    }

    //! Function to calculate the rotation quaternion from base frame to ITRS
    /*!
     *  Function to calculate the rotation quaternion from base frame to ITRS at specified time.
     *  \param ephemerisTime Time at which rotation is to be calculated.
     *  \return Rotation quaternion from base frame to ITRS at specified time.
     */
    Eigen::Quaterniond getRotationToTargetFrame( const double ephemerisTime )
    {
        return getRotationToBaseFrame( ephemerisTime ).inverse( );
    }

    //! Function to calculate the rotation quaternion from base frame to ITRS
    /*!
     *  Function to calculate the rotation quaternion from base frame to ITRS at specified time, in extended (e.g. Time class)
     *  formats
     *  \param ephemerisTime Time at which rotation is to be calculated.
     *  \return Rotation quaternion from base frame to ITRS at specified time.
     */
    Eigen::Quaterniond getRotationToTargetFrameFromExtendedTime( const Time ephemerisTime )
    {
        return getRotationToBaseFrameFromExtendedTime( ephemerisTime ).inverse( );
    }

    //! Function to calculate the derivative of the rotation matrix from ITRS to base frame
    /*!
     *  Function to calculate the derivative of the rotation matrix from ITRS to base frame at specified time,
     *  \param ephemerisTime Time at which derivative of rotation is to be calculated.
     *  \return Derivative of rotation from ITRS to base frame at specified time.
     */
    Eigen::Matrix3d getDerivativeOfRotationToBaseFrame( const double ephemerisTime )
    {
        return getDerivativeOfRotationToBaseFrameFromExtendedTime( Time( ephemerisTime ) );
    }

    //! Function to calculate the derivative of the rotation matrix from ITRS to base frame
    /*!
     *  Function to calculate the derivative of the rotation matrix from ITRS to base frame at specified time, in extended
     *  (e.g. Time class) format. The rotation R = R_CG * R_TC * R_IT (CIRS->GCRS, TIRS->CIRS, ITRS->TIRS) is differentiated
     *  w.r.t. the input time scale, consistently with getRotationToBaseFrameFromExtendedTime. The derivative of R_TC is computed
     *  analytically, with the Earth rotation angle rate scaled by the rate of UT1 w.r.t. the input time scale (which includes
     *  length-of-day variations). The derivatives of the slowly varying R_CG (precession, nutation) and R_IT (polar motion) are
     *  computed by a central difference of the same angles that are used for the rotation itself.
     *  \param ephemerisTime Time at which derivative of rotation is to be calculated.
     *  \return Derivative of rotation from ITRS to base frame at specified time.
     */
    Eigen::Matrix3d getDerivativeOfRotationToBaseFrameFromExtendedTime( const Time ephemerisTime )
    {
        using namespace earth_orientation;

        // Compute angles and UT1 at, before and after current time
        std::pair< Eigen::Vector5d, Time > currentAngles =
                anglesCalculator_->getRotationAnglesFromItrsToGcrs< Time >( ephemerisTime, inputTimeScale_ );
        std::pair< Eigen::Vector5d, Time > previousAngles =
                derivativeAnglesCalculator_->getRotationAnglesFromItrsToGcrs< Time >( ephemerisTime - derivativeTimeStep_, inputTimeScale_ );
        std::pair< Eigen::Vector5d, Time > nextAngles =
                derivativeAnglesCalculator_->getRotationAnglesFromItrsToGcrs< Time >( ephemerisTime + derivativeTimeStep_, inputTimeScale_ );

        auto getRotationFromCirsToGcrs = []( const Eigen::Vector5d& angles ) {
            return calculateRotationFromCirsToGcrs( angles[ 0 ], angles[ 1 ], angles[ 2 ] ).toRotationMatrix( );
        };
        auto getRotationFromItrsToTirs = []( const Eigen::Vector5d& angles, const double tioLocatorTime ) {
            return calculateRotationFromItrsToTirs( angles[ 3 ], angles[ 4 ], getApproximateTioLocator( tioLocatorTime ) )
                    .toRotationMatrix( );
        };

        // Compute derivatives of the rotations due to precession-nutation and polar motion
        const double currentTime = static_cast< double >( ephemerisTime );
        Eigen::Matrix3d rotationFromCirsToGcrsDerivative =
                ( getRotationFromCirsToGcrs( nextAngles.first ) - getRotationFromCirsToGcrs( previousAngles.first ) ) /
                ( 2.0 * derivativeTimeStep_ );
        Eigen::Matrix3d rotationFromItrsToTirsDerivative =
                ( getRotationFromItrsToTirs( nextAngles.first, currentTime + derivativeTimeStep_ ) -
                  getRotationFromItrsToTirs( previousAngles.first, currentTime - derivativeTimeStep_ ) ) /
                ( 2.0 * derivativeTimeStep_ );

        // Compute derivative due to Earth rotation angle, scaled by rate of UT1 w.r.t. input time scale
        double ut1Rate = static_cast< double >( nextAngles.second - previousAngles.second ) / ( 2.0 * derivativeTimeStep_ );
        Eigen::Matrix3d earthRotationAngleDerivative = calculateRotationRateFromItrsToGcrs< Time >( currentAngles, currentTime ) * ut1Rate;

        Eigen::Matrix3d rotationFromTirsToCirs =
                calculateRotationFromTirsToCirs( sofa_interface::calculateEarthRotationAngleTemplated< Time >( currentAngles.second ) )
                        .toRotationMatrix( );
        return frameBias_ *
                ( rotationFromCirsToGcrsDerivative * rotationFromTirsToCirs *
                          getRotationFromItrsToTirs( currentAngles.first, currentTime ) +
                  earthRotationAngleDerivative +
                  getRotationFromCirsToGcrs( currentAngles.first ) * rotationFromTirsToCirs * rotationFromItrsToTirsDerivative );
    }

    //! Function to calculate the derivative of the rotation matrix from base frame to ITRS
    /*!
     *  Function to calculate the derivative of the rotation matrix from base frame to ITRS at specified time, in extended
     *  (e.g. Time class) format.
     *  \param ephemerisTime Time at which derivative of rotation is to be calculated.
     *  \return Derivative of rotation from base frame to ITRS at specified time.
     */
    Eigen::Matrix3d getDerivativeOfRotationToTargetFrameFromExtendedTime( const Time ephemerisTime )
    {
        return getDerivativeOfRotationToBaseFrameFromExtendedTime( ephemerisTime ).transpose( );
    }

    //! Function to calculate the derivative of the rotation matrix from base frame to ITRS
    /*!
     *  Function to calculate the derivative of the rotation matrix from base frame to ITRS at specified time,
     *  \param ephemerisTime Time at which derivative of rotation is to be calculated.
     *  \return Derivative of rotation from base frame to ITRS at specified time.
     */
    Eigen::Matrix3d getDerivativeOfRotationToTargetFrame( const double ephemerisTime )
    {
        return getDerivativeOfRotationToBaseFrame( ephemerisTime ).transpose( );
    }

    //! Function to calculate the rotation quaternion between intermediate Earth-orientation frames.
    /*!
     *  Function to calculate the rotation quaternion from an original intermediate frame to a target intermediate frame at a
     *  specified time. The ICRS enum value denotes the GCRS-side endpoint of the IERS 2010 ITRS->TIRS->CIRS->GCRS rotation
     *  sequence used by this model.
     *  \param originalFrame Frame from which the rotation is calculated.
     *  \param targetFrame Frame to which the rotation is calculated.
     *  \param ephemerisTime Time at which rotation is to be calculated.
     *  \return Rotation quaternion from originalFrame to targetFrame at specified time.
     */
    Eigen::Quaterniond getRotationBetweenIntermediateFrames( const EarthOrientationIntermediateFrame originalFrame,
                                                             const EarthOrientationIntermediateFrame targetFrame,
                                                             const double ephemerisTime )
    {
        std::pair< Eigen::Vector5d, double > rotationAnglesAndUt1 =
                anglesCalculator_->getRotationAnglesFromItrsToGcrs< double >( ephemerisTime, inputTimeScale_ );

        auto getFrameIndex = []( const EarthOrientationIntermediateFrame frame ) {
            switch( frame )
            {
                case EarthOrientationIntermediateFrame::itrs:
                    return 0;
                case EarthOrientationIntermediateFrame::tirs:
                    return 1;
                case EarthOrientationIntermediateFrame::cirs:
                    return 2;
                case EarthOrientationIntermediateFrame::icrs:
                    return 3;
                default:
                    throw std::runtime_error( "Error when getting Earth rotation between intermediate frames, frame not recognized" );
            }
        };

        auto getForwardRotationForChainLink = [ & ]( const int lowerFrameIndex ) {
            switch( lowerFrameIndex )
            {
                case 0:
                    return earth_orientation::calculateRotationFromItrsToTirs(
                            rotationAnglesAndUt1.first[ 3 ],
                            rotationAnglesAndUt1.first[ 4 ],
                            earth_orientation::getApproximateTioLocator( ephemerisTime ) );
                case 1:
                    return earth_orientation::calculateRotationFromTirsToCirs(
                            sofa_interface::calculateEarthRotationAngleTemplated< double >( rotationAnglesAndUt1.second ) );
                case 2:
                    return earth_orientation::calculateRotationFromCirsToGcrs(
                            rotationAnglesAndUt1.first[ 0 ], rotationAnglesAndUt1.first[ 1 ], rotationAnglesAndUt1.first[ 2 ] );
                default:
                    throw std::runtime_error( "Error when getting Earth rotation between intermediate frames, chain link not recognized" );
            }
        };

        int originalFrameIndex = getFrameIndex( originalFrame );
        int targetFrameIndex = getFrameIndex( targetFrame );
        Eigen::Quaterniond rotationBetweenFrames = Eigen::Quaterniond::Identity( );

        if( originalFrameIndex < targetFrameIndex )
        {
            for( int currentFrameIndex = originalFrameIndex; currentFrameIndex < targetFrameIndex; currentFrameIndex++ )
            {
                rotationBetweenFrames = getForwardRotationForChainLink( currentFrameIndex ) * rotationBetweenFrames;
            }
        }
        else
        {
            for( int currentFrameIndex = originalFrameIndex - 1; currentFrameIndex >= targetFrameIndex; currentFrameIndex-- )
            {
                rotationBetweenFrames = getForwardRotationForChainLink( currentFrameIndex ).inverse( ) * rotationBetweenFrames;
            }
        }

        return rotationBetweenFrames;
    }

    //! Function to retrieve object responsible for computing the various rotation angles (precession, nutation, polar motion, etc.)
    /*!
     * Function to retrieve object responsible for computing the various rotation angles (precession, nutation, polar motion, etc.)
     * \return object responsible for computing the various rotation angles (precession, nutation, polar motion, etc.)
     */
    std::shared_ptr< earth_orientation::EarthOrientationAnglesCalculator > getAnglesCalculator( )
    {
        return anglesCalculator_;
    }

    //! Function to retrieve time scale in which the input time for class functions are interpreted
    /*!
     * Function to retrieve time scale in which the input time for class functions are interpreted
     * \return Time scale in which the input time for class functions are interpreted
     */
    basic_astrodynamics::TimeScales getInputTimeScale( )
    {
        return inputTimeScale_;
    }

    //! Function to retrieve time step of the central difference used in getDerivativeOfRotationToBaseFrameFromExtendedTime
    /*!
     * Function to retrieve time step of the central difference used in getDerivativeOfRotationToBaseFrameFromExtendedTime
     * \return Time step (in seconds) of the central difference
     */
    double getDerivativeTimeStep( )
    {
        return derivativeTimeStep_;
    }

    //! Function to reset time step of the central difference used in getDerivativeOfRotationToBaseFrameFromExtendedTime
    /*!
     * Function to reset time step of the central difference used in getDerivativeOfRotationToBaseFrameFromExtendedTime
     * \param derivativeTimeStep Time step (in seconds) of the central difference
     */
    void setDerivativeTimeStep( const double derivativeTimeStep )
    {
        if( !( derivativeTimeStep > 0.0 ) )
        {
            throw std::runtime_error( "Error in GCRS<->ITRS model, derivative time step must be positive" );
        }
        derivativeTimeStep_ = derivativeTimeStep;
    }

private:
    //! Time step (in seconds) of the central difference for the precession-nutation, polar motion and UT1 rates.
    /*!
     * Time step (in seconds) of the central difference for the precession-nutation, polar motion and UT1 rates. The default of
     * 30 s is small compared to the shortest (semi-diurnal) periods in these rotations, and to the (daily) spacing of the EOP data.
     */
    double derivativeTimeStep_ = 30.0;

    //! Object responsible for computing the various rotation angles (precession, nutation, polar motion, etc.)
    /*!
     *  Object responsible for computing the various rotation angles (precession, nutation, polar motion, etc.), as per IERS 2010
     *  conventions.
     */
    std::shared_ptr< earth_orientation::EarthOrientationAnglesCalculator > anglesCalculator_;

    //! Object computing the angles before and after the current time for the rates in the rotation derivative (see constructor)
    std::shared_ptr< earth_orientation::EarthOrientationAnglesCalculator > derivativeAnglesCalculator_;

    //! Time scale in which the input time for class functions are interpreted
    basic_astrodynamics::TimeScales inputTimeScale_;

    //! Frame rotation from GCRS to base frame
    /*!
     * Frame rotation from GCRS to base frame. If base frame is J2000, this is the standard frame bias, as computed from Spice.
     */
    Eigen::Matrix3d frameBias_;
};

}  // namespace ephemerides

}  // namespace tudat

#endif  // TUDAT_GCRSTOITRSROTATIONMODEL_H
