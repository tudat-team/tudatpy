#ifndef TUDAT_TABULATED_IONOSPHERE_MODEL_H
#define TUDAT_TABULATED_IONOSPHERE_MODEL_H

#include <memory>
#include <vector>
#include <utility>
#include <stdexcept>
#include <Eigen/Core>

#include "tudat/math/interpolators/multiDimensionalInterpolator.h"
#include "tudat/math/interpolators/createInterpolator.h"

namespace tudat
{

namespace environment
{

//! Base class for ionospheric model.
class IonosphereModel
{
public:
    virtual ~IonosphereModel( ) {}

    //! Get vertical total electron content in TECU (1e16 e-/m^2)
    virtual double getVerticalTotalElectronContent( const double latitude, const double longitude, const double time ) = 0;

    virtual double getReferenceIonosphereHeight( ) const = 0;
};

//! Class defining a VTEC model using tabulated IONEX data.
class TabulatedIonosphereModel : public IonosphereModel
{
public:
    //! Constructor from grid + interpolator settings
    TabulatedIonosphereModel( const std::vector< double >& times,
                              const std::vector< double >& latitudes,
                              const std::vector< double >& longitudes,
                              const boost::multi_array< double, 3 >& tecGrid,
                              const std::shared_ptr< interpolators::InterpolatorSettings >& interpolatorSettings )
    {
        std::vector< interpolators::BoundaryInterpolationType > boundaryHandling = interpolatorSettings->getBoundaryHandling( );

        if( boundaryHandling.empty( ) )
        {
            boundaryHandling = std::vector< interpolators::BoundaryInterpolationType >( 3, interpolators::use_boundary_value_with_warning );
        }

        tecInterpolator_ = interpolators::createMultiDimensionalInterpolator< double, double, 3 >(
                { times, latitudes, longitudes }, tecGrid, interpolatorSettings );
    }

    //! Constructor directly from interpolator
    /*!
     * Constructor directly from interpolator
     * \param interpolator Interpolator of the vertical TEC [TECU] over (time, latitude [deg], longitude [deg])
     * \param referenceIonosphereHeight Height of the single-layer ionosphere above the base radius [m]
     * \param baseRadius Radius of the body used for the single-layer ionosphere mapping (IONEX 'BASE RADIUS') [m]
     * \param mapTimes Epochs of the maps in the interpolator (required for rotated-map interpolation)
     * \param useRotatedMapInterpolation Interpolate in time between maps rotated by the Earth's rotation w.r.t. the Sun
     * (IONEX format description, Schaer et al., 1998, Eq. 3) instead of between the maps at the same Earth-fixed longitude
     */
    explicit TabulatedIonosphereModel(
            const std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > >& interpolator,
            const double referenceIonosphereHeight,
            const double baseRadius,
            const std::vector< double >& mapTimes = std::vector< double >( ),
            const bool useRotatedMapInterpolation = false );

    //! Get vertical TEC at given lat [deg], lon [deg], and time [s since J2000]
    double getVerticalTotalElectronContent( const double latitude, const double longitude, const double time ) override;

    //! Get vertical TEC RMS/uncertainty at given lat [deg], lon [deg], and time [s since J2000].
    //! Returns NaN if no RMS data is available.
    double getVerticalTecRms( const double latitude, const double longitude, const double time )
    {
        if( rmsInterpolator_ == nullptr )
        {
            return std::numeric_limits< double >::quiet_NaN( );
        }
        std::vector< double > query = { time, latitude, longitude };
        try
        {
            return rmsInterpolator_->interpolate( query );
        }
        catch( std::runtime_error& caughtException )
        {
            throw std::runtime_error( "Error in TEC RMS interpolator.\nOriginal error: " + std::string( caughtException.what( ) ) );
        }
    }

    //! Check whether RMS data is available.
    bool hasRmsData( ) const
    {
        return rmsInterpolator_ != nullptr;
    }

    //! Set the RMS interpolator (call after construction to add uncertainty data).
    void setRmsInterpolator( const std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > >& rmsInterpolator )
    {
        rmsInterpolator_ = rmsInterpolator;
    }

    //! For debugging — return last query
    std::vector< double > getLastQuery( ) const
    {
        return lastQuery_;
    }

    double getReferenceIonosphereHeight( ) const override
    {
        return referenceIonosphereHeight_;
    }

    //! Get radius of the body used for the single-layer ionosphere mapping [m]
    double getBaseRadius( ) const
    {
        return baseRadius_;
    }

private:
    std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > > tecInterpolator_;
    std::shared_ptr< interpolators::MultiDimensionalInterpolator< double, double, 3 > > rmsInterpolator_;
    std::vector< double > lastQuery_;
    double referenceIonosphereHeight_;
    double baseRadius_;

    //! Epochs of the maps in tecInterpolator_ (used for rotated-map interpolation)
    std::vector< double > mapTimes_;

    //! Whether to interpolate in time between rotated maps (IONEX format description, Eq. 3)
    bool useRotatedMapInterpolation_ = false;
};

}  // namespace environment
}  // namespace tudat

#endif  // TUDAT_TABULATED_IONOSPHERE_MODEL_H
