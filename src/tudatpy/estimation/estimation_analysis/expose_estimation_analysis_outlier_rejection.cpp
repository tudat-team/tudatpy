/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rights reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */
#if TUDATPY_ENABLE_DETAILED_PYBIND11_ERRORS
#define PYBIND11_DETAILED_ERROR_MESSAGES
#endif
#include "expose_estimation_analysis_outlier_rejection.h"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "scalarTypes.h"
#include "tudat/simulation/estimation_setup/outlierRejectionSettings.h"

namespace py = pybind11;
namespace tss = tudat::simulation_setup;

using BaseSettings = tss::OutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE >;
using CarpinoSettings = tss::CarpinoOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE >;
using SimpleSettings = tss::SimpleOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE >;

namespace tudatpy
{
namespace estimation
{
namespace estimation_analysis
{

void expose_estimation_analysis_outlier_rejection( py::module& m )
{
    py::class_< BaseSettings, std::shared_ptr< BaseSettings > >( m, "OutlierRejectionSettings", R"doc(

         Base class for defining the settings of an outlier rejection algorithm.

         Base class for defining the settings of an outlier rejection algorithm. This object is not instantiated directly but is created
         through one of its derived classes.

         All algorithms use a (recovery, rejection) pair of thresholds per
         :class:`~tudatpy.estimation.observations.ObservationSelectionCondition`. Each condition defines a group of
         observations that share one pair of thresholds. Observations that match no condition are not affected by the outlier
         rejection, and an error is raised at the start of the estimation if an observation matches more than one condition.

      )doc" )
            .def_property_readonly( "first_iteration_with_rejection",
                                    &BaseSettings::getFirstIterationWithRejection,
                                    R"doc(

         **read-only**

         Index of the first estimation iteration (counted from zero) in which observations may be rejected.

         :type: int
      )doc" )
            .def_property_readonly( "thresholds_per_condition",
                                    &BaseSettings::getThresholdsPerCondition,
                                    R"doc(

         **read-only**

         (recovery, rejection) thresholds per observation selection condition, in the order in which they were provided.
         If a single pair of thresholds was provided, this list holds one entry, with a condition that
         selects all observations (:meth:`~tudatpy.estimation.observations.ObservationSelectionCondition.all`).

         :type: list[tuple[ObservationSelectionCondition, tuple[float, float]]]
      )doc" );

    py::class_< CarpinoSettings, std::shared_ptr< CarpinoSettings >, BaseSettings >( m,
                                                                                     "CarpinoOutlierRejectionSettings",
                                                                                     R"doc(

         Class for defining the settings of the outlier rejection algorithm of :cite:t:`carpino2003`.

         Class for defining the settings of the outlier rejection algorithm of :cite:t:`carpino2003`. Objects of this
         class are typically created through the
         :func:`~tudatpy.estimation.estimation_analysis.carpino_outlier_rejection_settings` function.

      )doc" );

    m.def( "carpino_outlier_rejection_settings",
           py::overload_cast< const std::pair< double, double >&, const int >(
                   &tss::carpinoOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE > ),
           py::arg( "chi2_thresholds" ),
           py::arg( "first_iteration_with_rejection" ) = 1,
           R"doc(

 Function for creating settings for the outlier rejection algorithm of :cite:t:`carpino2003`.

 Function for creating settings for the outlier rejection algorithm of :cite:t:`carpino2003`. This algorithm rejects and
 recovers outliers based on the :math:`\chi^2` value of the residual:

 .. math::
        \chi^2 = \xi_i \gamma^{-1}_{\xi_i} \xi_i^T

 where :math:`\xi_i` is the post-fit residual and :math:`\gamma_{\xi_i}` is the covariance matrix of the residuals. For a scalar
 observable, this is the square of the ratio of the residual value to its uncertainty. For a vector observable, it is the
 squared Mahalanobis distance of the residual. Note that :math:`\gamma_{\xi_i}` is **not** equal to the observation
 covariance/uncertainty. The residual covariance also takes into account whether an observation was included in the
 least-squares inversion or not.

 When the :math:`\chi^2` value of an observation exceeds the rejection threshold, the observation is marked as an outlier
 and excluded from the next iteration. Only 20% of the available observations (or 1, when N < 5), can be rejected per iteration.
 The rejection threshold is adjusted dynamically per iteration as: :math:`\max(\chi^2_{\text{rej}} + 400\cdot 1.2^{-N}, \chi^2_{\max}/4)`, with :math:`\chi^2_{\text{rej}}` the
 rejection threshold from the settings, :math:`N` the number of observations that are not rejected, and
 :math:`\chi^2_{\max}` the largest :math:`\chi^2` value of these observations. If a
 rejected observation has a :math:`\chi^2` value below the recovery threshold, it is no longer an outlier, and is included
 in the next iteration of the least-squares fit again. Use a recovery threshold below the rejection threshold to improve the stability
 of the algorithm.

 This function uses one set of threshold for all observations. Provide a ``list[tuple[ObservationSelectionCondition, tuple[float, float]]]``
 to provide thresholds for groups of observations instead. Note that the algorithm assumes weights accurately correspond to observation covariance
 of the measurements, and a warning will be given when default weights are used.

 The resulting settings object is provided to the :class:`~tudatpy.estimation.estimation_analysis.EstimationInput`
 class, through its ``outlier_rejection_settings`` input.

 Parameters
 ----------
 chi2_thresholds : tuple[float, float]
     (recovery, rejection) :math:`\chi^2` thresholds, applied to all observations (except those that are inactive before estimation starts).
     Recovery threshold must be less than or equal to the rejection threshold. Both must be non-negative.
 first_iteration_with_rejection : int
     Index of the first estimation iteration in which observations may be rejected, counted from zero. By default, 1.

 Returns
 -------
 :class:`~tudatpy.estimation.estimation_analysis.CarpinoOutlierRejectionSettings`
     Instance of the :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings` derived
     :class:`~tudatpy.estimation.estimation_analysis.CarpinoOutlierRejectionSettings` class.


 Examples
 --------
 .. code-block:: python

     # Rejection thresholds corresponding to 3-sigma for scalar observables
     settings = estimation_analysis.carpino_outlier_rejection_settings((8.5, 9.0))

     )doc" );

    m.def( "carpino_outlier_rejection_settings",
           py::overload_cast< const CarpinoSettings::ThresholdsPerCondition&, const int >(
                   &tss::carpinoOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE > ),
           py::arg( "chi2_thresholds_per_condition" ),
           py::arg( "first_iteration_with_rejection" ) = 1,
           R"doc(

 Function for creating settings for the outlier rejection algorithm of :cite:t:`carpino2003`, with thresholds per observation selection condition.

 Creates settings for Carpino outlier rejection that applies different thresholds on groups of observations. The rejection threshold is
 adjusted dynamically per iteration, based on the group of observations:
 :math:`\max(\chi^2_{\text{rej,i}} + 400\cdot 1.2^{-N}, \chi^2_{\max,i}/4)`, with :math:`\chi^2_{\text{rej,i}}` the rejection threshold
 for group :math:`i`, :math:`N` the total number of active observations (of all groups), and :math:`\chi^2_{\max,i}` the maximum
 :math:`\chi^2` of the accepted observations in group :math:`i`. Only 20% of observations per group can be rejected per iteration (or
 1 when :math:`N_i` < 5).

 Observations that are not matched by any of the selection conditions are unaffected by outlier rejection. An observation may not be
 selected by multiple conditions. The conditions are evaluated only once, at the start of the estimation.

 Parameters
 ----------
 chi2_thresholds_per_condition : list[tuple[ObservationSelectionCondition, tuple[float, float]]]
     List of (condition, (recovery, rejection)) entries. Must not be empty. For each entry, both thresholds must be
     non-negative, and the recovery threshold must not exceed the rejection threshold.
 first_iteration_with_rejection : int
     Index of the first estimation iteration in which observations may be rejected, counted from zero. By default, 1.

 Returns
 -------
 :class:`~tudatpy.estimation.estimation_analysis.CarpinoOutlierRejectionSettings`
     Instance of the :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings` derived
     :class:`~tudatpy.estimation.estimation_analysis.CarpinoOutlierRejectionSettings` class.


 Examples
 --------
 .. code-block:: python

     from tudatpy.estimation.observable_models_setup import model_settings
     from tudatpy.estimation.observations import observation_query

     # Apply different thresholds per observable type, as chi-squared grows with the number of dimensions
     settings = estimation_analysis.carpino_outlier_rejection_settings(
         [
             # Roughly 3-sigma (99.7% probability) thresholds for both range and angles
             (observation_query.observable_type == model_settings.one_way_range_type, (8.5, 9.0)),
             (observation_query.observable_type == model_settings.angular_position_type, (11, 11.5)),
         ]
     )

     )doc" );

    py::class_< SimpleSettings, std::shared_ptr< SimpleSettings >, BaseSettings >( m,
                                                                                   "SimpleOutlierRejectionSettings",
                                                                                   R"doc(

         Class for defining the settings of the simple outlier rejection algorithm.

         Class for defining the settings of an outlier rejection algorithm that compares the residual of an observation
         against a (recovery, rejection) pair of thresholds. Objects of this class are typically created through the
         :func:`~tudatpy.estimation.estimation_analysis.simple_outlier_rejection_settings` function.

      )doc" );

    m.def( "simple_outlier_rejection_settings",
           py::overload_cast< const std::pair< double, double >&, const int >(
                   &tss::simpleOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE > ),
           py::arg( "residual_thresholds" ),
           py::arg( "first_iteration_with_rejection" ) = 1,
           R"doc(

 Function for creating settings for the simple outlier rejection algorithm.

 Function for creating settings for the simple outlier rejection algorithm, deciding rejection status based on the absolute
 post-fit (after parameter adjustment) residuals.
 When the largest residual of the observable exceeds the rejection
 threshold, the observation is rejected in the next iteration. For a rejected observation, when the largest residual is below the recovery
 threshold, it is included again in the next iteration. Use a recovery threshold below the rejection threshold to improve the stability
 of the algorithm. Set the recovery threshold to zero to disable recovery.

 This function uses one set of threshold for all observations. Provide a ``list[tuple[ObservationSelectionCondition, tuple[float, float]]]``
 to provide thresholds for groups of observations instead.

 The resulting settings object is provided to the :class:`~tudatpy.estimation.estimation_analysis.EstimationInput`
 class, through its ``outlier_rejection_settings`` input.

 Parameters
 ----------
 residual_thresholds : tuple[float, float]
     (recovery, rejection) absolute residual thresholds, applied to all observations (except those that were rejected before the estimation
     starts). Thresholds should be provided in SI units (e.g. [m], [rad], [Hz]). Recovery threshold must be less than or equal to rejection
     threshold. Both must be non-negative.
 first_iteration_with_rejection : int
     Index of the first estimation iteration in which observations may be rejected, counted from zero. By default, 1.

 Returns
 -------
 :class:`~tudatpy.estimation.estimation_analysis.SimpleOutlierRejectionSettings`
     Instance of the :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings` derived
     :class:`~tudatpy.estimation.estimation_analysis.SimpleOutlierRejectionSettings` class.


 Examples
 --------
 .. code-block:: python

     # Reject residuals above 10 m, recover them once below 5 m
     settings = estimation_analysis.simple_outlier_rejection_settings((5.0, 10.0))

     )doc" );

    m.def( "simple_outlier_rejection_settings",
           py::overload_cast< const SimpleSettings::ThresholdsPerCondition&, const int >(
                   &tss::simpleOutlierRejectionSettings< STATE_SCALAR_TYPE, TIME_TYPE > ),
           py::arg( "residual_thresholds_per_condition" ),
           py::arg( "first_iteration_with_rejection" ) = 1,
           R"doc(

 Function for creating settings for the simple outlier rejection algorithm, with thresholds per observation selection condition.

 Allows one to apply different thresholds for groups of observations. Observations that are not matched by any of the selection
 conditions are unaffected by outlier rejection. An observation may not be
 selected by multiple conditions. The conditions are evaluated only once, at the start of the estimation.

 Parameters
 ----------
 residual_thresholds_per_condition : list[tuple[ObservationSelectionCondition, tuple[float, float]]]
     List of (condition, (recovery, rejection)) entries, in SI units. Must not be empty. For each entry, both thresholds
     must not be negative, and the recovery threshold must not exceed the rejection threshold.
 first_iteration_with_rejection : int
     Index of the first estimation iteration in which observations may be rejected, counted from zero. By default, 1.

 Returns
 -------
 :class:`~tudatpy.estimation.estimation_analysis.SimpleOutlierRejectionSettings`
     Instance of the :class:`~tudatpy.estimation.estimation_analysis.OutlierRejectionSettings` derived
     :class:`~tudatpy.estimation.estimation_analysis.SimpleOutlierRejectionSettings` class.


 Examples
 --------
 .. code-block:: python

     from tudatpy.estimation.observable_models_setup import links
     from tudatpy.estimation.observations import observation_query

     # Space-based astrometry is far more accurate than ground-based astrometry, so it gets tighter thresholds
     # (in radians)
     from_gaia = observation_query.receiver == links.body_origin_link_end_id("Gaia")
     settings = estimation_analysis.simple_outlier_rejection_settings(
         [
             (from_gaia, (5.0e-9, 1.0e-8)),
             (~from_gaia, (5.0e-6, 1.0e-5)),
         ]
     )

     )doc" );
}

}  // namespace estimation_analysis
}  // namespace estimation
}  // namespace tudatpy
