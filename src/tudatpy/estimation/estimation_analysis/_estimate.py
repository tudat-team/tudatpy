"""Estimation with the commonly used estimation input."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from tudatpy.kernel.estimation.estimation_analysis import (
    EstimationInput,
    estimation_convergence_checker,
)

if TYPE_CHECKING:
    from tudatpy.estimation.estimation_analysis import (
        EstimationOutput,
        Estimator,
        OutlierRejectionSettings,
    )
    from tudatpy.estimation.observations import ObservationDataset


def estimate(
    estimator: Estimator,
    observation_dataset: ObservationDataset,
    maximum_iterations: int = 5,
    apriori_sigmas: list[float] | None = None,
    outlier_rejection_settings: OutlierRejectionSettings | None = None,
    reintegrate_variational_equations: bool = True,
) -> EstimationOutput:
    """Perform an estimation with a maximum number of iterations and a diagonal a priori covariance.

    Creates the :class:`~tudatpy.estimation.estimation_analysis.EstimationInput` and calls
    :meth:`~tudatpy.estimation.estimation_analysis.Estimator.perform_estimation`.

    Parameters
    ----------
    estimator : tudatpy.estimation.estimation_analysis.Estimator
        Estimator to use.
    observation_dataset : tudatpy.estimation.observations.ObservationDataset
        Observations, with their weights.
    maximum_iterations : int, default = 5
        Maximum number of iterations (see
        :func:`~tudatpy.estimation.estimation_analysis.estimation_convergence_checker`).
    apriori_sigmas : list[float], default = None
        A priori uncertainty of each parameter; 0 leaves a parameter unconstrained. If None, no a priori
        covariance is used.
    outlier_rejection_settings : tudatpy.estimation.estimation_analysis.OutlierRejectionSettings, default = None
        Settings for the rejection of outliers during the estimation; if None, no outliers are rejected.
    reintegrate_variational_equations : bool, default = True
        If false, the variational equations integrated when the estimator was created are used in all
        iterations.

    Returns
    -------
    tudatpy.estimation.estimation_analysis.EstimationOutput
        Output of the estimation.
    """

    estimation_input = EstimationInput(
        observation_dataset=observation_dataset,
        convergence_checker=estimation_convergence_checker(maximum_iterations=maximum_iterations),
        inverse_apriori_covariance=(
            np.diag([sigma**-2.0 if sigma > 0.0 else 0.0 for sigma in apriori_sigmas])
            if apriori_sigmas
            else np.zeros((0, 0))
        ),
        outlier_rejection_settings=outlier_rejection_settings,
    )
    estimation_input.define_estimation_settings(
        reintegrate_variational_equations=reintegrate_variational_equations
    )
    return estimator.perform_estimation(estimation_input)
