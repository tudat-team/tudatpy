"""Custom step of setup.json: the Doppler bias of Juno's spin."""

import numpy as np

from tudatpy.data_input.environment_data import spice
from tudatpy.estimation.observations import ObservationDataset


def _spin_rate(time: float) -> float:
    """Spin rate [Hz] of Juno from its SPICE attitude (JUNO_SPACECRAFT frame), by central differences over 0.1 s."""

    rotation_rate = (
        spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time + 0.05)
        - spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time - 0.05)
    ) / 0.1
    angular_velocity = (
        rotation_rate
        @ spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time).T
    )
    return np.linalg.norm(
        [angular_velocity[2, 1], angular_velocity[0, 2], angular_velocity[1, 0]]
    ) / (2.0 * np.pi)


def get_spin_doppler_biases(
    observations: ObservationDataset, arc_start_times: list[float], turnaround_ratio: float
) -> list[list[float]]:
    """Return, for each arc, the X-band Doppler bias [Hz] of Juno's spin, minus (1 + turnaround_ratio) times the spin
    rate, averaged over the observation times in the arc (arc i from arc_start_times[i] to the next arc start).
    """

    times = np.array(
        [
            float(time)
            for set_id in range(observations.number_of_observation_sets)
            for time in observations.observation_times_for_set(set_id)
        ]
    )
    arc_indices = np.searchsorted(arc_start_times, times, side="right") - 1
    return [
        [
            np.mean(
                -(1.0 + turnaround_ratio)
                * np.array([_spin_rate(time) for time in times[arc_indices == arc]])
            )
        ]
        for arc in range(len(arc_start_times))
    ]
