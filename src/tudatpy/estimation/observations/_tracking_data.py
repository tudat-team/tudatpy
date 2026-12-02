"""Creation of an observation dataset from the output of tracking-data readers."""

from __future__ import annotations

from typing import TYPE_CHECKING

from tudatpy.kernel.estimation.observations import (
    create_observation_dataset_from_tracking_data,
    set_tracking_supplementary_data_in_bodies,
)

if TYPE_CHECKING:
    from tudatpy.data_input.tracking_data import TrackingData, TrackingSupplementaryData
    from tudatpy.dynamics.environment import SystemOfBodies
    from tudatpy.estimation.observations import ObservationDataset


def load_observation_dataset(
    tracking_data: list[
        TrackingData
        | list[TrackingData]
        | tuple[list[TrackingData], list[TrackingSupplementaryData]]
    ],
    bodies: SystemOfBodies,
    apply_corrections: bool = False,
) -> ObservationDataset:
    """Create an observation dataset from the output of one or more tracking-data readers.

    The supplementary data that the readers return are stored in the bodies with
    :func:`~tudatpy.estimation.observations.set_tracking_supplementary_data_in_bodies`, after which the dataset is
    created with :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data`.

    Parameters
    ----------
    tracking_data : list
        Output of each tracking-data reader (see :ref:`tracking_data`): a
        :class:`~tudatpy.data_input.tracking_data.TrackingData` object, a list of them, or a tuple of such a list and
        a list of supplementary data, as returned by for instance
        :func:`~tudatpy.data_input.tracking_data.obs_80_cols.read_80_column_data`.
    bodies : tudatpy.dynamics.environment.SystemOfBodies
        System of bodies in which the supplementary data are stored.
    apply_corrections : bool, default = False
        Whether the corrections stored in the tracking data are applied (see
        :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data`).

    Returns
    -------
    tudatpy.estimation.observations.ObservationDataset
        Observation dataset with the observations of all readers.
    """

    data = []
    supplementary_data = []
    for reader_output in tracking_data:
        if isinstance(reader_output, tuple):
            reader_output, supplementary = reader_output
            supplementary_data.extend(supplementary)
        data.extend(reader_output if isinstance(reader_output, list) else [reader_output])
    if supplementary_data:
        set_tracking_supplementary_data_in_bodies(bodies, supplementary_data)
    return create_observation_dataset_from_tracking_data(data, bodies, apply_corrections)
