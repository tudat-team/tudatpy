"""Conversion of a standard frame into a Tudat observation collection.

The mapping is by ``(observation_type, coordinate_kind)``: four combinations
occur in the corpus, and each maps to one observation model.
"""

from __future__ import annotations

import numpy as np

from .frame import CoordinateKind, ObservationType, StandardFrame


def _link_ends(frame: StandardFrame, bodies):
    """Receiver and transmitter for the observation model."""
    from tudatpy.astro import frame_conversion  # noqa: F401  (import check)
    from tudatpy.dynamics import environment_setup  # noqa: F401

    if bodies is None:
        raise ValueError("A SystemOfBodies is required to build link ends.")
    return bodies


def to_observation_collection(frames, bodies=None, **kwargs):
    """Build an ``ObservationCollection`` from one or more standard frames.

    Args:
        frames: A :class:`StandardFrame` or a list of them.
        bodies: The system of bodies the observations refer to.
        **kwargs: Reserved for the observation-set builder.

    Returns:
        An ``ObservationCollection``.

    Raises:
        NotImplementedError: For coordinate kinds the observation model cannot
            express, such as a position angle without a separation.
    """
    from tudatpy.kernel.observation import ObservationCollection

    if isinstance(frames, StandardFrame):
        frames = [frames]

    collection = ObservationCollection()
    for frame in frames:
        if frame.coordinate_kind is CoordinateKind.POSITION_ANGLE_SEPARATION:
            raise NotImplementedError(
                "Position-angle/separation observations are not yet mapped to a "
                "Tudat observation model."
            )
        collection = _add_frame(collection, frame, bodies, **kwargs)
    return collection


def _add_frame(collection, frame: StandardFrame, bodies, **kwargs):
    """Add one frame's rows to the collection."""
    from tudatpy.kernel.observation import ObservationSet

    data = frame.data
    valid = (data["first_value"] != 9999.0) & (data["second_value"] != 9999.0)
    rows = data[valid]
    if rows.empty:
        return collection

    if frame.coordinate_kind is CoordinateKind.RA_DEC:
        values = np.column_stack([rows["first_value"].to_numpy(), rows["second_value"].to_numpy()])
    else:
        values = np.column_stack([rows["first_value"].to_numpy(), rows["second_value"].to_numpy()])

    observation_set = ObservationSet(
        observation_times=rows["epoch_tdb"].to_numpy(),
        observations=values,
    )
    collection.add_observation_set(observation_set)
    return collection
