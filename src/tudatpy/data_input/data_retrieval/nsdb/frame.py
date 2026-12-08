"""The standard observation frame NSDB data is converted into.

Units are radians and TDB seconds since J2000, matching
``tudatpy.astro.time_reference_epochs``.  The frame is a plain
:class:`pandas.DataFrame`; :class:`StandardFrame` only records the metadata that
cannot be recovered from the columns.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum

import pandas as pd

#: Marker written into ``first_value`` / ``second_value`` for a missing measurement.
NOT_GIVEN: float = 9999.0


class ObservationType(StrEnum):
    """Whether a measurement is absolute or relative to a reference body."""

    ABSOLUTE = "absolute"
    RELATIVE = "relative"


class CoordinateKind(StrEnum):
    """The pair of quantities a measurement carries."""

    RA_DEC = "ra_dec"
    CARTESIAN_XY = "cartesian_xy"
    POSITION_ANGLE_SEPARATION = "position_angle_separation"


class FrameCenter(StrEnum):
    """The origin the coordinates are referred to."""

    TOPOCENTRIC = "topocentric"
    GEOCENTRIC = "geocentric"
    BARYCENTRIC = "barycentric"
    HELIOCENTRIC = "heliocentric"
    SPACECRAFT = "spacecraft"
    UNKNOWN = "unknown"


class ReferenceFrame(StrEnum):
    """The kind of coordinate: astrometric, apparent or barycentric."""

    ASTROMETRIC = "astrometric"
    APPARENT = "apparent"
    BCRS = "bcrs"
    UNKNOWN = "unknown"


class ReceptorType(StrEnum):
    """The detector that recorded the observation."""

    CCD = "ccd"
    PHOTOGRAPHIC = "photographic"
    MERIDIAN = "meridian"
    PHOTOMETRIC = "photometric"
    VISUAL = "visual"
    UNKNOWN = "unknown"


@dataclass(frozen=True)
class StandardFrame:
    """A converted dataset: the rows plus the metadata the columns do not carry.

    Attributes:
        data: One row per observation, in the standard column layout.
        observation_type: Absolute or relative.
        coordinate_kind: Which pair of quantities the rows hold.
        frame_center: Origin of the coordinates.
        reference_frame: Kind of coordinate.
        time_scale: Scale the source epochs were given in.
        satellite: The observed satellite, as the descriptor names it.  A
            dataset that mixes several keeps the first here; the ``satellite``
            column in ``data`` carries the one each row belongs to.
        reference_body: For a relative measurement, the body it is referred to.
        position_angle_reversed: Whether the position angle runs from the
            observed body to the reference rather than the other way round.
        unsigned_offsets: Whether the X/Y pair is a magnitude with no sign.
            The sign cannot be recovered from the file, so a caller that needs
            a signed offset has to take the direction from a model.
    """

    data: pd.DataFrame
    observation_type: ObservationType
    coordinate_kind: CoordinateKind
    frame_center: FrameCenter
    reference_frame: ReferenceFrame
    time_scale: str
    satellite: str = ""
    reference_body: str = ""
    position_angle_reversed: bool = False
    unsigned_offsets: bool = False

    def __len__(self) -> int:
        return len(self.data)
