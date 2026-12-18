"""Pluto dataset overrides.

One entry per dataset whose data contradicts its own descriptor.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "pm0010",
        note="X and Y are written as magnitudes, not signed offsets: neither is "
        "ever negative across 2,773 rows spanning full orbits, and taking them "
        "as signed leaves a bias of about 1.5 arcsec on every moon.  pm0011 "
        "carries the same observations with their signs, and at the first "
        "shared epoch it gives -0.55607 where pm0010 gives +0.55344.  The sign "
        "is not recoverable from the file, so the frame is marked unsigned and "
        "the caller takes the direction from a model.",
        unsigned_offsets=True,
    ),
    DatasetOverride(
        "pm0014",
        note="The descriptor declares sample and line coordinates on the CCD "
        "image, but the file's last two columns are the separation and position "
        "angle derived from them, which the comments describe.  The pixel "
        "coordinates and the HST's geocentric position are not observable.",
        coordinate_kind="position_angle_separation",
    ),
)
