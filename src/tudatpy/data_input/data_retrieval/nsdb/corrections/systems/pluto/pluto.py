"""Pluto dataset overrides.

One entry per dataset whose data contradicts its own descriptor.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "pm0010",
        note="The X/Y offsets are measured from the Pluto reference position "
        "the file records in its own RA/DEC columns, not from Pluto itself.  "
        "That position sits a constant 3.9 arcsec west and 1.0 arcsec north of "
        "the ephemeris, so the offsets carry the same shift; the per-night "
        "scatter of about 4 arcsec in one axis is the source's own reference "
        "frame, not a reading error.",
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
