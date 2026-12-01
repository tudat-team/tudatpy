"""Uranus dataset overrides.

Placeholder: no entries yet.  Add them here as the system is brought up, one
:class:`~..overrides.DatasetOverride` per dataset that needs a correction.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "um0004",
        note="The right ascension is written '12 33.996' where the ephemeris "
        "puts the satellite at 21h12m34s: the hour is wrong and the seconds sit "
        "in the minute column.  The declination is correct.",
        sexagesimal={
            "hour": "hour of right ascension",
            "minute": "minute of right ascension",
            "degrees": "degree of declination",
            "arcminutes": "minute of declination",
            "arcseconds": "second of declination",
            "fixed_hour": "21",
            "fixed_minute": "12",
        },
    ),
)
