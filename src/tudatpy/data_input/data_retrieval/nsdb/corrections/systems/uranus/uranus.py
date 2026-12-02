"""Uranus dataset overrides.

Placeholder: no entries yet.  Add them here as the system is brought up, one
:class:`~..overrides.DatasetOverride` per dataset that needs a correction.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "um0064",
        note="Declares 'Paris Mean Time' but was observed at USNO Washington "
        "(786), a 5.29 h error; and its position angle runs from the reference "
        "satellite to the observed one, the opposite of um0043 and the rest, so "
        "every satellite-against-satellite pair is 180 degrees out.",
        time_scale="Washington Mean Time",
        position_angle_reversed=True,
    ),
    DatasetOverride(
        "um0083",
        note="Declares 'Sideral Time, Paris Mean Time' but was observed at "
        "Munich (532); the descriptor names the wrong meridian, a 0.5 h error.  "
        "Its separation is in revolutions of the micrometer screw, not "
        "arcseconds, and the descriptor gives no screw constant: the recorded "
        "values vary by a factor of two while the true separation is nearly "
        "constant, so no single scale recovers it.",
        time_scale="Munich Mean Time",
        unsupported="separation is in micrometer screw revolutions with no "
        "stated screw constant",
    ),
    DatasetOverride(
        "um0053",
        note="Declares 'Mt. Hamilton Sideral Time', but the recorded times are "
        "already UT: applying the meridian offset puts every position angle "
        "10-14 degrees out, and removing it brings them to 0.07.",
        time_scale="UTC",
    ),
    DatasetOverride(
        "um0013",
        note="The satellite list omits U4-Oberon, which the data file uses as the "
        "reference body for most rows.",
        satellites={"4": "Oberon"},
    ),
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
    DatasetOverride(
        "um0041",
        note="Barnard's 1919-1922 position angles for Titania alternate between "
        "roughly 343 and 170 degrees on adjacent nights, a 180 degree flip that "
        "no orbit can produce.  The flip is in the published values, not in the "
        "reading: the same rows carry the same satellite and reference numbers.  "
        "The separation is unaffected.",
    ),
    DatasetOverride(
        "um0072",
        note="Observed at Birr Castle, which the descriptor names only as "
        "'(???) Birr Castle' with no MPC code, and whose timescale is the bare "
        "'Sideric Time' with no meridian.  Without either the sidereal time was "
        "read as UT, putting every epoch 0.53 h out.",
        time_scale="Birr Castle Mean Time",
    ),
    DatasetOverride(
        "um0120",
        note="Mutual occultations and eclipses from the 2007-2008 campaign.  The "
        "position angle is measured along the apparent relative trajectory of "
        "the satellite, not from the reference body's direction, and the "
        "reference body varies per row through the phenomenon code ('1o2' is "
        "Ariel occulting Umbriel).  Neither is a separation-vector position "
        "angle, so the observable is not modelled.",
        unsupported="position angle is along the apparent relative trajectory "
        "of a mutual occultation or eclipse",
    ),
    DatasetOverride(
        "uo0009",
        note="The satellite list labels index 19 'U19-Prospero', a duplicate of "
        "index 18, and leaves index 21 blank.  The data file's own positions "
        "identify 19 as Setebos and 21 as Trinculo: each matches its named body "
        "to about 5 arcsec and no other body to better than 400.",
        satellites={"19": "Setebos", "21": "Trinculo"},
    ),
    DatasetOverride(
        "uo0018",
        note="Declares UTC, but the recorded times are 1.75 h ahead of it: with "
        "the declared scale every position is about 950 arcsec out in "
        "declination, and shifting the epochs by +1.75 h brings all 57 rows to "
        "under an arcsecond.  The offset is constant across the dataset, so it "
        "is a clock offset rather than a date error.",
        epoch_offset_days=1.75 / 24.0,
    ),
    DatasetOverride(
        "uo0024",
        note="The descriptor counts 6 positions but the file carries 12: each "
        "epoch appears twice, about 0.02 s apart in right ascension.  Both rows "
        "match Francisco and no other body, so the second is a repeat "
        "measurement rather than a second satellite.  The residuals are the "
        "source's own scatter.",
    ),
)
