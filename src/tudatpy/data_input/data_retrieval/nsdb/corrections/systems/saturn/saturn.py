"""Saturn dataset overrides.

One entry per dataset whose data contradicts its own descriptor.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride, SentinelFix

#: The Strugnell-Taylor catalogue's per-row type code, and the pair of
#: quantities each value means.  The same two columns hold an absolute
#: position, a pair of X/Y offsets, a differential RA/Dec or a position angle
#: and separation, depending on this code.
_STRUGNELL_TYPES = {
    "0": "ra_dec",
    "1": "cartesian_xy",
    "2": "cartesian_xy",
    "3": "position_angle_separation",
}

#: The Strugnell-Taylor datasets, which all share the same row layout: a type
#: code, a pair of presence flags, and a subject/reference satellite code.
_STRUGNELL_DATASETS = (
    "sm0034",
    "sm0035",
    "sm0036",
    "sm0044",
)

#: sm0039's descriptor gives a FORTRAN format string rather than a column list,
#: so its fields are named here by position.  The order is the one the
#: descriptor's own prose recalls, and the data file confirms it.
_SM0039_COLUMNS = {
    1: "Opposition number",
    2: "Year of observation",
    3: "Month of observation",
    4: "UTC date of observation",
    5: "TT-UTC",
    6: "Observatory code",
    7: "Reference code",
    8: "Observation type",
    9: "Subject satellite",
    10: "Presence flag for first observation",
    11: "X, arcsec",
    12: "Y, arcsec",
    13: "Epoch of equinox",
    14: "Centre of frame",
    15: "Residual for first observation",
    16: "Residual for second observation",
    17: "Reference satellite",
    18: "Index reserved",
    19: "Number of the series",
    20: "X pixel",
    21: "Y pixel",
}

#: The satellite number each code names, as the descriptors' own "relative to"
#: legend gives it.  0 is the planet.
_SATURN_SATELLITES = {
    "0": "Saturn",
    "1": "Mimas",
    "2": "Enceladus",
    "3": "Tethys",
    "4": "Dione",
    "5": "Rhea",
    "6": "Titan",
    "7": "Hyperion",
    "8": "Iapetus",
    "9": "Phoebe",
}

#: The subject and reference satellite of each row, keyed by the code the file
#: writes: ``Ns*10 + Nr``, so 23 is Tethys against Enceladus.  An absolute row
#: writes the subject alone, with no reference, so the single digit is the
#: subject against the planet.
_STRUGNELL_PAIRS = {
    f"{subject}{reference}": (_SATURN_SATELLITES[subject], _SATURN_SATELLITES[reference])
    for subject in _SATURN_SATELLITES
    for reference in _SATURN_SATELLITES
}
_STRUGNELL_PAIRS.update(
    {
        subject: (_SATURN_SATELLITES[subject], "Saturn")
        for subject in _SATURN_SATELLITES
        if subject != "0"
    }
)
#: The plate centre is not a physical body, so a row measured against it has no
#: satellite of its own to place.  The descriptor writes it "C" followed by the
#: reference satellite's number, or "C*" when there is none.
_STRUGNELL_PAIRS.update(
    {
        f"C{reference}": ("", _SATURN_SATELLITES[reference])
        for reference in _SATURN_SATELLITES
        if reference != "0"
    }
)
_STRUGNELL_PAIRS["C*"] = ("", "Saturn")

_STRUGNELL_OVERRIDES = tuple(
    DatasetOverride(
        identifier,
        row_type_column="observation type",
        row_type_kinds=_STRUGNELL_TYPES,
        # Type 0 is an absolute position; the other three are offsets from the
        # reference body.
        row_type_absolute=("0",),
        row_body_column="subject satellite",
        row_body_pairs=_STRUGNELL_PAIRS,
        presence_columns=(
            "presence flag for first observation",
            "presence flag for second observation",
        ),
        # The equinox and the frame centre are per-row codes: 0 is B1950, 1 the
        # equinox of date and 2 J2000, while 0 is topocentric, 1 geocentric and
        # 2 heliocentric.
        row_equinox_column="epoch of equinox",
        row_equinoxes={"0": "b1950", "1": "date", "2": "j2000"},
        # The equinox code is wrong on the station-136 rows: it says 0 (B1950)
        # on all of them, but references 38, 41, 45 and 51 are reduced to the
        # mean equinox of date.  The offset is identical for all eight
        # satellites and grows at the precession rate, which is what an equinox
        # error looks like and what a station-position error does not.  Ref 56
        # is genuinely B1950, so a blanket "0 is of-date" would break it.
        row_equinoxes_by_column="reference code",
        row_equinoxes_by={"38": "date", "41": "date", "45": "date", "51": "date"},
        row_center_column="centre of frame",
        row_center_centers={"0": "topocentric", "1": "geocentric"},
        # The catalogue re-reduced the nineteenth-century observations into a
        # modern file and dates them by the civil day.  Its pre-1925 day
        # fractions peak at 5.8 h, which is a night observation on a civil
        # clock; a noon-to-noon astronomical date would put it at 17.8 h.
        # Read as astronomical, every pre-1925 epoch is twelve hours late and
        # the position angles come out 19 degrees from the ephemeris where they
        # are 1.4 degrees out as they stand.
        civil_day=True,
        # An absolute position is in degrees, a differential pair in
        # arcseconds, and a position angle in degrees beside a separation in
        # arcseconds, all in the same two columns.  Type 2 is the exception the
        # descriptor's own comments name: "Type 2 are similar to type 1 except
        # Delta alpha is in seconds of time", so its first column is a
        # right-ascension difference in seconds of time while its second is
        # still an arcsecond difference.  Read as arcseconds, the first column
        # is fifteen times too small: the median residual is +41 arcsec as it
        # stands and -1 arcsec once the unit is applied.
        row_unit_column="observation type",
        row_units={"0": "degree", "1": "arcsec", "2": "arcsec"},
        row_angle_units={"3": "degree"},
        # The first column of a type-2 row is a difference in seconds of time,
        # not an arcsecond offset, so it takes its own unit.
        row_first_units={"2": "second of time"},
        # The two value columns are named by position, not by quantity, because
        # the quantity depends on the row's type code.
        columns={
            12: "X, arcsec",
            13: "Y, arcsec",
        },
        # sm0035's station 136 (Engelhardt Observatory, Kasan) is offset by
        # about +1350 arcsec in right ascension and -495 arcsec in declination.
        # The offset is the same for all eight satellites, so it is the
        # station's own position or reduction that is wrong rather than any one
        # satellite's measurement.  The file carries no station coordinates to
        # correct it with, so the rows are left as published.
        note=(
            "The Strugnell-Taylor catalogue stores an absolute position, a "
            "pair of X/Y offsets, a differential RA/Dec and a position angle "
            "with separation in the same two value columns, with a type code "
            "in the 'Observation type' column saying which each row is.  "
            "Reading the whole file as one kind misreads the rows of the other "
            "three.  The subject and reference satellite are a per-row code "
            "too, written as Ns*10+Nr."
            + (
                "  Station 136 (Engelhardt Observatory, Kasan) is offset by "
                "about +1350 arcsec in right ascension and -495 arcsec in "
                "declination, the same for all eight satellites and growing at "
                "the precession rate.  That is an equinox error, not a station "
                "position error: the rows carry equinox code 0 (nominally "
                "B1950) but references 38, 41, 45 and 51 are reduced to the "
                "mean equinox of date, so the equinox is resolved from the "
                "reference code instead.  Reference 56 is genuinely B1950."
                if identifier == "sm0035"
                else ""
            )
        ),
    )
    for identifier in _STRUGNELL_DATASETS
)

#: The satellite number each of these files names, as its own legend gives it.
_SATURN_NUMBERED = {
    "1": "Mimas",
    "2": "Enceladus",
    "3": "Tethys",
    "4": "Dione",
    "5": "Rhea",
    "6": "Titan",
    "7": "Hyperion",
    "8": "Iapetus",
}

#: sm0019's descriptor gives a FORTRAN format string rather than a column
#: list, so its fields are named here by position.
_SM0019_COLUMNS = {
    1: "Number of satellite (N sat)",
    2: "Julian date of observation",
    3: "Hour of right ascension (alpha, h)",
    4: "Minute of right ascension (alpha, m)",
    5: "Second of right ascension (alpha, s)",
    6: "Degree of declination (delta, deg)",
    7: "Minute of declination (delta, ')",
    8: "Second of declination (delta, '')",
}

#: si0003's per-row type code, and the pair of quantities each value means.
#: Its own note gives the list: 0 is RA/DE, 1 is {Delta}RA*cosDE/{Delta}DE,
#: 2 is {Delta}RA/{Delta}DE and 3 is a position angle with a separation.
_SI0003_TYPES = {
    "0": "ra_dec",
    "1": "cartesian_xy",
    "2": "cartesian_xy",
    "3": "position_angle_separation",
}

#: si0003's satellite numbers, from its own note: 0 is Saturn, 1-8 are S1-S8,
#: 12 is Helene, 13 Telesto and 14 Calypso.  "C" is the plate centre, which is
#: not a physical body.
_SI0003_SATELLITES = {
    "0": "Saturn",
    "1": "Mimas",
    "2": "Enceladus",
    "3": "Tethys",
    "4": "Dione",
    "5": "Rhea",
    "6": "Titan",
    "7": "Hyperion",
    "8": "Iapetus",
    "12": "Helene",
    "13": "Telesto",
    "14": "Calypso",
}

#: si0003's subject/reference pairs.  The code is the subject's number
#: followed by the reference's, and either may be two characters ("12" for
#: Helene) or one ("5" for Rhea), so the split is not at a fixed position:
#: "125" is Helene against Rhea and "C5" is the plate centre against Rhea.
#: A row measured against the plate centre has no satellite of its own to
#: place, so its subject is left empty.
_SI0003_PAIRS = {
    f"{subject}{reference}": (_SI0003_SATELLITES[subject], _SI0003_SATELLITES[reference])
    for subject in _SI0003_SATELLITES
    for reference in _SI0003_SATELLITES
}
_SI0003_PAIRS.update(
    {
        subject: (_SI0003_SATELLITES[subject], "Saturn")
        for subject in _SI0003_SATELLITES
        if subject != "0"
    }
)
_SI0003_PAIRS.update(
    {
        f"C{reference}": ("", _SI0003_SATELLITES[reference])
        for reference in _SI0003_SATELLITES
        if reference != "0"
    }
)
_SI0003_PAIRS["C*"] = ("", "Saturn")

OVERRIDES: tuple[DatasetOverride, ...] = (
    *_STRUGNELL_OVERRIDES,
    DatasetOverride(
        "si0003",
        note="The descriptor declares X, Y, but the file is type-coded like the "
        "Strugnell-Taylor catalogue: 'ObsType' says whether the two value "
        "columns hold an absolute position, a differential RA/Dec pair or a "
        "position angle with a separation, and 'Obs1'/'Obs2' are the values.  "
        "The equinox, the frame centre and the subject/reference satellite are "
        "per-row codes too, so a single answer for the file would rotate and "
        "place most rows wrongly.  The plate centre 'C' is not a physical body, "
        "so a row measured against it has no satellite of its own.",
        columns={12: "X, arcsec", 13: "Y, arcsec"},
        row_type_column="observation type",
        row_type_kinds=_SI0003_TYPES,
        row_type_absolute=("0",),
        row_body_column="subject satellite",
        row_body_pairs=_SI0003_PAIRS,
        presence_columns=(
            "flag of presence of the first coordinate",
            "flag of presence of the second coordinate",
        ),
        row_equinox_column="reference system",
        row_equinoxes={"0": "b1950", "1": "true of date", "2": "j2000"},
        row_center_column="reference frame",
        row_center_centers={"0": "topocentric", "1": "geocentric", "2": "heliocentric"},
        row_unit_column="observation type",
        row_units={"0": "degree", "1": "arcsec", "2": "arcsec"},
        row_angle_units={"3": "degree"},
        drop_rows=("subject satellite", ("C",)),
    ),
    DatasetOverride(
        "si0004",
        unsupported="the observable is a separation from Saturn's centre "
        "projected onto the ring major axis, which is a one-dimensional "
        "quantity rather than a direction",
    ),
    DatasetOverride(
        "si1001",
        unsupported="the observable is an apparent distance from Saturn's "
        "centre, signed by which side of the planet the satellite is on, which "
        "is a one-dimensional quantity rather than a direction",
    ),
    DatasetOverride(
        "si1003",
        unsupported="the observable is an apparent distance from Saturn's "
        "centre, signed by which side of the planet the satellite is on, which "
        "is a one-dimensional quantity rather than a direction",
    ),
    DatasetOverride(
        "si1004",
        unsupported="the observable is an apparent distance from Saturn's "
        "centre, signed by which side of the planet the satellite is on, which "
        "is a one-dimensional quantity rather than a direction",
    ),
    DatasetOverride(
        "sm0010",
        note="The equinox is recorded per row: the epoch column writes 0 for "
        "J2000 and 5 for B1950.  The 1973-1975 rows are B1950 and the rest "
        "J2000, so a single equinox for the file leaves the earlier rows "
        "0.7 degrees out in right ascension.",
        row_equinox_column="number of epoch of equinox",
        row_equinoxes={"0": "j2000", "5": "b1950"},
    ),
    DatasetOverride(
        "sm0033",
        note="The descriptor says a missing right ascension or magnitude is "
        "left blank, but the file writes -99.0 instead.  Read as a "
        "measurement, that is a right ascension of -99 hours, which lands "
        "75 degrees from Saturn.",
        sentinel=SentinelFix(declared=-99.0, observed=-99.0),
    ),
    DatasetOverride(
        "sm0058",
        note="The equinox and the frame centre are recorded per row: the "
        "equinox column writes 1950.0 or 2000.0, and the centre column 0 for "
        "geocentric and 1 for topocentric.  A single equinox for the file "
        "would rotate half the rows by the wrong amount, and a single centre "
        "would place half the observations at the wrong origin.  The source "
        "also drops the sign of a declination between -1 and 0 degrees, "
        "writing '0 50 52.86' where the value is -0.85 degrees: the degree "
        "field is an integer, so the sign is lost when it truncates to zero.  "
        "Thirteen rows are affected, all in 1981, and the file carries nothing "
        "that recovers the sign, so they are left as published.  Row 872 "
        "writes an hour of 37, and the 1974 Iapetus rows repeat one right "
        "ascension across three nights; both are source defects too.",
        row_equinox_column="epoch of equinox",
        row_equinoxes={"1950": "b1950", "2000": "j2000"},
        row_center_column="center of frame",
        row_center_centers={"0": "geocentric", "1": "topocentric"},
    ),
    DatasetOverride(
        "sm0065",
        note="The descriptor lists no satellites at all, though the file's "
        "first column is the satellite number.",
        satellites=_SATURN_NUMBERED,
    ),
    DatasetOverride(
        "sm0021",
        note="The file records CCD pixel coordinates of each satellite in the "
        "frame, not an astrometric position.  Turning them into a direction "
        "needs the plate solution, which the descriptor does not carry.",
        unsupported="the observable is a CCD pixel coordinate, not a position",
    ),
    DatasetOverride(
        "sm0022",
        note="The file records CCD pixel coordinates of each satellite in the "
        "frame, not an astrometric position.  Turning them into a direction "
        "needs the plate solution, which the descriptor does not carry.",
        unsupported="the observable is a CCD pixel coordinate, not a position",
    ),
    DatasetOverride(
        "sm0076",
        note="The observable is the satellite's position along a reference "
        "line through a reference point, with the position angle of the line "
        "normal to it.  That is a one-dimensional measurement of a Hipparcos "
        "transit, not a direction, and the reference point's own position is "
        "carried beside it rather than being the observed body.",
        unsupported="the observable is a position along a reference line, not a direction",
    ),
    DatasetOverride(
        "sm0019",
        note="The descriptor gives a FORTRAN format string rather than a "
        "column list, so the fields are named by position.",
        columns=_SM0019_COLUMNS,
        satellites=_SATURN_NUMBERED,
    ),
    DatasetOverride(
        "sm0020",
        note="The descriptor declares a differential pair, but names its two "
        "value columns 'Position {Delta}RA' and 'Position {Delta}DE', which "
        "the right-ascension and declination markers do not match.",
        columns={11: "X, arcsec", 12: "Y, arcsec"},
        row_body_column="subject satellite",
        row_body_pairs=_STRUGNELL_PAIRS,
    ),
    DatasetOverride(
        "sm0039",
        note="The descriptor gives a FORTRAN format string rather than a "
        "column list, so the fields are named by position.  The layout is the "
        "Strugnell-Taylor one: a type code, a pair of presence flags and a "
        "subject/reference satellite code.",
        columns=_SM0039_COLUMNS,
        row_type_column="observation type",
        row_type_kinds=_STRUGNELL_TYPES,
        # Type 0 is an absolute position; the other three are offsets from the
        # reference body.
        row_type_absolute=("0",),
        row_body_column="subject satellite",
        row_body_pairs=_STRUGNELL_PAIRS,
        presence_columns=(
            "presence flag for first observation",
            "presence flag for second observation",
        ),
        row_equinox_column="epoch of equinox",
        row_equinoxes={"0": "b1950", "1": "date", "2": "j2000"},
        row_center_column="centre of frame",
        row_center_centers={"0": "topocentric", "1": "geocentric"},
        drop_rows=("subject satellite", ("C",)),
    ),
    DatasetOverride(
        "sm0041",
        note="The descriptor declares X, Y, but the file's two value columns "
        "are the observed right ascension and declination in arcseconds, "
        "named 'ObsRA' and 'ObsDE'; the 'Original coordinate in X/Y direction' "
        "pair at the end of the row is in pixels, not an angle, so it is not "
        "the observable.  The subject and reference satellite are a per-row "
        "code, written as Ns*10+Nr.  The plate centre's own rows are coded "
        "'C*', which are the astrometric solution rather than a measurement of "
        "any satellite.",
        columns={10: "X, arcsec", 11: "Y, arcsec"},
        row_body_column="subject satellite",
        row_body_pairs=_STRUGNELL_PAIRS,
        drop_rows=("subject satellite", ("C",)),
    ),
    DatasetOverride(
        "sm0045",
        note="The descriptor declares X, Y, but the file's two value columns "
        "are named only by position, 'First coordinate' and 'Second "
        "coordinate'; the X/Y pair it means is the 'Original X/Y coordinate' "
        "pair at the end of the row.  The subject and reference satellite are "
        "a per-row code, written as Ns*10+Nr.  The plate centre's own rows are "
        "coded 'C*' and 'C5', which are the astrometric solution rather than a "
        "measurement of any satellite.",
        columns={12: "X, arcsec", 13: "Y, arcsec"},
        row_body_column="subject satellite",
        row_body_pairs=_STRUGNELL_PAIRS,
        drop_rows=("subject satellite", ("C",)),
    ),
    DatasetOverride(
        "sm0074",
        note="A declination between -1 and 0 degrees is written as a bare 0 in "
        "the degree field with no sign anywhere, so '0 6 13.983' composes to "
        "+0.1039 degrees where the true value is -0.1039.  The file prints its "
        "own (O-C) declination residual beside each row, but that residual is "
        "measured against the catalogue position rather than the ephemeris, so "
        "it cannot tell a lost sign from a genuinely small positive "
        "declination: 17 rows on the 1981-03-30 plate are 750 arcsec out in "
        "declination and 63 more are within a few arcsec.  The rows are left as "
        "published.",
    ),
    DatasetOverride(
        "sm0079",
        note="The same missing declination sign as sm0074, which is the same "
        "observations from the same plate collection: a declination between -1 "
        "and 0 degrees is written as a bare 0 in the degree field, and the sign "
        "cannot be recovered from the file.  The rows are left as published.",
    ),
)
