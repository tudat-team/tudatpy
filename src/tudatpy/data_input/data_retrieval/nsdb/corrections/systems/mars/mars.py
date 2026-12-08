"""Mars dataset overrides.

One entry per dataset whose data contradicts its own descriptor.
"""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride

#: The ESOC catalogue's per-row type code, and the pair of quantities each
#: value means.  The same two columns hold a separation and a position angle, a
#: pair of X/Y offsets, or a differential RA/Dec, depending on this code.
_ESOC_TYPES = {
    "0": "position_angle_separation",
    # Both a pair of X/Y offsets and a differential RA/Dec are two arcsecond
    # offsets in the same two columns, so they share a reader.
    "1": "cartesian_xy",
    "2": "cartesian_xy",
}

#: The ESOC datasets, which all share the same row layout.
_ESOC_DATASETS = (
    "mm0001",
    "mm0006",
    "mm0007",
    "mm0008",
    "mm0009",
    "mm0010",
    "mm0011",
    "mm0012",
    "mm0013",
    "mm0014",
    "mm0015",
    "mm0018",
)

_ESOC_OVERRIDES = tuple(
    DatasetOverride(
        identifier,
        note="The ESOC catalogue stores separation/position angle, X/Y offsets "
        "and differential RA/Dec in the same two value columns, with a type "
        "code in the 'Obs. type' column saying which each row is.  Reading the "
        "whole file as one kind misreads the rows of the other two.  In "
        "mm0001 the position angle is measured from north through east, like "
        "the model's, at every station but four: Pulkovo (481), Cambridge "
        "(503), Paris (7) and Oxford (996) record it from south, so their "
        "angles are 180 degrees out.  Nothing in the file says which "
        "convention a station used, and the four are a minority of 1,950 "
        "rows, so the angles are left as recorded rather than guessed at.",
        row_type_column="obs. type",
        row_type_kinds=_ESOC_TYPES,
        # The observed body and the body it is measured against are a per-row
        # code: 1 is Phobos against Mars, 2 Deimos against Mars, 3 Deimos
        # against Phobos.
        row_body_column="observed body",
        row_body_pairs={
            "1": ("Phobos", "Mars"),
            "2": ("Deimos", "Mars"),
            "3": ("Deimos", "Phobos"),
        },
        # The descriptor declares the position angle first and the separation
        # second, and every file writes them the other way round: the first
        # column never exceeds 107 arcseconds, while the second runs to 359
        # degrees.
        swap_values=True,
        presence_columns=(
            "presence flag for 1st value",
            "presence flag for 2st value",
        ),
        # The reference system is a per-row code: 1 is the true equator and
        # equinox of date, 2 B1900, 3 B1950, 4 J2000.  The position angle is
        # measured from the true pole of date, which is what most rows use.
        row_equinox_column="ref. system",
        epoch_of_equinox="true of date",
        # The nineteenth-century rows count the position angle from south
        # through east, the modern ones from north; the reference-system code
        # is what tells the two apart.
        position_angle_offset_column="ref. system",
        position_angle_offsets={"1": 180.0, "2": 0.0, "3": 0.0, "4": 0.0},
        # The position angle is in degrees, where the column's own name says
        # arcseconds because it holds a separation on the other row types.
        units={"X, arcsec": "degree"},
        # The two value columns are named by position, not by quantity, because
        # the quantity depends on the row's type code.
        columns={
            14: "X, arcsec",
            15: "Y, arcsec",
        },
    )
    for identifier in _ESOC_DATASETS
)

OVERRIDES: tuple[DatasetOverride, ...] = (
    *_ESOC_OVERRIDES,
    DatasetOverride(
        "mm0023",
        note="The equinox and the frame centre are recorded per row: 71 rows "
        "are B1950 and 177 J2000, and 99 are geocentric while 149 are "
        "topocentric.  A single equinox for the file would rotate half the "
        "rows by the wrong amount, and a single centre would place half the "
        "observations at the wrong origin.  Separately, 51 of the 1988 "
        "Ordubad rows write a declination of 0 to +0.9 degrees where the "
        "ephemeris puts it at -0.2 to -0.6: the sign is missing from the "
        "source, and no column in the file records it.",
        row_equinox_column="epoch of equinox",
        row_center_column="center of frame",
        row_center_centers={"0": "geocentric", "1": "topocentric"},
    ),
    DatasetOverride(
        "mm0034",
        note="The observable is the angular separation between Deimos and "
        "Saturn as seen from Mars Express, not a position of Deimos.  The "
        "spacecraft's own position and Saturn's direction are carried beside "
        "it, so the dataset is a spacecraft-to-spacecraft measurement rather "
        "than an astrometric position.",
        unsupported="the observable is an angular separation from Saturn, not a position",
    ),
    DatasetOverride(
        "mm0035",
        note="The observable is the angular separation between Phobos and "
        "Jupiter as seen from Mars Express, not a position of Phobos.",
        unsupported="the observable is an angular separation from Jupiter, not a position",
    ),
    DatasetOverride(
        "mm0036",
        note="The observable is the angular separation between Phobos and "
        "Saturn as seen from Mars Express, not a position of Phobos.",
        unsupported="the observable is an angular separation from Saturn, not a position",
    ),
    DatasetOverride(
        "mm0037",
        note="The observable is the angular separation between Phobos and "
        "Deimos as seen from Mars Express, not a position of Phobos.",
        unsupported="the observable is an angular separation, not a position",
    ),
)
