"""The NSDB reader's descriptor parsing and unit resolution.

These are the pure functions the reader's correctness rests on: a column's
declared unit decides the scale of every value in it, and a CDS table states
that unit in a column of its own rather than in the label.
"""

import numpy as np
import pandas as pd

from tudatpy.data_input.data_retrieval.nsdb.corrections import aliases
from tudatpy.data_input.data_retrieval.nsdb.parser import _parse_format

ARCSECOND = np.pi / 180.0 / 3600.0
SECOND_OF_TIME = np.pi / 180.0 / 240.0


def test_declared_unit_wins_over_the_label():
    """A CDS units column is the source's own answer, so it beats the label.

    sm0020 writes "DRA Position {Delta}RA [s]": a right-ascension difference in
    seconds of time.  Reading it as degrees because the label says "RA" makes
    every residual fifteen times too large.
    """
    assert aliases.angular_unit("DRA Position {Delta}RA [s]") == SECOND_OF_TIME
    assert aliases.angular_unit("DDE Position {Delta}DE [arcsec]") == ARCSECOND


def test_label_still_decides_when_no_unit_is_declared():
    """A label with no bracketed unit keeps the old heuristics."""
    assert aliases.angular_unit("Right ascension (alpha), hours") == np.pi / 12.0
    assert aliases.angular_unit("Degrees of declination") == np.pi / 180.0
    assert aliases.angular_unit("X, arcsec") == ARCSECOND


def test_format_parser_keeps_the_units_column():
    """The units column is appended to the description, not dropped.

    si0002 names its two value columns only "X" and "Y", and a label with no
    unit is read as degrees: 432,000 arcsec becomes 2.1 radians.
    """
    block = (
        "  1-  4  I4    yr     Obs.Y   Year of observation\n"
        " 17- 24  F8.3  arcsec X       Differential coordinate\n"
    )
    columns = _parse_format(block)
    assert "[yr]" in columns[0].description
    assert "[arcsec]" in columns[1].description
    assert aliases.angular_unit(columns[1].description) == ARCSECOND


def test_format_parser_reads_a_one_byte_field():
    """A CDS field one byte wide has no range, and is still a column.

    si0002's month is ``     6  I1    ---     Obs.M``.  Read as a continuation
    of the column above it, the month is appended to the year and the epoch is
    wrong by months.
    """
    block = (
        "  1-  4  I4    yr     Obs.Y   Year of observation\n"
        "      6  I1    ---    Obs.M   Month of observation\n"
        "  8- 15  F8.5  d      Obs.D   Decimal day\n"
    )
    columns = _parse_format(block)
    assert len(columns) == 3
    assert columns[1].start == 6 and columns[1].end == 6
    assert "Month" in columns[1].description
    assert "Month" not in columns[0].description


def test_format_parser_omits_a_placeholder_unit():
    """A "---" units field names nothing, so it is not appended as a unit."""
    block = "  1-  3  I3    ---    Opp     Opposition year code\n"
    columns = _parse_format(block)
    assert "[" not in columns[0].description


def test_satellite_index_fallback_uses_the_planet_letter():
    """An entry with only an index is spelled with the descriptor's planet.

    so1037 lists Saturn's "19 - S19 : 7".  Spelling the fallback "U19" makes the
    index look like a Uranian designation, and the body is then never found.
    """
    from tudatpy.data_input.data_retrieval.nsdb.parser import _parse_satellites

    saturn = _parse_satellites("19 - S19 : 7, 20 - S20 : 14", "Saturn")
    assert set(saturn) == {"S19", "S20"}
    assert saturn["S19"]["index"] == "19"

    uranus = _parse_satellites("21 - U21- : 4", "Uranus")
    assert set(uranus) == {"U21"}


def test_satellite_list_drops_a_per_year_breakdown():
    """A parenthesised breakdown counts one body, it does not list more.

    so0005 writes "S9-Phoebe : 7 (1995-1995 : 6, 1997-1997 : 1 )": one satellite
    observed in two years.  Read as entries, the breakdown invents a body called
    "1997 : 1 )".
    """
    from tudatpy.data_input.data_retrieval.nsdb.parser import _parse_satellites

    parsed = _parse_satellites("S9-Phoebe : 7 (1995-1995 : 6, 1997-1997 : 1 )", "Saturn")
    assert set(parsed) == {"Phoebe"}
    assert parsed["Phoebe"]["count"] == 7


def test_saturn_number_is_not_a_provisional_designation():
    """The outer descriptors write the IAU number as "S19", which is Ymir.

    A provisional designation always carries a slash, so a bare "S<digits>" is
    the number.  Reading it as a designation leaves the body unnamed and the
    ephemeris cannot place it.
    """
    assert aliases.satellite_name("S19") == "Ymir"
    assert aliases.satellite_name("S29") == "Siarnaq"
    assert aliases.satellite_name("S/2004 S 12") == "S/2004_S_12"
    assert aliases.satellite_name("S/2002 N 5") == "S/2002_N_5"


def test_misspelled_saturnian_names_fold_to_the_iau_spelling():
    """The outer descriptors drop a letter from two names."""
    assert aliases.satellite_name("Erriapo") == "Erriapus"
    assert aliases.satellite_name("Hyrokkin") == "Hyrrokkin"


def test_mjd_definition_is_not_an_epoch_offset():
    """A label that spells out what MJD is is not declaring an offset.

    so0005's "Julian date in MJD (JD - 2400000.5) UTC" holds MJD values.  Read
    as an offset from a Julian Date, every epoch lands in the year 8566.
    """
    from tudatpy.data_input.data_retrieval.nsdb.corrections.preprocessing import (
        time_formatting,
    )

    values = pd.Series([49961.07556, 49963.05571])
    assert (
        time_formatting._reference_offset_days(
            "Julian date in MJD (JD - 2400000.5) UTC", values
        )
        == 0.0
    )
    # A genuine offset is still applied.
    assert (
        time_formatting._reference_offset_days(
            "Measurement epoch with respect to JD 2440000.0", pd.Series([7967.96])
        )
        == 2440000.0
    )
