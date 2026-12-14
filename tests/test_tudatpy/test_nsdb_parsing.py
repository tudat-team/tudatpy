"""The NSDB reader's descriptor parsing and unit resolution.

These are the pure functions the reader's correctness rests on: a column's
declared unit decides the scale of every value in it, and a CDS table states
that unit in a column of its own rather than in the label.
"""

import numpy as np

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
