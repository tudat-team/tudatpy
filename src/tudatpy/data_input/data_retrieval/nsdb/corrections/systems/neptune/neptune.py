"""Neptune dataset overrides."""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride, SentinelFix

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "nm0021",
        note="P sentinel declared 999, file writes 999.9 (not 999.99 as in the "
        "other datasets of this form).",
        sentinel=SentinelFix(declared=999.0, observed=999.9, column="position angle"),
    ),
    DatasetOverride(
        "nm0027",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99, column="position angle"),
    ),
    DatasetOverride(
        "nm0051",
        note="One row, observatory 'Cambridge' with no code and no meridian; "
        "UK and Massachusetts differ by ~4.7 hours.",
        unsupported="ambiguous meridian with no longitude",
    ),
    DatasetOverride(
        "nm0071",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99, column="position angle"),
    ),
    DatasetOverride(
        "nm0073",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99, column="position angle"),
    ),
    DatasetOverride(
        "nm0075",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99, column="position angle"),
    ),
    DatasetOverride(
        "nm0076",
        note="P sentinel declared 999, file writes 999.99; 147 values affected.",
        sentinel=SentinelFix(declared=999.0, observed=999.99, column="position angle"),
    ),
    DatasetOverride(
        "nm0001",
        note="Day and hour are written as one glued field ('30.45754620' is day "
        "30 and hour 45), so the epoch cannot be recovered by whitespace splitting.",
        unsupported="day and hour are a single glued field",
    ),
    DatasetOverride(
        "nm0002",
        note="Day and hour are written as one glued field, as in nm0001.",
        unsupported="day and hour are a single glued field",
    ),
    DatasetOverride(
        "nm0005",
        note="Day and hour are written as one glued field, as in nm0001.",
        unsupported="day and hour are a single glued field",
    ),
    DatasetOverride(
        "nm0006",
        note="Day and hour are written as one glued field, as in nm0001.",
        unsupported="day and hour are a single glued field",
    ),
    DatasetOverride(
        "nm0031",
        note="Row 8 reads '1896 10 39', which is not a date; the day is "
        "probably 29 with the 9 mistyped.",
        unsupported="impossible calendar date (day 39)",
    ),
    DatasetOverride(
        "nm0081",
        note="Declares 'epoch of equinox: J2015.0', which is Gaia DR1's catalogue "
        "epoch rather than an equinox; the coordinates are ICRS-aligned.",
        epoch_of_equinox="J2000",
    ),
    DatasetOverride(
        "nm1010",
        note="Declares 'epoch of equinox: 1950.0' but is a 2003 Subaru CCD "
        "observation; the coordinates are J2000, as nm0081.",
        epoch_of_equinox="J2000",
    ),
    DatasetOverride(
        "no0007",
        note="The satellite list is truncated with '...' and the data file uses "
        "indices it never declares: 9 is Halimede, not Laomedeia, and 201-204 "
        "are the 2004 observations of the same four satellites.",
        satellites={
            "9": "Halimede",
            "10": "Psamathe",
            "11": "Sao",
            "12": "Laomedeia",
            "13": "Neso",
            "201": "Halimede",
            "202": "Sao",
            "203": "Laomedeia",
            "204": "Neso",
        },
    ),
    DatasetOverride(
        "nm0043",
        note="Declares 'Paris M. T.' but was observed at USNO Washington (786); "
        "the descriptor names the wrong clock.",
        time_scale="Washington M.T.",
    ),
    DatasetOverride(
        "nm0044",
        note="Declares 'Paris M. T.' but was observed at USNO Washington (786), "
        "as nm0043.",
        time_scale="Washington M.T.",
    ),
    DatasetOverride(
        "nm0063",
        note="Declares 'Paris M. T. aberration time corrected' but was observed "
        "at USNO Washington (786), as nm0043.",
        time_scale="Washington M.T.",
    ),
    DatasetOverride(
        "nm0045",
        note="Row 12 writes '9999' for the position angle where the descriptor "
        "declares 999.",
        sentinel=SentinelFix(declared=999.0, observed=9999.0, column="position angle"),
    ),
)
