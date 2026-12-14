"""Conversion of a parsed descriptor and its data file into a standard frame.

Units are radians and TDB seconds since J2000.  Every decision that could be
wrong is either an alias lookup (which raises on an unknown value) or an
override (which is recorded in a file), never a silent guess.
"""

from __future__ import annotations

import re
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .corrections import aliases
from .corrections.overrides import DatasetOverride
from .corrections.preprocessing import precession, time_formatting, time_scales
from .errors import NSDBFormatError
from .frame import (
    NOT_GIVEN,
    CoordinateKind,
    FrameCenter,
    ObservationType,
    StandardFrame,
)
from .parser import DatasetRecord

#: Column-name fragments that identify each quantity.
_RA = ("right ascension", "alpha", "r.a.", "r.a")
_DEC = ("declination", "delta", "decl.")
_EPOCH = ("epoch", "date", "jd", "mjd", "year", "julian day", "observation time")
_POSITION_ANGLE = ("position angle", "pos. angle", "pos angle")
_SEPARATION = ("separation", "distance")

#: Sexagesimal component markers, matched against the parenthesised unit in a
#: column description such as ``Hour of right ascension (alpha, h)``.  The
#: declination markers are matched on the unit symbol alone because the
#: descriptors write ``(delta, '  )`` with inconsistent spacing.
#: Sexagesimal markers.  A descriptor may write the unit in parentheses, as
#: "(alpha, h)", or spell the component out, as "Hour of right ascension".
_HOURS = ("alpha, h", "hour of right ascension", "hours of right ascension")
_MINUTES = ("alpha, m", "minute of right ascension", "minutes of right ascension")
#: "Secondes" is the French spelling, which pm0002 uses throughout.
_SECONDS = (
    "alpha, s",
    "second of right ascension",
    "seconds of right ascension",
    "seconde of right ascension",
    "secondes of right ascension",
)
#: Words that mark a coordinate or separation column rather than a time-of-day one.
_COORDINATE_WORDS = (
    "right ascension",
    "alpha",
    "declination",
    "delta",
    "separation",
    "position angle",
    "arcsec",
    "arcmin",
)
#: Words that mark a *correction* to the time scale rather than a time-of-day
#: field.  The Strugnell-Taylor catalogue carries "ET-UTC in seconds to the
#: nearest tenth of a second" beside the date; its description names seconds,
#: but the value is a clock offset, and reading it as seconds-of-time displaces
#: every epoch by that offset.
_TIME_CORRECTION_WORDS = ("et-utc", "et - utc", "utc-ut", "ut1-utc", "correction")

_DEGREES = ("delta, deg", "degree of declination", "degrees of declination")
#: "Arcmin." and "Arcsec." are the abbreviations pm0002 uses.
_ARCMINUTES = (
    "delta, '",
    "arcminute of declination",
    "arcminutes of declination",
    "arcmin. of declination",
    # mm0019 spells the component out as "Minutes of degree of Declination".
    "minutes of degree of declination",
    # sm0069 splits a separation into "Minutes of arc of separation" and
    # "Seconds of separation".
    "minutes of arc of separation",
)
#: The arcsecond is written as two apostrophes or as a double quote.
_ARCSECONDS = (
    "delta, ''",
    'delta, "',
    "arcsecond of declination",
    "arcseconds of declination",
    "arcsec. of declination",
    "secondes of degree of declination",
    "seconds of degree of declination",
    "seconds of separation",
)


def _normalise(name: object) -> str:
    """A column description folded for matching.

    Articles are dropped: pm0002 writes "Minutes of the right ascension of
    Pluto" where every other descriptor writes "minute of right ascension", and
    the article is the only difference.
    """
    text = re.sub(r"\s+", " ", str(name).strip().lower())
    return re.sub(r"\bthe\b\s*", "", text)


def _find(columns, needles, *, exclude=()) -> str | None:
    """First column whose name contains one of ``needles`` and none of ``exclude``."""
    for column in columns:
        text = _normalise(column)
        if any(needle in text for needle in needles) and not any(bad in text for bad in exclude):
            return column
    return None


def _read_data(
    path: Path, record: DatasetRecord, override: DatasetOverride | None = None
) -> pd.DataFrame:
    """Read the data file, honouring declared byte spans when present.

    An override may rename a column by its 1-based position, for the files
    whose descriptor names a column by what it holds on some rows only.
    """
    if record.is_fixed_width:
        # The descriptor counts bytes from one and includes both ends, while
        # read_fwf counts from zero and excludes the end.
        spans = [(column.start - 1, column.end) for column in record.format_columns]
        names = [column.description for column in record.format_columns]
        frame = pd.read_fwf(path, colspecs=spans, names=names, header=None)
        return _rename_columns(frame, override)

    names = _unique_names(record)
    # Read as text first: a handful of files use a comma as the decimal separator
    # or a semicolon inside a sexagesimal field, and pandas would otherwise infer
    # a numeric dtype and fail on those rows.  The rows are split by hand because
    # a file may be ragged: no0007 carries a trailing column on some rows only,
    # and pandas would reject the whole file rather than the odd row.
    lines = [
        line
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    rows = [line.split() for line in lines]
    width = max((len(row) for row in rows), default=0)
    # A descriptor may declare one column for a triple of fields, as um0043 does
    # with "Hour, minute, second of the observation of P".  Expand those before
    # naming, or every later column shifts by two.
    names = _expand_triples(names)
    declared = len(names)
    frame = None
    if width < declared:
        # A row may omit a field the descriptor declares, leaving a blank in the
        # middle: nm0011 and um0033 record either a position angle or a distance,
        # never both, so every row is one field short and a whitespace split
        # cannot tell which column is missing.  The character positions can.
        frame = _read_aligned(lines, declared)
    if frame is None:
        frame = pd.DataFrame(
            [row + [None] * (width - len(row)) for row in rows], dtype=object
        )
    # Some descriptors under-declare the format: the file carries a trailing
    # filter or band column that the Format section never mentions.  Name the
    # extras rather than letting them land in the last declared column, and leave
    # them as text since nothing declares their type.
    if frame.shape[1] > declared:
        # The undeclared field is not necessarily trailing: nm0059 omits the
        # seconds of the time of day from its Format section, so the extra field
        # sits in the middle and every later column would shift by one.  Insert
        # it where the time-of-day triple is incomplete.
        placed = _insert_extra(names, frame.shape[1] - declared)
        frame.columns = placed + [
            f"_extra_{i}" for i in range(frame.shape[1] - len(placed))
        ]
    else:
        frame.columns = names[: frame.shape[1]]
    for column in frame.columns[:declared]:
        frame[column] = _to_numeric(_repair_ocr(frame[column]))
    return _rename_columns(frame, override)


def _rename_columns(
    frame: pd.DataFrame, override: DatasetOverride | None
) -> pd.DataFrame:
    """Rename a column by its 1-based position, when an override says so."""
    if override is None or not override.columns:
        return frame
    renamed = {}
    for position, name in override.columns.items():
        if 1 <= position <= len(frame.columns):
            renamed[frame.columns[position - 1]] = name
    frame = frame.rename(columns=renamed)
    # A file whose columns are named only by position is read as text, so the
    # renamed columns are converted here rather than before the rename.
    for name in renamed.values():
        if name in frame.columns:
            frame[name] = _to_numeric(_repair_ocr(frame[name]))
    return frame


#: A declared column that is really three fields, e.g. "Hour, minute, second".
_TRIPLE = re.compile(r"hour\s*,\s*minute\s*,\s*second", re.IGNORECASE)


def _read_aligned(lines: list[str], declared: int) -> pd.DataFrame | None:
    """Split rows on character position when a field is blank in the middle.

    A whitespace split cannot recover a field that a row leaves empty, because
    the gap is invisible once the line is tokenised.  The columns of such a file
    still line up, so the distinct end offsets of the tokens give the layout.
    Returns ``None`` when the offsets do not resolve to exactly ``declared``
    columns, which leaves the caller on the whitespace path.
    """
    ends = sorted({match.end() for line in lines for match in re.finditer(r"\S+", line)})
    if len(ends) != declared:
        return None
    starts = [0] + ends[:-1]
    rows = [
        [line[start:end].strip() or None for start, end in zip(starts, ends)]
        for line in lines
    ]
    return pd.DataFrame(rows, dtype=object)


def _expand_triples(names: list[str]) -> list[str]:
    """Split a declared hour/minute/second column into its three fields."""
    expanded: list[str] = []
    for name in names:
        if _TRIPLE.search(name):
            expanded.extend([f"{name} (hour)", f"{name} (minute)", f"{name} (second)"])
        else:
            expanded.append(name)
    return expanded


def _insert_extra(names: list[str], count: int) -> list[str]:
    """Place an undeclared column where the declared layout is evidently short.

    Only the time-of-day triple is known to be under-declared in practice, so the
    extra field is inserted after the minute column when there is no second
    column.  Otherwise it is appended.
    """
    if count != 1:
        return names
    for index, name in enumerate(names):
        text = _normalise(name)
        if "minute" in text and "right ascension" not in text and "declination" not in text:
            if index + 1 < len(names) and "second" in _normalise(names[index + 1]):
                return names
            return names[: index + 1] + ["_extra_seconds"] + names[index + 1 :]
    return names


def _to_numeric(series: pd.Series) -> pd.Series:
    """Convert a column to float, leaving it as text if it is not numeric.

    Not every declared column is a number: descriptors also declare the filter
    band, the observatory code and the MPC reference, which are text.  Coercing
    those would either raise or silently blank them.
    """
    text = series.str.replace(",", ".", regex=False)
    numeric = pd.to_numeric(text, errors="coerce")
    if numeric.isna().sum() > text.isna().sum():
        return text
    # "-00" is a negative zero: the sign is the whole point of the field, and
    # pd.to_numeric turns it into a plain 0.  Keep it as -0.0 so a declination
    # between -1 and 0 degrees keeps its sign.
    negative_zero = text.str.match(r"^-0+(\.0*)?$").fillna(False)
    if negative_zero.any():
        numeric = numeric.astype(float)
        numeric[negative_zero] = -0.0
    return numeric


#: OCR slips in the scanned historical tables, repaired before the column is
#: coerced.  ``8.l`` is a letter l for a 1, ``-4.8S`` a stray S, and
#: ``-1568.8+1`` two fields run together.
_OCR_REPAIRS: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(r"^(?P<sign>-?\d+\.\d+)[A-Za-z]$"), r"\g<sign>"),
    (re.compile(r"^(?P<sign>-?\d+\.\d+)\+\d+$"), r"\g<sign>"),
    (re.compile(r"^(?P<sign>-?\d+\.)l$"), r"\g<sign>1"),
    # "5.3C02" and "28.225C": a stray letter inside or after the day field.
    (re.compile(r"^(?P<sign>-?\d+\.\d+)[A-Za-z]\d+$"), r"\g<sign>"),
    (re.compile(r"^(?P<sign>-?\d+\.\d+)[A-Za-z]$"), r"\g<sign>"),
    # ".00.82" and ".20.58": a stray leading point before the seconds field.
    (re.compile(r"^\.(?P<value>\d+\.\d+)$"), r"\g<value>"),
)


def _repair_ocr(series: pd.Series) -> pd.Series:
    """Undo the OCR slips that would otherwise make a column unreadable."""
    text = series.astype(str).str.strip()
    for pattern, replacement in _OCR_REPAIRS:
        text = text.str.replace(pattern, replacement, regex=True)
    return text


def _unique_names(record: DatasetRecord) -> list[str]:
    """Declared column descriptions, made unique.

    A few descriptors repeat a description verbatim, which pandas rejects as
    duplicate column names.
    """
    names: list[str] = []
    seen: dict[str, int] = {}
    for column in record.format_columns:
        name = column.description
        if name in seen:
            seen[name] += 1
            name = f"{name} #{seen[name]}"
        else:
            seen[name] = 0
        names.append(name)
    return names


def _sentinel_mask(series: pd.Series, column, override: DatasetOverride | None) -> pd.Series:
    """Rows holding the "not given" marker for this column.

    An override adds a marker the file uses but the descriptor does not declare;
    it never removes the declared one, because a file can write both.
    """
    markers = [column.sentinel]
    if override is not None and override.sentinel is not None:
        fix = override.sentinel
        if fix.column is None or fix.column in _normalise(column.description):
            markers.append(fix.observed)
    markers = [marker for marker in markers if marker is not None]
    # A descriptor may declare a character marker, e.g. "(* if not measured)".
    text = series.astype(str).str.strip()
    mask = pd.Series(False, index=series.index)
    if getattr(column, "is_text_marker", False):
        mask |= text == "*"
    if not markers:
        return mask
    values = pd.to_numeric(text, errors="coerce")
    # A descriptor may declare "999.9" while the file writes "999.99": the
    # marker is a repeated digit, and the number of repeats is not reliable.
    # Match on the leading digits rather than the exact value.
    return mask | np.logical_or.reduce(
        [np.isclose(values, marker, rtol=0.0, atol=1e-6) for marker in markers]
        + [_repeated_digit_match(values, marker) for marker in markers]
    )


def _repeated_digit_match(values: pd.Series, marker: float) -> pd.Series:
    """Rows whose value is the marker with more or fewer repeated digits.

    ``999.9`` and ``999.99`` are the same "not given" marker written to
    different precision, and the corpus uses both for the same column.
    """
    digits = str(abs(marker)).replace(".", "").rstrip("0")
    if len(set(digits)) != 1:
        return pd.Series(False, index=values.index)
    pattern = rf"^-?{digits[0]}+(\.{digits[0]}+)?$"
    # A float column renders 999 as "999.0", so the trailing ".0" is dropped
    # before matching; an integer column renders it as "999" already.
    text = values.astype(str).str.strip().str.replace(r"\.0+$", "", regex=True)
    return text.str.match(pattern).fillna(False)


def _scaled(series: pd.Series, column_name: str, override: DatasetOverride | None) -> pd.Series:
    """Convert a column to radians using its declared unit."""
    if override is not None and column_name in override.units:
        scale = aliases.angular_unit(override.units[column_name])
    else:
        scale = aliases.angular_unit(column_name)
    # A column may still hold a character marker, e.g. "*" for "not measured";
    # those rows are masked out by the caller, so they only need to be NaN here.
    return pd.to_numeric(series, errors="coerce") * scale


def _epoch_seconds(data: pd.DataFrame, columns) -> pd.Series:
    """Observation epochs as seconds since J2000, on the source's own timescale.

    Delegates to the ported preprocessing module, which routes every encoding
    through TudatPy's ``DateTime`` so the pipeline's notion of an instant is
    Tudat's rather than a reimplementation of it.
    """
    layout = _epoch_layout(data, columns)
    frame = time_formatting.to_seconds_since_j2000(data, layout)
    return frame[time_formatting.EPOCH_COLUMN]


#: A day field with the hour glued on: "22.41451421" is day 22.41451, hour 21.
#: The fraction always carries five decimals, so the trailing two digits are the
#: hour and the rest is the day.
_GLUED_DAY_HOUR = re.compile(r"^(?P<day>\d{1,2}\.\d{5})(?P<hour>\d{2})$")


def _split_glued_day_hour(data: pd.DataFrame, day_column: str) -> pd.DataFrame | None:
    """Separate a day field that carries the hour on its end.

    Returns a frame with the day and hour split out, or ``None`` when the column
    does not have that shape.
    """
    text = data[day_column].astype(str).str.strip()
    match = text.str.extract(_GLUED_DAY_HOUR)
    if match["day"].isna().any():
        return None
    split = data.copy()
    split[day_column] = match["day"].astype(float)
    split["_glued_hour"] = match["hour"].astype(float)
    return split


def _epoch_layout(data: pd.DataFrame, columns):
    """How this dataset encodes its epoch.

    The descriptor's own column descriptions are the authority, because the data
    file has no header for the layout detector to read.
    """
    # "Opposition year code number (1=1874 to 122=1999)" also carries the word
    # "year", but it is the opposition's index, not a calendar year: read as
    # one it dates every row to the first century.  The real column is the one
    # beside it, "Year of observation".
    year = _component(columns, "year", exclude=("opposition", "code"))
    month = _component(columns, "month")
    # The day of the month is written "Day of the moment of observation" or
    # "UTC date of observation (DD.dddddd)", the latter carrying the fraction
    # of a day in place of an hour column.
    day = _component(
        columns, ("day", "date of observation"), exclude=("year", "month")
    )
    if year is not None and month is not None and day is not None:
        hour = _component(columns, ("hour", "hours"), exclude=_COORDINATE_WORDS)
        # A day field may carry the hour on its end, with no hour column of its
        # own; the split is written back into the frame the caller passed.
        if hour is None:
            split = _split_glued_day_hour(data, day)
            if split is not None:
                data[day] = split[day]
                data["_glued_hour"] = split["_glued_hour"]
                hour = "_glued_hour"
        return time_formatting.EpochLayout(
            "calendar",
            {
                "year": year,
                "month": month,
                "day": day,
                "hour": hour,
                "minute": _component(
                    columns, ("minute", "minutes"), exclude=_COORDINATE_WORDS
                ),
                "second": _component(
                    columns,
                    ("second", "seconds"),
                    exclude=_COORDINATE_WORDS + _TIME_CORRECTION_WORDS,
                ),
            },
        )
    epoch_column = _find(columns, _EPOCH)
    if epoch_column is None:
        raise NSDBFormatError("no epoch column found.")
    # The descriptor names the encoding, so pick the role from its wording
    # rather than letting the detector guess from a renamed column.  MJD is
    # tested first because a label may name both: so0005 writes "Julian date in
    # MJD (JD - 2400000.5)", which is a Modified Julian Date, and reading it as
    # a Julian Date puts every epoch 2,400,000 days in the past.
    text = _normalise(epoch_column)
    if "mjd" in text or "modified" in text:
        kind = "mjd"
    elif "julian" in text or "jd" in text:
        kind = "jd"
    elif "iso" in text:
        kind = "iso"
    else:
        kind = "jd"
    # A label may declare a reference the values are counted from, e.g.
    # "Gaia-centric epoch in TCB relative to 2455197.5".  Without it the values
    # read as Julian Dates six thousand years in the past.
    offset = time_formatting._reference_offset_days(epoch_column, data[epoch_column])
    return time_formatting.EpochLayout(kind, {kind: epoch_column}, offset_days=offset)


#: An X or Y column that names the satellite it belongs to, as um0001 does:
#: "X, arcsec, for U5-Miranda (999.99 - the data are absent)".
_WIDE_XY = re.compile(r"^\s*([XY])\s*,.*?for\s+([A-Z]\d+)\s*-\s*([^()]+)", re.IGNORECASE)


def _wide_xy_pairs(columns) -> dict[str, tuple[str, str]]:
    """The X/Y column pair per satellite, for a dataset that holds several.

    A wide dataset puts one row per exposure and one X/Y pair per satellite in
    that row.  Returns ``{designation: (x_column, y_column)}``, empty when the
    dataset is not of that shape.
    """
    pairs: dict[str, dict[str, str]] = {}
    for column in columns:
        match = _WIDE_XY.match(column)
        if match is None:
            continue
        axis, designation, _ = match.groups()
        pairs.setdefault(designation.strip(), {})[axis.upper()] = column
    return {
        designation: (axes["X"], axes["Y"])
        for designation, axes in pairs.items()
        if "X" in axes and "Y" in axes
    }


#: A wide dataset that names the satellite in its own column before each pair,
#: as um0013 does: "Number of first satellite measured", then X and Y.
_WIDE_INDEXED = re.compile(
    r"number of (?:first|second|third|fourth|fifth)\s+satellite", re.IGNORECASE
)


def _melt_indexed_xy(
    data: pd.DataFrame, columns, record: DatasetRecord, override=None
) -> pd.DataFrame | None:
    """One row per satellite, from a dataset that indexes its pairs by column.

    um0013 writes the satellite number in a column of its own, then the X/Y pair
    measured against a shared reference satellite.  Returns ``None`` when the
    dataset is not of that shape.
    """
    index_columns = [column for column in columns if _WIDE_INDEXED.search(column)]
    if len(index_columns) < 2:
        return None
    pairs = []
    for index_column in index_columns:
        position = columns.index(index_column)
        following = columns[position + 1 : position + 3]
        if len(following) < 2:
            continue
        x_column, y_column = following
        if not (_normalise(x_column).startswith("x") and _normalise(y_column).startswith("y")):
            continue
        pairs.append((index_column, x_column, y_column))
    if len(pairs) < 2:
        return None

    reference_column = _component(columns, ("reference satellite", "reference body"))
    by_index = {}
    for key, entry in record.satellites.items():
        name = entry.get("name") or key
        for candidate in (entry.get("index"), entry.get("designation"), name):
            if candidate:
                by_index.setdefault(str(candidate).strip().lower(), name)
        digits = re.sub(r"\D", "", entry.get("index") or entry.get("designation") or "")
        if digits:
            by_index.setdefault(str(int(digits)), name)

    # An override may name a satellite the descriptor's list omits.
    if override is not None and override.satellites:
        by_index.update({str(k).lower(): v for k, v in override.satellites.items()})

    def resolve(value):
        # The index column reads as a float once pandas has coerced it, so "3.0"
        # has to be tried as "3" as well as literally.
        text = str(value).strip()
        if text.endswith(".0"):
            text = text[:-2]
        return by_index.get(text.lower()) or by_index.get(
            str(int(text)) if text.isdigit() else "", text
        )

    shared = [
        column
        for column in columns
        if column not in {c for triple in pairs for c in triple}
        and column != reference_column
    ]
    rows = []
    for index_column, x_column, y_column in pairs:
        block = data[shared].copy()
        block["first_value"] = data[x_column]
        block["second_value"] = data[y_column]
        block["_x_column"] = x_column
        block["_y_column"] = y_column
        block["satellite"] = data[index_column].map(resolve)
        if reference_column is not None:
            block["reference_satellite"] = data[reference_column].map(
                lambda value: resolve(value) if pd.notna(value) else None
            )
        rows.append(block)
    melted = pd.concat(rows, ignore_index=True)
    # A pair the file leaves empty is not an observation.
    melted = melted[melted["satellite"].notna()]
    return melted.reset_index(drop=True)


def _melt_wide_xy(data: pd.DataFrame, columns, record: DatasetRecord) -> pd.DataFrame | None:
    """One row per satellite, from a dataset that holds several per row.

    The epoch and the other shared columns are repeated; the X/Y pair is the
    one belonging to that satellite.  Returns ``None`` when the dataset is not
    of that shape.
    """
    pairs = _wide_xy_pairs(columns)
    if len(pairs) < 2:
        return None
    by_designation = {
        (entry.get("designation") or "").strip(): entry.get("name") or key
        for key, entry in record.satellites.items()
    }
    shared = [column for column in columns if column not in {c for pair in pairs.values() for c in pair}]
    rows = []
    for designation, (x_column, y_column) in pairs.items():
        name = by_designation.get(designation, designation)
        block = data[shared].copy()
        block["first_value"] = data[x_column]
        block["second_value"] = data[y_column]
        block["_x_column"] = x_column
        block["_y_column"] = y_column
        block["satellite"] = name
        rows.append(block)
    return pd.concat(rows, ignore_index=True)


def _find_xy(columns, axis: str) -> str | None:
    """The column whose description starts with ``X`` or ``Y`` as a word.

    The axis must be followed by a delimiter, so ``Y, arcsec`` matches but
    ``Year of the moment`` does not.  A description may also name the axis in
    parentheses after a longer phrase, as pm0016's ``differential X-coordinate
    (X, arcsec)`` does, so a parenthesised axis is accepted as a fallback.
    """
    for column in columns:
        text = _normalise(column)
        # "X, arcsec", "X (arcsec)" and sm0046's "X=Delta(alpha)*cos(delta)".
        if text == axis or (
            text.startswith(axis) and text[len(axis)] in ", (="
        ):
            return column
    for column in columns:
        text = _normalise(column)
        if re.search(rf"\(\s*{axis}\s*[,)]", text):
            return column
    # "X, Y (pos angle, separation)" declares both axes in one label, so the
    # pair is a position angle and a separation rather than two offsets.
    for column in columns:
        text = _normalise(column)
        if text.startswith("x") and "y" in text and "pos" in text:
            return column
    return None


def _component(columns, marker, exclude=()) -> str | None:
    """The column whose description carries ``marker``, or any of several."""
    markers = (marker,) if isinstance(marker, str) else marker
    for column in columns:
        text = _normalise(column)
        if any(candidate in text for candidate in markers) and not any(
            bad in text for bad in exclude
        ):
            return column
    return None


def _sexagesimal(
    data: pd.DataFrame,
    columns,
    markers,
    *,
    scale: float,
    record: DatasetRecord | None = None,
    override: DatasetOverride | None = None,
) -> pd.Series | None:
    """Compose a sexagesimal pair or triple into a single value in radians.

    A source may give only two parts, with the decimals on the second: um0004
    writes "12 33.996" for a right ascension, with no seconds column at all.
    Returns ``None`` when the columns are not present, so the caller can fall
    back to a single-column pair.
    """
    parts = [_component(columns, marker) if marker else None for marker in markers]
    if parts[0] is None or parts[1] is None:
        return None
    # sm0079 writes the sign as a field of its own, "- 0 04 29.006", so the
    # degree column holds nothing but the sign and does not read as a number.
    major = pd.to_numeric(data[parts[0]], errors="coerce")
    middle = pd.to_numeric(data[parts[1]], errors="coerce")
    # A declination between -1 and 0 degrees is written "-00 49 55.7", so the
    # sign lives in the text of the degree field rather than in its value:
    # np.sign(-0.0) is 0.0, and the sign would be lost.  Some files instead
    # write "0 -51 21.7", putting the sign on the minute field, and uo0018
    # writes "00  0 -44.3", putting it on the seconds.  All three are
    # consulted, and a negative in any makes the whole value negative.
    texts = [data[part].astype(str).str.strip() for part in parts if part is not None]
    sign = np.sign(major).replace(0.0, 1.0)
    for text in texts:
        sign = sign.where(~text.str.startswith("-"), -1.0)
    if major.isna().any():
        for text in texts:
            sign = sign.where(~(text == "-"), -1.0)
        major = major.fillna(0.0)
    # A part may carry its own "not given" marker, as sm0069's separation does
    # with -99 minutes and 99.99 seconds.  A marked part is absent, not a
    # measurement, so it contributes nothing and the whole value is absent when
    # the major part is.
    masks = [
        _sentinel_mask(
            data[part],
            _column_for(record, part) if record is not None else _Undeclared(),
            override,
        )
        for part in parts
        if part is not None
    ]
    if parts[2] is None:
        magnitude = major.abs() + middle.abs().where(~masks[1], 0.0) / 60.0
    else:
        minor = pd.to_numeric(data[parts[2]], errors="coerce").fillna(0.0)
        magnitude = (
            major.abs()
            + middle.abs().where(~masks[1], 0.0) / 60.0
            + minor.abs().where(~masks[2], 0.0) / 3600.0
        )
    composed = sign * magnitude * scale
    composed[masks[0]] = NOT_GIVEN
    return composed


def _ra_dec(
    data: pd.DataFrame, columns, override=None, record: DatasetRecord | None = None
) -> tuple[pd.Series, pd.Series] | None:
    """Right ascension and declination, from either a triple or a single column."""
    # One hour of right ascension is 15 degrees; the triple is in hours.
    hour_scale = np.pi / 12.0
    # A dataset may declare its own layout, for the files whose fields do not
    # sit where the descriptor says they do.  A fixed hour covers the files that
    # write the seconds in the minute column and a wrong hour beside them.  It
    # wins over the default markers, which would otherwise match and be wrong.
    if override is not None and override.sexagesimal:
        layout = override.sexagesimal
        ra = _sexagesimal(
            data,
            columns,
            (layout["hour"], layout["minute"], layout.get("second")),
            scale=hour_scale,
            record=record,
            override=override,
        )
        if ra is not None and ("fixed_hour" in layout or "fixed_minute" in layout):
            # The file's own hour and minute are wrong, so they are replaced
            # rather than added to: the field that is right is the one holding
            # the seconds, which the descriptor calls the minute.
            hour_column = _component(columns, layout["hour"])
            minute_column = _component(columns, layout["minute"])
            if hour_column is not None:
                ra = ra - data[hour_column].astype(float) * hour_scale
            if minute_column is not None:
                # The field the descriptor calls the minute holds the seconds,
                # so it is moved to the second place rather than dropped.
                ra = ra - data[minute_column].astype(float) * hour_scale / 60.0
                ra = ra + data[minute_column].astype(float) * hour_scale / 3600.0
            ra = ra + float(layout.get("fixed_hour", 0)) * hour_scale
            ra = ra + float(layout.get("fixed_minute", 0)) * hour_scale / 60.0
        dec = _sexagesimal(
            data,
            columns,
            (layout["degrees"], layout["arcminutes"], layout.get("arcseconds")),
            scale=np.pi / 180.0,
            record=record,
            override=override,
        )
        if ra is not None and dec is not None:
            return ra, dec
    ra = _sexagesimal(
        data, columns, (_HOURS, _MINUTES, _SECONDS), scale=hour_scale,
        record=record, override=override,
    )
    dec = _sexagesimal(
        data, columns, (_DEGREES, _ARCMINUTES, _ARCSECONDS), scale=np.pi / 180.0,
        record=record, override=override,
    )
    if ra is not None and dec is not None:
        return ra, dec
    return None


def format_frame(
    record: DatasetRecord,
    data: pd.DataFrame,
    override: DatasetOverride | None = None,
) -> StandardFrame:
    """Convert a record and its data into a standard frame.

    Args:
        record: The parsed descriptor.
        data: The data file, as read by :func:`_read_data`.
        override: Corrections for this dataset, if any.

    Returns:
        The frame and its metadata.

    Raises:
        NSDBFormatError: If a required column cannot be located.
    """
    if override is not None and not override.is_supported:
        raise NSDBFormatError(f"{record.identifier}: {override.unsupported}")

    # A row that is not a measurement of a body is dropped before anything
    # reads the columns, so no later stage has to know it was there.
    if override is not None and override.drop_rows:
        column, prefixes = override.drop_rows
        source = _find(list(data.columns), (column,))
        if source is not None:
            codes = data[source].astype(str).str.strip()
            dropped = codes.str.startswith(tuple(prefixes))
            if dropped.any():
                data = data.loc[~dropped].reset_index(drop=True)

    parameters = record.informations
    if override is not None and override.coordinate_kind:
        kind = CoordinateKind(override.coordinate_kind)
    else:
        kind = aliases.coordinate_kind(parameters.get("coordinates", ""))
    # A relative measurement is one referred to another body: X/Y offsets,
    # differential RA/Dec, or a position angle and separation.  Only a plain
    # RA/Dec pair is absolute.
    # A relative measurement is one referred to another body: X/Y offsets,
    # differential RA/Dec, or a position angle and separation.  Only a plain
    # RA/Dec pair is absolute.  The label may say "differential", "differences
    # in", or "Delta(R.A.)", so the test is on any of those.
    label = _normalise(parameters.get("coordinates", ""))
    is_differential = any(
        word in label for word in ("differential", "difference", "delta(", "delta (")
    ) or label.startswith("relative")
    observation_type = (
        ObservationType.ABSOLUTE
        if kind is CoordinateKind.RA_DEC and not is_differential
        else ObservationType.RELATIVE
    )
    # A descriptor whose label is a code list names every kind the file holds,
    # so it cannot say whether one kind's rows are absolute.  sm0034's label
    # lists "0 - absolute (alpha, delta), 1 - X, Y, 2 - differential ...",
    # which reads as differential and would leave its absolute rows
    # unprecessed to J2000.
    if override is not None and override.observation_type:
        observation_type = (
            ObservationType.ABSOLUTE
            if override.observation_type.strip().lower().startswith("abs")
            else ObservationType.RELATIVE
        )

    columns = list(data.columns)
    # A wide dataset holds one X/Y pair per satellite in each row; it is melted
    # to one row per satellite before anything else reads the columns.
    melted = _melt_indexed_xy(data, columns, record, override)
    if melted is None:
        melted = _melt_wide_xy(data, columns, record)
    if melted is not None:
        data = melted
        columns = list(data.columns)
    frame = pd.DataFrame(index=data.index)

    if override is not None and override.epoch_column:
        frame["epoch_tdb"] = _epoch_seconds(
            data.rename(columns={override.epoch_column: "JD"}), ["JD"]
        )
    else:
        frame["epoch_tdb"] = _epoch_seconds(data, columns)
    if override is not None and override.epoch_offset_days:
        frame["epoch_tdb"] = frame["epoch_tdb"] + override.epoch_offset_days * 86400.0

    if kind is CoordinateKind.RA_DEC:
        pair = _ra_dec(data, columns, override, record)
        if pair is not None:
            frame["first_value"], frame["second_value"] = pair
        elif override is not None and override.columns:
            # The file names its two value columns by position, not by
            # quantity, so the pair is the two renamed columns.
            first = _find_xy(columns, "x")
            second = _find_xy(columns, "y")
            if first is None or second is None:
                raise NSDBFormatError(
                    f"{record.identifier}: cannot locate the RA/Dec columns among {columns}."
                )
            for target, source in (("first_value", first), ("second_value", second)):
                series = data[source]
                mask = _sentinel_mask(series, _column_for(record, source), override)
                values = _scaled(series, source, override)
                values[mask] = NOT_GIVEN
                frame[target] = values
        else:
            # "delta of right ascension" carries the word "delta", so the
            # declination search must not claim it.
            first = _find(columns, _RA)
            second = _find(columns, _DEC, exclude=("right ascension", "r.a."))
            if first is None or second is None:
                raise NSDBFormatError(
                    f"{record.identifier}: cannot locate the RA/Dec columns among {columns}."
                )
            for target, source in (("first_value", first), ("second_value", second)):
                series = data[source]
                mask = _sentinel_mask(series, _column_for(record, source), override)
                values = _scaled(series, source, override)
                values[mask] = NOT_GIVEN
                frame[target] = values
    elif "first_value" in data.columns and "second_value" in data.columns:
        # Already melted from a wide dataset: the pair is in place, but each
        # satellite's columns carry their own sentinel, so it is applied here.
        for target, source, origin in (
            ("first_value", "first_value", "_x_column"),
            ("second_value", "second_value", "_y_column"),
        ):
            series = data[source]
            # Each satellite's pair carries its own declared sentinel, so the
            # column the value came from is what names it.  The origin varies by
            # row, so it is resolved per row rather than from the first one.
            declared = (
                data[origin] if origin in data.columns else pd.Series(source, index=data.index)
            )
            mask = pd.Series(False, index=data.index)
            for column, positions in declared.groupby(declared).groups.items():
                mask.loc[positions] = _sentinel_mask(
                    series.loc[positions], _column_for(record, column), override
                )
            values = _scaled(
                series, declared.iloc[0] if origin in data.columns else source, override
            )
            values[mask] = NOT_GIVEN
            frame[target] = values
    else:
        if kind is CoordinateKind.POSITION_ANGLE_SEPARATION and override is not None and override.columns:
            # The ESOC catalogue names its two value columns by position, not
            # by quantity, so the position angle and the separation are the
            # two renamed columns rather than anything the description says.
            first = _find_xy(columns, "x")
            second = _find_xy(columns, "y")
        elif kind is CoordinateKind.POSITION_ANGLE_SEPARATION:
            # A descriptor may name a second angle that is not the observable:
            # pm0014 carries the HST's WFC roll angle, "position angle of the
            # HST's V3 axis", beside Charon's own position angle.  The roll
            # angle is an instrument attitude, so it is excluded.
            first = _find(
                columns, _POSITION_ANGLE, exclude=_SEPARATION + ("roll", "axis")
            )
            second = _find(columns, _SEPARATION)
            # Some descriptors split the position angle into degrees and minutes,
            # each with its own sentinel, so the pair has to be composed.
            # "Minutes of P", "P (position angle) arcmin", "P, arcmin", and
            # um0074's "Arcmin of P (position angle) in degrees".
            minutes = _find(
                columns,
                (
                    "minutes of p",
                    "arcmin of p",
                    "position angle) arcmin",
                    "position angle, arcmin",
                ),
                exclude=_SEPARATION,
            )
            if first is not None and minutes is not None:
                first = _compose_position_angle(data, first, minutes, record, override)
            # A separation may be split the same way, as sm0069's "Minutes of
            # arc of separation" and "Seconds of separation" are.
            if second is not None:
                arcminutes = _component(columns, _ARCMINUTES)
                arcseconds = _component(columns, _ARCSECONDS)
                if arcminutes is not None and arcseconds is not None:
                    second = _compose_separation(
                        data, arcminutes, arcseconds, record, override
                    )
        else:
            first = _find_xy(columns, "x")
            second = _find_xy(columns, "y")
        # A position angle may be published on its own, with no separation
        # column at all (um0026, um0028).  That is a one-component dataset, not
        # a broken one, so the missing half is left as the sentinel.
        if first is None and second is None:
            raise NSDBFormatError(
                f"{record.identifier}: cannot locate the {kind.value} columns among {columns}."
            )
        for target, source in (("first_value", first), ("second_value", second)):
            if source is None:
                frame[target] = NOT_GIVEN
                continue
            if isinstance(source, pd.Series):
                # Already in radians, and already carrying the sentinel.
                frame[target] = source
                continue
            series = data[source]
            mask = _sentinel_mask(series, _column_for(record, source), override)
            absent = data.get(f"_absent_{source}")
            if absent is not None:
                mask = mask | absent.to_numpy(dtype=bool)
            values = _scaled(series, source, override)
            values[mask] = NOT_GIVEN
            frame[target] = values

    # A position angle is written in [0, 360) by nearly every source, while the
    # rest of the library keeps angles in [-pi, pi].  Left as it stands, an
    # angle just below north reads as just below 360 degrees and a residual
    # against a model near zero comes out at -360.
    if kind is CoordinateKind.POSITION_ANGLE_SEPARATION:
        angle = frame["first_value"].to_numpy(dtype=float)
        given = np.isfinite(angle) & (angle != NOT_GIVEN)
        frame.loc[given, "first_value"] = np.angle(np.exp(1j * angle[given]))

    frame["data_source"] = "nsdb"
    frame["source_set_id"] = record.identifier
    frame["observatory_code"] = _observatory_column(data, columns, record)
    frame["reference"] = (record.reference or "").split("\n")[0]
    # The descriptor may give a code list rather than a single equinox, as the
    # ESOC catalogue does; the override's own value is what the frame is
    # actually reduced to, so it is what a caller should see.
    frame["original_equinox"] = (
        override.epoch_of_equinox
        if override is not None and override.epoch_of_equinox
        else parameters.get("epoch_of_equinox", "")
    )
    # A file that records the equinox per row has no single equinox to report,
    # and the descriptor's code list is not one: a caller reading it as an
    # equinox name finds nothing it recognises.  The row's own equinox is what
    # the row was reduced from, so that is what the column carries.
    if override is not None and override.row_equinox_column:
        resolved = _row_equinoxes(data, override)
        if resolved is not None and resolved.notna().any():
            frame["original_equinox"] = resolved.fillna(frame["original_equinox"])
    frame["original_reference_frame"] = parameters.get("reference_frame", "")
    frame["original_reduction"] = parameters.get("reduction", "")
    frame["first_unit"] = "rad"
    frame["second_unit"] = "rad"
    # A melted wide dataset already carries the satellite per row.
    if "satellite" in data.columns:
        frame["satellite"] = data["satellite"].to_numpy()
    else:
        frame["satellite"] = _satellite_column(data, columns, record, override)
    # A melted wide dataset already carries the reference body per row.
    if "reference_satellite" in data.columns:
        frame["reference_satellite"] = data["reference_satellite"].to_numpy()
    else:
        frame["reference_satellite"] = _reference_satellite_column(
            data, columns, record, override
        )

    # The ported resolver reads the descriptor's own phrase, because it knows the
    # zone and meridian offsets that a canonical scale name throws away: "Pacific
    # Standard Time" is UT1 - 8 h, not UT1.  An override wins, for the datasets
    # whose descriptor names the wrong observatory's clock.
    raw_scale = parameters.get("time_scale", "")
    if override is not None and override.time_scale:
        raw_scale = override.time_scale
    scale = aliases.time_scale(raw_scale)
    frame["epoch_tdb"] = _to_tdb(
        frame["epoch_tdb"],
        raw_scale or scale,
        record,
        astronomical_day=not (override is not None and override.civil_day),
    )

    equinox = parameters.get("epoch_of_equinox", "")
    if override is not None and override.epoch_of_equinox:
        equinox = override.epoch_of_equinox
    # A differential pair is an offset from a reference body, not a direction,
    # so rotating it as though it were a position would be meaningless.
    if kind is CoordinateKind.RA_DEC and observation_type is ObservationType.ABSOLUTE:
        if override is not None and override.row_equinox_column:
            _precess_rows_to_j2000(frame, data, override)
        else:
            _precess_to_j2000(frame, equinox, parameters.get("reference_frame", ""))

    # A dataset may mix frame centres row by row, as mm0023 does with its
    # geocentric and topocentric rows.  The frame's own centre is then the
    # first row's, and the column carries the one each row belongs to.
    center = _frame_center(parameters.get("center_of_frame", ""), record)
    if override is not None and override.row_center_column:
        source = _find(data.columns, (override.row_center_column,))
        if source is not None:
            codes = data[source].astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
            mapped = codes.map(
                {str(k): v for k, v in override.row_center_centers.items()}
            )
            if mapped.notna().any():
                frame["frame_center"] = mapped.fillna(center.value)
                first = mapped.dropna().iloc[0]
                center = FrameCenter(first)

    satellite = next(iter(record.satellites), "")
    return StandardFrame(
        data=frame,
        observation_type=observation_type,
        coordinate_kind=kind,
        frame_center=center,
        reference_frame=aliases.reference_frame(parameters.get("reference_frame", "")),
        time_scale=scale,
        satellite=satellite,
        reference_body=_reference_body(parameters.get("relative_to", ""), record),
        position_angle_reversed=bool(
            override is not None and override.position_angle_reversed
        ),
        unsigned_offsets=bool(override is not None and override.unsigned_offsets),
    )


def _row_equinoxes(
    data: pd.DataFrame, override: DatasetOverride
) -> pd.Series | None:
    """The equinox each row was reduced to, as the override resolves it.

    The file's own equinox code is not always trustworthy: sm0035 writes 0
    (B1950) on every station-136 row, but four of the five references those
    rows cite are reduced to the equinox of date.  A second key column, keyed
    on the reference code, therefore wins where it has an entry, and the
    equinox code decides the rest.
    """
    resolved: pd.Series | None = None
    if override.row_equinoxes_by_column:
        source = _find(data.columns, (override.row_equinoxes_by_column,))
        if source is not None:
            codes = _codes(data[source])
            resolved = codes.map(
                {str(k): v for k, v in override.row_equinoxes_by.items()}
            )
    source = _find(data.columns, (override.row_equinox_column,))
    if source is not None:
        codes = _codes(data[source])
        mapped = codes.map(
            {str(k): v for k, v in (override.row_equinoxes or {}).items()}
        )
        resolved = mapped if resolved is None else resolved.fillna(mapped)
    return resolved


def _codes(column: pd.Series) -> pd.Series:
    """A code column as stripped strings, with a trailing ``.0`` removed."""
    return column.astype(str).str.strip().str.replace(r"\.0$", "", regex=True)


def _precess_rows_to_j2000(
    frame: pd.DataFrame,
    data: pd.DataFrame,
    override: DatasetOverride,
) -> None:
    """Precess each row from its own equinox, when the file records one per row.

    mm0023 mixes B1950 and J2000 rows in one file, so a single equinox for the
    whole frame would rotate half of them by the wrong amount.  A file may write
    a code rather than a name, which the override's maps translate.
    """
    equinoxes = _row_equinoxes(data, override)
    if equinoxes is None:
        return
    for equinox, positions in equinoxes.groupby(equinoxes).groups.items():
        subset = frame.loc[positions]
        ra = subset["first_value"].to_numpy(dtype=float)
        dec = subset["second_value"].to_numpy(dtype=float)
        given = np.isfinite(ra) & np.isfinite(dec) & (ra != NOT_GIVEN) & (dec != NOT_GIVEN)
        if not given.any():
            continue
        try:
            rotated_ra, rotated_dec = precession.precess_radec(
                ra[given],
                dec[given],
                from_equinox=equinox,
                epoch_tdb=subset["epoch_tdb"].to_numpy(dtype=float)[given],
            )
        except (ValueError, KeyError):
            continue
        frame.loc[subset.index[given], "first_value"] = rotated_ra
        frame.loc[subset.index[given], "second_value"] = rotated_dec


def _frame_center(value: str, record: DatasetRecord) -> FrameCenter:
    """The frame centre, corrected when the descriptor's own station is a spacecraft.

    ui0001 declares a topocentre but names HST as its only observatory, with no
    MPC code: the positions are measured from a spacecraft, not from a point on
    the Earth's surface, and a caller that trusted the label would place a
    ground station that never existed.  Pluto's descriptors give HST the code
    250, which is not an MPC observatory either, so the name decides.
    """
    center = aliases.frame_center(value)
    if center is FrameCenter.TOPOCENTRIC and record.observatories:
        names = " ".join((entry.get("name") or "") for entry in record.observatories)
        if re.search(r"hst|hubble|space ?craft|gaia", names, re.IGNORECASE):
            return FrameCenter.SPACECRAFT
    return center


def _to_tdb(
    epochs: pd.Series,
    scale: str,
    record: DatasetRecord,
    astronomical_day: bool = True,
) -> pd.Series:
    """Carry epochs from the source's timescale to TDB.

    The epochs leaving :func:`_epoch_seconds` are on whatever scale the
    descriptor declared, so this is where UTC, UT1, TAI and the local mean times
    are actually applied.  A scale the ported resolver cannot place is left
    alone rather than guessed at.

    ``astronomical_day`` decides whether a pre-1925 epoch is read as a
    noon-to-noon astronomical date, which is twelve hours later than the same
    digits read as a civil date.  That is a property of the *source*, not of the
    timescale: a catalogue that re-reduced nineteenth-century observations into
    a modern file writes civil dates, while a file transcribed from the
    nineteenth-century publications writes astronomical ones.
    """
    try:
        converted = time_scales.to_tdb_seconds_since_j2000(
            epochs.to_numpy(dtype=float),
            scale,
            observatory_code=record.primary_observatory_code,
            allow_pre_1925_shift=astronomical_day,
        )
    except (ValueError, KeyError):
        return epochs
    return pd.Series(converted, index=epochs.index)


def _precess_to_j2000(
    frame: pd.DataFrame, equinox: str, reference_frame: str = ""
) -> None:
    """Reorient an RA/Dec pair from the source's equinox to J2000, in place.

    Only an RA/Dec pair is rotated.  A position angle is measured from the
    reference frame's north pole, so its pole is part of the measurement's
    definition rather than a later correction, and the caller sets it through the
    observable's ancillary settings.  A tangent-plane X/Y offset needs the
    reference body's direction at each epoch, which the reader does not have.

    An ``apparent`` direction in the equinox of date is a *true* of-date one:
    the descriptor's two fields are independent, and "apparent" says aberration
    is included while "of date" says the axes are the mean equinox.  A meridian
    circle measures against the true equator, so the nutation is in the numbers
    and has to come out with the precession.  Read as mean of date, the nutation
    is left in the residual, where it is a sinusoid of up to 18 arcsec with the
    18.6-year period of the lunar node: ``sm0052``'s right ascension correlates
    +0.94 with the nutation in longitude, and reading it as true of date halves
    the rms and removes the drift.

    Rows marked "not given" are left alone: the sentinel is not an angle, and
    rotating it would turn it into a plausible-looking number.
    """
    if reference_frame.strip().lower().startswith("apparent"):
        equinox = _true_of_date(equinox)
    ra = frame["first_value"].to_numpy(dtype=float)
    dec = frame["second_value"].to_numpy(dtype=float)
    given = np.isfinite(ra) & np.isfinite(dec) & (ra != NOT_GIVEN) & (dec != NOT_GIVEN)
    if not given.any():
        return
    try:
        rotated_ra, rotated_dec = precession.precess_radec(
            ra[given],
            dec[given],
            from_equinox=equinox,
            epoch_tdb=frame["epoch_tdb"].to_numpy(dtype=float)[given],
        )
    except (ValueError, KeyError):
        # An equinox the vocabulary cannot place is left as the source wrote it,
        # rather than guessed at.
        return
    frame.loc[given, "first_value"] = rotated_ra
    frame.loc[given, "second_value"] = rotated_dec


def _true_of_date(equinox: str) -> str:
    """The true-of-date label for an equinox that names the mean equinox of date.

    A fixed equinox is already unambiguous and is returned unchanged: only the
    of-date family has a mean and a true form to choose between.
    """
    if precession.parse_equinox(equinox).system is precession.EquinoxSystem.OF_DATE:
        return "true of date"
    return equinox


def _compose_position_angle(data, degrees, minutes, record, override):
    """Fold a degrees/minutes position angle into one column, in radians.

    Only the degrees carry the "not given" marker.  A sentinel in the minutes
    means the angle has no fractional part, not that it is absent: ``264 99`` is
    264 degrees exactly.
    """
    deg = data[degrees].astype(float)
    mins = data[minutes].astype(float)
    deg_sentinel = _sentinel_mask(deg, _column_for(record, degrees), override)
    min_sentinel = _sentinel_mask(mins, _column_for(record, minutes), override)
    composed = (deg + mins.where(~min_sentinel, 0.0) / 60.0) * (np.pi / 180.0)
    composed[deg_sentinel] = NOT_GIVEN
    return composed


class _Undeclared:
    """A column the descriptor does not declare, so it carries no sentinel."""

    sentinel = None
    is_text_marker = False


def _compose_separation(data, arcminutes, arcseconds, record, override):
    """Fold an arcminutes/arcseconds separation into one column, in radians.

    Each part carries its own "not given" marker, so a marked part contributes
    nothing and a marked major part makes the whole value absent.
    """
    minutes = pd.to_numeric(data[arcminutes], errors="coerce")
    seconds = pd.to_numeric(data[arcseconds], errors="coerce")
    min_sentinel = _sentinel_mask(
        minutes, _column_for(record, arcminutes), override
    )
    sec_sentinel = _sentinel_mask(
        seconds, _column_for(record, arcseconds), override
    )
    composed = (
        minutes.abs().where(~min_sentinel, 0.0) * 60.0
        + seconds.abs().where(~sec_sentinel, 0.0)
    ) * (np.pi / 180.0 / 3600.0)
    composed[min_sentinel & sec_sentinel] = NOT_GIVEN
    return composed


def _column_for(record: DatasetRecord, name: str):
    """The declared column whose description matches ``name``."""
    for column in record.format_columns:
        if column.description == name:
            return column
    return _Undeclared()


def _satellite_column(
    data: pd.DataFrame, columns, record: DatasetRecord, override=None
) -> pd.Series:
    """The satellite each row belongs to, from the ``N sat`` index column.

    A dataset may mix several satellites, so the descriptor's satellite list is
    only a legend; the row's own index says which one it is.  The index is
    matched against the leading number of each entry, and against the
    designation as a fallback.  A dataset with a single satellite needs no
    column, and one whose index cannot be placed keeps the first name.

    An override's ``satellites`` map wins over the descriptor, for the datasets
    whose list is wrong or truncated.
    """
    # A dataset whose rows name their own body and reference overrides the
    # descriptor's list entirely: the ESOC catalogue stores three different
    # pairs in one file, keyed by a code column.
    if override is not None and override.row_body_column and override.row_body_pairs:
        source = _find(columns, (override.row_body_column,))
        if source is not None:
            codes = (
                data[source]
                .astype(str)
                .str.strip()
                .str.replace(r"\.0$", "", regex=True)
            )
            pairs = codes.map(
                {str(k): v for k, v in override.row_body_pairs.items()}
            )
            return pairs.map(
                lambda pair: aliases.satellite_name(pair[0]) if isinstance(pair, tuple) else ""
            ).astype(object)

    names = list(record.satellites)
    if not names and not (override is not None and override.satellites):
        return pd.Series("", index=data.index, dtype=object)

    index_column = _component(
        columns,
        (
            "n sat",
            "number of satellite",
            "index of satellite",
            "satellite's index",
            "observed satellite number",
        ),
    )
    if index_column is None:
        return pd.Series(
            aliases.satellite_name(names[0]) if names else "",
            index=data.index,
            dtype=object,
        )
    if len(names) == 1 and not (override is not None and override.satellites):
        return pd.Series(aliases.satellite_name(names[0]), index=data.index, dtype=object)

    lookup = {}
    for key, entry in record.satellites.items():
        name = entry.get("name") or key
        # The row's own index is the primary key, so it is registered first and
        # never shadowed by a designation: uo0009's "16 - U16-Caliban" would
        # otherwise register "16" from the designation before the index.
        index = entry.get("index")
        if index:
            lookup.setdefault(str(int(index)) if index.isdigit() else index, name)
        for candidate in (entry.get("designation"), name):
            if candidate:
                lookup.setdefault(str(candidate).strip().lower(), name)
        # The index column may drop leading zeros, e.g. "01" for "1".
        for candidate in (entry.get("designation"),):
            digits = re.sub(r"\D", "", candidate or "")
            if digits:
                lookup.setdefault(str(int(digits)), name)

    raw = data[index_column].astype(str).str.strip()
    if override is not None and override.satellites:
        # The override names only the indices the descriptor gets wrong, so the
        # rest still come from the descriptor's own list.
        corrected = raw.map(override.satellites)
        if corrected.notna().any():
            resolved = corrected.fillna(raw.str.lower().map(lookup))
            return (
                resolved.fillna(names[0] if names else "")
                .map(aliases.satellite_name)
                .astype(object)
            )
    resolved = raw.str.lower().map(lookup)
    if resolved.isna().all():
        resolved = raw.map(lambda value: lookup.get(str(int(value)) if value.isdigit() else ""))
    # An index the descriptor's list does not name is the planet itself, not the
    # first satellite: um0007 writes "0 for Uranus" and lists only U1-U5, so
    # falling back to the first name would model 1,729 Uranian positions as
    # Ariel.  A dataset whose index is simply unplaceable keeps the first name.
    planet = _planet_name(record)
    if planet:
        resolved = resolved.fillna(
            raw.map(lambda value: planet if value.strip() in _PLANET_INDEX_CODES else "")
        )
    return resolved.fillna(names[0] if names else "").map(aliases.satellite_name).astype(object)


#: Index codes a descriptor uses for the planet rather than a satellite.
_PLANET_INDEX_CODES = frozenset({"0", "00", "-1", ""})


def _planet_name(record: DatasetRecord) -> str:
    """The planet a descriptor's rows are measured from, or ``""``."""
    planet = record.planet
    if not planet:
        return ""
    return aliases.satellite_name(planet.get("name") or "")


def _observatory_column(
    data: pd.DataFrame, columns, record: DatasetRecord
) -> pd.Series:
    """The observatory code each row was measured from.

    A dataset may be measured from more than one station, and says which in a
    per-row code column: um0030 uses both 711 and 703, and nm1035 spans eleven
    sites.  The descriptor's observatory list is only a legend, so the row's own
    code wins; a dataset with no such column uses the first listed observatory.
    """
    default = record.primary_observatory_code or ""
    column = _component(
        columns,
        (
            "n obs",
            "observatory code",
            "code of observatory",
            "number of observatory",
            # mm0023 names the column "Observatory (MPC code)", and the ESOC
            # files "Observatory N"; both are the station, not the observer.
            "observatory (mpc code)",
            "observatory n",
        ),
        # um0034's plate identifier names the observatory in its description but
        # holds a plate label such as "P34", not a code.
        exclude=("plate", "identificator", "identifier"),
    )
    if column is None:
        return pd.Series(default, index=data.index, dtype=object)
    raw = data[column].astype(str).str.strip()
    return raw.where(raw.str.fullmatch(r"[A-Z]?\d+"), default).astype(object)


#: "U4 - Oberon : 2598" or "Uranus: 113, Titania: 39" in the "relative to" field.
_RELATIVE_TO = re.compile(r"([A-Z]\d+)\s*-\s*([A-Za-z][A-Za-z ]*?)\s*(?::|,|$)")


def _reference_body(relative_to: str, record: DatasetRecord) -> str:
    """The body a relative dataset is measured against.

    The descriptor's "relative to" field names it: "U4 - Oberon" means every
    measurement is against Oberon, while "Uranus: 113, Titania: 39" means the
    reference varies and the data file's own column says which.  A dataset with
    no such field is measured against the planet.
    """
    planet = record.planet["name"] if record.planet else ""
    text = (relative_to or "").strip()
    if not text:
        return planet
    # "planet, U4-Oberon" names two references, so the per-row column decides
    # which applies; only a single named reference is the default for every row.
    if "planet" in text.lower():
        return planet
    matches = _RELATIVE_TO.findall(text)
    if len(matches) == 1:
        return matches[0][1].strip()
    # Several references, or none recognised: the per-row column decides.
    return planet


def _reference_satellite_column(
    data: pd.DataFrame, columns, record: DatasetRecord, override=None
) -> pd.Series:
    """The body each row's measurement is referred to.

    A relative dataset may measure against the planet or against another
    satellite, and says which in a reference column: um0043 writes 0 for Uranus
    and 1-5 for the satellites.  A dataset with no such column is referred to
    the planet throughout.
    """
    # A dataset whose rows name their own body and reference overrides the
    # descriptor's list entirely.
    if override is not None and override.row_body_column and override.row_body_pairs:
        source = _find(columns, (override.row_body_column,))
        if source is not None:
            codes = (
                data[source]
                .astype(str)
                .str.strip()
                .str.replace(r"\.0$", "", regex=True)
            )
            pairs = codes.map(
                {str(k): v for k, v in override.row_body_pairs.items()}
            )
            return pairs.map(
                lambda pair: aliases.satellite_name(pair[1]) if isinstance(pair, tuple) else ""
            ).astype(object)

    # The descriptor's "relative to" field names the reference when it is the
    # same for every row; the data file's own column overrides it when it varies.
    default = _reference_body(record.informations.get("relative_to", ""), record)
    column = _component(
        columns, ("reference satellite", "reference body", "ref.")
    )
    if column is None:
        return pd.Series(default, index=data.index, dtype=object)

    lookup = {}
    for key, entry in record.satellites.items():
        name = entry.get("name") or key
        for candidate in (entry.get("index"), entry.get("designation"), name):
            if candidate:
                lookup.setdefault(str(candidate).strip().lower(), name)
        digits = re.sub(r"\D", "", entry.get("index") or entry.get("designation") or "")
        if digits:
            lookup.setdefault(str(int(digits)), name)
    if override is not None and override.satellites:
        lookup.update({str(k).lower(): v for k, v in override.satellites.items()})

    raw = data[column].astype(str).str.strip()
    resolved = raw.str.lower().map(lookup)
    if resolved.isna().any():
        resolved = resolved.fillna(raw.map(lambda v: lookup.get(str(int(v)) if v.isdigit() else "")))
    # Index 0 is the planet itself.
    resolved = resolved.where(raw != "0", default)
    return resolved.fillna(default).map(aliases.satellite_name).astype(object)


def read_frame(
    record: DatasetRecord,
    data_path: str | Path,
    override: DatasetOverride | None = None,
) -> StandardFrame:
    """Read a data file and convert it in one step.

    A dataset whose rows carry their own type code is split by it: each kind is
    formatted on its own and the results are concatenated, with a
    ``coordinate_kind`` column recording which kind each row is.  The frame's
    own ``coordinate_kind`` is then the kind of the first group, and a caller
    that needs one kind filters on the column.
    """
    data = _read_data(Path(data_path), record, override)
    if override is not None and override.row_type_column and override.row_type_kinds:
        return _format_by_row_type(record, data, override)
    return format_frame(record, data, override)


def _format_by_row_type(
    record: DatasetRecord, data: pd.DataFrame, override: DatasetOverride
) -> StandardFrame:
    """Format a dataset whose rows carry their own observable type.

    The ESOC catalogue stores separation/position angle, X/Y offsets and
    differential RA/Dec in the same two value columns, with a type code saying
    which each row is.  Each kind is formatted separately, because the columns
    mean different things, and the results are stacked.
    """
    column = _find(data.columns, (override.row_type_column,))
    if column is None:
        raise NSDBFormatError(
            f"{record.identifier}: the row-type column "
            f"{override.row_type_column!r} is not in the file."
        )
    data = data.reset_index(drop=True)
    codes = (
        data[column]
        .astype(str)
        .str.strip()
        .str.replace(r"\.0$", "", regex=True)
        .to_numpy()
    )
    frames = []
    for code, kind in override.row_type_kinds.items():
        subset = data[codes == str(code)].reset_index(drop=True)
        if subset.empty:
            continue
        # The type column is not a measurement, so it is dropped before the
        # kind-specific reader sees the columns.
        subset = subset.drop(columns=[column]).reset_index(drop=True)
        if override.presence_columns:
            # A value the file marks absent is not a measurement, so it is
            # replaced with the sentinel before the kind-specific reader runs.
            # The flags are in the file's own column order, so they are read
            # before any swap, which is what keeps each beside its own value.
            subset = subset.copy()
            for value_name, flag_name in zip(
                ("X, arcsec", "Y, arcsec"), override.presence_columns
            ):
                flag = _find(subset.columns, (flag_name,))
                if flag is None:
                    continue
                absent = subset[flag].astype(str).str.strip().isin({"0", "0.0"})
                # The value is scaled on the way out, so the sentinel is
                # recorded in a flag column rather than written into the raw
                # value, where it would be scaled along with the measurements.
                subset[f"_absent_{value_name}"] = absent
        if override.swap_values and kind == "position_angle_separation":
            # The two value columns are in the opposite order to the declared
            # one, so their contents are exchanged before the kind-specific
            # reader runs.  Only the separation/position-angle rows are
            # affected: the X/Y and differential RA/Dec rows already write
            # their two components in the declared order.  The absence flags
            # travel with their values.
            subset = subset.copy()
            for left, right in (
                ("X, arcsec", "Y, arcsec"),
                ("_absent_X, arcsec", "_absent_Y, arcsec"),
            ):
                if left in subset.columns and right in subset.columns:
                    subset[left], subset[right] = (
                        subset[right].copy(),
                        subset[left].copy(),
                    )
        if kind == "position_angle_separation" and (
            override.position_angle_offset or override.position_angle_offset_column
        ):
            # The offset belongs to the position angle, which is the first value
            # column once the swap has run.  A separation-only row leaves that
            # column absent, so it is left alone.
            angle = subset["X, arcsec"].to_numpy(dtype=float)
            offset = np.full(len(subset), override.position_angle_offset)
            if override.position_angle_offset_column:
                source = _find(subset.columns, (override.position_angle_offset_column,))
                if source is not None:
                    row_codes = (
                        subset[source]
                        .astype(str)
                        .str.strip()
                        .str.replace(r"\.0$", "", regex=True)
                    )
                    offset = row_codes.map(
                        {
                            str(k): v
                            for k, v in override.position_angle_offsets.items()
                        }
                    ).fillna(0.0).to_numpy(dtype=float)
            # A row that carries only a separation leaves the position angle
            # absent, and shifting the separation by 180 degrees would be
            # nonsense, so the offset is applied where the angle is present.
            # The column is still in the source's own unit, so the offset is
            # added in that unit rather than in radians.
            present = subset["_absent_Y, arcsec"].to_numpy(dtype=bool)
            subset = subset.copy()
            subset["X, arcsec"] = np.where(present, angle + offset, angle)
        # The columns are already renamed and swapped, so the kind-specific
        # reader must not apply the rename again.
        # The unit override applies to the position angle only, so it is
        # dropped for the other kinds, whose columns are arcseconds.
        # A file may change the unit with the row's type, as the
        # Strugnell-Taylor catalogue does: an absolute position is in degrees
        # and every other type in arcseconds, in the same two columns.
        units = dict(override.units) if kind == "position_angle_separation" else {}
        if override.row_unit_column and override.row_units:
            unit = override.row_units.get(str(code))
            if unit:
                units["X, arcsec"] = unit
                units["Y, arcsec"] = unit
            # A position angle is in degrees beside a separation in arcseconds,
            # so the two columns of one row take different units.
            angle_unit = override.row_angle_units.get(str(code))
            if angle_unit:
                units["X, arcsec"] = angle_unit
            # A differential pair may take a different unit in each column: the
            # Strugnell-Taylor catalogue writes a type-2 right-ascension
            # difference in seconds of time beside a declination difference in
            # arcseconds, so the first column is fifteen times the second.
            first_unit = override.row_first_units.get(str(code))
            if first_unit:
                units["X, arcsec"] = first_unit
        kind_override = replace(
            override,
            coordinate_kind=kind,
            row_type_column=None,
            units=units,
            # The descriptor's label is a code list naming every kind the file
            # holds, so it cannot say whether this kind's rows are absolute.
            # sm0034's lists "0 - absolute (alpha, delta), 1 - X, Y, 2 -
            # differential ...", which reads as differential and would leave
            # its absolute rows unprecessed to J2000.
            observation_type=(
                "absolute"
                if str(code) in override.row_type_absolute
                else "relative"
            ),
        )
        frame = format_frame(record, subset, kind_override)
        frame.data["coordinate_kind"] = kind
        # A file may mix absolute positions with offsets from the reference
        # body, and the descriptor's own label is a code list that names both,
        # so the type is recorded per row rather than taken from the first.
        if override.row_type_absolute:
            absolute = str(code) in override.row_type_absolute
            frame.data["observation_type"] = (
                ObservationType.ABSOLUTE if absolute else ObservationType.RELATIVE
            )
        frames.append(frame)
    if not frames:
        raise NSDBFormatError(
            f"{record.identifier}: no row carries a type code in "
            f"{sorted(override.row_type_kinds)}."
        )
    first = frames[0]
    merged = pd.concat([frame.data for frame in frames], ignore_index=True)
    return replace(first, data=merged)
