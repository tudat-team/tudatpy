"""Conversion of a parsed descriptor and its data file into a standard frame.

Units are radians and TDB seconds since J2000.  Every decision that could be
wrong is either an alias lookup (which raises on an unknown value) or an
override (which is recorded in a file), never a silent guess.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .corrections import aliases
from .corrections.overrides import DatasetOverride
from .errors import NSDBFormatError
from .frame import (
    NOT_GIVEN,
    CoordinateKind,
    ObservationType,
    StandardFrame,
)
from .parser import DatasetRecord

#: Column-name fragments that identify each quantity.
_RA = ("right ascension", "alpha")
_DEC = ("declination", "delta")
_EPOCH = ("epoch", "date", "jd", "mjd", "year")
_POSITION_ANGLE = ("position angle",)
_SEPARATION = ("separation", "distance")

#: Sexagesimal component markers, matched against the parenthesised unit in a
#: column description such as ``Hour of right ascension (alpha, h)``.  The
#: declination markers are matched on the unit symbol alone because the
#: descriptors write ``(delta, '  )`` with inconsistent spacing.
_HOURS = "alpha, h"
_MINUTES = "alpha, m"
_SECONDS = "alpha, s"
_DEGREES = "delta, deg"
_ARCMINUTES = "delta, '"
#: The arcsecond is written as two apostrophes or as a double quote.
_ARCSECONDS = ("delta, ''", 'delta, "')


def _normalise(name: object) -> str:
    return re.sub(r"\s+", " ", str(name).strip().lower())


def _find(columns, needles, *, exclude=()) -> str | None:
    """First column whose name contains one of ``needles`` and none of ``exclude``."""
    for column in columns:
        text = _normalise(column)
        if any(needle in text for needle in needles) and not any(bad in text for bad in exclude):
            return column
    return None


def _read_data(path: Path, record: DatasetRecord) -> pd.DataFrame:
    """Read the data file, honouring declared byte spans when present."""
    if record.is_fixed_width:
        spans = [(column.start, column.end) for column in record.format_columns]
        names = [column.description for column in record.format_columns]
        return pd.read_fwf(path, colspecs=spans, names=names, header=None)

    names = _unique_names(record)
    # Read as text first: a handful of files use a comma as the decimal separator
    # or a semicolon inside a sexagesimal field, and pandas would otherwise infer
    # a numeric dtype and fail on those rows.
    frame = pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        comment="#",
        dtype=str,
        engine="python",
    )
    # Some descriptors under-declare the format: the file carries a trailing
    # filter or band column that the Format section never mentions.  Name the
    # extras rather than letting them land in the last declared column, and leave
    # them as text since nothing declares their type.
    declared = len(names)
    if frame.shape[1] > declared:
        frame.columns = names + [f"_extra_{i}" for i in range(frame.shape[1] - declared)]
    else:
        frame.columns = names[: frame.shape[1]]
    for column in frame.columns[:declared]:
        frame[column] = _to_numeric(frame[column])
    return frame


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
    return numeric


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
    """Rows holding the "not given" marker for this column."""
    declared = column.sentinel
    if override is not None and override.sentinel is not None:
        declared = override.sentinel.observed
    if declared is None:
        return pd.Series(False, index=series.index)
    return np.isclose(series.astype(float), declared, rtol=0.0, atol=1e-6)


def _scaled(series: pd.Series, column_name: str, override: DatasetOverride | None) -> pd.Series:
    """Convert a column to radians using its declared unit."""
    if override is not None and column_name in override.units:
        scale = aliases.angular_unit(override.units[column_name])
    else:
        scale = aliases.angular_unit(column_name)
    return series.astype(float) * scale


#: Julian date of J2000.0, and the reference of the Gaia-style day count.
_JD_J2000 = 2451545.0
_JD_GAIA_REFERENCE = 2455197.5


def _epoch_seconds(series: pd.Series, description: str = "") -> pd.Series:
    """A single epoch column to TDB seconds since J2000.

    Three encodings occur: a decimal year, a Julian date, and a day count
    relative to a stated reference.  The magnitude decides which, because the
    descriptor's wording is not reliable enough to key on.
    """
    values = pd.to_numeric(series, errors="coerce").astype(float)
    finite = values.dropna()
    if finite.empty:
        return values
    typical = float(finite.iloc[0])
    if 1.0e6 < typical < 1.0e7:
        return (values - _JD_J2000) * 86400.0
    if abs(typical) < 1.0e5 and "2455197" in description:
        return (values - (_JD_GAIA_REFERENCE - _JD_J2000)) * 86400.0
    return (values - 2000.0) * 365.25 * 86400.0


def _epoch_from_calendar(data: pd.DataFrame, columns) -> pd.Series | None:
    """Compose year, month and day-of-month into TDB seconds since J2000.

    Returns ``None`` when the three columns are not all present, so the caller can
    fall back to a single decimal-year column.
    """
    year = _component(columns, "year")
    month = _component(columns, "month")
    day = _component(columns, "day")
    if year is None or month is None or day is None:
        return None
    # The day carries the time of day as a fraction, so it must not be truncated.
    day_of_month = pd.to_numeric(data[day], errors="coerce")
    stamps = pd.to_datetime(
        {
            "year": pd.to_numeric(data[year], errors="coerce").astype("Int64"),
            "month": pd.to_numeric(data[month], errors="coerce").astype("Int64"),
            "day": 1,
        },
        errors="coerce",
    )
    # J2000 is noon, not midnight: using midnight here offsets every epoch by
    # half a day, which shows up as a diurnal signal in the residuals.
    seconds = (
        stamps - pd.Timestamp("2000-01-01T12:00:00")
    ).dt.total_seconds() + (day_of_month - 1) * 86400.0
    return seconds + _time_of_day(data, columns)


def _time_of_day(data: pd.DataFrame, columns) -> pd.Series:
    """Seconds into the day from separate hour, minute and second columns.

    Many descriptors give the time of day as three columns rather than as a
    fraction of the day.  Ignoring them puts every observation of a night at
    midnight, which shows up as a diurnal signal in the residuals.
    """
    # Descriptors write "hour" and "hours", "minute" and "min" interchangeably.
    hour = _component(columns, ("hour", "hours"))
    minute = _component(columns, ("minute", "min"))
    second = _component(columns, ("second", "sec"))
    if hour is None:
        return pd.Series(0.0, index=data.index)
    # A decimal hour with no minute column is the whole time of day.
    if minute is None:
        return pd.to_numeric(data[hour], errors="coerce").fillna(0.0) * 3600.0
    # The seconds are often folded into a decimal minute instead of being a
    # column of their own, so they are optional.
    seconds = (
        pd.to_numeric(data[second], errors="coerce").fillna(0.0)
        if second is not None
        else 0.0
    )
    return (
        pd.to_numeric(data[hour], errors="coerce").fillna(0.0) * 3600.0
        + pd.to_numeric(data[minute], errors="coerce").fillna(0.0) * 60.0
        + seconds
    )


def _find_xy(columns, axis: str) -> str | None:
    """The column whose description starts with ``X`` or ``Y`` as a word.

    The axis must be followed by a delimiter, so ``Y, arcsec`` matches but
    ``Year of the moment`` does not.
    """
    for column in columns:
        text = _normalise(column)
        if text == axis or (text.startswith(axis) and text[len(axis)] in ", ("):
            return column
    return None


def _component(columns, marker) -> str | None:
    """The column whose description carries ``marker``, or any of several."""
    markers = (marker,) if isinstance(marker, str) else marker
    for column in columns:
        text = _normalise(column)
        if any(candidate in text for candidate in markers):
            return column
    return None


def _sexagesimal(data: pd.DataFrame, columns, markers, *, scale: float) -> pd.Series | None:
    """Compose a sexagesimal triple into a single value in radians.

    Returns ``None`` when the columns are not present, so the caller can fall back
    to a single-column pair.
    """
    parts = [_component(columns, marker) for marker in markers]
    if any(part is None for part in parts):
        return None
    major, middle, minor = (data[part].astype(float) for part in parts)
    sign = np.sign(major).replace(0.0, 1.0)
    magnitude = major.abs() + middle / 60.0 + minor / 3600.0
    return sign * magnitude * scale


def _ra_dec(data: pd.DataFrame, columns) -> tuple[pd.Series, pd.Series] | None:
    """Right ascension and declination, from either a triple or a single column."""
    # One hour of right ascension is 15 degrees; the triple is in hours.
    hour_scale = np.pi / 12.0
    ra = _sexagesimal(data, columns, (_HOURS, _MINUTES, _SECONDS), scale=hour_scale)
    dec = _sexagesimal(data, columns, (_DEGREES, _ARCMINUTES, _ARCSECONDS), scale=np.pi / 180.0)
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

    parameters = record.informations
    kind = aliases.coordinate_kind(parameters.get("coordinates", ""))
    # A relative measurement is one referred to another body: X/Y offsets,
    # differential RA/Dec, or a position angle and separation.  Only a plain
    # RA/Dec pair is absolute.
    observation_type = (
        ObservationType.ABSOLUTE
        if kind is CoordinateKind.RA_DEC
        and "differential" not in _normalise(parameters.get("coordinates", ""))
        else ObservationType.RELATIVE
    )

    columns = list(data.columns)
    frame = pd.DataFrame(index=data.index)

    if override is not None and override.epoch_column:
        frame["epoch_tdb"] = _epoch_seconds(data[override.epoch_column])
    else:
        calendar = _epoch_from_calendar(data, columns)
        if calendar is not None:
            frame["epoch_tdb"] = calendar
        else:
            epoch_column = _find(columns, _EPOCH)
            if epoch_column is None:
                raise NSDBFormatError(f"{record.identifier}: no epoch column found.")
            frame["epoch_tdb"] = _epoch_seconds(
                data[epoch_column], str(epoch_column)
            )

    if kind is CoordinateKind.RA_DEC:
        pair = _ra_dec(data, columns)
        if pair is not None:
            frame["first_value"], frame["second_value"] = pair
        else:
            first, second = _find(columns, _RA), _find(columns, _DEC)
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
        if kind is CoordinateKind.POSITION_ANGLE_SEPARATION:
            first = _find(columns, _POSITION_ANGLE, exclude=_SEPARATION)
            second = _find(columns, _SEPARATION)
        else:
            first = _find_xy(columns, "x")
            second = _find_xy(columns, "y")
        if first is None or second is None:
            raise NSDBFormatError(
                f"{record.identifier}: cannot locate the {kind.value} columns among {columns}."
            )
        for target, source in (("first_value", first), ("second_value", second)):
            series = data[source]
            mask = _sentinel_mask(series, _column_for(record, source), override)
            values = _scaled(series, source, override)
            values[mask] = NOT_GIVEN
            frame[target] = values

    frame["data_source"] = "nsdb"
    frame["source_set_id"] = record.identifier
    frame["observatory_code"] = record.primary_observatory_code or ""
    frame["reference"] = (record.reference or "").split("\n")[0]
    frame["original_equinox"] = parameters.get("epoch_of_equinox", "")
    frame["original_reference_frame"] = parameters.get("reference_frame", "")
    frame["original_reduction"] = parameters.get("reduction", "")
    frame["first_unit"] = "rad"
    frame["second_unit"] = "rad"

    satellite = next(iter(record.satellites), "")
    return StandardFrame(
        data=frame,
        observation_type=observation_type,
        coordinate_kind=kind,
        frame_center=aliases.frame_center(parameters.get("center_of_frame", "")),
        reference_frame=aliases.reference_frame(parameters.get("reference_frame", "")),
        time_scale=aliases.time_scale(parameters.get("time_scale", "")),
        satellite=satellite,
        reference_body=record.planet["name"] if record.planet else "",
    )


def _column_for(record: DatasetRecord, name: str):
    """The declared column whose description matches ``name``."""
    for column in record.format_columns:
        if column.description == name:
            return column
    return type("_Undeclared", (), {"sentinel": None})()


def read_frame(
    record: DatasetRecord,
    data_path: str | Path,
    override: DatasetOverride | None = None,
) -> StandardFrame:
    """Read a data file and convert it in one step."""
    return format_frame(record, _read_data(Path(data_path), record), override)
