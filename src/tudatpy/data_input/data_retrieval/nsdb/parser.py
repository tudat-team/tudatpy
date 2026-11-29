"""Descriptor parsing.

An NSDB descriptor is an HTML page whose body is a ``<PRE>`` block of sections:
``Content``, ``Informations``, ``Reference``, ``Comments`` and ``Format``.  This
module turns that text into a :class:`DatasetRecord` and does no I/O beyond
reading the file it is given.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from .corrections import aliases
from .errors import NSDBParseError

#: A rule of four or more hyphens, marking the start of the worked data example.
_SEPARATOR = re.compile(r"^-{4,}\s*$")

#: ``key: value``.  Keys are words, spaces and periods only; excluding ``-`` and
#: ``:`` is what stops a continuation line being promoted to a key.
_FIELD = re.compile(r"^([\w .]+):\s*(.*)$")

#: ``8 - Neptune``.
#: ``8 - Neptune``, and ``Neptune`` alone, which some descriptors write.
_PLANET = re.compile(r"^(?:(\d+)\s*-\s*)?(.+)$")

#: ``N2-Nereid   :174`` or ``N1 - Triton : 10``.
#: ``N1 - Triton : 433``, ``N1-Triton:433``, and ``02 - N2 Nereid : 91``, where
#: the leading number is the satellite's own number rather than a designation.
_SATELLITE = re.compile(
    r"^(?:\d+\s*-\s*)?([A-Za-z]\d+)\s*-?\s*([^:]+?)\s*(?::\s*(\d+))?$"
)

#: ``083 - Bordeaux``, ``H80 -``, ``999 Bordeaux-Floirac``, ``Cambridge``.
_OBSERVATORY = re.compile(r"^(?:(\d+|[A-Z]\d{2})\s*-?\s*)?(.*)$")

#: ``1 - Pulkovo 26-inch refractor``.
_TELESCOPE = re.compile(r"^(\d+)\s+-\s+(.+)$")

#: ``Column 1- 3. Opposition number``.
_FORMAT_SPAN = re.compile(r"^\s*(\d+)\.\s*Column\s+(\d+)\s*-\s*(\d+)\.\s*(.+)$", re.IGNORECASE)

#: ``1. Opposition number (1 - 1874, 112 - 1989)``.
_FORMAT_PLAIN = re.compile(r"^\s*(\d+)\.\s*(.+)$")

#: ``(999 if not given)``.
_SENTINEL = re.compile(r"\(\s*(-?\d+(?:\.\d+)?)\s+if\s+(?:P|S|not given)", re.IGNORECASE)


@dataclass(frozen=True)
class FormatColumn:
    """One declared data column.

    Attributes:
        index: 1-based position.
        description: The descriptor's text for the column.
        start: First byte, for fixed-width files.
        end: Last byte, for fixed-width files.
    """

    index: int
    description: str
    start: int | None = None
    end: int | None = None

    @property
    def sentinel(self) -> float | None:
        """The sentinel the description declares, if any."""
        match = _SENTINEL.search(self.description)
        return float(match.group(1)) if match else None


@dataclass(frozen=True)
class DatasetRecord:
    """Everything a descriptor says about one dataset.

    Attributes:
        identifier: Dataset name.
        sections: Raw text of each section, keyed by canonical name.
        contents: Parsed ``Content`` fields.
        informations: Parsed ``Informations`` fields, keyed canonically.
        format_columns: Declared data columns, in file order.
        planet: ``{"number", "name"}``, or ``None``.
        satellites: Short designation to ``{"designation", "count"}``.
        total_number: Declared observation count.
        observatories: ``[{"code", "name"}]`` in file order.
        telescopes: ``[{"index", "name"}]``, or ``None``.
        telescope_index: Format-column value to observatory code.
        reference: Bibliography text.
        comments: Free-text comments.
        unparsed: Observatory lines that did not match, kept so gaps are visible.
    """

    identifier: str
    sections: dict[str, str] = field(default_factory=dict)
    contents: dict[str, str] = field(default_factory=dict)
    informations: dict[str, str] = field(default_factory=dict)
    format_columns: tuple[FormatColumn, ...] = ()
    planet: dict | None = None
    satellites: dict[str, dict] = field(default_factory=dict)
    total_number: int | None = None
    observatories: tuple[dict, ...] = ()
    telescopes: tuple[dict, ...] | None = None
    telescope_index: dict[str, str] = field(default_factory=dict)
    reference: str | None = None
    comments: str | None = None
    unparsed: tuple[str, ...] = ()

    @property
    def primary_observatory_code(self) -> str | None:
        """The first observatory's MPC code."""
        return self.observatories[0].get("code") if self.observatories else None

    @property
    def is_fixed_width(self) -> bool:
        """Whether the columns are declared as byte spans."""
        return any(column.start is not None for column in self.format_columns)


def _text_of(html: str) -> str:
    """The descriptor body, with tags stripped."""
    match = re.search(r"<PRE>(.*?)</PRE>", html, re.IGNORECASE | re.DOTALL)
    body = match.group(1) if match else html
    body = re.sub(r"<[^>]+>", "", body)
    return body.replace("\ufffd", "?").replace("\r\n", "\n").replace("\r", "\n")


def _split_sections(text: str) -> dict[str, str]:
    """Split the body into sections keyed by canonical name."""
    sections: dict[str, list[str]] = {}
    current: str | None = None
    for line in text.split("\n"):
        stripped = line.strip()
        candidate = aliases.section(stripped) if stripped and ":" not in stripped else None
        if candidate is not None:
            current = candidate
            sections.setdefault(current, [])
            continue
        if current is not None:
            sections[current].append(line)
    return {name: "\n".join(lines).strip() for name, lines in sections.items()}


def _parse_fields(block: str) -> dict[str, str]:
    """Parse a ``key: value`` block, joining continuation lines.

    A line matching ``key: value`` starts a new field; anything else continues the
    previous one.  Keys exclude ``-`` and ``:``, which is what stops a continuation
    such as ``188 - Z6: The 60-cm Zeiss Reflector`` becoming a key of its own.
    """
    fields: dict[str, list[str]] = {}
    key: str | None = None
    for line in block.split("\n"):
        if not line.strip():
            key = None
            continue
        match = _FIELD.match(line)
        if match is not None:
            key = match.group(1).strip().lower()
            fields.setdefault(key, []).append(match.group(2).strip())
        elif key is not None:
            fields[key].append(line.strip())
    return {name: re.sub(r"\s+", " ", " ".join(parts)).strip() for name, parts in fields.items()}


def _parse_format(block: str) -> tuple[FormatColumn, ...]:
    """Parse the ``Format`` section into declared columns."""
    columns: list[FormatColumn] = []
    for line in block.split("\n"):
        if _SEPARATOR.match(line.strip()):
            break
        span = _FORMAT_SPAN.match(line)
        if span is not None:
            index, start, end, description = span.groups()
            columns.append(FormatColumn(int(index), description.strip(), int(start), int(end)))
            continue
        plain = _FORMAT_PLAIN.match(line)
        if plain is not None:
            index, description = plain.groups()
            columns.append(FormatColumn(int(index), description.strip()))
    return tuple(columns)


def _parse_observatories(block: str) -> tuple[tuple[dict, ...], tuple[str, ...]]:
    """Parse the ``observatory`` field into codes and names."""
    entries: list[dict] = []
    unparsed: list[str] = []
    for line in block.split("\n"):
        stripped = line.strip()
        if not stripped:
            continue
        match = _OBSERVATORY.match(stripped)
        code, name = match.groups() if match else (None, stripped)
        name = name.strip(" -")
        if code is None and not name:
            unparsed.append(stripped)
            continue
        entries.append({"code": code, "name": name})
    return tuple(entries), tuple(unparsed)


def _parse_telescopes(block: str) -> tuple[dict, ...] | None:
    """Parse the ``telescope`` field into indexed entries."""
    entries: list[dict] = []
    for line in block.split("\n"):
        match = _TELESCOPE.match(line.strip())
        if match is not None:
            index, name = match.groups()
            entries.append({"index": index, "name": name.strip()})
    return tuple(entries) if entries else None


def _parse_satellites(block: str) -> dict[str, dict]:
    """Parse the ``satellites`` field."""
    satellites: dict[str, dict] = {}
    for line in block.split("\n"):
        # A trailing comma separates entries on one line, e.g. "N2 Nereid : 91,".
        match = _SATELLITE.match(line.strip().rstrip(","))
        if match is None:
            continue
        designation, name, count = match.groups()
        satellites[name.strip()] = {
            "designation": designation,
            "count": int(count) if count else None,
        }
    return satellites


def parse(path: str | Path) -> DatasetRecord:
    """Parse a descriptor file.

    Args:
        path: The ``.html`` descriptor.

    Returns:
        The parsed record.

    Raises:
        NSDBParseError: If the file cannot be read or has no ``Content`` section.
    """
    path = Path(path)
    try:
        html = path.read_text(encoding="utf-8", errors="replace")
    except OSError as error:
        raise NSDBParseError(f"Cannot read descriptor {path}: {error}") from error

    sections = _split_sections(_text_of(html))
    if "contents" not in sections:
        raise NSDBParseError(f"Descriptor {path.name} has no Content section.")

    contents = _parse_fields(sections["contents"])
    informations = _parse_fields(sections.get("informations", ""))
    parameters = {
        canonical: value
        for key, value in informations.items()
        if (canonical := aliases.information_key(key)) is not None
    }

    planet = None
    if "planet" in contents:
        match = _PLANET.match(contents["planet"].strip())
        if match is not None:
            number, name = match.groups()
            planet = {
                "number": int(number) if number else None,
                "name": name.strip(),
            }

    observatories, unparsed = _parse_observatories(contents.get("observatory", ""))

    total = contents.get("total number", "")
    total_number = int(total) if total.strip().isdigit() else None

    return DatasetRecord(
        identifier=path.stem,
        sections=sections,
        contents=contents,
        informations=parameters,
        format_columns=_parse_format(sections.get("format", "")),
        planet=planet,
        satellites=_parse_satellites(contents.get("satellites", "")),
        total_number=total_number,
        observatories=observatories,
        telescopes=_parse_telescopes(parameters.get("telescope", "")),
        reference=sections.get("reference") or None,
        comments=sections.get("comments") or None,
        unparsed=unparsed,
    )
