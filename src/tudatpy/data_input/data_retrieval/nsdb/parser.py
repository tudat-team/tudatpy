"""Descriptor parsing.

An NSDB descriptor is an HTML page whose body is a ``<PRE>`` block of sections:
``Content``, ``Informations``, ``Reference``, ``Comments`` and ``Format``.  This
module turns that text into a :class:`DatasetRecord` and does no I/O beyond
reading the file it is given.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from pathlib import Path

from .corrections import aliases
from .errors import NSDBParseError

#: A rule of four or more hyphens, marking the start of the worked data example.
_SEPARATOR = re.compile(r"^-{4,}\s*$")

#: A heading that ends the numbered column list: the notes that follow describe
#: the columns rather than continuing the last one, and appending them to its
#: description makes that column match every marker.
_FORMAT_END = re.compile(r"^(?:notes?|comments?)\b", re.IGNORECASE)

#: ``key: value``.  Keys are words, spaces and periods only; excluding ``-`` and
#: ``:`` is what stops a continuation line being promoted to a key.
#:
#: A key may not end in a digit: the Saturnian descriptors write their satellite
#: list as ``S2 Enceladus: 2,`` / ``S3 Tethys : 188,``, and without this the
#: designation of every entry but the first is read as a key of its own, leaving
#: a seven-satellite dataset with one satellite.
_FIELD = re.compile(r"^([\w .]*[^\d\W]):\s*(.*)$")

#: ``8 - Neptune``.
#: ``8 - Neptune``, and ``Neptune`` alone, which some descriptors write.
_PLANET = re.compile(r"^(?:(\d+)\s*-\s*)?(.+)$")

#: ``N2-Nereid   :174`` or ``N1 - Triton : 10``.
#: ``N1 - Triton : 433``, ``N1-Triton:433``, ``02 - N2 Nereid : 91``, where the
#: leading number is the satellite's own number rather than a designation, and
#: ``S/2002 N 1``, a provisional designation with no permanent number yet.
#: Pluto's descriptors write the designation without the ``S/`` and the year,
#: as ``P1 Charon`` or ``2005 P1``, so a bare ``<year> P<n>`` is accepted too.
_SATELLITE = re.compile(
    r"^([A-Za-z]\d+|\d{4}\s*[A-Z]\s*\d+|S/\d{4}\s*[A-Z]\s*\d+)?\s*-?\s*(.*)$"
)

#: A provisional designation on its own, e.g. ``S/2002 N05`` or ``S/2023 U1``.
#: The planet letter is not always N: the Uranian descriptors write U.
_PROVISIONAL = re.compile(r"^S/\d{4}\s*[A-Z]\s*\d+$")

#: Pluto's short form of a provisional designation, ``2005 P1``, which carries
#: the discovery year but not the ``S/`` prefix.
_PROVISIONAL_SHORT = re.compile(r"^\d{4}\s*[A-Z]\s*\d+$")

#: ``083 - Bordeaux``, ``H80 -``, ``999 Bordeaux-Floirac``, ``Cambridge``.
_OBSERVATORY = re.compile(r"^(?:(\d+|[A-Z]\d{2})\s*-?\s*)?(.*)$")

#: ``1 - Pulkovo 26-inch refractor``.
_TELESCOPE = re.compile(r"^(\d+)\s+-\s+(.+)$")

#: ``Column 1- 3. Opposition number``, and ``Column    35. Observation type``
#: for a field one byte wide.
_FORMAT_SPAN = re.compile(
    r"^\s*(\d+)\.\s*Column\s+(\d+)(?:\s*-\s*(\d+))?\.\s*(.+)$", re.IGNORECASE
)

#: ``1. Opposition number (1 - 1874, 112 - 1989)``.
_FORMAT_PLAIN = re.compile(r"^\s*(\d+)\.\s*(.+)$")

#: The CDS byte-by-byte table, ``  1-  3  I3    ---    Opp     Opposition ...``.
#: The label is the fourth field; the explanation that follows it is prose.
#: A CDS field: byte span, Fortran format, units, label, explanation.  The
#: units are captured because the label alone does not always name them: si0002
#: writes "X" and "Y" for a pair of arcsecond offsets, and a label with no unit
#: falls back to degrees, which reads 432,000 arcsec as 2.1 radians.
_FORMAT_BYTES = re.compile(
    r"^\s*(\d+)\s*-\s*(\d+)\s+\S+\s+(\S+)\s+(\S+)\s{2,}(.+)$"
)

#: A CDS field one byte wide, which has no range: ``     6  I1    ---     Obs.M
#: Month of the mean instant``.  Without this the line is read as a continuation
#: of the column above it, and si0002's month is appended to its year.
_FORMAT_BYTES_SINGLE = re.compile(
    r"^\s*(\d+)\s+\S+\s+(\S+)\s+(\S+)\s{2,}(.+)$"
)

#: ``(999 if not given)``.
#: ``(999.99 if not given)``, and the bare ``(* if not measured)`` marker.
_SENTINEL = re.compile(
    r"\(\s*(-?\d+(?:\.\d+)?)\s+(?:if\s+(?:P|S|not given)|-\s*the\s+data\s+are\s+absent)"
    r"|\*\s*if\s+not\s+(?:given|measured)",
    re.IGNORECASE,
)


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
        if match is None:
            return None
        return float(match.group(1)) if match.group(1) else None

    @property
    def is_text_marker(self) -> bool:
        """Whether the "not given" marker is a character rather than a number."""
        match = _SENTINEL.search(self.description)
        return match is not None and match.group(1) is None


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
    """The descriptor body, with tags stripped.

    A descriptor may close and reopen ``<PRE>`` around a block it wants to
    render differently, as pm0014 does around its LaTeX equations.  Taking only
    the first block would drop everything after it, including the Format
    section, so every block is joined in order.
    """
    blocks = re.findall(r"<PRE>(.*?)</PRE>", html, re.IGNORECASE | re.DOTALL)
    body = "\n".join(blocks) if blocks else html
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

    A repeated key is joined rather than overwritten: pm0010 writes one
    ``satellites:`` line per body, and keeping only the last would leave a single
    satellite in a five-satellite dataset.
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


def _described(units: str, label: str, explanation: str) -> str:
    """A column's description, with its declared units when it names any.

    The units column is where a CDS table states the scale, and the label does
    not always repeat it: si0002's "X" and "Y" are arcseconds, and a label with
    no unit is read as degrees.  A placeholder ("---", "----") names nothing, so
    it is left out rather than appended as if it were a unit.
    """
    text = f"{label.strip()} {explanation.strip()}"
    unit = units.strip()
    if unit and set(unit) != {"-"}:
        text = f"{text} [{unit}]"
    return text


def _parse_format(block: str) -> tuple[FormatColumn, ...]:
    """Parse the ``Format`` section into declared columns.

    A description may wrap onto the next line, as um0007's does: "as a Julian
    day" continues "and the fraction minus 2440000".  The continuation carries
    the reference the values are counted from, so it is appended rather than
    dropped.
    """
    columns: list[FormatColumn] = []
    for line in block.split("\n"):
        # A CDS table puts a rule above its header and another below it, so a
        # separator only ends the list once a column has been read.
        if _FORMAT_END.match(line.strip()) or (
            columns and _SEPARATOR.match(line.strip())
        ):
            break
        span = _FORMAT_SPAN.match(line)
        if span is not None:
            index, start, end, description = span.groups()
            # A one-byte field has no range, so its start is its end.
            end = end or start
            columns.append(FormatColumn(int(index), description.strip(), int(start), int(end)))
            continue
        plain = _FORMAT_PLAIN.match(line)
        if plain is not None:
            index, description = plain.groups()
            columns.append(FormatColumn(int(index), description.strip()))
            continue
        # A CDS table gives the byte span and a short label, with the prose
        # explanation after it.  The label is what names the column, so the
        # explanation is kept beside it rather than dropped.
        byte_span = _FORMAT_BYTES.match(line)
        if byte_span is not None:
            start, end, units, label, explanation = byte_span.groups()
            columns.append(
                FormatColumn(
                    len(columns) + 1,
                    _described(units, label, explanation),
                    int(start),
                    int(end),
                )
            )
            continue
        # A one-byte CDS field has no range, so its start is its end.
        single_byte = _FORMAT_BYTES_SINGLE.match(line)
        if single_byte is not None:
            start, units, label, explanation = single_byte.groups()
            columns.append(
                FormatColumn(
                    len(columns) + 1,
                    _described(units, label, explanation),
                    int(start),
                    int(start),
                )
            )
            continue
        if columns and line.strip() and not _FORMAT_PLAIN.match(line):
            previous = columns[-1]
            columns[-1] = replace(
                previous, description=f"{previous.description} {line.strip()}"
            )
    return tuple(columns)


def _parse_observatories(block: str) -> tuple[tuple[dict, ...], tuple[str, ...]]:
    """Parse the ``observatory`` field into codes and names.

    The field is one entry per line in the descriptor, but the Contents block
    has already been joined into a single line, so a continuation is recognised
    by the code that starts it: pm0009 writes "689 - U.S. Naval Observatory,
    Flagstaff 711 - McDonald Observatory, Fort Davis 807 - ..." on one line.
    """
    entries: list[dict] = []
    unparsed: list[str] = []
    # Split before a code that follows a name, keeping the code with its entry.
    text = re.sub(r"\s+(?=(?:\d{3}|[A-Z]\d{2})\s*-\s)", "\n", block)
    for line in text.split("\n"):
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


def _parse_satellites(block: str, planet: str = "") -> dict[str, dict]:
    """Parse the ``satellites`` field.

    Entries are comma-separated and may run onto several lines.  Each is
    ``<index> - <designation> <name> : <count>``, where the index and the
    designation are both optional: ``N5 - Despina : 6``, ``9 - N9 Laomedeia :
    8``, ``1 - S/2002 N 1 : 17`` and ``200205 - S/2002 N05 : 26`` all occur.

    ``planet`` is the descriptor's own planet name, used only to spell the
    fallback designation of an entry that carries an index and nothing else.
    """
    satellites: dict[str, dict] = {}
    # Entries are separated by a comma or, in the Uranian and Plutonian
    # descriptors, by nothing at all: "U1-Ariel : 42 U2-Umbriel : 47" and
    # "2 - 2005 P1 : 4 3 - 2005 P2 : 4".  Every entry ends with its count, so
    # splitting after ": <count>" is unambiguous, where splitting before a
    # designation has to guess whether a leading number is an index or part of
    # the designation.  A count may be prose (um0086's "see reference
    # satellites"), which ends the entry just as a number does.  The next entry
    # starts with either a designation ("U2-Umbriel") or a bare index
    # ("3 - 2005 P2"), so both are accepted.
    text = re.sub(
        r"(:\s*(?:\d+|see\b[^:]*?))\s+(?=(?:\d+\s*-|[A-Za-z]\d+\s*-))",
        r"\1,",
        block.replace("\n", " "),
    )
    # A single satellite may carry a per-year breakdown in parentheses, as
    # so0005's "S9-Phoebe : 7 (1995-1995 : 6, 1997-1997 : 1 )" does.  The
    # breakdown is a count of the same body, not a list of bodies, so it is
    # dropped rather than read as entries of its own.
    text = re.sub(r"\([^()]*\)", "", text)
    for entry in text.split(","):
        entry = entry.strip()
        if not entry:
            continue
        head, _, count = entry.rpartition(":")
        if not head:
            head, count = entry, ""
        # A count may be prose rather than a number: um0086 writes "U1-Ariel :
        # see reference satellites", naming the bodies the row is measured
        # against instead of counting positions.  The entry still names a
        # satellite, so the count is dropped rather than the entry.
        if count.strip() and not count.strip().isdigit():
            head, count = entry, ""
        # A leading number is the satellite's own index, which the data file
        # repeats in its "N sat" column.  It may be followed by a designation
        # ("16 - U16-Caliban") or by the name alone ("9 - N9 Laomedeia").
        index = ""
        leading = re.match(r"^(\d+)\s*-\s*", head.strip())
        if leading is not None:
            index = leading.group(1)
            head = head.strip()[leading.end() :]
        match = _SATELLITE.match(head.strip())
        if match is None:
            continue
        designation, name = match.groups()
        name = name.strip()
        # A name may carry a prose note where the count belongs, as um0086's
        # "Ariel : see reference satellites" does.  The note is not part of the
        # name, so it is dropped.
        name = re.sub(r"\s*:\s*see\b.*$", "", name, flags=re.IGNORECASE).strip()
        # A provisional designation is the name when no permanent one is given.
        if not name and designation and (
            _PROVISIONAL.match(designation) or _PROVISIONAL_SHORT.match(designation)
        ):
            name, designation = designation, ""
        # An entry may carry only an index, as uo0009's "21 - U21-" does.  Keep
        # it so the data file's own index still resolves, and let an override
        # name the body.  The letter is the planet's own: so1037 lists Saturn's
        # "19 - S19 : 7", and spelling it "U19" makes the index look like a
        # Uranian designation.
        if not name:
            if not index:
                continue
            name = f"{planet[:1].upper() or 'U'}{index}"
        # "U1-Ariel/U4" is Ariel measured against Oberon, so the entry names a
        # pair rather than a single body.  A provisional designation also
        # carries a slash ("S/1999 U 1 Setebos"), so only a slash after the
        # designation can introduce the reference.
        relative_to = ""
        if "/" in name and not _PROVISIONAL.match(name):
            name, _, relative_to = name.partition("/")
            name, relative_to = name.strip(), relative_to.strip()
        # A pair is its own entry: "Ariel" and "Ariel/U4" are different
        # measurements, and collapsing them would lose one.  So is a repeated
        # name under a different index: uo0009 lists "18 - U18-Prospero" and
        # "19 - U19-Prospero", which are two bodies the descriptor mislabels.
        key = f"{name}/{relative_to}" if relative_to else name
        if key in satellites:
            key = f"{key}#{index or len(satellites)}"
        satellites[key] = {
            "designation": designation or "",
            "index": index,
            "name": name,
            "relative_to": relative_to,
            "count": int(count) if count.strip().isdigit() else None,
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
        satellites=_parse_satellites(
            contents.get("satellites", ""), (planet or {}).get("name", "")
        ),
        total_number=total_number,
        observatories=observatories,
        telescopes=_parse_telescopes(parameters.get("telescope", "")),
        reference=sections.get("reference") or None,
        comments=sections.get("comments") or None,
        unparsed=unparsed,
    )
