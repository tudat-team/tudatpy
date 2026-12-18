"""Per-dataset corrections.

An override states that one dataset's data contradicts its own descriptor.  It is
keyed on an identifier and cannot be written without one.  The test: *can you
write the entry without naming a dataset?*  If yes, it belongs in
:mod:`.aliases` instead.

Entries live in one module per planetary system under :mod:`.systems`.  This
module holds the type and the lookup; it holds no entries.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class SentinelFix:
    """The sentinel a descriptor declares, and the one the file actually uses.

    ``um0053`` declares ``999.9`` but writes ``999.99``; taking the declaration at
    face value reads 1,374 "not given" values as real measurements.
    """

    declared: float
    observed: float
    #: Restrict the fix to the column whose description contains this text.
    #: Without it the fix applies to every column, which silently replaces the
    #: sentinel of a *different* column that happens to be declared correctly.
    column: str | None = None


@dataclass(frozen=True)
class DatasetOverride:
    """Corrections for one dataset.

    Every field is optional; an entry sets only what it needs.

    Attributes:
        identifier: Dataset name, e.g. ``um0053``.
        note: Why this entry exists, in one sentence.
        sentinel: Declared-versus-observed sentinel mismatch.
        telescope_index: Format-column value to observatory code, when the
            descriptor's acronyms cannot be resolved by prefix.
        columns: Explicit column names by 1-based position.
        coordinate_kind: The pair of quantities to read, when the descriptor's
            ``coordinates`` label describes something the library cannot use.
            pm0014 declares pixel coordinates and appends the separation and
            position angle derived from them; only the latter are observable.
        unsigned_offsets: Whether an X/Y pair is written as a magnitude rather
            than a signed offset.  pm0010's X and Y are never negative across
            2,773 rows spanning full orbits, and taking them as signed leaves a
            bias of about 1.5 arcsec on every moon; taking their magnitude
            reproduces the ephemeris to 0.05 arcsec.  The sign is recovered from
            the model, so the pair is read as a magnitude and the caller applies
            the direction.
        epoch_column: Column holding the epoch, when it cannot be inferred.
        epoch_offset_days: Days to add to the epoch column, when the file counts
            from a reference its label does not name.
        time_scale: Time scale, when the descriptor is wrong.
        civil_day: Whether the file dates its epochs by the civil day, which
            begins at midnight, rather than by the astronomical day, which began
            at noon until 1925.  The default is the astronomical convention,
            which is what a file transcribed from the nineteenth-century
            publications carries: ``um0046`` records its Washington Mean Times
            at a median of 11 h, which is a night observation only if the day
            starts at noon.  A catalogue that re-reduced the old observations
            into a modern file writes civil dates instead, and reading those as
            astronomical displaces every pre-1925 epoch by twelve hours:
            ``sm0034``'s day fractions peak at 5.8 h, a night observation on a
            civil clock, and shifting them leaves the position angles 19 degrees
            out against the ephemeris where they are 1.4 degrees out as they
            stand.
        units: Per-column angular unit, when the label is ambiguous.
        epoch_of_equinox: Equinox to precess from, when the label is misleading.
        aberration: Whether to remove aberration from an apparent frame.  ``None``
            applies it whenever a system of bodies is available; ``False`` keeps
            the recorded direction as it stands.
        satellites: Satellite name by the index the data file uses, when the
            descriptor's own list is wrong or incomplete.
        sexagesimal: Explicit hour/minute/second column names, when the file's
            fields do not sit where the descriptor says they do.
        position_angle_reversed: Whether the position angle runs from the
            observed body to the reference rather than the other way round.
        position_angle_offset: A constant angle in degrees added to every
            position angle, for a source that measures it from a different
            direction: the ESOC catalogue counts from south through east, so
            its angles are 180 degrees from the usual north-through-east.
        row_unit_column: The column whose code says which unit the value
            columns are in, with ``row_units`` giving the unit per code.  The
            Strugnell-Taylor catalogue writes an absolute position in degrees
            and every other type in arcseconds, in the same two columns.
        row_angle_units: The unit of the position angle for each row-type code,
            when a row's two columns take different units: the same catalogue
            writes a position angle in degrees beside a separation in
            arcseconds.
        row_first_units: The unit of the *first* value column for each row-type
            code, when the two columns of one row take different units and the
            first is not the position angle.  The Strugnell-Taylor catalogue's
            type 2 writes a right-ascension difference in seconds of time
            beside a declination difference in arcseconds, so its first column
            is fifteen times the second.
        position_angle_offset_column: The column whose code says which offset
            applies, with ``position_angle_offsets`` giving the angle per code.
            The ESOC catalogue changes convention partway through: its modern
            rows count from south, its nineteenth-century ones from north.
        presence_columns: The two columns whose value says whether the
            corresponding value is present, in the same order as the values.
            The ESOC catalogue writes 0.0 for an absent value and flags it in
            a separate column, so a zero is not a measurement.
        swap_values: Whether the two value columns are in the opposite order to
            the one the descriptor declares.  mm0012 writes the separation
            first and the position angle second, where every other ESOC file
            writes the position angle first.
        row_body_column: Column whose value names the observed body and the
            body it is measured against, and the value-to-(satellite,
            reference) map.  The ESOC catalogue stores Phobos against Mars,
            Deimos against Mars and Deimos against Phobos in one file, with a
            code saying which each row is.
        row_equinox_column: Column whose value is the equinox of that row, when
            the descriptor gives one equinox for the whole file but the rows
            differ.  mm0023 mixes B1950 and J2000 rows.
        row_equinoxes: The equinox each code names, when the column writes a
            number rather than a name: the Strugnell-Taylor catalogue writes
            0 for B1950, 1 for the equinox of date and 2 for J2000.
        row_equinoxes_by_column: A second per-row key column, consulted before
            ``row_equinox_column``, for the files whose own equinox code is
            wrong for some rows.  sm0035 writes 0 (B1950) on every station-136
            row, but four of the five references it cites are reduced to the
            equinox of date.
        row_equinoxes_by: The equinox each code of ``row_equinoxes_by_column``
            names.  A code absent from this map falls back to
            ``row_equinoxes``.
        row_center_column: Column whose value is the frame centre of that row,
            and the value-to-centre map.  mm0023 mixes geocentric and
            topocentric rows.
        row_type_column: Column whose value selects the observable per row, and
            the value-to-kind map.  The ESOC catalogue (mm0001, mm0006-mm0018)
            stores separation/position angle, X/Y offsets and differential
            RA/Dec in the same two value columns, with a type code saying which
            each row is.  Reading the whole file as one kind misreads the rows
            of the other two.
        row_type_absolute: The row-type codes whose values are absolute
            positions rather than offsets from the reference body.  A file
            that mixes both cannot take the descriptor's single answer, and
            the descriptor's own label is a code list that names both.
        observation_type: Whether the rows are absolute or relative, when the
            descriptor's own label cannot say.  sm0034's label is a code list
            naming all four of its row types, so it reads as differential and
            its absolute rows would never be precessed to J2000.
        drop_rows: Column whose value marks rows that are not observations of a
            body, with the prefixes to drop.  si0003 writes the plate centre's
            own right ascension and declination on rows coded ``C*``, and the
            plate centre's offset from a satellite on rows coded ``C5`` and
            ``C3``: they are the astrometric solution the other rows were
            reduced against, not a measurement of any satellite, and reading
            them as one puts a phantom body in the system.  Dropping every row
            whose subject starts with ``C`` leaves the 124 the descriptor
            declares.
        unsupported: Why the dataset cannot be read.  Set means "do not try".
    """

    identifier: str
    note: str = ""
    sentinel: SentinelFix | None = None
    telescope_index: dict[str, str] = field(default_factory=dict)
    columns: dict[int, str] = field(default_factory=dict)
    coordinate_kind: str | None = None
    unsigned_offsets: bool = False
    epoch_column: str | None = None
    epoch_offset_days: float = 0.0
    time_scale: str | None = None
    civil_day: bool = False
    units: dict[str, str] = field(default_factory=dict)
    epoch_of_equinox: str | None = None
    aberration: bool | None = None
    satellites: dict[str, str] = field(default_factory=dict)
    sexagesimal: dict[str, str] = field(default_factory=dict)
    position_angle_reversed: bool = False
    position_angle_offset: float = 0.0
    row_unit_column: str | None = None
    row_units: dict[str, str] = field(default_factory=dict)
    row_angle_units: dict[str, str] = field(default_factory=dict)
    row_first_units: dict[str, str] = field(default_factory=dict)
    position_angle_offset_column: str | None = None
    position_angle_offsets: dict[str, float] = field(default_factory=dict)
    presence_columns: tuple[str, str] | None = None
    swap_values: bool = False
    row_body_column: str | None = None
    row_body_pairs: dict[str, tuple[str, str]] = field(default_factory=dict)
    row_equinox_column: str | None = None
    row_equinoxes: dict[str, str] = field(default_factory=dict)
    row_equinoxes_by_column: str | None = None
    row_equinoxes_by: dict[str, str] = field(default_factory=dict)
    row_center_column: str | None = None
    row_center_centers: dict[str, str] = field(default_factory=dict)
    row_type_column: str | None = None
    row_type_kinds: dict[str, str] = field(default_factory=dict)
    row_type_absolute: tuple[str, ...] = ()
    observation_type: str | None = None
    drop_rows: tuple[str, tuple[str, ...]] | None = None
    unsupported: str | None = None

    @property
    def is_supported(self) -> bool:
        """Whether this dataset can be read at all."""
        return self.unsupported is None


def _load() -> dict[str, DatasetOverride]:
    from ..systems import jupiter, mars, neptune, pluto, saturn, uranus

    table: dict[str, DatasetOverride] = {}
    for module in (neptune, saturn, uranus, jupiter, mars, pluto):
        for entry in module.OVERRIDES:
            if entry.identifier in table:
                raise ValueError(f"Duplicate override for {entry.identifier!r}.")
            table[entry.identifier] = entry
    return table


#: Every override, keyed by identifier.  Built once at import.
OVERRIDES: dict[str, DatasetOverride] = _load()


def get(identifier: str) -> DatasetOverride | None:
    """The override for a dataset, or ``None``."""
    return OVERRIDES.get(identifier)


def all() -> list[DatasetOverride]:
    """Every override, in identifier order."""
    return [OVERRIDES[key] for key in sorted(OVERRIDES)]
