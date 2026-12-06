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
    units: dict[str, str] = field(default_factory=dict)
    epoch_of_equinox: str | None = None
    aberration: bool | None = None
    satellites: dict[str, str] = field(default_factory=dict)
    sexagesimal: dict[str, str] = field(default_factory=dict)
    position_angle_reversed: bool = False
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
