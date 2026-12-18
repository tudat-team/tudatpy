"""Dataset summaries and the support table."""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from .corrections import overrides


@dataclass(frozen=True)
class DatasetSummary:
    """What the catalogue says about one dataset, before it is read.

    Attributes:
        identifier: Dataset name, e.g. ``nm0001``.
        planet: System name.
        category: Category name within the system.
        start_year: First year covered, if the catalogue states it.
        end_year: Last year covered, if the catalogue states it.
        n_positions: Declared number of observations.
        observation_type: The catalogue's own type string, e.g. ``"CCD, abs"``.
        site: Observatory as written in the catalogue.
        entry_date: When the dataset was entered, as written.
    """

    identifier: str
    planet: str
    category: str
    start_year: int | None = None
    end_year: int | None = None
    n_positions: int | None = None
    observation_type: str = ""
    site: str = ""
    entry_date: str = ""

    @property
    def override(self):
        """The override recorded for this dataset, if any."""
        return overrides.get(self.identifier)

    @property
    def is_supported(self) -> bool:
        """Whether the dataset is known to be readable."""
        entry = self.override
        return entry is None or entry.is_supported


def capabilities(planet: str, categories, summaries: list[DatasetSummary]) -> pd.DataFrame:
    """Support status per category.

    Args:
        planet: System name.
        categories: The system's category descriptors.
        summaries: Datasets returned by the catalogue.

    Returns:
        One row per category with the dataset count, how many are readable, and
        the reason for any that are not.
    """
    rows = []
    for category in categories:
        members = [item for item in summaries if item.category == category.name]
        blocked = [item for item in members if not item.is_supported]
        if not members:
            status = "unknown"
        elif not blocked:
            status = "supported"
        elif len(blocked) == len(members):
            status = "unsupported"
        else:
            status = "partial"
        rows.append(
            {
                "planet": planet,
                "category": category.name,
                "status": status,
                "datasets": len(members),
                "unsupported": len(blocked),
                "reason": blocked[0].override.unsupported if blocked else "",
            }
        )
    return pd.DataFrame(rows)
