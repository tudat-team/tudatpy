"""The dataset object and collections of them."""

from __future__ import annotations

import pandas as pd

from .corrections import observer, overrides
from .downloader import NSDBDownloader
from .errors import NSDBUnsupportedDatasetError
from .formatter import read_frame
from .frame import StandardFrame
from .parser import parse
from .summary import DatasetSummary


class NSDBDataset:
    """One NSDB dataset, read lazily.

    Nothing is fetched until :meth:`frame` or :meth:`to_tudat` is called.

    Args:
        identifier: Dataset name, e.g. ``nm0001``.
        downloader: The downloader to fetch through.
        categories: The owning system's categories, used to name the category.
    """

    def __init__(self, identifier: str, downloader: NSDBDownloader, categories) -> None:
        self.identifier = identifier
        self._downloader = downloader
        self._categories = categories
        self._frame: StandardFrame | None = None

    @property
    def category(self) -> str:
        """Category name, inferred from the identifier prefix."""
        prefix = self.identifier[:2]
        for category in self._categories:
            if category.prefix == prefix:
                return category.name
        return "unknown"

    @property
    def override(self):
        """The override recorded for this dataset, if any."""
        return overrides.get(self.identifier)

    @property
    def summary(self) -> DatasetSummary:
        """A summary built from the identifier and the override table."""
        return DatasetSummary(
            identifier=self.identifier,
            planet="",
            category=self.category,
        )

    def frame(self, bodies=None) -> StandardFrame:
        """Read and convert the dataset, caching the result in memory.

        Args:
            bodies: A system of bodies, needed only for the corrections that
                depend on the observer's motion.  Without it an apparent frame
                keeps the direction the telescope recorded.

        Returns:
            The converted frame.
        """
        if self._frame is None:
            entry = self.override
            if entry is not None and not entry.is_supported:
                raise NSDBUnsupportedDatasetError(f"{self.identifier}: {entry.unsupported}")
            cached = self._downloader.fetch(self.identifier)
            record = parse(cached.descriptor_path)
            self._frame = read_frame(record, cached.data_path, entry)
        entry = self.override
        if entry is not None and entry.aberration is False:
            return self._frame
        return observer.correct(self._frame, bodies)

    def to_tudat(self, bodies=None, **kwargs):
        """Convert to a Tudat observation collection.

        Args:
            bodies: The system of bodies the observations refer to.
            **kwargs: Passed through to the observation-set builder.

        Returns:
            An ``ObservationCollection``.
        """
        from .tudat import to_observation_collection

        return to_observation_collection(self.frame(), bodies, **kwargs)

    def describe(self) -> str:
        """A short human-readable summary of what this dataset is and how it was read."""
        entry = self.override
        lines = [f"{self.identifier}  {self.category}"]
        if entry is not None:
            lines.append(f"  override: {entry.note or entry.unsupported}")
        cached = self._downloader.cache.get(self.identifier)
        if cached is not None:
            lines.append(f"  source:   {cached.base_url} fetched {cached.fetched_at:%Y-%m-%d}")
            lines.append(f"  sha256:   {cached.descriptor_sha256[:16]}…")
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"NSDBDataset({self.identifier!r})"


class NSDBCollection:
    """Several datasets, read lazily and concatenated on demand.

    Args:
        datasets: The datasets to group.
    """

    def __init__(self, datasets) -> None:
        self.datasets = list(datasets)

    def frame(self, bodies=None) -> pd.DataFrame:
        """All datasets as one frame, in order."""
        frames = [dataset.frame(bodies).data for dataset in self.datasets]
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    def to_tudat(self, bodies=None, **kwargs):
        """Convert the whole collection to a Tudat observation collection."""
        from .tudat import to_observation_collection

        frames = [dataset.frame(bodies) for dataset in self.datasets]
        return to_observation_collection(frames, bodies, **kwargs)

    def filter(self, predicate) -> NSDBCollection:
        """A new collection holding the datasets that satisfy ``predicate``."""
        return NSDBCollection([dataset for dataset in self.datasets if predicate(dataset)])

    def summary(self) -> str:
        """One line per dataset."""
        return "\n".join(dataset.describe() for dataset in self.datasets)

    def __len__(self) -> int:
        return len(self.datasets)

    def __iter__(self):
        return iter(self.datasets)

    def __add__(self, other: NSDBCollection) -> NSDBCollection:
        return NSDBCollection(self.datasets + other.datasets)

    def __repr__(self) -> str:
        return f"NSDBCollection({len(self.datasets)} datasets)"
