"""The reader base class and the category descriptor."""

from __future__ import annotations

from dataclasses import dataclass

from ..cache import CacheMode, CachePolicy, NSDBCache
from ..corrections.preprocessing import observatories as _observatories
from ..dataset import NSDBCollection, NSDBDataset
from ..downloader import NSDBDownloader
from ..summary import DatasetSummary, capabilities


@dataclass(frozen=True)
class Category:
    """One satellite category within a system.

    Attributes:
        name: Short name, e.g. ``"main"``.
        page: Catalogue page stem, e.g. ``"mnepomai"``.
        prefix: Dataset identifier prefix, e.g. ``"nm"``.
        label: Human-readable description.
    """

    name: str
    page: str
    prefix: str
    label: str


class NSDBReader:
    """Entry point for one planetary system.

    Subclasses supply :meth:`_catalogue_root` and :meth:`_categories`; everything
    else is shared.

    Args:
        cache_dir: Override the OS cache location.
        mode: Cache freshness policy.
        base_url: Override the IMCCE catalogue root.
        observatory_catalogue: Path to the MPC observatory catalogue, needed by
            the datasets whose time scale is a local meridian.  Without it those
            datasets keep the scale the descriptor names.
    """

    planet: str = ""

    def __init__(
        self,
        *,
        cache_dir=None,
        mode: CacheMode = CacheMode.PREFER_CACHE,
        base_url: str | None = None,
        observatory_catalogue: str | None = None,
    ) -> None:
        self._cache = NSDBCache(cache_dir, CachePolicy(mode=mode))
        self._downloader = NSDBDownloader(base_url or self._catalogue_root(), self._cache)
        if observatory_catalogue is not None:
            _observatories.set_observatories_path(observatory_catalogue)

    def _catalogue_root(self) -> str:
        raise NotImplementedError

    def _categories(self) -> list[Category]:
        raise NotImplementedError

    @property
    def categories(self) -> list[Category]:
        """The categories this system publishes."""
        return self._categories()

    def list_datasets(self, category: str | None = None) -> list[DatasetSummary]:
        """Datasets published for this system, optionally filtered by category."""
        return self._downloader.list_datasets(self.planet, category, self._categories())

    def dataset(self, identifier: str) -> NSDBDataset:
        """A single dataset, read lazily."""
        return NSDBDataset(identifier, self._downloader, self._categories())

    def collection(self, identifiers) -> NSDBCollection:
        """Several datasets, read lazily."""
        return NSDBCollection([self.dataset(name) for name in identifiers])

    def capabilities(self):
        """Support status per category, as a DataFrame."""
        return capabilities(self.planet, self._categories(), self.list_datasets())
