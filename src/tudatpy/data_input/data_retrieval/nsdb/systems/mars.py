"""Mars."""

from __future__ import annotations

from .base import Category, NSDBReader


class MarsNSDB(NSDBReader):
    """Mars's natural satellites.

    One category: main (``mm``), which carries Phobos and Deimos.
    """

    planet = "mars"

    def _catalogue_root(self) -> str:
        return "https://nsdb.imcce.fr/obspos/OBS_COLL/M/"

    def _categories(self) -> list[Category]:
        return [
            Category("main", "mmapomai", "mm", "Mars main satellites"),
        ]
