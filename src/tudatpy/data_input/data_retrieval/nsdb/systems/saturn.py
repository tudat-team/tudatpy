"""Saturn."""

from __future__ import annotations

from .base import Category, NSDBReader


class SaturnNSDB(NSDBReader):
    """Saturn's natural satellites.

    Three categories: inner (``si``), main (``sm``) and outer (``so``).
    """

    planet = "saturn"

    def _catalogue_root(self) -> str:
        return "https://nsdb.imcce.fr/obspos/OBS_COLL/S/"

    def _categories(self) -> list[Category]:
        return [
            Category("inner", "msapoinn", "si", "Saturn inner satellites"),
            Category("main", "msapomai", "sm", "Saturn main satellites"),
            Category("outer", "msapoout", "so", "Saturn outer satellites"),
        ]
