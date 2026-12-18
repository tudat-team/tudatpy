"""Uranus."""

from __future__ import annotations

from .base import Category, NSDBReader


class UranusNSDB(NSDBReader):
    """Uranus's natural satellites.

    Three categories: inner (``ui``), main (``um``) and outer (``uo``).
    """

    planet = "uranus"

    def _catalogue_root(self) -> str:
        return "https://nsdb.imcce.fr/obspos/OBS_COLL/U/"

    def _categories(self) -> list[Category]:
        return [
            Category("inner", "murpoinn", "ui", "Uranus inner satellites"),
            Category("main", "murpomai", "um", "Uranus main satellites"),
            Category("outer", "murpoout", "uo", "Uranus outer satellites"),
        ]
