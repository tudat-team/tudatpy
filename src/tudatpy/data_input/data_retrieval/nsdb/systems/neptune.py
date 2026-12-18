"""Neptune."""

from __future__ import annotations

from .base import Category, NSDBReader


class NeptuneNSDB(NSDBReader):
    """Neptune's natural satellites.

    Three categories: inner (``ni``), main (``nm``) and outer (``no``).
    """

    planet = "neptune"

    def _catalogue_root(self) -> str:
        return "https://nsdb.imcce.fr/obspos/OBS_COLL/N/"

    def _categories(self) -> list[Category]:
        return [
            Category("inner", "mnepoinn", "ni", "Neptune inner satellites"),
            Category("main", "mnepomai", "nm", "Neptune main satellites"),
            Category("outer", "mnepoout", "no", "Neptune outer satellites"),
        ]
