"""Pluto."""

from __future__ import annotations

from .base import Category, NSDBReader


class PlutoNSDB(NSDBReader):
    """Pluto's natural satellites.

    One category: main (``pm``), which carries Charon and the four small moons.
    """

    planet = "pluto"

    def _catalogue_root(self) -> str:
        return "https://nsdb.imcce.fr/obspos/OBS_COLL/P/"

    def _categories(self) -> list[Category]:
        return [
            Category("main", "mplpomai", "pm", "Pluto main satellites"),
        ]
