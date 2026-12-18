"""Planetary systems.

Each system supplies a catalogue root and a category list; everything else is
shared machinery in :mod:`..reader`.  A new system is a handful of lines.
"""

from __future__ import annotations

from .base import Category, NSDBReader
from .mars import MarsNSDB
from .neptune import NeptuneNSDB
from .pluto import PlutoNSDB
from .saturn import SaturnNSDB
from .uranus import UranusNSDB

__all__ = [
    "Category",
    "MarsNSDB",
    "NSDBReader",
    "NeptuneNSDB",
    "PlutoNSDB",
    "SaturnNSDB",
    "UranusNSDB",
]
