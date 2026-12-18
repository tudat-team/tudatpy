"""Per-system override tables.

One module per planetary system.  Only Neptune has entries; the rest are
placeholders to be filled in as each system is brought up.
"""

from __future__ import annotations

from . import jupiter, mars, neptune, pluto, saturn, uranus

__all__ = ["jupiter", "mars", "neptune", "pluto", "saturn", "uranus"]
