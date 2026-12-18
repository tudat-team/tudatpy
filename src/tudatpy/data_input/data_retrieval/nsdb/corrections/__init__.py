"""Corrections applied to NSDB data.

Two mechanisms, deliberately separate:

* :mod:`.aliases` maps a descriptor string to a concept.  Keyed on text, never on
  a dataset; adding an entry benefits every dataset that uses that string.
* :mod:`.overrides` states that one dataset's data contradicts its descriptor.
  Keyed on an identifier; cannot be written without one.

The test: *can you write the entry without naming a dataset?*  If yes, it is an
alias.  If no, it is an override.
"""

from __future__ import annotations

from . import aliases, overrides
from .overrides import DatasetOverride, SentinelFix

__all__ = ["aliases", "overrides", "DatasetOverride", "SentinelFix"]
