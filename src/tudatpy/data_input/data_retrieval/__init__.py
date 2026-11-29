"""Download utilities for external mission and ancillary data sources.

This module groups Python download helpers for mission archives, atmospheric
ancillary products, media corrections, and related external data products used
as inputs to Tudat analyses.

The :mod:`.nsdb` subpackage reads astrometry of planetary satellites from the
IMCCE Natural Satellites Data Base.
"""

from . import media_corrections, missions, nsdb
