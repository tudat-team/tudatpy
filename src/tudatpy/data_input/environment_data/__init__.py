"""Environment-data readers and query interfaces.

This module groups helpers for external environment data sources, including
SPICE kernels, Horizons, SBDB, Space-Track, DIScos, ILRS/SINEX data, space
weather, comet-coma data, DAMIT asteroid models, and mission-specific
environment products.
"""

from tudatpy.kernel.data_input.environment_data import *

from . import (
    coma,
    damit,
    discos,
    horizons,
    ilrs,
    missions,
    sbdb,
    sp3,
    space_weather,
    spacetrack,
    spice,
)
from .dsn_amc import read_dsn_amc_zenith_delays
