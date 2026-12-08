"""Reader for the IMCCE Natural Satellites Data Base (NSDB).

NSDB publishes astrometry of planetary satellites as one descriptor page and one
data file per dataset.  This package downloads them once, parses the descriptor,
converts the data to a standard frame, and hands it to Tudat.

Usage::

    from tudatpy.data_input.data_retrieval import nsdb

    reader = nsdb.NeptuneNSDB()
    frame = reader.dataset("nm0001").frame()
    observations = reader.collection(["nm0001", "nm0002"]).to_tudat(bodies)

Data are cached under the OS cache directory (``TUDATPY_NSDB_CACHE`` overrides
it).  A warm cache performs no network access.

Two mechanisms handle the corpus's inconsistencies, and they are deliberately
separate.  *Aliases* map a descriptor string to a concept and are keyed on text;
*overrides* state that one dataset's data contradicts its descriptor and are
keyed on an identifier.  See :mod:`.corrections`.

Please cite IMCCE/NSDB when publishing results derived from these data.
"""

from __future__ import annotations

from .cache import CacheEntry, CacheMode, CachePolicy, NSDBCache
from .corrections import DatasetOverride, SentinelFix
from .dataset import NSDBCollection, NSDBDataset
from .downloader import NSDBDownloader
from .errors import (
    NSDBCacheMissError,
    NSDBChecksumError,
    NSDBDownloadError,
    NSDBError,
    NSDBFormatError,
    NSDBParseError,
    NSDBUnsupportedDatasetError,
)
from .frame import (
    NOT_GIVEN,
    CoordinateKind,
    FrameCenter,
    ObservationType,
    ReceptorType,
    ReferenceFrame,
    StandardFrame,
)
from .parser import DatasetRecord, FormatColumn, parse
from .summary import DatasetSummary
from .systems import (
    Category,
    MarsNSDB,
    NSDBReader,
    NeptuneNSDB,
    PlutoNSDB,
    SaturnNSDB,
    UranusNSDB,
)

__all__ = [
    "CacheEntry",
    "CacheMode",
    "CachePolicy",
    "Category",
    "CoordinateKind",
    "DatasetOverride",
    "DatasetRecord",
    "DatasetSummary",
    "FormatColumn",
    "FrameCenter",
    "NOT_GIVEN",
    "NSDBCache",
    "NSDBCacheMissError",
    "NSDBChecksumError",
    "NSDBCollection",
    "NSDBDataset",
    "NSDBDownloadError",
    "NSDBDownloader",
    "NSDBError",
    "NSDBFormatError",
    "NSDBParseError",
    "NSDBReader",
    "NSDBUnsupportedDatasetError",
    "MarsNSDB",
    "NeptuneNSDB",
    "PlutoNSDB",
    "SaturnNSDB",
    "UranusNSDB",
    "ObservationType",
    "ReceptorType",
    "ReferenceFrame",
    "SentinelFix",
    "StandardFrame",
    "parse",
]
