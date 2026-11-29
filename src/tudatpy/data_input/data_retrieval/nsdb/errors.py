"""Exceptions raised by the NSDB reader."""

from __future__ import annotations


class NSDBError(Exception):
    """Base class for every NSDB failure."""


class NSDBCacheMissError(NSDBError):
    """A dataset was requested offline and is not cached."""


class NSDBChecksumError(NSDBError):
    """A downloaded artefact does not match its recorded checksum."""


class NSDBDownloadError(NSDBError):
    """A download failed or returned an unexpected status."""


class NSDBParseError(NSDBError):
    """A descriptor could not be parsed."""


class NSDBFormatError(NSDBError):
    """A data file could not be converted to a standard frame."""


class NSDBUnsupportedDatasetError(NSDBError):
    """A dataset is known to be unreadable, and the reason is recorded."""
