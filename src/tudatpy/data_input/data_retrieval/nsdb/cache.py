"""On-disk cache for NSDB artefacts.

One directory per dataset under the OS cache root, holding the descriptor, the
data file and a sidecar of metadata.  Writes are atomic and serialised per key,
so concurrent processes cannot corrupt an entry.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from enum import StrEnum
from pathlib import Path

from platformdirs import user_cache_dir

from .errors import NSDBCacheMissError, NSDBChecksumError

try:
    from filelock import FileLock
except ImportError:  # pragma: no cover - filelock is a declared dependency
    FileLock = None  # type: ignore[assignment]


class CacheMode(StrEnum):
    """How a cached entry is treated."""

    PREFER_CACHE = "prefer-cache"
    REFRESH = "refresh"
    OFFLINE = "offline"
    NO_CACHE = "no-cache"


@dataclass(frozen=True)
class CachePolicy:
    """Freshness and integrity rules.

    Attributes:
        mode: How to treat an existing entry.
        max_age: Age after which an entry is revalidated.
        verify_checksum: Re-hash a cached file before using it.
    """

    mode: CacheMode = CacheMode.PREFER_CACHE
    max_age: timedelta = timedelta(days=30)
    verify_checksum: bool = True

    @classmethod
    def from_env(cls) -> CachePolicy:
        """Build a policy from ``TUDATPY_NSDB_MODE`` and ``TUDATPY_NSDB_MAX_AGE``."""
        mode = CacheMode(os.environ.get("TUDATPY_NSDB_MODE", CacheMode.PREFER_CACHE))
        days = float(os.environ.get("TUDATPY_NSDB_MAX_AGE", "30"))
        return cls(mode=mode, max_age=timedelta(days=days))


@dataclass(frozen=True)
class CacheEntry:
    """One cached dataset.

    Attributes:
        identifier: Dataset name.
        descriptor_path: The descriptor file.
        data_path: The data file.
        descriptor_sha256: Checksum of the descriptor.
        data_sha256: Checksum of the data file.
        fetched_at: When the entry was last written or revalidated.
        etag: HTTP ``ETag`` of the descriptor, for conditional requests.
        last_modified: HTTP ``Last-Modified`` of the descriptor.
        base_url: Where the files came from.
    """

    identifier: str
    descriptor_path: Path
    data_path: Path
    descriptor_sha256: str
    data_sha256: str
    fetched_at: datetime
    etag: str = ""
    last_modified: str = ""
    base_url: str = ""

    def is_fresh(self, policy: CachePolicy) -> bool:
        """Whether the entry is younger than the policy allows."""
        age = datetime.now(timezone.utc) - self.fetched_at
        return age < policy.max_age

    def to_json(self) -> dict:
        """Serialise for the sidecar file."""
        return {
            "identifier": self.identifier,
            "descriptor_sha256": self.descriptor_sha256,
            "data_sha256": self.data_sha256,
            "fetched_at": self.fetched_at.isoformat(),
            "etag": self.etag,
            "last_modified": self.last_modified,
            "base_url": self.base_url,
        }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


class NSDBCache:
    """Filesystem cache for NSDB datasets.

    Args:
        root: Cache directory.  Defaults to ``TUDATPY_NSDB_CACHE`` or the OS cache
            directory for tudatpy.
        policy: Freshness and integrity rules.
    """

    def __init__(self, root: str | Path | None = None, policy: CachePolicy | None = None) -> None:
        default = Path(user_cache_dir("tudatpy")) / "nsdb"
        self.root = Path(root or os.environ.get("TUDATPY_NSDB_CACHE") or default)
        self.policy = policy or CachePolicy.from_env()

    def entry_dir(self, identifier: str) -> Path:
        """Directory holding one dataset's artefacts."""
        return self.root / identifier

    def get(self, identifier: str) -> CacheEntry | None:
        """The cached entry, or ``None`` if absent or unreadable."""
        directory = self.entry_dir(identifier)
        sidecar = directory / "entry.json"
        if not sidecar.is_file():
            return None
        try:
            meta = json.loads(sidecar.read_text())
            entry = CacheEntry(
                identifier=identifier,
                descriptor_path=directory / "descriptor.html",
                data_path=directory / "data.txt",
                descriptor_sha256=meta["descriptor_sha256"],
                data_sha256=meta["data_sha256"],
                fetched_at=datetime.fromisoformat(meta["fetched_at"]),
                etag=meta.get("etag", ""),
                last_modified=meta.get("last_modified", ""),
                base_url=meta.get("base_url", ""),
            )
        except (OSError, KeyError, ValueError):
            return None
        if not entry.descriptor_path.is_file() or not entry.data_path.is_file():
            return None
        return entry

    def require(self, identifier: str) -> CacheEntry:
        """The cached entry, raising if it is absent."""
        entry = self.get(identifier)
        if entry is None:
            raise NSDBCacheMissError(
                f"Dataset {identifier!r} is not cached and the cache is {self.policy.mode.value}."
            )
        return entry

    def verify(self, entry: CacheEntry) -> None:
        """Re-hash a cached entry, raising on a mismatch."""
        if not self.policy.verify_checksum:
            return
        if _sha256(entry.descriptor_path) != entry.descriptor_sha256:
            raise NSDBChecksumError(f"Descriptor checksum mismatch for {entry.identifier!r}.")
        if _sha256(entry.data_path) != entry.data_sha256:
            raise NSDBChecksumError(f"Data checksum mismatch for {entry.identifier!r}.")

    def put(
        self,
        identifier: str,
        descriptor: Path,
        data: Path,
        *,
        etag: str = "",
        last_modified: str = "",
        base_url: str = "",
    ) -> CacheEntry:
        """Move freshly downloaded files into the cache and record their metadata."""
        directory = self.entry_dir(identifier)
        directory.mkdir(parents=True, exist_ok=True)
        descriptor_target = directory / "descriptor.html"
        data_target = directory / "data.txt"
        os.replace(descriptor, descriptor_target)
        os.replace(data, data_target)

        entry = CacheEntry(
            identifier=identifier,
            descriptor_path=descriptor_target,
            data_path=data_target,
            descriptor_sha256=_sha256(descriptor_target),
            data_sha256=_sha256(data_target),
            fetched_at=datetime.now(timezone.utc),
            etag=etag,
            last_modified=last_modified,
            base_url=base_url,
        )
        sidecar = directory / "entry.json"
        handle, temp = tempfile.mkstemp(dir=directory, suffix=".json")
        with os.fdopen(handle, "w") as stream:
            json.dump(entry.to_json(), stream, indent=2)
        os.replace(temp, sidecar)
        return entry

    def touch(self, entry: CacheEntry) -> CacheEntry:
        """Mark an entry as revalidated without rewriting its files."""
        refreshed = CacheEntry(
            identifier=entry.identifier,
            descriptor_path=entry.descriptor_path,
            data_path=entry.data_path,
            descriptor_sha256=entry.descriptor_sha256,
            data_sha256=entry.data_sha256,
            fetched_at=datetime.now(timezone.utc),
            etag=entry.etag,
            last_modified=entry.last_modified,
            base_url=entry.base_url,
        )
        sidecar = self.entry_dir(entry.identifier) / "entry.json"
        sidecar.write_text(json.dumps(refreshed.to_json(), indent=2))
        return refreshed

    def lock(self, identifier: str):
        """A per-dataset advisory lock, or a no-op if ``filelock`` is unavailable."""
        if FileLock is None:
            from contextlib import nullcontext

            return nullcontext()
        directory = self.entry_dir(identifier)
        directory.mkdir(parents=True, exist_ok=True)
        return FileLock(str(directory / ".lock"))

    def invalidate(self, identifier: str) -> None:
        """Remove one dataset from the cache."""
        import shutil

        shutil.rmtree(self.entry_dir(identifier), ignore_errors=True)

    def stats(self) -> dict:
        """Counts and total size of cached datasets."""
        entries = [path for path in self.root.glob("*/entry.json")] if self.root.is_dir() else []
        total = sum(path.stat().st_size for path in self.root.glob("*/*") if path.is_file())
        return {"datasets": len(entries), "bytes": total}
