"""HTTP access to the IMCCE catalogue."""

from __future__ import annotations

import re
import tempfile
from pathlib import Path

import requests

from .cache import CacheEntry, CacheMode, NSDBCache
from .errors import NSDBDownloadError
from .summary import DatasetSummary

#: ``<A HREF="N/nm0001.html">Content</A>`` on a category page.
_DATASET_LINK = re.compile(r'HREF="[A-Za-z]+/([a-z]{2}\d{4})\.html"', re.IGNORECASE)

#: ``2001-2001     3  CCD, abs  Table Mountain ...`` — period, count, type, site.
_ROW = re.compile(
    r"^\s*(\d{4})\s*-\s*(\d{4})\s+(\d+)\s+(.+?)\s{2,}(.+?)\s{2,}"
    r".*?-\s+([a-z]{2}\d{4})\s+(\S+)\s*$",
    re.IGNORECASE,
)

#: Pluto's page splits the count in two, ``P1 Other``, so its rows carry two
#: numbers where every other page carries one.  Either may be blank.  Its type
#: column also writes ``CCD  abs`` where the other pages write ``CCD, abs``, so
#: the receptor and the absolute/relative marker are matched explicitly rather
#: than split on whitespace.
_ROW_TWO_COUNTS = re.compile(
    r"^\s*(\d{4})\s*-\s*(\d{4})\s+(\d*)\s+(\d*)\s*(\S+\s+(?:abs|rel))\s{2,}(.+?)\s{2,}"
    r".*?-\s+([a-z]{2}\d{4})\s+(\S+)\s*$",
    re.IGNORECASE,
)

#: The header line that announces a split count column.
_TWO_COUNTS = re.compile(r"\bP1\s+Other\b", re.IGNORECASE)

#: Mars's page splits the count five ways, ``M1/M M2/M M1/M2 M1 M2``: the
#: mutual events and the two satellites' own positions.  A count that does not
#: apply is written ``-`` rather than left blank.  The type column writes
#: ``phot rel``, ``CCD, abs``, or a bare ``phot``/``space`` with no
#: absolute/relative marker at all.
_ROW_FIVE_COUNTS = re.compile(
    r"^\s*(\d{4})\s*-\s*(\d{4})\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+"
    r"(\S+\s*,?\s*(?:abs|rel)?)\s{2,}(.+?)\s{2,}"
    r".*?-\s+([a-z]{2}\d{4})\s+(\S+)\s*$",
    re.IGNORECASE,
)

#: The same row, for the entries whose site runs straight into the reference
#: with a single space: mm0017 writes "Viking, Mariner... Duxbury, Callahan".
_ROW_FIVE_COUNTS_TIGHT = re.compile(
    r"^\s*(\d{4})\s*-\s*(\d{4})\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+"
    r"(\S+\s*,?\s*(?:abs|rel)?)\s+(.+?)\s{2,}"
    r".*?-\s+([a-z]{2}\d{4})\s+(\S+)\s*$",
    re.IGNORECASE,
)

#: The header line that announces Mars's five count columns.
_FIVE_COUNTS = re.compile(r"\bM1/M\s+M2/M\s+M1/M2\b", re.IGNORECASE)

#: Saturn's main page counts each of its eight satellites separately, ``S1`` to
#: ``S8``, and writes ``-`` for one that does not appear.  Its type column also
#: carries a receptor suffix, ``phot rel/S`` or ``CCD  rel/S5``, and a bare
#: ``rel.``/``abs`` with no receptor at all.
_ROW_EIGHT_COUNTS = re.compile(
    r"^\s*(\d{4})\s*-\s*(\d{4})\s+"
    r"(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+"
    r"(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+(\d+|-)\s+"
    r"(\S+(?:\s*,?\s*(?:abs|rel))?(?:/\S+)?)\s{2,}(.+?)\s{2,}"
    r".*?-\s+([a-z]{2}\d{4})\s+(\S+)\s*$",
    re.IGNORECASE,
)

#: The header line that announces Saturn's eight count columns.
_EIGHT_COUNTS = re.compile(r"\bS1\s+S2\s+S3\s+S4\b", re.IGNORECASE)


class NSDBDownloader:
    """Fetches descriptors and data files, going through the cache.

    Args:
        base_url: Catalogue root, e.g. ``https://nsdb.imcce.fr/obspos/OBS_COLL/N/``.
        cache: The cache to read from and write to.
        timeout: Per-request timeout in seconds.
        session: An existing :class:`requests.Session`.
    """

    def __init__(
        self,
        base_url: str,
        cache: NSDBCache,
        *,
        timeout: float = 30.0,
        session: requests.Session | None = None,
    ) -> None:
        self.base_url = base_url.rstrip("/") + "/"
        self.cache = cache
        self.timeout = timeout
        self.session = session or requests.Session()

    def url_for(self, identifier: str, suffix: str) -> str:
        """Absolute URL of one artefact."""
        return f"{self.base_url}{identifier}.{suffix}"

    def fetch(self, identifier: str) -> CacheEntry:
        """Return a usable cache entry, downloading or revalidating as needed."""
        policy = self.cache.policy
        if policy.mode is CacheMode.NO_CACHE:
            return self._fetch_uncached(identifier)

        entry = self.cache.get(identifier)
        if entry is not None and policy.mode is CacheMode.PREFER_CACHE and entry.is_fresh(policy):
            self.cache.verify(entry)
            return entry
        if entry is not None and policy.mode is CacheMode.OFFLINE:
            self.cache.verify(entry)
            return entry
        if entry is None and policy.mode is CacheMode.OFFLINE:
            return self.cache.require(identifier)

        with self.cache.lock(identifier):
            entry = self.cache.get(identifier)
            if entry is not None and entry.is_fresh(policy):
                return entry
            return self._download(identifier, entry)

    def _download(self, identifier: str, entry: CacheEntry | None) -> CacheEntry:
        descriptor = self._stream(self.url_for(identifier, "html"), entry)
        data = self._stream(self.url_for(identifier, "txt"), None)
        return self.cache.put(identifier, descriptor, data, base_url=self.base_url)

    def _fetch_uncached(self, identifier: str) -> CacheEntry:
        descriptor = self._stream(self.url_for(identifier, "html"), None)
        data = self._stream(self.url_for(identifier, "txt"), None)
        return self.cache.put(identifier, descriptor, data, base_url=self.base_url)

    def _stream(self, url: str, entry: CacheEntry | None) -> Path:
        headers = {}
        if entry is not None and entry.etag:
            headers["If-None-Match"] = entry.etag
        try:
            response = self.session.get(url, timeout=self.timeout, headers=headers, stream=True)
        except requests.RequestException as error:
            raise NSDBDownloadError(f"GET {url} failed: {error}") from error
        if response.status_code == 304 and entry is not None:
            self.cache.touch(entry)
            return entry.descriptor_path
        if response.status_code != 200:
            raise NSDBDownloadError(f"GET {url} returned {response.status_code}.")

        handle, temp = tempfile.mkstemp(suffix=Path(url).suffix)
        with open(handle, "wb") as stream:
            for block in response.iter_content(1 << 16):
                stream.write(block)
        return Path(temp)

    def list_datasets(
        self,
        planet: str,
        category: str | None,
        categories,
    ) -> list[DatasetSummary]:
        """Datasets published for a system, read from the category pages."""
        summaries: list[DatasetSummary] = []
        for descriptor in categories:
            if category is not None and descriptor.name != category:
                continue
            summaries.extend(self._read_category_page(planet, descriptor))
        return summaries

    def _read_category_page(self, planet: str, category) -> list[DatasetSummary]:
        url = f"{self.base_url.rstrip('/').rsplit('/', 1)[0]}/{category.page}.html"
        try:
            response = self.session.get(url, timeout=self.timeout)
        except requests.RequestException as error:
            raise NSDBDownloadError(f"GET {url} failed: {error}") from error
        if response.status_code != 200:
            raise NSDBDownloadError(f"GET {url} returned {response.status_code}.")

        text = response.text
        summaries: list[DatasetSummary] = []
        seen: set[str] = set()
        # Pluto's page counts the P1 satellite and the others separately, and
        # Mars's counts the mutual events and each satellite's own positions,
        # so those rows carry more numbers than the common one-count page.
        if _EIGHT_COUNTS.search(text):
            pattern = _ROW_EIGHT_COUNTS
        elif _FIVE_COUNTS.search(text):
            pattern = _ROW_FIVE_COUNTS
        elif _TWO_COUNTS.search(text):
            pattern = _ROW_TWO_COUNTS
        else:
            pattern = _ROW
        for line in text.splitlines():
            match = pattern.match(line)
            if match is None and pattern is _ROW_FIVE_COUNTS:
                match = _ROW_FIVE_COUNTS_TIGHT.match(line)
            if match is None:
                continue
            if pattern is _ROW_EIGHT_COUNTS:
                groups = match.groups()
                start, end = groups[0], groups[1]
                count = sum(int(value) for value in groups[2:10] if value.isdigit())
                kind, site, identifier, entry_date = groups[10:]
            elif pattern is _ROW_FIVE_COUNTS:
                groups = match.groups()
                start, end = groups[0], groups[1]
                count = sum(int(value) for value in groups[2:7] if value.isdigit())
                kind, site, identifier, entry_date = groups[7:]
                # A site that runs into the reference with one space leaves the
                # absolute/relative marker in the site field: mm0026 writes
                # "673 - Table Mount. Jacobson R.A.(2012)Private c.".
                if site.strip() in {"abs", "rel"}:
                    kind, site = f"{kind} {site.strip()}", ""
            elif pattern is _ROW_TWO_COUNTS:
                start, end, first, second, kind, site, identifier, entry_date = match.groups()
                count = int(first or 0) + int(second or 0)
            else:
                start, end, count, kind, site, identifier, entry_date = match.groups()
                count = int(count)
            if identifier in seen:
                continue
            seen.add(identifier)
            summaries.append(
                DatasetSummary(
                    identifier=identifier,
                    planet=planet,
                    category=category.name,
                    start_year=int(start),
                    end_year=int(end),
                    n_positions=count,
                    observation_type=kind.strip(),
                    site=site.strip(),
                    entry_date=entry_date.strip(),
                )
            )
        if not summaries:
            for identifier in dict.fromkeys(_DATASET_LINK.findall(text)):
                summaries.append(
                    DatasetSummary(
                        identifier=identifier,
                        planet=planet,
                        category=category.name,
                    )
                )
        return summaries
