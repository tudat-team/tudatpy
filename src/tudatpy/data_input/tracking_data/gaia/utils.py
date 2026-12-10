from pathlib import Path
from tudatpy.resource_installer import (
    DEFAULT_CACHE,
    DEFAULT_DEST,
    _verify_md5,
    download_extra_file,
)

try:
    import duckdb

    DUCKDB_AVAILABLE = True
except ModuleNotFoundError:
    DUCKDB_AVAILABLE = False

_DEFAULT_GAIA_RESOURCES = DEFAULT_DEST / "gaia"
_OBSERVATION_PARQUET = _DEFAULT_GAIA_RESOURCES / "SsoObservation.parquet"
_SOURCE_PARQUET = _DEFAULT_GAIA_RESOURCES / "SsoSource.parquet"


def _download_parquet_files(
    destination_path: Path,
    catalog_name: str,
    force: bool = False,
) -> list[Path]:
    """Downloads the individual parquet files into the same directory, for one catalog (e.g. SsoObservation)"""
    destination_path.mkdir(parents=True, exist_ok=True)
    base_url = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Solar_system/" + catalog_name
    md5sums_url = f"{base_url}/_MD5SUM.txt"
    md5sums_file = download_extra_file(md5sums_url, destination_path, DEFAULT_CACHE, force)
    files_and_checksums = {}
    with open(md5sums_file, "r") as f:
        for line in f:
            checksum, file_url = line.strip().split()
            files_and_checksums[file_url] = checksum
    md5sums_file.unlink()
    max_tries = 3
    files_to_join = []
    for file_url, checksum in files_and_checksums.items():
        file_name = file_url.rsplit("/", 1)[-1]
        path_to_file = destination_path / file_name
        files_to_join.append(path_to_file)
        if path_to_file.is_file() and not force and _verify_md5(path_to_file, checksum):
            continue
        for i in range(max_tries):  # Attempt 3 times
            download_extra_file(
                f"{base_url}/{file_url[2:]}",  # remove preceding ./
                path_to_file,
                DEFAULT_CACHE,
                True,
            )
            if _verify_md5(path_to_file, checksum):
                break
            if i == max_tries - 1:
                raise RuntimeError(
                    f"Could not verify MD5 checksum for {file_name}. Aborting download."
                )
    return files_to_join


def _join_parquet_files(
    destination_path: Path,
    files_to_join: list[Path],
    parquet_name: str,
    requested_columns: list[str] | None = None,
    memory_limit_gb: float = 4.0,
    thread_limit: int = 4,
) -> Path:
    """Joins parquet files of a catalog into one larger, sorted parquet file.
    Uses ``memory_limit_gb`` of RAM during sorting, the rest spills to disk."""
    temp_dir = destination_path / "tmp"
    temp_dir.mkdir(parents=True, exist_ok=True)

    connection = duckdb.connect()
    connection.execute(f"SET memory_limit = '{memory_limit_gb}GB'")
    connection.execute("SET temp_directory = '{}'".format(str(temp_dir).replace("'", "''")))
    connection.execute(f"SET threads = {thread_limit}")
    requested_columns = ", ".join(requested_columns) if requested_columns else "*"
    parquet_path = destination_path / (parquet_name + ".parquet")
    temp_parquet_path = temp_dir / parquet_path.name
    connection.execute(
        """
        COPY (
            SELECT {}
            FROM read_parquet(?)
            ORDER BY source_id
        )
        TO '{}'
        (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 250000)
        """.format(requested_columns, str(temp_parquet_path).replace("'", "''")),
        [[str(path) for path in files_to_join]],
    )
    connection.close()

    if not temp_parquet_path.is_file():
        raise FileNotFoundError("Parquet join failed")
    for file in files_to_join:
        file.unlink()  # Remove individual parquets
    temp_parquet_path.replace(parquet_path)
    temp_parquet_path.parent.rmdir()
    return parquet_path


def download_gaia_archive(
    destination_path: Path | str | None = None,
    force: bool = False,
    memory_limit_gb: float = 4.0,
    thread_limit: int = 4,
) -> None:
    """
    This function downloads and stores a local copy of the Gaia archives ( https://gea.esac.esa.int/archive/)

    This function downloads Gaia DR4 astrometry and orbital data for all objects included in this release.
    It downloads the individual parquet files from https://cdn.gea.esac.esa.int/?prefix=Gaia/, and joins them
    into a single, sorted (by object) parquet file for faster lookups. The downloaded astrometry is stored under
    "SsoObservation.parquet", the source data are stored as "SsoSource.parquet".

    Requires ``duckdb`` to be installed.

    Parameters
    ----------
    destination_path : Path | str, optional
        Define path to which the output files are written. If None, it is stored under
        ``~/.tudat/resource/gaia/``
    force : bool
        Forces files to be overwritten. By default, False
    memory_limit_gb : float
        RAM size to use while joining parquets. Decrease if the joining causes problems. By default, 4
    thread_limit : int
        Number of threads to use for joining parquets. Decrease if the joining causes problems. By default, 4
    """
    if not DUCKDB_AVAILABLE:
        raise ModuleNotFoundError(
            "Gaia DR4 downloader requires DuckDB to be installed. "
            "Run ``conda install duckdb`` from your tudatpy environment."
        )
    if destination_path is None:
        destination_path = _DEFAULT_GAIA_RESOURCES
    destination_path = Path(destination_path)
    for catalog in ("SsoObservation", "SsoSource"):
        parquet_path = destination_path / (catalog + ".parquet")
        if parquet_path.is_file() and not force:
            continue
        print("Downloading Gaia DR4 parquet files...")
        files_to_join = _download_parquet_files(destination_path, catalog, force)
        print("Joining Gaia DR4 parquet files...")
        _join_parquet_files(
            destination_path,
            files_to_join,
            catalog,
            None,
            memory_limit_gb,
            thread_limit,
        )


def _query_aip(query: str):
    """Run an ADQL query on the AIP mirror of the Gaia archive and return an astropy table"""
    from io import BytesIO
    from astropy.io.votable import parse
    import requests

    response = requests.get(
        "https://gaia.aip.de/tap/sync",
        params={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "votable",
            "MAXREC": 200000,
            "QUERY": query,
        },
        timeout=30.0,
    )
    response.raise_for_status()
    result = parse(BytesIO(response.content))
    for resource in result.resources:
        for info in resource.infos:
            if info.name == "QUERY_STATUS" and info.value != "OK":
                raise RuntimeError(f"Gaia AIP query {info.value}: {info.content}")
    return result.get_first_table().to_table(use_names_over_ids=True)
