import numpy as np
from tudatpy.constants import ASTRONOMICAL_UNIT, JULIAN_DAY
import pandas as pd
from warnings import warn
from tudatpy.astro.time_representation import TCB_to_TDB, julian_day_to_seconds_since_epoch
from tudatpy.astro.element_conversion import j2000_to_eclipj2000
from tudatpy.data_input.environment_data import spice
from tudatpy.data_input.tracking_data.gaia.downloader import _DEFAULT_GAIA_RESOURCES

_CATALOG = "gaiadr4"  # Gaia Data Release 4
_J2010 = 2455197.5  # Reference time J2010.0 in Julian days
_TIME_SCALE_CORRECTION = 1 - 1.550519768e-8  # See e.g. Klioner (2003)

_AU_TO_M = ASTRONOMICAL_UNIT * _TIME_SCALE_CORRECTION
_AU_PER_DAY_TO_M_PER_S = ASTRONOMICAL_UNIT / JULIAN_DAY
_HOURS_TO_S = 3600.0


def _gaia_epoch_to_tdb(jd: float) -> float:
    """Convert a Gaia epoch (TCB Julian days since J2010) to TDB seconds since J2000"""
    return TCB_to_TDB(julian_day_to_seconds_since_epoch(jd + _J2010))


def _upper_triangle_to_symmetric(values, n: int = 6) -> np.ndarray:
    """Build a symmetric matrix from its upper triangle, given row by row"""
    matrix = np.zeros((n, n))
    matrix[np.triu_indices(n)] = values
    return matrix + np.triu(matrix, 1).T


def _rotation_to(frame_orientation: str) -> np.ndarray:
    """6x6 rotation of a Cartesian state from J2000 to the given frame orientation"""
    if frame_orientation == "J2000":
        rotation = np.identity(3)
    elif frame_orientation == "ECLIPJ2000":
        rotation = j2000_to_eclipj2000()
    else:
        raise ValueError("frame_orientation must be J2000 or ECLIPJ2000")
    return np.kron(np.identity(2), rotation)


class GaiaSource:
    """
    Class that holds information related to a single object that is observed by Gaia

    Parameters
    ----------
    raw_data: dict
        Raw source data is provided in the Gaia archives
    """

    def __init__(self, raw_data: dict):
        self._source_data = self._convert_units(raw_data)
        self._body_name = self.denomination

    def __repr__(self):
        return f"GaiaSource(source_id={self.source_id}, denomination={self.denomination}, type={self.sso_type})"

    @property
    def source_data(self) -> dict:
        """Return a copy of the source data. Units are converted to SI."""
        return self._source_data.copy()

    @property
    def source_id(self) -> int:
        """Return object's unique source ID"""
        return self._source_data["source_id"]

    @property
    def denomination(self) -> str:
        """Return the official designation"""
        return self._source_data["denomination"]

    @property
    def number_mp(self) -> int:
        """Return the MPC number"""
        return self._source_data["number_mp"]

    @property
    def sso_type(self) -> int:
        """Return the SSO type. 2 = natural satellite, 3 = asteroid, 4 = comet"""
        return self._source_data["type"]

    @property
    def body_name(self) -> str:
        """Returns the body name that is used in the Tudat environment. By default, this is the denomination.
        Change using ``set_body_name(name)``"""
        return self._body_name

    def set_body_name(self, name: str) -> None:
        """Replace the default body name"""
        self._body_name = str(name)

    @property
    def has_orbit_solution(self) -> bool:
        """Indicates whether this source has an orbit solution in the Gaia archives."""
        return self._source_data["h_state_vector"] is not None

    def _require_orbit_solution(self):
        if not self.has_orbit_solution:
            raise ValueError(f"Gaia provides no orbit solution for {self}")

    def state(
        self,
        frame_origin: str = "Sun",
        frame_orientation: str = "J2000",
    ) -> tuple[float, np.ndarray]:
        """
        Return the Gaia-derived state vector of this source. An appropriate spice kernel must be loaded to translate the
        ``frame_origin``.

        Parameters
        ----------
        frame_origin : str
            Origin of the state vector, by default 'Sun'
        frame_orientation : str
            Orientation of the state vector, 'J2000' or 'ECLIPJ2000'. By default 'J2000'

        Returns
        -------
        float
            Epoch of the state vector in TDB seconds since J2000.
        np.ndarray
            Cartesian state vector in SI units.
        """
        self._require_orbit_solution()
        epoch = self._source_data["epoch_state_vector"]
        state = self._source_data["h_state_vector"].copy()  # Heliocentric J2000

        # Translate origin
        if frame_origin != "Sun":
            state = state + spice.get_body_cartesian_state_at_epoch(
                target_body_name="Sun",
                observer_body_name=frame_origin,
                reference_frame_name="J2000",
                aberration_corrections="NONE",
                ephemeris_time=epoch,
            )

        return epoch, _rotation_to(frame_orientation) @ state

    def state_covariance(self) -> tuple[float, np.ndarray]:
        """
        Return the Cartesian state covariance matrix corresponding to the ``state`` of this source. The covariance matrix follows Gaia convention
        and is Heliocentric J2000.

        Returns
        -------
        float
            Epoch of the covariance in TDB seconds since J2000.
        np.ndarray
            Cartesian state covariance matrix in SI units.
        """
        self._require_orbit_solution()
        return (
            self._source_data["epoch_state_vector"],
            self._source_data["h_state_vector_var_covar_matrix"].copy(),
        )

    def kepler_covariance(self) -> tuple[float, np.ndarray]:
        """
        Return the Keplerian covariance matrix corresponding to the ``state`` of this source.

        Returns
        -------
        float
            Epoch of the covariance in TDB seconds since J2000.
        np.ndarray
            Keplerian covariance matrix in SI and radians, ordered as
            ``[semi-major axis, eccentricity, inclination, RAAN, arg. of periapsis, mean anomaly]``
        """
        self._require_orbit_solution()
        return (
            self._source_data["epoch_state_vector"],
            self._source_data["orbital_elements_var_covar_matrix"].copy(),
        )

    @staticmethod
    def _convert_units(raw_data: dict) -> dict:
        """Convert a raw Gaia row to SI units and TDB seconds since J2000"""
        data = dict(raw_data)

        # Epochs: TCB Julian days since J2010 -> TDB seconds since J2000
        data["ref_epoch_phot"] = _gaia_epoch_to_tdb(data["ref_epoch_phot"])

        # Sources without an orbit solution have epoch 0 and no state or covariance
        orbit_columns = (
            "epoch_state_vector",
            "h_state_vector",
            "h_state_vector_var_covar_matrix",
            "orbital_elements_var_covar_matrix",
        )
        if data["epoch_state_vector"] == 0 or data["h_state_vector"] is None:
            for column in orbit_columns:
                data[column] = None
        else:
            data["epoch_state_vector"] = _gaia_epoch_to_tdb(data["epoch_state_vector"])

            # Cartesian state and covariance: AU, AU/day -> m, m/s
            state_scale = np.repeat([_AU_TO_M, _AU_PER_DAY_TO_M_PER_S], 3)
            data["h_state_vector"] = state_scale * np.asarray(data["h_state_vector"])
            state_covariance = _upper_triangle_to_symmetric(data["h_state_vector_var_covar_matrix"])
            data["h_state_vector_var_covar_matrix"] = (
                np.outer(state_scale, state_scale) * state_covariance
            )

            # Orbital element covariance: semi-major axis AU -> m, other elements are unitless
            elements_scale = np.array([_AU_TO_M, 1, 1, 1, 1, 1])
            elements_covariance = _upper_triangle_to_symmetric(
                data["orbital_elements_var_covar_matrix"]
            )
            data["orbital_elements_var_covar_matrix"] = (
                np.outer(elements_scale, elements_scale) * elements_covariance
            )

        # Arc length: days -> s
        data["arc_length"] *= JULIAN_DAY

        # Spin period: hours -> s
        for column in ("spin_period", "spin_period_error"):
            data[column] *= _HOURS_TO_S

        # Angles: deg -> rad
        for column in (
            "pole_long",
            "pole_long_error",
            "pole_long2",
            "pole_lat",
            "pole_lat_error",
            "pole_lat2",
            "phi0",
            "phi02",
        ):
            data[column] = np.deg2rad(data[column])

        # Phase slope: mag/deg -> mag/rad (per-angle unit, so multiply by deg-per-rad)
        for column in ("mag_phase_slope", "mag_phase_slope_error", "mag_phase_slope2"):
            data[column] *= 180 / np.pi

        return data


def retrieve_gaia_sources(
    *,
    mpc_numbers: list[int] | None = None,
    denominations: list[str] | None = None,
    sso_types: list[int] | None = None,
):
    """
    Retrieves a list of GaiaSource objects. These can be passed to the constructors for GaiaAstrometry to retrieve
    the astrometry. Locally downloaded SsoSource.parquet will be used if it exists. Otherwise, a query to the online
    database is attempted.

    Parameters
    ----------
    mpc_numbers : list[int]
        Queries numbered asteroids with this permanent MPC number
    denominations : list[str]
        Queries objects with this denomination. Must provide an sso type for each denomination
    sso_types : list[int]
        Types corresponding to the denominations. 2 = natural satellite, 3 = asteroid, 4 = comet

    Returns
    -------
    list[GaiaSource]
        List of queried GaiaSource objects, in no particular order
    """
    mpc_numbers = [] if mpc_numbers is None else list(mpc_numbers)
    denominations = [] if denominations is None else list(denominations)
    sso_types = [] if sso_types is None else list(sso_types)
    if not mpc_numbers and not denominations:
        raise ValueError("Must provide either MPC numbers or denominations for query")
    if any(num <= 0 for num in mpc_numbers):
        raise ValueError("mpc_number must be a positive integer")
    if len(sso_types) != len(denominations):
        raise ValueError("Every denomination must have an associated SSO type")
    if len(set(sso_types) - {2, 3, 4}) > 0:
        raise ValueError("sso_type must be either 2, 3, or 4")
    # Try loading from locally downloaded archive
    parquet_path = _DEFAULT_GAIA_RESOURCES / "SsoSource.parquet"
    if parquet_path.exists():
        filters = []
        if mpc_numbers:
            filters.append([("number_mp", "in", mpc_numbers)])
        for denomination, sso_type in zip(denominations, sso_types):
            filters.append(
                [
                    ("denomination", "==", str(denomination).strip().lower()),
                    ("type", "==", sso_type),
                ]
            )
        table = pd.read_parquet(parquet_path, filters=filters)
    # Query online databases (first astroquery, then AIP mirror)
    else:
        print("Quering Gaia sources via astroquery...")
        query = (
            f"SELECT * FROM {_CATALOG}.sso_source "
            f"WHERE {_adql_source_condition(mpc_numbers, denominations, sso_types)}"
        )
        try:
            from astroquery.gaia import Gaia

            table = Gaia.launch_job_async(query).get_results().to_pandas()
        except Exception as err:
            print(
                f"Query via astroquery failed with error: {err}. Attempting query via AIP mirror..."
            )
            try:
                table = _query_aip(query).to_pandas()
            except Exception as aip_err:
                raise RuntimeError(
                    f"Could not retrieve Gaia sources from astroquery or the AIP mirror: \n{aip_err}"
                ) from aip_err
    if table.empty:
        raise LookupError("No sources found for query")
    missing_mpc_number = set(mpc_numbers) - set(table["number_mp"])
    if missing_mpc_number:
        warn(f"No sources found matching MPC numbers {missing_mpc_number}")
    missing_denominations = set(denominations) - set(table["denomination"])
    if missing_denominations:
        warn(f"No sources found matching denominations {missing_denominations}")
    return [GaiaSource(row) for row in table.to_dict("records")]


def _adql_source_condition(
    mpc_numbers: list[int],
    denominations: list[str],
    sso_types: list[int],
) -> str:
    """ADQL 'WHERE' condition that selects sources by MPC number, or by denomination and SSO type"""
    conditions = []
    if mpc_numbers:
        conditions.append(f"number_mp IN ({', '.join(str(int(num)) for num in mpc_numbers)})")
    for denomination, sso_type in zip(denominations or [], sso_types or []):
        quoted = "'" + str(denomination).strip().lower().replace("'", "''") + "'"
        conditions.append(f"(denomination = {quoted} AND type = {int(sso_type)})")
    if not conditions:
        raise ValueError("No sources given")
    return " OR ".join(conditions)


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
