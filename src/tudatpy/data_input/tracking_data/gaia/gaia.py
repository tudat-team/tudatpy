"""
Retrieve Gaia DR4 astrometry from the archives
"""

import numpy as np
import pandas as pd
from datetime import datetime
from tudatpy.astro.time_representation import (
    julian_day_to_seconds_since_epoch,
    TCB_to_TDB,
    DateTime,
    TimeScales,
    default_time_scale_converter,
    tdb_scale,
)
from tudatpy.data_input.tracking_data import (
    AngularObservationCorrectionSettings,
    set_block_weights,
    TrackingData,
    TrackingSupplementaryData,
    TranslationalStateSupplementaryData,
)
from tudatpy.constants import ASTRONOMICAL_UNIT, JULIAN_DAY
from scipy.linalg import block_diag
from scipy.constants import arcsec
import copy
from collections.abc import Iterable
from tudatpy.data_input.tracking_data.gaia.sources import GaiaSource, retrieve_gaia_sources
from tudatpy.data_input.tracking_data.gaia.utils import _query_aip, _OBSERVATION_PARQUET

# Constants
_J2010 = 2455197.5  # Reference time J2010.0 in Julian days
_TIME_SCALE_CORRECTION = 1 - 1.550519768e-8  # See e.g. Klioner (2003)
_TIME_SCALE_CONVERTER = default_time_scale_converter()


class GaiaAstrometry:
    """The class acts as a container for all Gaia astrometric observations and its metadata. It takes care of
    retrieval, filtering/correcting of observations, applying weights and conversion to a tudat-compatible format.

    Parameters
    ----------
    sources: list[GaiaSource]
        List of GaiaSource objects, that are retrieved using ``retrieve_gaia_sources``. Unique objects are stored
        on ``sources``.
    """

    def __init__(self, sources: list[GaiaSource]) -> None:
        """
        Retrieves Gaia observations from unique source IDs stored on ``sources``.
        First attempts to load from parquet that is downloaded via ``download_gaia_archive``.
        If not present, it loads from the online databases. First, it attempts astroquery. If that fails, another
        attempt is made at the AIP mirror.
        """
        if not sources:
            raise ValueError("No Gaia sources provided")
        unique_sources = {source.source_id: source for source in sources}
        unique_ids = list(unique_sources.keys())
        # Try parquet load
        if _OBSERVATION_PARQUET.exists():
            table = pd.read_parquet(_OBSERVATION_PARQUET, filters=[("source_id", "in", unique_ids)])
        # Try online query (first astroquery, then AIP mirror)
        else:
            query = """
            SELECT * 
            FROM gaiadr4.sso_observation
            WHERE source_id IN ({})
            """.format(", ".join(map(str, unique_ids)))
            try:
                print("Retrieving observations via astroquery...")
                from astroquery.gaia import Gaia

                table = Gaia.launch_job_async(query).get_results().to_pandas()
            except Exception as err:
                print(
                    f"Query via astroquery failed with error {err}. Attempting query via AIP mirror"
                )
                try:
                    table = _query_aip(query).to_pandas()
                except Exception as err:
                    raise RuntimeError(
                        "Could not retrieve observations from astroquery or AIP"
                    ) from err

        self._sources = unique_sources
        self._table = self._convert_units(table)

    @property
    def sources(self) -> dict[int, GaiaSource]:
        """Returns unique ``GaiaSource`` objects stored on this object, as a dict with keys the source_id and values the
        ``GaiaSource`` object."""
        return self._sources

    @property
    def table(self) -> pd.DataFrame:
        """Read-only copy of the astrometry table."""
        return self._table.copy()

    def __repr__(self):
        source_count, transit_count = (
            self._table["source_id"].nunique(),
            self._table["transit_id"].nunique(),
        )
        observation_count = len(self._table)
        return f"GaiaAstrometry(sources={source_count}, transits={transit_count}, observations={observation_count})"

    def copy(self) -> "GaiaAstrometry":
        """Get a copy of the ``GaiaAstrometry`` object.

        Returns
        -------
        GaiaAstrometry
            Deep copy of the current ``GaiaAstrometry`` object.
        """
        return copy.deepcopy(self)

    def _get_observation_covariance(self, table: pd.DataFrame) -> list:
        """
        Build observation covariance matrix for one asteroid. Returns a list of blocks that represent the covariance
        over single transits, in the same order as  the observations
        """
        components_to_matrix = lambda ra, dec, corr: np.array(
            [[ra**2, ra * dec * corr], [ra * dec * corr, dec**2]]
        )
        observation_covariance_matrix = []

        # Transit ID must be increasing with epoch to build a matrix consistent with the observations:
        if not table["transit_id"].is_monotonic_increasing:
            raise RuntimeError(
                "Error while building observation covariance matrix: possible broken observation entries"
            )

        for transit_id, transit_rows in table.groupby("transit_id", sort=False):

            transit_length = len(transit_rows)

            # Sigma's and correlation for current transit:
            uncertainty_random = transit_rows[
                ["ra_error_random", "dec_error_random", "ra_dec_correlation_random"]
            ]
            uncertainty_systematic = transit_rows[
                ["ra_error_systematic", "dec_error_systematic", "ra_dec_correlation_systematic"]
            ]

            # Random and systematic components of covariance for current transit
            covariance_random = block_diag(
                *[
                    components_to_matrix(ra, dec, corr)
                    for ra, dec, corr in uncertainty_random.to_numpy()
                ]
            )
            covariance_systematic_submatrix = components_to_matrix(
                *uncertainty_systematic.iloc[0]
            )  # Systematic component is constant over transit
            covariance_systematic = np.tile(
                covariance_systematic_submatrix, (transit_length, transit_length)
            )

            observation_covariance_matrix.append(covariance_random + covariance_systematic)

        return observation_covariance_matrix

    def to_tracking_data(
        self,
        light_deflection_bodies: Iterable[str] | None = None,
        photocenter_correction: bool = False,
    ) -> tuple[list[TrackingData], list[TrackingSupplementaryData]]:
        """Collect Gaia observations into one :class:`~tudatpy.data_input.tracking_data.TrackingData` object per
        transit and attach the observation weights according to the Gaia weighting scheme.
        Observations remain uncorrected, in the ``J2000`` frame. Requested corrections
        are evaluated when creating the observation dataset with ``apply_corrections=True``.
        Each CCD observation carries its scan angle [rad] as numerical metadata
        under the key ``"along_scan_angle"``.

        Parameters
        ----------
        light_deflection_bodies : Iterable[str] | None, optional
            Body names of bodies that exert relativistic light-deflection in the environment. Each body must have an
            ephemeris and mass. The bodies being estimated must also have an ephemeris so that their position in time
            can be retrieved. If ``None``, no correction will be applied.
        photocenter_correction : bool, optional
            If true, computes the photocenter-barycenter offset for each observation. The sun, Gaia and the estimated
            bodies must have an ephemeris in the environment. The estimated bodies must also have a shape model, of the
            type ``SphericalBodyShapeModel`` or ``TriAxialEllipsoidBodyShapeModel``.

        Returns
        -------
        tuple[list[TrackingData], list[TrackingSupplementaryData]]
            One tracking-data object per transit and one shared Gaia geocentric state
            history, including velocities, with Earth origin, J2000 orientation and
            TDB epochs.
        """
        # Force the weight matrix to be completely symmetric (due to possible numerical error introduced in inversion)
        force_symmetric = lambda mat: (mat + mat.T) / 2

        correction_settings = AngularObservationCorrectionSettings(
            light_deflection_bodies=(
                [] if light_deflection_bodies is None else list(light_deflection_bodies)
            ),
            photocenter_correction=photocenter_correction,
        )
        tracking_data_objects = []

        body_names = [source.body_name for source in self._sources.values()]
        if len(set(body_names)) != len(self._sources):
            raise ValueError("Body names assigned to different Gaia sources must be unique.")

        for source_id, table_for_object in self._table.groupby("source_id", sort=False):

            body_name = self.sources[source_id].body_name
            observation_covariance_matrices = self._get_observation_covariance(table_for_object)

            for (_, transit_rows), covariance_matrix in zip(
                table_for_object.groupby("transit_id", sort=False),
                observation_covariance_matrices,
            ):
                observation_angles = transit_rows.loc[:, ["ra", "dec"]].to_numpy()
                observation_times = transit_rows["epoch"].to_numpy()

                tracking_data = TrackingData(
                    observable_type="AngularPosition",
                    link_ends=[
                        ((body_name, ""), "transmitter"),
                        (("Gaia", ""), "receiver"),
                    ],
                    observations=[
                        np.array(observation, dtype=float) for observation in observation_angles
                    ],
                    epochs=observation_times.tolist(),
                    reference_link_end="receiver",
                    time_scale="TDB",
                )

                weight_matrix = force_symmetric(np.linalg.inv(covariance_matrix))
                tracking_data.weight_settings.set_observation_weight_settings(
                    set_block_weights(weight_matrix)
                )
                tracking_data.correction_settings.set_observation_correction_settings(
                    correction_settings
                )
                tracking_data.add_numerical_observation_metadata(
                    "along_scan_angle", transit_rows["position_angle_scan"].tolist()
                )
                tracking_data_objects.append(tracking_data)

        if self._table.empty:
            return tracking_data_objects, []
        state_columns = [
            component + "_gaia_geocentric" for component in ("x", "y", "z", "vx", "vy", "vz")
        ]
        supplementary_data = TrackingSupplementaryData("Gaia", "")
        supplementary_data.translational_state_supplementary_data = (
            TranslationalStateSupplementaryData(
                state_history=dict(
                    zip(self._table["epoch"], self._table[state_columns].to_numpy())
                ),
                frame_origin="Earth",
                is_velocity_defined=True,
                time_scale="TDB",
                frame_orientation="J2000",
            )
        )
        return tracking_data_objects, [supplementary_data]

    @staticmethod
    def _convert_units(table: pd.DataFrame) -> pd.DataFrame:
        """Convert raw table values into a tudat-compatible format."""
        table = table.copy()

        # Convert Gaia TCB to tudat TDB epoch
        gaia_to_tudat_epoch = lambda jd: TCB_to_TDB(julian_day_to_seconds_since_epoch(jd + _J2010))
        table["epoch"] = table["epoch"].apply(gaia_to_tudat_epoch)

        # Convert angles to rad
        table["ra"] = (np.deg2rad(table["ra"]) + np.pi) % (2 * np.pi) - np.pi
        table["dec"] = np.deg2rad(table["dec"])
        table["position_angle_scan"] = np.deg2rad(table["position_angle_scan"])

        # Convert mas to radians
        table[
            ["ra_error_random", "dec_error_random", "ra_error_systematic", "dec_error_systematic"]
        ] *= (arcsec / 1e3)

        # Remove the cos delta factor from the right ascension uncertainty values
        table["ra_error_random"] /= np.cos(table["dec"])
        table["ra_error_systematic"] /= np.cos(table["dec"])

        # Convert Gaia state vectors to SI, apply correction to position vectors due to time scale change
        position_labels = [
            "x_gaia",
            "y_gaia",
            "z_gaia",
            "x_gaia_geocentric",
            "y_gaia_geocentric",
            "z_gaia_geocentric",
        ]
        table.loc[:, position_labels] *= ASTRONOMICAL_UNIT * _TIME_SCALE_CORRECTION
        velocity_labels = [
            "vx_gaia",
            "vy_gaia",
            "vz_gaia",
            "vx_gaia_geocentric",
            "vy_gaia_geocentric",
            "vz_gaia_geocentric",
        ]
        table.loc[:, velocity_labels] *= ASTRONOMICAL_UNIT / JULIAN_DAY

        return table.sort_values(by=["source_id", "epoch"]).reset_index(drop=True)

    def apply_filters(
        self,
        exclude_poor_observations: bool = True,
        source_ids: list[int] | None = None,
        epoch_start: float | DateTime | None = None,
        epoch_end: float | DateTime | None = None,
        transit_ids: list[int] | None = None,
        observation_ids: list[int] | None = None,
    ) -> None:
        """
        Apply filters to the set of observations in-place. This modifies the dataset. In any case, this function should
        be called **before** creating ``TrackingData`` objects.

        Parameters
        ----------
        exclude_poor_observations : bool
            Exclude observations which have ``astrometric_outcome_ccd != 1`` or ``astrometric_outcome_transit != 1``.
            These observations may be affected by one of several issues and can be unreliable. See Gaia documentation
            for more information.
        source_ids : list[int], optional
            Remove objects with this source ID.
        epoch_start : float | DateTime, optional
            Remove observations before this epoch
        epoch_end : float | DateTime, optional
            Remove observations later than this epoch.
        transit_ids : list[int] | None, optional
            Removes complete transits with this ID.
        observation_ids : list[int] | None, optional
            Removes individual CCD observations with this observation ID.
        """
        # Filter observations
        if exclude_poor_observations:
            poor_observation_filter = (self._table["astrometric_outcome_ccd"] != 1) | (
                self._table["astrometric_outcome_transit"] != 1
            )
            self._table = self._table[~poor_observation_filter]

        # Filter by epoch
        if isinstance(epoch_start, DateTime):
            epoch_start = epoch_start.epoch()
        if isinstance(epoch_end, DateTime):
            epoch_end = epoch_end.epoch()

        if epoch_start is not None:
            epoch_start_filter = self._table["epoch"] >= epoch_start
            self._table = self._table[epoch_start_filter]
        if epoch_end is not None:
            epoch_end_filter = self._table["epoch"] <= epoch_end
            self._table = self._table[epoch_end_filter]

        # Filter objects
        if source_ids is not None:
            self._table = self._table[~self._table["source_id"].isin(source_ids)]

        # Filter transits and CCD observations
        if transit_ids is not None:
            self._table = self._table[~self._table["transit_id"].isin(transit_ids)]
        if observation_ids is not None:
            self._table = self._table[~self._table["observation_id"].isin(observation_ids)]

        if self._table.empty:
            raise RuntimeError("No observations left after applying filters")


def read_gaia_astrometry_data(
    target: int | str,
    target_type: int | None = None,
    target_body_name: str | None = None,
    epoch_start: float | DateTime | datetime | None = None,
    epoch_end: float | DateTime | datetime | None = None,
    time_scale: TimeScales = tdb_scale,
) -> tuple[list[TrackingData], list[TrackingSupplementaryData]]:
    """Convenience wrapper function around :class:`~tudatpy.data_input.tracking_data.gaia.GaiaAstrometry`, that
    retrieves the astrometry for one object and converts it into ``TrackingData``. Filters poor observations
    (``exclude_poor_observations=True``) and applies the solar relativistic light-deflection correction.

    Parameters
    ----------
    target : int | str
        Permanent MPC asteroid number, or denomination (needed for natural satellites). Digits are interpeted as MPC
        number
    target_type: int | None
        Type of the target (2 = natural satellite, 3 = asteroid, 4 = comet). If None, it is assumed target is an asteroid
    target_body_name : str, optional
        Body name to use for the target in the environment. If None, uses the default name.
    epoch_start, epoch_end : float | DateTime | datetime, optional
        Inclusive interval bounds, in seconds since J2000 or calendar dates.
    time_scale : TimeScales, default tdb_scale
        Time scale of the interval bounds. They are converted to Gaia's TDB scale.

    Returns
    -------
    list[TrackingData]
        List of TrackingData objects (empty if no data is found)
    list[TrackingSupplementaryData]
        List of supplementary TrackingData objects (empty if no data is found)
    """
    if isinstance(epoch_start, datetime):
        epoch_start = DateTime.from_python_datetime(epoch_start).epoch()
    elif isinstance(epoch_start, DateTime):
        epoch_start = epoch_start.epoch()
    if isinstance(epoch_end, datetime):
        epoch_end = DateTime.from_python_datetime(epoch_end).epoch()
    elif isinstance(epoch_end, DateTime):
        epoch_end = epoch_end.epoch()
    if time_scale != tdb_scale:
        if epoch_start is not None:
            epoch_start = _TIME_SCALE_CONVERTER.convert_time(
                time_scale, tdb_scale, float(epoch_start)
            )
        if epoch_end is not None:
            epoch_end = _TIME_SCALE_CONVERTER.convert_time(time_scale, tdb_scale, float(epoch_end))
    if epoch_start is not None and epoch_end is not None and epoch_start > epoch_end:
        raise ValueError("Gaia interval start must not be later than its end.")
    try:
        if str(target).isdigit():
            source = retrieve_gaia_sources(mpc_numbers=[int(target)])
        else:
            source = retrieve_gaia_sources(
                denominations=[str(target)], sso_types=[target_type] if target_type else [3]
            )
    except LookupError:
        print(f"No source found matching {target}")
        return [], []
    if target_body_name:
        source[0].set_body_name(target_body_name)
    gaia = GaiaAstrometry(source)
    try:
        gaia.apply_filters(
            exclude_poor_observations=True, epoch_start=epoch_start, epoch_end=epoch_end
        )
    except RuntimeError as error:
        if str(error) == "No observations left after applying filters":
            print(f"No Gaia observations for {target} in the selected interval.", flush=True)
            return [], []
        raise
    table = gaia.table
    print(
        f"Loaded {len(table)} Gaia CCD observations in "
        f"{table.transit_id.nunique()} transits for {target}.",
        flush=True,
    )
    return gaia.to_tracking_data(
        light_deflection_bodies=("Sun",),
    )
