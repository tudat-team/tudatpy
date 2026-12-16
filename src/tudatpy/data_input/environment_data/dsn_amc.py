"""Zenith path delays from DSN Advanced Media Calibration (AMC) files."""

from __future__ import annotations

import numpy as np

from tudatpy.kernel.data_input.environment_data import (
    get_valid_dsn_amc_zenith_delays,
    read_dsn_amc_file,
)


def read_dsn_amc_zenith_delays(
    file_names: dict[str, list[str]],
) -> dict[str, dict[float, np.ndarray]]:
    """Read the valid zenith path delays of a number of DSN Advanced Media Calibration (AMC) files per station.

    Combines :func:`read_dsn_amc_file` and :func:`get_valid_dsn_amc_zenith_delays`, with the default rejection
    criteria of the latter.

    Parameters
    ----------
    file_names : dict[str, list[str]]
        Names of the AMC files of each station, with the station name as key

    Returns
    -------
    dict[str, dict[float, numpy.ndarray]]
        For each station, the zenith [dry, wet] path delays [m], with UTC time (seconds since J2000) as key, which can
        be used as input for
        :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.measured_tropospheric_light_time_correction`
    """

    return {
        station: {
            time: delays
            for file_name in station_file_names
            for time, delays in get_valid_dsn_amc_zenith_delays(
                read_dsn_amc_file(file_name)
            ).items()
        }
        for station, station_file_names in file_names.items()
    }
