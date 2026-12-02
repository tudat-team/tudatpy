"""Write the inputs of setup.json that mpc_radar_gaia_estimation.py downloads or computes at run time.

Reads the target from variables.json. Downloads the MPC astrometry of the target and writes the records of the observation period, without
the excluded observatories, to an 80-column file, except the occultation astrometry (code 275), which
is written to an ADES file with the uncertainty of 5 mas that the script assigns to it. Writes the
target's SPICE ID, the observation period, the propagation epochs, the initial-state guess (Horizons),
the perturber ephemeris interval, the radius of the shape model used by the Gaia photocenter correction
(SBDB) and the Earth GM converted to TDB to variables.json.
"""

import datetime
import json
import xml.etree.ElementTree as ET

import numpy as np
from astroquery.mpc import MPC

from tudatpy import constants
from tudatpy.astro import time_representation
from tudatpy.data_input.environment_data import spice
from tudatpy.data_input.environment_data.sbdb import SBDBquery
from tudatpy.data_input.tracking_data import get_tracking_data_epoch_bounds
from tudatpy.data_input.tracking_data.ades import read_ades_data
from tudatpy.data_input.tracking_data.ades.parsers import CATALOG_DICT
from tudatpy.data_input.tracking_data.gaia import read_gaia_astrometry_data
from tudatpy.data_input.tracking_data.jpl_radar import read_jpl_radar_data
from tudatpy.data_input.tracking_data.mpc import BatchMPC
from tudatpy.data_input.tracking_data.obs_80_cols import read_80_column_data
from tudatpy.data_input.tracking_data.optical_utilities import datetime_to_utc_seconds
from tudatpy.dynamics import environment_setup

with open("variables.json") as file:
    TARGET = json.load(file)["target"]
OBSERVATION_START = datetime.datetime(2000, 1, 1)
OBSERVATION_END = datetime.datetime(2026, 7, 1)
EXCLUDED_OBSERVATORIES = [
    "C57",
    "C51",
    "786",
    "258",
    "704",
    "S04",
    "C53",
    "E54",
    "R39",
    "V55",
    "X26",
]
OCCULTATION_UNCERTAINTY_ARCSEC = 0.005

# MPC records of the observation period, without excluded observatories and radar records
batch = BatchMPC()
batch.get_observations([TARGET], use_mpc80_format=True)
batch.filter(
    epoch_start=OBSERVATION_START,
    epoch_end=OBSERVATION_END,
    observatories_exclude=EXCLUDED_OBSERVATORIES,
)


def utc_epoch(record):
    day = float(record[23:32])
    date = datetime.datetime(int(record[15:19]), int(record[20:22]), int(day))
    return datetime_to_utc_seconds(date) + (day - int(day)) * 86400.0


start, end = datetime_to_utc_seconds(OBSERVATION_START), datetime_to_utc_seconds(OBSERVATION_END)
records = [
    str(record)
    for record in MPC.get_observations(TARGET, get_mpcformat=True)["obs"]
    if str(record)[14] not in "Rr"
    and str(record)[77:80] not in EXCLUDED_OBSERVATORIES
    and start <= utc_epoch(str(record)) <= end
]
with open(f"mpc_{TARGET}_observations.txt", "w") as file:
    file.write("\n".join(record for record in records if record[77:80] != "275") + "\n")

# Occultation astrometry (code 275) with the observer positions and the uncertainty of the script
ades = ET.Element("ades", version="2022")
observation_data = ET.SubElement(ET.SubElement(ades, "obsBlock"), "obsData")
catalog_names = {letter: name for name, letter in CATALOG_DICT.items()}
for row in batch.table[batch.table["observatory"] == "275"].itertuples():
    fields = {
        "permID": TARGET,
        "mode": "OCC",
        "stn": "275",
        "sys": "ICRF_KM",
        "ctr": "399",
        "pos1": repr(row.spacecraft_position_x / 1000.0),
        "pos2": repr(row.spacecraft_position_y / 1000.0),
        "pos3": repr(row.spacecraft_position_z / 1000.0),
        "obsTime": time_representation.DateTime.from_epoch(row.epoch_seconds_UTC).to_iso_string(
            add_T=True, number_of_digits_seconds=6
        )
        + "Z",
        "ra": repr(np.degrees(row.RA) % 360.0),
        "dec": repr(np.degrees(row.DEC)),
        "rmsRA": repr(OCCULTATION_UNCERTAINTY_ARCSEC),
        "rmsDec": repr(OCCULTATION_UNCERTAINTY_ARCSEC),
        "astCat": catalog_names[row.catalog],
    }
    optical = ET.SubElement(observation_data, "optical")
    for name, value in fields.items():
        ET.SubElement(optical, name).text = value
ET.indent(ades)
ET.ElementTree(ades).write(f"mpc_{TARGET}_occultations.xml", encoding="utf-8", xml_declaration=True)

# Tracking data as read by setup.json
mpc_data, _ = read_80_column_data([f"mpc_{TARGET}_observations.txt"])
occultation_data, _ = read_ades_data(f"mpc_{TARGET}_occultations.xml")
radar_data, _ = read_jpl_radar_data(TARGET, TARGET, start, end, timeout=60.0)
gaia_data, _ = read_gaia_astrometry_data(
    int(TARGET),
    parquet_path=f"gaia_{TARGET}_fpr.parquet",
    epoch_start=time_representation.DateTime.from_python_datetime(OBSERVATION_START).to_epoch(),
    epoch_end=time_representation.DateTime.from_python_datetime(OBSERVATION_END).to_epoch(),
)
tracking_data = mpc_data + occultation_data + radar_data + gaia_data
assert sum(len(data.epochs) for data in mpc_data + occultation_data) == len(batch.table)

# Estimation epoch: middle of the observations (or J2000, if later); propagation with a buffer of two months
first_observation, last_observation = (
    float(epoch) for epoch in get_tracking_data_epoch_bounds(tracking_data)
)
estimation_epoch = max(0.0, 0.5 * (first_observation + last_observation))
first_epoch = first_observation - 2.0 * 31.0 * constants.JULIAN_DAY
final_epoch = last_observation + 2.0 * 31.0 * constants.JULIAN_DAY

# Initial guess: Horizons state at the estimation epoch, from the same query as the target's ephemeris
spice.load_standard_kernels()
horizons_ephemeris = environment_setup.create_body_ephemeris(
    environment_setup.ephemeris.jpl_horizons(
        horizons_query=f"{TARGET};",
        horizons_location="500@10",
        frame_origin="Sun",
        frame_orientation="J2000",
        epoch_start=first_epoch,
        epoch_end=final_epoch,
        epoch_step="24h",
        extended_query=True,
    ),
    TARGET,
)
initial_state = horizons_ephemeris.cartesian_state(estimation_epoch)

# Radius of the target's spherical shape model (photocenter correction): half the SBDB diameter,
# read from the raw SBDB response when astroquery drops its unit (asymmetric errors), as in the script
try:
    target_radius = 0.5 * SBDBquery(TARGET).diameter
except ValueError:
    from astropy import units
    from astroquery.jplsbdb import SBDB

    parameters = SBDB.query_async(TARGET, phys=True).json().get("phys_par", [])
    diameter = next(parameter for parameter in parameters if parameter["name"] == "diameter")
    target_radius = 0.5 * (float(diameter["value"]) * units.Unit(diameter["units"])).to_value(
        units.m
    )

# Earth GM of the gravity field model (TT-compatible) converted to TDB (IERS Conventions 2010, Sec. 1.2)
earth_gravitational_parameter = (
    environment_setup.get_default_body_settings(["Earth"], "SSB", "J2000")
    .get("Earth")
    .gravity_field_settings.gravitational_parameter
    * (1.0 - 1.550519768e-8)
    / (1.0 - 6.969290134e-10)
)

variables = {
    "target": TARGET,
    "target_spice_id": f"2{int(TARGET):06d}",
    "observation_start": time_representation.DateTime.from_python_datetime(
        OBSERVATION_START
    ).to_epoch(),
    "observation_end": time_representation.DateTime.from_python_datetime(
        OBSERVATION_END
    ).to_epoch(),
    "initial_time": estimation_epoch,
    "initial_state": initial_state.tolist(),
    "arc_start": first_epoch,
    "arc_end": final_epoch,
    "perturber_ephemeris_start": first_epoch - constants.JULIAN_YEAR,
    "perturber_ephemeris_end": final_epoch + constants.JULIAN_YEAR,
    "target_radius": target_radius,
    "earth_gravitational_parameter": earth_gravitational_parameter,
}
with open("variables.json", "w") as file:
    json.dump(variables, file, indent=2)
    file.write("\n")
