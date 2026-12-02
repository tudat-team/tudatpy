"""Write the inputs of setup.json that the estimation_with_mpc example computes at run time.

Chooses the asteroid, downloads its MPC astrometry for the observation period of the
example, and writes the observation file and, to variables.json, the target, the propagation
epochs and the initial-state guess.
"""

import datetime
import json
import os

import numpy as np
import spiceypy
from astroquery.mpc import MPC

from tudatpy.astro import time_representation
from tudatpy.data_input import resource_paths
from tudatpy.data_input.environment_data import spice
from tudatpy.data_input.tracking_data.mpc import BatchMPC
from tudatpy.data_input.tracking_data.obs_80_cols.unpackers import OBS_TYPES_TO_DROP
from tudatpy.data_input.tracking_data.optical_utilities import datetime_to_utc_seconds

# Random numbered asteroid of the codes_300ast_20100725.bsp kernel, other than Eros (433).
# This gives 303 (Josephina), the name used in the JSON files.
kernel = os.path.join(resource_paths.get_spice_kernel_path(), "codes_300ast_20100725.bsp")
candidates = [spk_id - 2000000 for spk_id in sorted(spiceypy.spkobj(kernel)) if spk_id != 2000433]
target_mpc_code = int(np.random.default_rng(seed=905).choice(candidates))
target_name = str(target_mpc_code)

observations_start = datetime.datetime(2018, 1, 1)
observations_end = datetime.datetime(2023, 7, 1)
time_buffer = 31.0 * 86400.0

# Observations as selected by the example
batch = BatchMPC()
batch.get_observations([target_mpc_code])
batch.filter(epoch_start=observations_start, epoch_end=observations_end)


# The same MPC records in 80-column format (Note 2 filter of BatchMPC, same epochs)
def utc_epoch(record):
    day = float(record[23:32])
    date = datetime.datetime(int(record[15:19]), int(record[20:22]), int(day))
    return datetime_to_utc_seconds(date) + (day - int(day)) * 86400.0


start, end = datetime_to_utc_seconds(observations_start), datetime_to_utc_seconds(observations_end)
records = [
    str(record)
    for record in MPC.get_observations(target_mpc_code, get_mpcformat=True)["obs"]
    if str(record)[14] not in OBS_TYPES_TO_DROP and start <= utc_epoch(str(record)) <= end
]
assert len(records) == batch.size
with open(f"mpc_{target_name}_observations.txt", "w") as file:
    file.write("\n".join(records) + "\n")

# Propagation from the first observation minus the buffer to the last one plus the buffer
converter = time_representation.default_time_scale_converter()
epochs_tdb = [
    converter.convert_time(
        input_scale=time_representation.utc_scale,
        output_scale=time_representation.tdb_scale,
        input_value=float(epoch),
    )
    for epoch in (batch.table["epoch_seconds_UTC"].min(), batch.table["epoch_seconds_UTC"].max())
]
initial_time = epochs_tdb[0] - time_buffer
final_time = epochs_tdb[1] + time_buffer

# Initial guess: SPICE state with the random offset of the example
spice.load_standard_kernels()
initial_guess = spice.get_body_cartesian_state_at_epoch(
    str(2000000 + target_mpc_code), "SSB", "J2000", "NONE", initial_time
)
rng = np.random.default_rng(seed=1)
initial_guess[0:3] += (2.0 * rng.random(3) - 1.0) * 1.0e9
initial_guess[3:6] += (2.0 * rng.random(3) - 1.0) * 100.0

variables = {
    "target": target_name,
    "initial_time": initial_time,
    "final_time": final_time,
    "initial_state": initial_guess.tolist(),
}
with open("variables.json", "w") as file:
    json.dump(variables, file, indent=2)
    file.write("\n")
