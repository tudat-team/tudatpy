"""Write the inputs that the original example computes: the Delfi-C3 initial state from its TLE and the observation times."""

import json

import numpy as np

from tudatpy.astro.time_representation import DateTime
from tudatpy.data_input.environment_data import spice
from tudatpy.dynamics import environment_setup

spice.load_standard_kernels()

# The propagation in setup.json starts 10 s before the first observation and ends 10 s after the last.
observation_start_epoch = DateTime(2000, 1, 1).to_epoch()
observation_end_epoch = DateTime(2000, 1, 4).to_epoch()
time_buffer = 10.0

delfi_tle = environment_setup.ephemeris.sgp4(
    "1 32789U 07021G   08119.60740078 -.00000054  00000-0  00000+0 0  9999",
    "2 32789 098.0082 179.6267 0015321 307.2977 051.0656 14.81417433    68",
)
delfi_ephemeris = environment_setup.create_body_ephemeris(delfi_tle, "Delfi-C3")
with open("initial_state.json", "w") as file:
    json.dump(
        delfi_ephemeris.cartesian_state(observation_start_epoch - time_buffer).tolist(),
        file,
        indent=2,
    )

with open("observation_times.json", "w") as file:
    json.dump(np.arange(observation_start_epoch, observation_end_epoch, 60.0).tolist(), file)
