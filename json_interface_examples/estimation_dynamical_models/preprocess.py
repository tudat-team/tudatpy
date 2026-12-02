"""Write the inputs that the original example computes: the MEX initial state from its SPICE kernel and the observation times.

The Mars Express kernel is the one of the original example (tudatpy-examples, estimation/ORMM_T19_031222180906_00052.BSP);
its path is the first argument, by default the current directory.
"""

import json
import sys

import numpy as np

from tudatpy.astro.time_representation import DateTime
from tudatpy.data_input.environment_data import spice

spice.load_standard_kernels()
spice.load_kernel(sys.argv[1] if len(sys.argv) > 1 else "ORMM_T19_031222180906_00052.BSP")

# Propagation and observation period of setup.json
start_epoch = DateTime(2004, 1, 1).to_epoch()
end_epoch = DateTime(2004, 1, 11).to_epoch()

initial_state = spice.get_body_cartesian_state_at_epoch(
    target_body_name="MEX",
    observer_body_name="Mars",
    reference_frame_name="ECLIPJ2000",
    aberration_corrections="none",
    ephemeris_time=start_epoch,
)
with open("initial_state.json", "w") as file:
    json.dump(initial_state.tolist(), file, indent=2)

with open("observation_times.json", "w") as file:
    json.dump(np.arange(start_epoch, end_epoch, 60.0).tolist(), file)
