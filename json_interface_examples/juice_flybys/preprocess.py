"""Download the JUICE kernels, find the Ganymede flybys of JUICE and write one propagation arc per flyby.

The flyby search is the find_closest_approaches function of the original example. Each arc starts at the
closest approach, from the SPICE state of JUICE (NAIF ID -28) with respect to Ganymede, and is propagated
one hour backwards and forwards.
"""

import json
import urllib.request
from pathlib import Path

import numpy as np

from tudatpy import constants
from tudatpy.data_input.environment_data import spice

flyby_moon = "Ganymede"
kernels = ["kernels/kernel_juice.bsp", "kernels/kernel_noe.bsp"]
for kernel in kernels:
    if not Path(kernel).exists():
        Path(kernel).parent.mkdir(exist_ok=True)
        urllib.request.urlretrieve(
            "https://raw.githubusercontent.com/tudat-team/tudatpy-examples/master/" + kernel, kernel
        )
spice.load_standard_kernels(kernels)


def distance_to_moon(time):
    return np.linalg.norm(
        spice.get_body_cartesian_position_at_epoch("-28", flyby_moon, "J2000", "none", time)
    )


def find_closest_approaches(lower_time_bound, upper_time_bound, threshold):
    flyby_times = []
    tolerance = 1.0
    step = 100.0
    lower_time = lower_time_bound
    mid_time = lower_time_bound + step
    upper_time = lower_time_bound + 2.0 * step
    while upper_time <= upper_time_bound:
        upper_value = distance_to_moon(upper_time)
        mid_value = distance_to_moon(mid_time)
        lower_value = distance_to_moon(lower_time)
        if (upper_value - mid_value) > 0 and (mid_value - lower_value) < 0:
            current_lower_time = lower_time
            current_upper_time = upper_time
            current_mid_time = (current_lower_time + current_upper_time) / 2.0
            current_test_time = current_mid_time
            counter = 0
            while np.abs(current_mid_time - current_test_time) > tolerance:
                current_test_time = current_mid_time
                sign_upper_derivative = np.sign(
                    (
                        distance_to_moon(current_upper_time)
                        - distance_to_moon(current_upper_time - tolerance)
                    )
                    / tolerance
                )
                sign_lower_derivative = np.sign(
                    (
                        distance_to_moon(current_lower_time)
                        - distance_to_moon(current_lower_time - tolerance)
                    )
                    / tolerance
                )
                sign_test_derivative = np.sign(
                    (
                        distance_to_moon(current_test_time)
                        - distance_to_moon(current_test_time - tolerance)
                    )
                    / tolerance
                )
                if sign_upper_derivative > 0 and sign_test_derivative < 0:
                    current_mid_time = (current_upper_time + current_test_time) / 2.0
                    current_lower_time = current_test_time
                elif sign_lower_derivative < 0 and sign_test_derivative > 0:
                    current_mid_time = (current_test_time + current_lower_time) / 2.0
                counter += 1
                if counter > 1000:
                    raise Exception("No Minimum Identified")
            if distance_to_moon(current_mid_time) <= threshold:
                flyby_times.append(current_mid_time)
        lower_time = lower_time + step
        mid_time = mid_time + step
        upper_time = upper_time + step
    return flyby_times


time_around_closest_approach = 3600.0
arcs = []
for flyby_time in find_closest_approaches(
    32.0 * constants.JULIAN_YEAR, 34.5 * constants.JULIAN_YEAR, 2.0e7
):
    initial_state = spice.get_body_cartesian_state_at_epoch(
        "-28", flyby_moon, "J2000", "None", flyby_time
    )
    arcs.append(
        {
            "translational_from_acceleration_settings": {
                "central_bodies": [flyby_moon],
                "acceleration_settings": {"$ref": "acceleration_settings.json"},
                "bodies_to_integrate": ["JUICE"],
                "initial_states": initial_state.tolist(),
                "initial_time": flyby_time,
                "integrator_settings": {"$ref": "integrator_settings.json"},
                "termination_settings": {
                    "non_sequential_termination": {
                        "forward_termination_settings": {
                            "time_termination": {
                                "termination_time": flyby_time + time_around_closest_approach
                            }
                        },
                        "backward_termination_settings": {
                            "time_termination": {
                                "termination_time": flyby_time - time_around_closest_approach
                            }
                        },
                    }
                },
                "output_variables": {"$ref": "dependent_variable_settings.json"},
            }
        }
    )

with open("propagator_settings.json", "w") as file:
    json.dump({"multi_arc": {"single_arc_settings": arcs}}, file, indent=2)
