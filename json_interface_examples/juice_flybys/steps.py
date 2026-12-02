"""Custom step of setup.json: the flyby arcs of JUICE, found with the closest-approach search of the original
example (find_closest_approaches)."""

import numpy as np

from tudatpy.data_input.environment_data import spice


def _distance(spacecraft: str, flyby_moon: str, time: float) -> float:
    return np.linalg.norm(
        spice.get_body_cartesian_position_at_epoch(spacecraft, flyby_moon, "J2000", "none", time)
    )


def find_flyby_arcs(
    spacecraft: str,
    flyby_moon: str,
    start_epoch: float,
    end_epoch: float,
    maximum_distance: float,
    arc_half_length: float,
) -> dict[str, list]:
    """Return, for each closest approach of the spacecraft to the moon between start_epoch and end_epoch closer than
    maximum_distance (from SPICE), the epoch of closest approach, the SPICE state of the spacecraft w.r.t. the moon
    (J2000) at that epoch, and the epochs arc_half_length before and after it."""

    flyby_times = []
    tolerance = 1.0
    step = 100.0
    lower_time = start_epoch
    mid_time = start_epoch + step
    upper_time = start_epoch + 2.0 * step
    while upper_time <= end_epoch:
        upper_value = _distance(spacecraft, flyby_moon, upper_time)
        mid_value = _distance(spacecraft, flyby_moon, mid_time)
        lower_value = _distance(spacecraft, flyby_moon, lower_time)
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
                        _distance(spacecraft, flyby_moon, current_upper_time)
                        - _distance(spacecraft, flyby_moon, current_upper_time - tolerance)
                    )
                    / tolerance
                )
                sign_lower_derivative = np.sign(
                    (
                        _distance(spacecraft, flyby_moon, current_lower_time)
                        - _distance(spacecraft, flyby_moon, current_lower_time - tolerance)
                    )
                    / tolerance
                )
                sign_test_derivative = np.sign(
                    (
                        _distance(spacecraft, flyby_moon, current_test_time)
                        - _distance(spacecraft, flyby_moon, current_test_time - tolerance)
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
                    raise RuntimeError("No minimum identified")
            if _distance(spacecraft, flyby_moon, current_mid_time) <= maximum_distance:
                flyby_times.append(current_mid_time)
        lower_time = lower_time + step
        mid_time = mid_time + step
        upper_time = upper_time + step

    return {
        "initial_time": flyby_times,
        "initial_state": [
            spice.get_body_cartesian_state_at_epoch(
                spacecraft, flyby_moon, "J2000", "None", time
            ).tolist()
            for time in flyby_times
        ],
        "start_time": [time - arc_half_length for time in flyby_times],
        "end_time": [time + arc_half_length for time in flyby_times],
    }
