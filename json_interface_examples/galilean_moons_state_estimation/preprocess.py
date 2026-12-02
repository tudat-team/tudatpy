"""Write the inputs that the original example computes: the acceleration settings with the tidal time
lags, the initial states of the moons from SPICE, and the observation epochs."""

import json
import math

import numpy as np

from tudatpy import constants
from tudatpy.data_input.environment_data import spice

with open("propagator_settings.json") as file:
    settings = json.load(file)["translational_from_acceleration_settings"]
moons = settings["bodies_to_integrate"]
start_epoch = settings["initial_time"]
end_epoch = settings["termination_settings"]["time_termination"]["termination_time"]

# Tidal time lags, computed as in the original example (Dirkx et al. 2016, Lari 2018, Lainey et al. 2009)
love_number_moons = 0.3
q_moons = love_number_moons / 0.015
love_number_jupiter = 0.38
q_jupiter = love_number_jupiter / 1.1e-5
mean_motions = {
    moon: degrees_per_day * (math.pi / 180.0) / constants.JULIAN_DAY
    for moon, degrees_per_day in zip(moons, [203.49, 101.37, 50.32, 21.57])
}
spin_frequency_jupiter = math.pi / 23.3 + mean_motions["Io"]

acceleration_settings = {}
for moon in moons:
    mean_motion = mean_motions[moon]
    accelerations = {
        "Jupiter": [
            {
                "mutual_spherical_harmonic_gravity": {
                    "maximum_degree_body_exerting": 8,
                    "maximum_order_body_exerting": 0,
                    "maximum_degree_body_undergoing": 2,
                    "maximum_order_body_undergoing": 2,
                }
            },
            {
                "direct_tidal_dissipation_acceleration": {
                    "k2_love_number": love_number_moons,
                    "time_lag": 1.0 / mean_motion * np.arctan(1.0 / q_moons),
                    "include_direct_radial_component": True,
                    "use_tide_raised_on_planet": False,
                }
            },
            {
                "direct_tidal_dissipation_acceleration": {
                    "k2_love_number": love_number_jupiter,
                    "time_lag": 1.0
                    / (spin_frequency_jupiter - mean_motion)
                    * np.arctan(1.0 / q_jupiter),
                    "include_direct_radial_component": True,
                    "use_tide_raised_on_planet": True,
                }
            },
        ]
    }
    for other_moon in moons:
        if other_moon != moon:
            accelerations[other_moon] = [
                {
                    "mutual_spherical_harmonic_gravity": {
                        "maximum_degree_body_exerting": 2,
                        "maximum_order_body_exerting": 2,
                        "maximum_degree_body_undergoing": 2,
                        "maximum_order_body_undergoing": 2,
                    }
                }
            ]
    accelerations["Sun"] = ["point_mass_gravity"]
    accelerations["Saturn"] = ["point_mass_gravity"]
    acceleration_settings[moon] = accelerations
with open("acceleration_settings.json", "w") as file:
    json.dump(acceleration_settings, file, indent=2)

spice.load_standard_kernels()
initial_states = np.concatenate(
    [
        spice.get_body_cartesian_state_at_epoch(moon, "Jupiter", "ECLIPJ2000", "none", start_epoch)
        for moon in moons
    ]
)
with open("initial_states.json", "w") as file:
    json.dump(initial_states.tolist(), file, indent=2)

with open("observation_times.json", "w") as file:
    json.dump(np.arange(start_epoch, end_epoch, 3.0 * 3600.0).tolist(), file, indent=0)
