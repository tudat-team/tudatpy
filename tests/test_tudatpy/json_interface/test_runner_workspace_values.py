"""Use of step results in settings through ${name}, and the check on names used for both."""

import json

import numpy as np
import pytest

from tudatpy.json_interface import JSONSettingsValidationError, run_setup


def _write_setup(directory, setup):
    path = directory / "setup.json"
    path.write_text(json.dumps(setup))
    return path


def test_initial_state_from_earlier_step(tmp_path):
    """Propagate the Moon from the state that an earlier step takes from its ephemeris."""

    bodies = {
        name: {"body_settings": {"body_name": name, "use_default_settings": True}}
        for name in ("Earth", "Moon")
    }
    setup = {
        "variables": {"epoch": 0.0},
        "steps": [
            "load_spice_kernels",
            {
                "create_bodies": {
                    "output": "bodies",
                    "settings": {
                        "body_list_settings": {
                            "body_settings": bodies,
                            "global_frame_origin": "Earth",
                            "global_frame_orientation": "J2000",
                        }
                    },
                }
            },
            {
                "get_initial_states": {
                    "output": "moon_state",
                    "bodies": "bodies",
                    "bodies_to_propagate": ["Moon"],
                    "central_bodies": ["Earth"],
                    "epoch": "${epoch}",
                }
            },
            {
                "create_propagator_settings": {
                    "output": "propagator_settings",
                    "bodies": "bodies",
                    "settings": {
                        "translational_from_acceleration_settings": {
                            "central_bodies": ["Earth"],
                            "acceleration_settings": {"Moon": {"Earth": "point_mass_gravity"}},
                            "bodies_to_integrate": ["Moon"],
                            "initial_states": "${moon_state}",
                            "initial_time": "${epoch}",
                            "integrator_settings": {
                                "runge_kutta_fixed_step": {
                                    "time_step": 60.0,
                                    "coefficient_set": "rk_4",
                                }
                            },
                            "termination_settings": {
                                "time_termination": {"termination_time": 600.0}
                            },
                        }
                    },
                }
            },
            {
                "propagate": {
                    "output": "propagation",
                    "bodies": "bodies",
                    "propagator_settings": "propagator_settings",
                }
            },
        ],
    }
    workspace = run_setup(_write_setup(tmp_path, setup))
    assert np.array_equal(
        workspace["propagation"].propagation_results.state_history[0.0], workspace["moon_state"]
    )


def test_name_used_as_variable_and_output(tmp_path):
    """A name that is both a variable and a step output is rejected before any step runs."""

    setup = {
        "variables": {"bodies": 1.0},
        "steps": [{"create_bodies": {"output": "bodies", "settings": {}}}],
    }
    with pytest.raises(JSONSettingsValidationError, match="both as variables and as step outputs"):
        run_setup(_write_setup(tmp_path, setup))
