"""Use of the bodies and of values calculated by a step in settings, and the check on names used for both."""

import json

import numpy as np
import pytest

from tudatpy.dynamics import propagation
from tudatpy.json_interface import (
    JSONSettingsValidationError,
    load_body_list_settings,
    run_setup,
)


def _write_setup(directory, setup):
    path = directory / "setup.json"
    path.write_text(json.dumps(setup))
    return path


def test_initial_states_from_environment(tmp_path):
    """Propagate the Moon, in a single arc and in two arcs, from the states in its ephemeris."""

    bodies = {
        name: {
            "body_settings": {
                "body_name": name,
                "use_default_settings": True,
                "base_frame_origin": "Earth",
                "base_frame_orientation": "J2000",
            }
        }
        for name in ("Earth", "Moon")
    }
    arc_epochs = (0.0, 86400.0)

    def arc(epoch):
        integrator = {"time_step": 60.0, "coefficient_set": "rk_4"}
        return {
            "translational_with_initial_states_from_environment": {
                "bodies": "${bodies}",
                "central_bodies": ["Earth"],
                "acceleration_settings": {"Moon": {"Earth": "point_mass_gravity"}},
                "bodies_to_integrate": ["Moon"],
                "initial_time": epoch,
                "integrator_settings": {"runge_kutta_fixed_step": integrator},
                "termination_settings": {"time_termination": {"termination_time": epoch + 600.0}},
            }
        }

    def propagation_step(output, settings):
        inputs = {"output": output, "bodies": "${bodies}", "propagator_settings": settings}
        return {"create_and_run_propagation": inputs}

    body_list_settings = {
        "body_settings": bodies,
        "global_frame_origin": "Earth",
        "global_frame_orientation": "J2000",
    }
    setup = {
        "steps": [
            "load_spice_kernels",
            {
                "create_bodies": {
                    "output": "bodies",
                    "settings": {"body_list_settings": body_list_settings},
                }
            },
            propagation_step("single_arc", arc(arc_epochs[0])),
            propagation_step(
                "two_arcs", {"multi_arc": {"single_arc_settings": [arc(t) for t in arc_epochs]}}
            ),
        ],
    }
    workspace = run_setup(_write_setup(tmp_path, setup))
    results = [
        workspace["single_arc"].propagation_results,
        *workspace["two_arcs"].propagation_results.single_arc_results,
    ]
    for result, epoch in zip(results, (arc_epochs[0], *arc_epochs), strict=True):
        expected = propagation.get_initial_state_of_bodies(
            ["Moon"], ["Earth"], workspace["bodies"], epoch
        )
        assert np.array_equal(result.state_history[epoch], expected)


def test_name_used_as_variable_and_output(tmp_path):
    """A name that is both a variable and a step output is rejected before any step runs."""

    setup = {
        "variables": {"bodies": 1.0},
        "steps": [{"create_bodies": {"output": "bodies", "settings": {}}}],
    }
    with pytest.raises(JSONSettingsValidationError, match="output must be a new name"):
        run_setup(_write_setup(tmp_path, setup))


def test_variables_in_load_functions(tmp_path):
    """The functions loading one settings file insert the given values; a name without a value is an error."""

    settings = {
        "body_list_settings_from_defaults": {
            "default_bodies": ["Earth"],
            "global_frame_origin": "${origin}",
            "global_frame_orientation": "J2000",
        }
    }
    path = tmp_path / "body_list_settings.json"
    path.write_text(json.dumps(settings))
    assert load_body_list_settings(path, workspace={"origin": "Earth"}).frame_origin == "Earth"
    with pytest.raises(JSONSettingsValidationError, match="undefined variable 'origin'"):
        load_body_list_settings(path)
