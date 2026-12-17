"""Checking a complete setup before it runs."""

import json
from pathlib import Path

import pytest

from tudatpy.json_interface import JSONSettingsValidationError, validate_setup

EXAMPLES = sorted(Path(__file__).parents[3].glob("json_interface_examples/*/setup.json"))


@pytest.mark.parametrize("setup_path", EXAMPLES, ids=lambda path: path.parent.name)
def test_examples(setup_path):
    """The example setups, with all their settings files, agree with the contracts."""

    validate_setup(setup_path)


def test_all_problems_reported(tmp_path):
    """Mistakes in all steps and settings are listed together, with their location."""

    propagator = {
        "translational_with_initial_states_from_environment": {
            "bodies": "${bodies}",
            "central_bodies": ["Earth"],
            "acceleration_settings": {"Moon": {"Earth": "point_mass_gravityy"}},
            "bodies_to_integrate": ["Moon"],
            "initial_time": "${epoch}",
            "integrator_settings": {
                "runge_kutta_fixed_step": {"time_step": 60.0, "coefficient_set": "rk_4"}
            },
            "termination_settings": {"time_termination": {"termination_time": 600.0}},
        }
    }
    setup = {
        "variables": {"epoch": 0.0},
        "steps": [
            {"create_bodies": {"output": ["bodies", "more"], "settings": "${body_settings}"}},
            {
                "create_and_run_propagation": {
                    "output": "epoch",
                    "bodies": "bodies",
                    "propagator_settings": propagator,
                }
            },
            {"save_results": {"objects": {"propagation": "${propagation}"}, "folder": "output"}},
            "save_all",
        ],
    }
    path = tmp_path / "setup.json"
    path.write_text(json.dumps(setup))
    with pytest.raises(JSONSettingsValidationError) as error:
        validate_setup(path)
    start = "steps[1].create_and_run_propagation"
    factory = f"{start}.propagator_settings.translational_with_initial_states_from_environment"
    undefined = "which is not a variable or the result of an earlier step"
    assert str(error.value).splitlines()[1:] == [
        f"- steps[0].create_bodies uses ${{body_settings}}, {undefined}",
        "- steps[0].create_bodies returns 1 result(s) (bodies), but its output names 2",
        f"- {start}.bodies must be an object of type SystemOfBodies from the workspace, given as ${{name}}",
        f"- {factory}.acceleration_settings.Moon.Earth contains unknown settings factory "
        "'point_mass_gravityy'",
        f"- {start}.output must be a new name, got 'epoch'",
        f"- steps[2].save_results uses ${{propagation}}, {undefined}",
        "- steps[2].save_results contains undeclared properties: folder",
        "- steps[3].save_all is not a step",
    ]
