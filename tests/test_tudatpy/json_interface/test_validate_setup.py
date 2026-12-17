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
    undefined = "which is not in the workspace at that point"
    assert str(error.value).splitlines()[1:] == [
        f"- steps[0].create_bodies.settings uses ${{body_settings}}, {undefined}",
        "- steps[0].create_bodies returns 1 result(s) (bodies), but its output names 2",
        f"- {start}.bodies must be an object of type SystemOfBodies from the workspace, given as ${{name}}",
        f"- {factory}.acceleration_settings.Moon.Earth contains unknown settings factory "
        "'point_mass_gravityy'",
        f"- {start}.output must be a new name, got 'epoch'",
        f"- steps[2].save_results.objects uses ${{propagation}}, {undefined}",
        "- steps[2].save_results contains undeclared properties: folder",
        "- steps[3].save_all is not a step",
    ]


def test_workspace_variables(tmp_path):
    """Workspace variables are also checked inside settings and ``$for_each``: those returned by a step, and those
    that a step adds with ``add_to_workspace``, from the moment that they are available."""

    contract = {
        "find_arcs": {"properties": {}, "returns": {"arcs": [{"start_time": "float"}]}},
    }
    (tmp_path / "steps.json").write_text(json.dumps(contract))
    dataset = {
        "output": "observations",
        "add_to_workspace": {"link_definitions": {"angular_position_type": "links"}},
        "bodies": "${bodies}",
        "tracking_data": "${bodies}",
    }
    estimation = {
        "add_to_workspace": {
            "propagator_settings": "arc_settings",
            "observation_model_settings": "observation_models",
        },
        "bodies": "${bodies}",
        "observations": "${observations}",
        "propagator_settings": {
            "multi_arc": {
                "single_arc_settings": {
                    "$for_each": "${arcs}",
                    "settings": {
                        "translational_with_initial_states_from_environment": {
                            "bodies": "${observations}",
                            "central_bodies": ["Earth"],
                            "acceleration_settings": {"Moon": {"Earth": "point_mass_gravity"}},
                            "bodies_to_integrate": ["Moon"],
                            "initial_time": "${start_time}",
                            "integrator_settings": {
                                "runge_kutta_fixed_step": {
                                    "time_step": 60.0,
                                    "coefficient_set": "rk_4",
                                }
                            },
                            "termination_settings": {
                                "time_termination": {"termination_time": "${end_time}"}
                            },
                        }
                    },
                }
            }
        },
        "parameter_settings": [
            {"initial_states": {"propagator_settings": "${arc_settings}", "bodies": "${bodies}"}},
            {"gravitational_parameter": {"body": "${observation_models}"}},
        ],
        "observation_model_settings": [
            {
                "$for_each": {"link_ends": "${links}"},
                "settings": {"angular_position": {"link_ends": "${link_ends}"}},
            },
            {"angular_position": {"link_ends": "${arc_settings}"}},
        ],
        "prefit_filter_settings": {
            "reject_outliers": {
                "observations": "${observations}",
                "bodies": "${bodies}",
                "observation_models": "${observation_models}",
                "sigma_limit": "5",
            }
        },
    }
    setup = {
        "custom_steps": {"module": "steps.py", "contract": "steps.json"},
        "steps": [
            {"find_arcs": {"output": "arcs"}},
            {
                "create_bodies": {
                    "output": "bodies",
                    "add_to_workspace": {"settings": "body_settings"},
                    "settings": {"get_default_body_settings": {"bodies": ["Moon"]}},
                }
            },
            {"create_observation_dataset": dataset},
            {"create_and_run_estimation": estimation},
        ],
    }
    path = tmp_path / "setup.json"
    path.write_text(json.dumps(setup))
    with pytest.raises(JSONSettingsValidationError) as error:
        validate_setup(path)
    start = "- steps[3].create_and_run_estimation"
    factory = "single_arc_settings[0].translational_with_initial_states_from_environment"
    assert str(error.value).splitlines()[1:] == [
        "- steps[1].create_bodies.add_to_workspace must be an object with names for any of: "
        "nothing (this step cannot add variables)",
        "- steps[2].create_observation_dataset.tracking_data must be of type TrackingData, "
        "but ${bodies} is SystemOfBodies",
        f"{start}.propagator_settings uses ${{end_time}}, which is not in the workspace at that point",
        f"{start}.parameter_settings uses ${{observation_models}}, which is not in the workspace at that point",
        f"{start}.propagator_settings.multi_arc.{factory}.bodies must be of type SystemOfBodies, "
        "but ${observations} is ObservationDataset",
        f"{start}.observation_model_settings[1].angular_position.link_ends must be of type LinkDefinition, "
        "but ${arc_settings} is PropagatorSettings",
        f'{start}.prefit_filter_settings.reject_outliers.sigma_limit must be of type float, got "5"',
    ]
