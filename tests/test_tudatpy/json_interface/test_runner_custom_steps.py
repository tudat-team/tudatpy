"""Steps defined by the user in a Python file with a contract (``custom_steps`` of a setup)."""

import json

import pytest

from tudatpy.json_interface import JSONSettingsValidationError, run_setup


def test_custom_steps(tmp_path):
    """A custom step runs like a built-in step, and can add its inputs to the workspace; a name of a built-in step is
    rejected."""

    (tmp_path / "steps.py").write_text(
        "def scale(values: list[float], factor: float) -> list[float]:\n"
        "    return [factor * value for value in values]\n"
        "\n"
        "propagate = scale\n"
    )
    contract = {
        "scale": {
            "properties": {"values": "float[]", "factor": "float"},
            "workspace_variables": {"values": "float[]"},
        }
    }
    (tmp_path / "steps.json").write_text(json.dumps(contract))
    setup = {
        "variables": {"factor": 2.0},
        "custom_steps": {"module": "steps.py", "contract": "steps.json"},
        "steps": [
            {
                "scale": {
                    "output": "doubled",
                    "add_to_workspace": {"values": "original"},
                    "values": [1.0, 2.0],
                    "factor": "${factor}",
                }
            },
            {"scale": {"output": "quadrupled", "values": "${doubled}", "factor": 2.0}},
            {"scale": {"output": "tripled", "values": "${original}", "factor": 3.0}},
        ],
    }
    (tmp_path / "setup.json").write_text(json.dumps(setup))
    workspace = run_setup(tmp_path / "setup.json")
    assert workspace["quadrupled"] == [4.0, 8.0]
    assert workspace["tripled"] == [3.0, 6.0]

    (tmp_path / "steps.json").write_text(json.dumps({"propagate": contract["scale"]}))
    with pytest.raises(JSONSettingsValidationError, match="names of built-in steps"):
        run_setup(tmp_path / "setup.json")


def test_failing_step(tmp_path):
    """The exception says which step failed, with the original exception; a contract that differs from the function is
    reported before the first step."""

    (tmp_path / "steps.py").write_text(
        "from tudatpy.dynamics import environment_setup\n"
        "\n"
        "def create_unknown_body(name: str) -> None:\n"
        "    environment_setup.create_system_of_bodies(\n"
        "        environment_setup.get_default_body_settings([name])\n"
        "    )\n"
    )
    contract = {"create_unknown_body": {"properties": {"name": "string"}}}
    (tmp_path / "steps.json").write_text(json.dumps(contract))
    setup = {
        "custom_steps": {"module": "steps.py", "contract": "steps.json"},
        "steps": ["load_spice_kernels", {"create_unknown_body": {"name": "Planet_X"}}],
    }
    path = tmp_path / "setup.json"
    path.write_text(json.dumps(setup))
    with pytest.raises(RuntimeError) as error:
        run_setup(path)
    first_line, message = str(error.value).split("\n", 1)
    assert first_line == f"Step 2 of 2 in {path}, create_unknown_body, failed:"
    assert str(error.value.__cause__) in message

    contract["create_unknown_body"]["properties"]["body_name"] = "string"
    (tmp_path / "steps.json").write_text(json.dumps(contract))
    setup["steps"][1]["create_unknown_body"]["body_name"] = "Planet_X"
    path.write_text(json.dumps(setup))
    with pytest.raises(JSONSettingsValidationError, match="contract-only .'body_name'."):
        run_setup(path)
