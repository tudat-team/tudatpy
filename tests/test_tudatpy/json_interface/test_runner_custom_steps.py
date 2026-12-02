"""Steps defined by the user in a Python file with a contract (``custom_steps`` of a setup)."""

import json

import pytest

from tudatpy.json_interface import JSONSettingsValidationError, run_setup


def test_custom_steps(tmp_path):
    """A custom step runs like a built-in step; a name of a built-in step is rejected."""

    (tmp_path / "steps.py").write_text(
        "def scale(values: list[float], factor: float) -> list[float]:\n"
        "    return [factor * value for value in values]\n"
        "\n"
        "propagate = scale\n"
    )
    contract = {"scale": {"properties": {"values": "float[]", "factor": "float"}}}
    (tmp_path / "steps.json").write_text(json.dumps(contract))
    setup = {
        "variables": {"factor": 2.0},
        "custom_steps": {"module": "steps.py", "contract": "steps.json"},
        "steps": [
            {"scale": {"output": "doubled", "values": [1.0, 2.0], "factor": "${factor}"}},
            {"scale": {"output": "quadrupled", "values": "${doubled}", "factor": 2.0}},
        ],
    }
    (tmp_path / "setup.json").write_text(json.dumps(setup))
    assert run_setup(tmp_path / "setup.json")["quadrupled"] == [4.0, 8.0]

    (tmp_path / "steps.json").write_text(json.dumps({"propagate": contract["scale"]}))
    with pytest.raises(JSONSettingsValidationError, match="names of built-in steps"):
        run_setup(tmp_path / "setup.json")
