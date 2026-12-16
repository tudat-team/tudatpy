"""Checking model definitions against their contracts without Tudat."""

import subprocess
import sys

import pytest

from tudatpy.json_interface import (
    JSONSettingsValidationError,
    find_settings_problems,
    validate_settings,
)
from tudatpy.json_interface._contract import substitute_variables

INTEGRATOR_TYPE = "dynamics.propagation_setup.integrator.integrator_settings"
ACCELERATIONS_TYPE = "dynamics.propagation_setup.acceleration[]{}{}"


def _integrator(**arguments):
    return {"runge_kutta_fixed_step": {"time_step": 60.0, "coefficient_set": "rk_4", **arguments}}


def test_valid_settings():
    """Valid settings, with a value inserted later (``${name}``) and a single-entry list given as its entry."""

    validate_settings(_integrator(time_step="${time_step}"), INTEGRATOR_TYPE)
    validate_settings({"Moon": {"Earth": "point_mass_gravity"}}, ACCELERATIONS_TYPE)


@pytest.mark.parametrize(
    "settings, type_expression, message",
    [
        (
            {"runge_kutta_fixed_step": {"time_step": 60.0}},
            INTEGRATOR_TYPE,
            "missing required properties: coefficient_set",
        ),
        (_integrator(time_step="60"), INTEGRATOR_TYPE, "time_step must be of type float"),
        (_integrator(coefficient_set="rk_5"), INTEGRATOR_TYPE, "unknown CoefficientSets member"),
        (_integrator(step=1.0), INTEGRATOR_TYPE, "undeclared properties: step"),
        (
            {"Moon": {"Earth": ["point_mass_gravityy"]}},
            ACCELERATIONS_TYPE,
            r"settings\.Moon\.Earth\[0\] contains unknown settings factory",
        ),
    ],
)
def test_invalid_settings(settings, type_expression, message):
    """Missing inputs, wrong types, unknown enum members and factories are reported with their location."""

    with pytest.raises(JSONSettingsValidationError, match=message):
        validate_settings(settings, type_expression)


def test_all_problems_reported():
    """All problems are reported, not only the first."""

    settings = {
        "Moon": {"Earth": ["point_mass_gravityy"], "Sun": "point_mass_gravity"},
        "Earth": {"Sun": [{"spherical_harmonic_gravity": {"maximum_degree": "2"}}]},
    }
    problems = find_settings_problems(settings, ACCELERATIONS_TYPE)
    assert problems == [
        "settings.Moon.Earth[0] contains unknown settings factory 'point_mass_gravityy'",
        "settings.Earth.Sun[0].spherical_harmonic_gravity is missing required properties: maximum_order",
        'settings.Earth.Sun[0].spherical_harmonic_gravity.maximum_degree must be of type int, got "2"',
    ]
    with pytest.raises(JSONSettingsValidationError, match="3 problem"):
        validate_settings(settings, ACCELERATIONS_TYPE)


def test_repeated_settings():
    """Settings repeated with ``$for_each`` are checked before the entries are known, and expanded to valid
    settings once they are."""

    settings = {
        "Moon": {
            "Earth": {
                "$for_each": "${degrees}",
                "settings": {
                    "spherical_harmonic_gravity": {
                        "maximum_degree": "${degree}",
                        "maximum_order": 0,
                    }
                },
            }
        }
    }
    validate_settings(settings, ACCELERATIONS_TYPE)
    expanded = substitute_variables(settings, {"degrees": [{"degree": 2}, {"degree": 4}]})
    validate_settings(expanded, ACCELERATIONS_TYPE)
    assert [
        item["spherical_harmonic_gravity"]["maximum_degree"] for item in expanded["Moon"]["Earth"]
    ] == [2, 4]

    del settings["Moon"]["Earth"]["settings"]["spherical_harmonic_gravity"]["maximum_order"]
    assert find_settings_problems(settings, ACCELERATIONS_TYPE) == [
        "settings.Moon.Earth[0].spherical_harmonic_gravity is missing required properties: maximum_order"
    ]


def test_validator_does_not_need_tudat():
    """The validator runs with the compiled Tudat made unavailable."""

    code = (
        "import sys\n"
        "sys.modules['tudatpy.kernel'] = None\n"
        "from tudatpy.json_interface import validate_settings\n"
        f"validate_settings({_integrator()!r}, {INTEGRATOR_TYPE!r})\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
