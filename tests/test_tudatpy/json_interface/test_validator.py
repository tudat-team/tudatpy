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


def test_repeated_entries():
    """A key with a name from ``$for_each`` gives an entry for each value, also next to other entries, and values
    can be inserted in a Python format."""

    def gravity_field(name):
        return {"gravity_field_settings": {"central_spice": {"body_name_to_use": name}}}

    settings = {
        "Sun": gravity_field("Sun"),
        "${asteroid}": {
            "$for_each": {"asteroid": "${asteroids}"},
            "settings": gravity_field("2${asteroid:06d}"),
        },
    }
    assert substitute_variables(settings, {"asteroids": [4, 704]}, strict=True) == {
        "Sun": gravity_field("Sun"),
        "4": gravity_field("2000004"),
        "704": gravity_field("2000704"),
    }
    for asteroids, message in ((["4"], "cannot insert '4'"), ([4, 4], "several entries for")):
        with pytest.raises(JSONSettingsValidationError, match=message):
            substitute_variables(settings, {"asteroids": asteroids})

    # Checked before the values are known; without the name in the key, the settings are a list
    bodies_type = "dynamics.environment_setup.BodySettings{}"
    validate_settings(settings, bodies_type)
    settings["Ceres"] = settings.pop("${asteroid}")
    assert find_settings_problems(settings, bodies_type)[0].startswith(
        "settings.Ceres must be an object"
    )


def test_repeated_entries_except():
    """Each body is attracted by all others, with a list of bodies that is known from the start, or only later."""

    others = {
        "$for_each": {"other": "${bodies}"},
        "except": "${body}",
        "settings": "point_mass_gravity",
    }
    settings = {"${body}": {"$for_each": {"body": "${bodies}"}, "settings": {"${other}": others}}}
    expected = {
        "Earth": {"Moon": "point_mass_gravity", "Sun": "point_mass_gravity"},
        "Moon": {"Earth": "point_mass_gravity", "Sun": "point_mass_gravity"},
        "Sun": {"Earth": "point_mass_gravity", "Moon": "point_mass_gravity"},
    }
    validate_settings(settings, ACCELERATIONS_TYPE)
    bodies = {"bodies": ["Earth", "Moon", "Sun"]}
    assert substitute_variables(settings, bodies, strict=True) == expected
    assert substitute_variables(substitute_variables(settings, {}), bodies, strict=True) == expected


def test_validator_does_not_need_tudat():
    """The validator runs with the compiled Tudat made unavailable."""

    code = (
        "import sys\n"
        "sys.modules['tudatpy.kernel'] = None\n"
        "from tudatpy.json_interface import validate_settings\n"
        f"validate_settings({_integrator()!r}, {INTEGRATOR_TYPE!r})\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)
