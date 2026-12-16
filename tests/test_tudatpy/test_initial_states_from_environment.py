"""Propagator settings with initial states taken from the environment."""

import numpy as np
import pytest

from tudatpy.data_input.environment_data import spice
from tudatpy.dynamics import environment_setup, propagation
from tudatpy.dynamics.propagation_setup import acceleration, integrator, propagator


@pytest.fixture(scope="module")
def bodies():
    spice.load_standard_kernels()
    settings = environment_setup.get_default_body_settings(["Earth", "Moon"], "Earth", "J2000")
    settings.get("Moon").rigid_body_settings = (
        environment_setup.rigid_body.constant_rigid_body_properties(7.0e22, np.zeros(3), np.eye(3))
    )
    return environment_setup.create_system_of_bodies(settings)


TIME = 1.0e8


def _common_inputs():
    return (
        TIME,
        integrator.runge_kutta_fixed_step(60.0, integrator.CoefficientSets.rk_4),
        propagator.time_termination(TIME + 600.0),
    )


def test_translational(bodies):
    settings = propagator.translational_with_initial_states_from_environment(
        bodies,
        ["Earth"],
        {"Moon": {"Earth": [acceleration.point_mass_gravity()]}},
        ["Moon"],
        *_common_inputs(),
    )
    expected = propagation.get_initial_state_of_bodies(["Moon"], ["Earth"], bodies, TIME)
    np.testing.assert_array_equal(settings.initial_states.flatten(), expected.flatten())


def test_rotational(bodies):
    settings = propagator.rotational_with_initial_states_from_environment(
        bodies, {}, ["Moon"], *_common_inputs()
    )
    expected = propagation.get_initial_rotational_state_of_body("Moon", "J2000", bodies, TIME)
    np.testing.assert_array_equal(settings.initial_states.flatten(), expected.flatten())


def test_mass(bodies):
    settings = propagator.mass_with_initial_states_from_environment(
        bodies, ["Moon"], {}, *_common_inputs()
    )
    assert settings.initial_states.flatten() == [7.0e22]
