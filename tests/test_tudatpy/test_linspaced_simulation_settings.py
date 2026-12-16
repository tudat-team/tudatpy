"""Observation simulation settings with equally spaced times."""

import numpy as np
import pytest

from tudatpy.estimation.observable_models_setup import links, model_settings
from tudatpy.estimation.observations_setup import observations_simulation_settings


def test_linspaced_simulation_times():
    """The times are those of numpy.linspace, for the single settings object and the list."""

    link_ends = links.LinkDefinition({links.observed_body: links.body_origin_link_end_id("Io")})
    observable_type = model_settings.position_observable_type
    times = (994032000.0, 1113944400.0, 11104)
    single = observations_simulation_settings.linspaced_simulation_settings(
        observable_type, link_ends, *times, links.observed_body
    )
    settings_list = observations_simulation_settings.linspaced_simulation_settings_list(
        {observable_type: [link_ends]}, *times, links.observed_body
    )
    for settings in (single, *settings_list):
        simulation_times = [float(time) for time in settings.simulation_times]
        np.testing.assert_array_equal(simulation_times, np.linspace(*times))

    with pytest.raises(RuntimeError, match="at least 2 times"):
        observations_simulation_settings.linspaced_simulation_settings(
            observable_type, link_ends, 0.0, 1.0, 1
        )
