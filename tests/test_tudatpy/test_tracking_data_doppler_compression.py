"""Compression of averaged Doppler data that is requested in the tracking data."""

import numpy as np
import pytest

from tudatpy.data_input.environment_data import spice
from tudatpy.data_input.tracking_data import TrackingData, constant_scalar_weights
from tudatpy.dynamics import environment_setup
from tudatpy.estimation import observations


def _doppler_tracking_data():
    """Two arcs of 120 counts of 1 s, separated by 1000 s."""

    epochs = np.concatenate([np.arange(120.0), 1000.0 + np.arange(120.0)])
    data = TrackingData(
        observable_type="DsnNWayAveragedDoppler",
        link_ends=[
            (("Earth", "DSS-25"), "transmitter"),
            (("Juno", ""), "reflector_1"),
            (("Earth", "DSS-25"), "receiver"),
        ],
        observations=[[np.sin(epoch)] for epoch in epochs],
        epochs=list(epochs),
        reference_link_end="receiver",
        time_scale="UTC",
    )
    data.add_double_ancillary_setting("Doppler observable integration time", 1.0)
    return data


def test_compression_in_conversion_to_dataset():
    """The converted dataset equals the one compressed after the conversion; weights are rejected."""

    spice.load_standard_kernels()
    body_settings = environment_setup.get_default_body_settings(["Earth"], "Earth", "J2000")
    body_settings.get("Earth").ground_station_settings = (
        environment_setup.ground_station.dsn_stations()
    )
    bodies = environment_setup.create_system_of_bodies(body_settings)

    data = _doppler_tracking_data()
    expected = observations.create_count_time_compressed_doppler_dataset(
        observations.create_observation_dataset_from_tracking_data([data], bodies), bodies, 10.0
    )
    data.set_doppler_compression(10.0)
    dataset = observations.create_observation_dataset_from_tracking_data([data], bodies)

    assert dataset.number_of_observation_sets == expected.number_of_observation_sets == 2
    for set_id in range(2):
        assert len(dataset.observations_for_set(set_id)) == 12
        np.testing.assert_array_equal(
            dataset.observations_for_set(set_id), expected.observations_for_set(set_id)
        )
        np.testing.assert_array_equal(
            dataset.observation_times_for_set(set_id), expected.observation_times_for_set(set_id)
        )

    data.weight_settings.set_observation_weight_settings(constant_scalar_weights(1.0))
    with pytest.raises(RuntimeError, match="weights cannot be set on Doppler data"):
        observations.create_observation_dataset_from_tracking_data([data], bodies)
