# Unsupported input types

This list contains types for which no JSON representation or settings-based
alternative exists. Raw acceleration-, torque-, and mass-rate-model maps remain
unavailable as JSON values, but their corresponding `*_from_*_settings`
factories provide the supported JSON path.

## Required inputs

JSON object keys may be strings, enum member names, or numbers (contract key
types `{float}` and `{int}`). Tuples are written as arrays (contract type
`(T1,T2,...)`). Tuple-valued keys have no JSON representation yet.

| Needed type | Contract factory inputs |
|---|---|
| `dict[tuple[int, int], list[tuple[int, int]]]` | `dynamics.parameters_setup.mode_coupled_k_love_numbers.love_number_indices` |
| `dict[tuple[int, int], dict[tuple[int, int], float]]` | `dynamics.environment_setup.gravity_field_variation.mode_coupled_solid_body_tide.love_numbers` |

## Optional inputs using Tudat defaults

| Needed type | Contract factory inputs |
|---|---|
| `tudatpy.math.interpolators.InterpolatorGenerationSettings` | `dynamics.environment_setup.rotation_model.gcrs_to_itrs.cio_interpolation_settings`; `tdb_to_tt_interpolation_settings`; `short_term_eop_interpolation_settings` |
| Python callable | `dynamics.environment_setup.rotation_model.aerodynamic_angle_based.angle_funcion`; `zero_pitch_moment_aerodynamic_angle_based.angle_funcion`; `orbital_state_direction_based.free_rotation_angle_function`; `estimation.observations_setup.observations_simulation_settings.tabulated_simulation_settings.noise_function`; `linspaced_simulation_settings.noise_function`; `continuous_arc_simulation_settings.noise_function` (noise is set in JSON with the `gaussian_noise` input of the simulation steps) |
| `tudatpy.dynamics.environment_setup.ground_station.WeatherDataSettings` (no factory or constructor in tudatpy) | `dynamics.environment_setup.ground_station.basic_station.weather_data_settings` |
| `tudatpy.estimation.observable_models_setup.model_settings.DopplerProperTimeRateSettings` (no factory in tudatpy) | `estimation.observable_models_setup.model_settings.one_way_doppler_instantaneous.transmitter_proper_time_rate_settings`; `receiver_proper_time_rate_settings`; the same two of `one_way_open_loop_doppler` |
| Deprecated inputs | `data_input.tracking_data.ades.read_ades_data.add_weights`; `estimation.observable_models_setup.light_time_corrections.ionex_ionospheric_light_time_correction.ionosphere_height` |

## Factories without a contract

Settings factories with a required Python callable (the `custom_*` factories,
`scaled_by_function`, `scaled_by_vector_function`, `time_variable_luminosity`,
`irradiance_based_time_variable_luminosity`, `time_varying_panel_geometry`,
`custom_inertial_direction_based`,
`step_size_control_custom_blockwise_*_tolerance`), factories taking runtime
data objects (`sp3_from_file_contents`, `observation_settings_from_collection`,
the DAMIT rotation and shape factories),
the Coma factories, the build-dependent Mars Climate Database factories, and
the deprecated integrator factories have no contract.
