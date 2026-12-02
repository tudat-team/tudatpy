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

## Inputs supplied from runtime context

These inputs are live objects that are supplied from the runtime context when
the settings are combined into models, not from JSON.

| Runtime input | Contract factory inputs |
|---|---|
| `tudatpy.dynamics.environment.SystemOfBodies` (required) | `dynamics.parameters_setup.initial_states.bodies` |
| Propagator settings (required) | `dynamics.parameters_setup.initial_states.propagator_settings` |
| Workspace: results of earlier steps, by name (required) | `json_interface.runner.save_results.workspace` |
| `tudatpy.dynamics.environment.SystemOfBodies` (optional) | `dynamics.propagation_setup.propagator.translational_from_acceleration_settings.bodies`; `rotational_from_torque_settings.bodies`; `mass_from_mass_rate_settings.bodies` |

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
