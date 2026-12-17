# estimation_dynamical_models

JSON version of the tudatpy example `estimation/estimation_dynamical_models.py`: Mars Express one-way range
(1 m noise, 1 cm bias) and one-way Doppler (1 mm/s noise) from New Norcia over 10 days, simulated with a dynamical
model that includes Phobos and Deimos and estimated (MEX initial state, Mars gravitational parameter) with a model
without them.

Run: `python preprocess.py` once in this directory (download of the kernel `ORMM_T19_031222180906_00052.BSP` from
tudatpy-examples), then `run_setup("setup.json")`; results go to `output/`.

## Two models in one setup
- `create_and_run_propagation` propagates MEX with the simulation model (`propagator_settings_simulation.json`). As in
  the original, `set_integrated_result` sets the result as the MEX ephemeris in `bodies_simulation`, with which
  `create_and_run_observation_simulation` then simulates the observations.
- `create_and_run_estimation` estimates with `bodies_estimation` and `propagator_settings_estimation.json`.

Both start from the MEX state w.r.t. Mars in its ephemeris in `body_list_settings.json`, interpolated from the MEX SPICE
kernel (`translational_with_initial_states_from_environment` in the two propagator files). The 14400 observation times
(`linspaced_simulation_settings`) are every 60 s, without the end of the last day (as the original's `np.arange`).

Hard-coded values computed by hand from the original: epochs (`DateTime(2004, 1, 1)` is 12:00, i.e.
126230400 s, end 127094400 s), angles in radians (station latitude -31.0482 deg, longitude 116.191 deg, minimum
elevation 15 deg), weights 1.0e6 s^2/m^2 (Doppler) and 1.0 m^-2 (range).

## Deviations from the original
- The original calls `define_estimation_settings(reintegrate_variational_equations=False,
  save_state_history_per_iteration=True)`; the `estimate` step has neither option. The variational equations are
  therefore integrated in every iteration (effect: at most 5e-5 formal errors on the estimates and 2.3e-5 relative
  on the formal error of the Mars gravitational parameter), and the per-iteration state histories, used only for the
  original's plots, are not stored.
- The ground station is defined in the Earth body settings instead of `add_ground_station` after creating the
  bodies (identical station position).

## Kept as in the original
`body_occultation_viability` uses the link end `["NNO", "MEX"]` (body "NNO", reference point "MEX"), which matches
no link end of the observations, so Tudat never applies this check (`["Earth", "NNO"]` would). The setup keeps it.

## Noise
The Gaussian noise generator is seeded with a process-wide counter that starts at 0 and increases by one for each
noise function. With the `gaussian_noise` entries in the original's order (Doppler, then range), a fresh process
reproduces the original noise exactly.
