# estimation_dynamical_models

JSON version of the tudatpy example `estimation/estimation_dynamical_models.py`: Mars Express one-way range
(1 m noise, 1 cm bias) and one-way Doppler (1 mm/s noise) from New Norcia over 10 days, simulated with a dynamical
model that includes Phobos and Deimos and estimated (MEX initial state, Mars gravitational parameter) with a model
without them.

Run: `python preprocess.py <path to ORMM_T19_031222180906_00052.BSP>` (once; the kernel is in tudatpy-examples,
`estimation/`), then `run_setup("setup.json")`; results go to `output/`.

## Two models in one setup
The setup creates each object twice under different names: `bodies_simulation`, `propagator_settings_simulation`,
`parameters_simulation` (initial state only) and `estimator_simulation` simulate the observations;
`bodies_estimation`, `propagator_settings_estimation`, `parameters_estimation` and `estimator_estimation` estimate.
Creating `estimator_simulation` propagates the simulation model and sets the MEX ephemeris of `bodies_simulation`,
which replaces the original's separate propagation with `set_integrated_result` and `create_observation_simulators`.

## Manual pre-processing (`preprocess.py`)
- `initial_state.json`: MEX state w.r.t. Mars (ECLIPJ2000) from the MEX SPICE kernel at the start epoch. The setup
  itself does not need the MEX kernel.
- `observation_times.json`: observation times every 60 s over the 10 days.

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
