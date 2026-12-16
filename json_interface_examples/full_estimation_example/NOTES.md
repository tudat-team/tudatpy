# full_estimation_example

JSON version of the tudatpy example `estimation/full_estimation_example.py`: Delfi-C3 initial state, Earth
gravitational parameter and drag coefficient estimated from simulated one-way Doppler data (1 mm/s noise, 15 deg
elevation limit, 60 s spacing, 3 days), starting from a perturbed initial guess, with constant weights.

Run: `run_setup("setup.json")`; results go to `output/`. No pre-processing:
- `translational_with_initial_states_from_environment` (in `propagator_settings.json`): the initial state is the one of the Delfi-C3 ephemeris in `body_list_settings.json` at
  the propagation start: the SGP4 ephemeris of its TLE, tabulated because Tudat stores the propagated orbit in it.
- `linspaced_simulation_settings` (in `observation_simulation_settings.json`): the 4320 observation times, every 60 s
  over the 3 days, without the end of the last day (as the original's `np.arange`).
- `create_and_run_self_consistent_estimation`: simulates the observations and estimates with the same models and
  estimator, starting from the true parameters plus `parameter_offsets`.

Hard-coded values computed by hand from the original:
- epochs: `DateTime(2000, 1, 1)` is 12:00 (not 00:00 as the original's comment says), i.e. 0 s; the propagation runs
  from -10 s to 259210 s (the original's 10 s buffer);
- angles in radians: station latitude 52.00667 deg, longitude 4.35556 deg, minimum elevation 15 deg;
- weight 1.0e6 s^2/m^2 = (1 mm/s)^-2; reference area 0.035 m^2.

## Deviations from the original
- The original runs the estimation twice: the second run starts from the first estimate plus the same offsets.
  The setup runs it once. The second estimate differs from the first by at most 3.5e-5 formal errors.
- The original calls `define_estimation_settings(reintegrate_variational_equations=False)`; the estimation step
  has no such option, so the variational equations are integrated in every iteration. Effect: at most 8e-5 formal
  errors on the estimates and 1e-6 relative on the formal errors (drag coefficient), see the report.
- The ground station is defined in the Earth body settings instead of `add_ground_station` after creating the
  bodies (identical station position).
- The weight is set per observable type instead of `ObservationSelectionCondition.all()`; the same with one type.

## Noise
The Gaussian noise generator is seeded with a process-wide counter that starts at 0 and increases by one for each
noise function, so a fresh process reproduces the original noise exactly.
