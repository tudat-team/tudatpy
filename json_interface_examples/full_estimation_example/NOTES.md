# full_estimation_example

JSON version of the tudatpy example `estimation/full_estimation_example.py`: Delfi-C3 initial state, Earth
gravitational parameter and drag coefficient estimated from simulated one-way Doppler data (1 mm/s noise, 15 deg
elevation limit, 60 s spacing, 3 days), starting from a perturbed initial guess, with constant weights.

Run: `python preprocess.py` (once), then `run_setup("setup.json")`; results go to `output/`.

## Manual pre-processing (`preprocess.py`)
- `initial_state.json`: Cartesian state of the SGP4 ephemeris from the Delfi-C3 TLE at the propagation start.
- `observation_times.json`: observation times every 60 s over the 3 days.

Hard-coded values computed by hand from the original:
- epochs: `DateTime(2000, 1, 1)` is 12:00 (not 00:00 as the original's comment says), i.e. 0 s; the propagation runs
  from -10 s to 259210 s (the original's 10 s buffer);
- angles in radians: station latitude 52.00667 deg, longitude 4.35556 deg, minimum elevation 15 deg;
- weight 1.0e6 s^2/m^2 = (1 mm/s)^-2; reference area 0.035 m^2.

## Deviations from the original
- The original runs the estimation twice: the second run starts from the first estimate plus the same offsets.
  The setup runs it once. The second estimate differs from the first by at most 3.5e-5 formal errors.
- The original calls `define_estimation_settings(reintegrate_variational_equations=False)`; the `estimate` step
  has no such option, so the variational equations are integrated in every iteration. Effect: at most 8e-5 formal
  errors on the estimates and 1e-6 relative on the formal errors (drag coefficient), see the report.
- The ground station is defined in the Earth body settings instead of `add_ground_station` after creating the
  bodies (identical station position).
- The weight is set per observable type instead of `ObservationSelectionCondition.all()`; the same with one type.

## Noise
The Gaussian noise generator is seeded with a process-wide counter that starts at 0 and increases by one for each
noise function, so a fresh process reproduces the original noise exactly.
