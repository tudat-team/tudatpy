# Galilean moons state estimation (JSON setup)

JSON version of the tudatpy example `galilean_moons_state_estimation`: estimate the initial states of
Io, Europa, Ganymede and Callisto (Jupiter-centered, ECLIPJ2000, 2031-07-02 12:00 to 2035-04-20 12:00 TDB)
from Cartesian-position "observations" of their SPICE ephemerides, every 3 hours.
Run with `run_setup("setup.json")`; the observations and the estimation output are written to `output/`.

## Files
- `setup.json`: the steps.
- `body_list_settings.json`: default bodies (global origin Jupiter); the moons get tabulated ephemerides
  (5 min step, from their default SPICE ephemerides) and synchronous rotation models.
- `propagator_settings.json`: translational propagator (RKDP8(7) fixed step of 1800 s, Keplerian states
  as dependent variables).
- `observation_models.json`, `observation_simulation_settings.json`: Cartesian-position models and epochs.

## Manual pre-processing (`preprocess.py`, run in this directory)
Reads the initial and final epochs from `propagator_settings.json` and writes:
- `acceleration_settings.json`: the accelerations of the original, with the tidal time lags computed from
  its Love numbers, dissipation parameters and mean motions;
- `initial_states.json`: the SPICE states of the moons w.r.t. Jupiter at the initial epoch;
- `observation_times.json`: the 11104 observation epochs.

The epochs 994032000.0 s and 1113955200.0 s (`DateTime(2031, 7, 2)` and `DateTime(2035, 4, 20)`,
whose default hour is 12) are written by hand in `body_list_settings.json` and `propagator_settings.json`.

## Observations
As in the original, the observations are simulated with observation simulators created directly on the
system of bodies, before the estimator exists, so they are the tabulated SPICE positions. Creating the
estimator propagates the moons and replaces their ephemerides in that system of bodies; simulating
with the estimator's simulators would therefore give the propagated orbit. The `simulate_observations`
step takes `observation_models` (instead of `estimator`) for this.

## Deviations from the original
- The acceleration models are created by `translational_from_acceleration_settings`, not by
  `create_acceleration_models` + `translational`. The Python round trip of Tudat's (unordered) acceleration
  map in the original changes the order in which the accelerations are summed, which changes the
  rounding: the propagated final positions differ by 7.9 cm after 3.8 years, the estimated initial states
  by up to 1.7 cm and 7.1e-7 m/s, the final residual rms by 5e-5 m (of 5459.16 m). The original with
  `translational_from_acceleration_settings` reproduces the JSON results bitwise.
- `save_state_history_per_iteration` is not set; the original uses the saved state history only for its
  plots (position differences to SPICE, Laplace resonance), which are not part of the setup.
