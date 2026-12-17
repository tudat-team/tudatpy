# Galilean moons state estimation (JSON setup)

JSON version of the tudatpy example `galilean_moons_state_estimation`: estimate the initial states of
Io, Europa, Ganymede and Callisto (Jupiter-centered, ECLIPJ2000, 2031-07-02 12:00 to 2035-04-20 12:00 TDB)
from Cartesian-position "observations" of their SPICE ephemerides, every 3 hours.
Run with `run_setup("setup.json")`; the observations and the estimation output are written to `output/`.

## Files
- `setup.json`: the steps; its variables are the initial and final epochs, 994032000.0 s and 1113955200.0 s
  (`DateTime(2031, 7, 2)` and `DateTime(2035, 4, 20)`, whose default hour is 12).
- `body_list_settings.json`: default bodies (global origin Jupiter); the moons get tabulated ephemerides
  (5 min step, from their default SPICE ephemerides) and synchronous rotation models.
- `propagator_settings.json`: translational propagator (RKDP8(7) fixed step of 1800 s, Keplerian states
  as dependent variables).
- `acceleration_settings.json`: the accelerations of the original. The tidal time lags are written as values,
  computed as in the original (Dirkx et al. 2016, Lari 2018, Lainey et al. 2009): for the tide raised on a moon,
  arctan(1/Q) / n with Q = 0.3 / 0.015 = 20 and the moon's mean motion n; for the tide raised on Jupiter,
  arctan(1/Q) / (omega - n) with Q = 0.38 / 1.1e-5 and omega = pi / 23.3 + n(Io) (as in the original; n in
  rad/s). The mean motions are 203.49, 101.37, 50.32 and 21.57 deg/day (Io, Europa, Ganymede, Callisto; day of
  86400 s).
- `observation_models.json`, `observation_simulation_settings.json`: Cartesian-position models and epochs.
  Both use the link ends of the four moons from `link_definitions.json`.

## Steps without pre-processing
- `translational_with_initial_states_from_environment` (in `propagator_settings.json`): the initial states of the moons w.r.t. Jupiter, from
  their (tabulated SPICE) ephemerides in the system of bodies at the initial epoch.
- `linspaced_simulation_settings_list` (in `observation_simulation_settings.json`): the 11104 observation epochs, every
  3 h from the initial epoch to 3 h before the final epoch (as the original's `np.arange`).

## Observations
As in the original, the observations are simulated with observation simulators created directly on the
system of bodies, before the estimator exists, so they are the tabulated SPICE positions. Creating the
estimator propagates the moons and replaces their ephemerides in that system of bodies; simulating
with the estimator's simulators would therefore give the propagated orbit. The step
`create_and_run_observation_simulation` simulates with simulators created on the bodies.

## Deviations from the original
- The acceleration models are created by `translational_with_initial_states_from_environment`, not by
  `create_acceleration_models` + `translational`. The Python round trip of Tudat's (unordered) acceleration
  map in the original changes the order in which the accelerations are summed, which changes the
  rounding: the propagated final positions differ by 7.9 cm after 3.8 years, the estimated initial states
  by up to 1.7 cm and 7.1e-7 m/s, the final residual rms by 5e-5 m (of 5459.16 m). The original with
  `translational_from_acceleration_settings` reproduced the earlier version of the setup (initial states from
  `preprocess.py`) bitwise.
- Initial states from the tabulated ephemerides of the bodies instead of directly from
  SPICE: the moon's SSB-centered table minus Jupiter's SSB state differs from the Jupiter-centered SPICE state by
  up to 8.3e-5 m and 3.6e-12 m/s (rounding). The estimation is not converged at the centimeter level after its 4
  iterations (last update up to 2.5 cm and 1.0e-6 m/s), so the estimate differs from the earlier version by up to
  2.2 cm and 8.8e-7 m/s, 1.25 times the formal errors (which assume 1 m noise, while the residual rms is
  5459.16 m), and the formal errors by 1.3e-7 (relative); same rounding-level sensitivity as the deviation above.
- `save_state_history_per_iteration` is not set; the original uses the saved state history only for its
  plots (position differences to SPICE, Laplace resonance), which are not part of the setup.
