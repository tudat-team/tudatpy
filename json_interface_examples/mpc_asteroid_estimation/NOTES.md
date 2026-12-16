# MPC asteroid estimation (from `estimation_with_mpc`)

Initial-state estimation of asteroid 303 (Josephina) from MPC astrometry of
2018-01-01 to 2023-07-01, with the settings of the `estimation_with_mpc` example
(Eros): point masses of the Sun, planets and Moon, Schwarzschild term of the Sun,
RKF7(8) with a 72000 s step, propagation from the first observation minus 31 days
to the last observation plus 31 days, VFCC17 weights, star-catalog corrections,
initial guess = Horizons state, 6 iterations.

## Asteroid choice
`np.random.default_rng(seed=905).choice(candidates)`, with `candidates` the 299
numbered asteroids of `codes_300ast_20100725.bsp` other than 433 (Eros), gives 303.
The setup variable `target_asteroid` (MPC number) selects the asteroid; it is the only input
that changes for another object (checked with 433, the original's Eros: 1381
observations, residual rms 1.74e-6 rad, estimate 35.2 km from the SPICE state,
formal errors 69.1 km, 32.1 km, 31.2 km).

## Running
`run_setup("setup.json")` (internet: MPC through astroquery, which caches the query, and
JPL Horizons); the estimation output goes to `output/`. No pre-processing:
- `read_mpc_data` reads the MPC astrometry of the target online, with the period of the
  example (`epoch_start`, `epoch_end`: 2018-01-01 and 2023-07-01 00:00 UTC as UTC seconds
  since J2000), VFCC17 weights and star-catalog corrections, as `BatchMPC` in the original.
- `get_tracking_data_interval` gives the propagation epochs: first observation minus 31 days
  and last observation plus 31 days (TDB).
- `create_bodies_during_interval` extends this interval by 1 day (`ephemeris_buffer`) on each side:
  `${ephemeris_start}` and `${ephemeris_end}` in `body_list_settings.json`, used for the target's
  Horizons ephemeris, which then contains the initial epoch (the Horizons table starts at a
  rounded epoch).
- `create_and_run_estimation` creates everything the estimation needs and runs it:
  - the initial guess is taken from the target's Horizons ephemeris (body settings,
    `jpl_horizons`), with `translational_with_initial_states_from_environment` in `propagator_settings.json`;
  - the observation models (`observation_models.json`, per observable type) are created for each
    observatory in the data.

## Deviations from the original example
- Initial guess: Horizons state (instead of the SPICE state of `codes_300ast_20100725.bsp`,
  which only has 300 asteroids), without the original's random offset (seed 1, about 1e9 m
  and 100 m/s), which only shows the convergence from a poor guess in the tutorial. The
  Horizons state differs from the SPICE state by -199277 m, -150046 m, -92852 m and
  7.9e-3 m/s, -2.9e-3 m/s, -4.5e-3 m/s; the estimate is the same (see Verification).
- `runge_kutta_variable_step_size` (deprecated) is written as `runge_kutta_variable_step`
  with the equivalent step-size control and validation settings.
- SBDB lookup not needed (the Horizons query uses the MPC number). Plots, the covariance and
  correlation analysis are post-processing and not reproduced.

## Verification
`estimation_with_mpc_original.py` is the original example with
`target_mpc_code = 303` and its key numbers saved to `output/original_results.json`.
The table is from the earlier version of the setup (80-column file of the same MPC records,
SPICE initial guess); the current setup differs from it by at most 8.1e-8 formal errors
(5 mm, 1.4e-10 m/s) and 5.6e-13 relative in the formal errors, and from the original by
2.4e-6 formal errors, with identical propagation epochs (0.0 s). Without the offset, the
estimate changes by at most 9.4e-8 formal errors and the formal errors by 7.2e-14
(relative); the residual rms (9.4849e-7 rad) is reached in the second
iteration.

| Quantity | Original | JSON | Difference |
|---|---|---|---|
| Initial / final epoch | 565409251.6479571 s / 740082427.0636929 s | same | 0.0 s |
| Initial guess | SPICE state + offset | same | 0.0 m, 0.0 m/s |
| Scalar observations | 4490 | 4490 | 0 |
| Estimated position x, y, z | -3.5515696052e11 m, 2.6748469405e11 m, 1.4103457158e11 m | same to 0.2 m | 0.112 m, -0.059 m, 0.128 m |
| Estimated velocity x, y, z | -11693.058802 m/s, -10351.859875 m/s, -6434.8291739 m/s | same to 5e-9 m/s | -4.3e-9 m/s, 1.6e-9 m/s, -9.3e-10 m/s |
| Difference / formal error (max) | | | 2.4e-6 (no unit) |
| Formal errors position | 104997 m, 55431 m, 54127 m | same | relative 4.3e-13 (max) |
| Formal errors velocity | 3.533e-3 m/s, 1.725e-3 m/s, 1.775e-3 m/s | same | relative 4.3e-13 (max) |
| Final residual rms | 9.4849037e-7 rad | 9.4849037e-7 rad | 5.0e-15 rad |

Table: original example vs JSON setup (final iteration).

Estimated minus SPICE (`codes_300ast_20100725.bsp`) initial state, JSON setup:
-366806.4 m, -5710.1 m, -22238.1 m (norm 367524.2 m) and 1.816e-2 m/s,
-9.431e-3 m/s, -7.926e-3 m/s (norm 2.195e-2 m/s); the original gives the same to
0.2 m and 5e-9 m/s. Over the observation period the estimated orbit differs from
SPICE by 325888 m rms and 568957 m at most.
