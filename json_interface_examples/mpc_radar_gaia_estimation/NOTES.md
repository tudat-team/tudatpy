# MPC, radar and Gaia estimation of 16 (Psyche) (from `mpc_radar_gaia_estimation.py`)

Estimation of the initial state and Yarkovsky parameter A2 of 16 (Psyche), as in the set-up that the script
runs by default (`RUN_ONLY_LAST_SETUP = True`, `USE_GAIA = True`): the last of its comparison fits,
"MPC astrometry and Gaia". The JPL radar database has no observations of 16, so the radar fits are absent; the
setup still queries it (`read_jpl_radar_data`, empty result), as the script does. Settings as in the script:
MPC astrometry 2000-01-01 to 2026-07-01 (11 observatories excluded) with VFCC17 weights and star-catalog
corrections, occultation astrometry (code 275) with 5 mas uncertainties, Gaia FPR astrometry with its
correlated weights, Horizons ephemeris of 16 for the initial guess and a 5-sigma prefit rejection (not for Gaia),
Sun, planets (barycenters from Mars outward), Moon and 15 asteroid perturbers, RKF5(6) with 1.0e-14
tolerances and a 43200 s maximum step, Carpino outlier rejection, 10 iterations, variational equations
integrated once.

## Running
Set `target_asteroid` (MPC number) in the `variables` of `setup.json`; it is the only input that changes for another
object. `run_setup("setup.json")` (internet: MPC through astroquery, JPL radar, Horizons, and the Gaia AIP archive
if `gaia_<target_asteroid>_fpr.parquet` is not there; about 70 s for 16). No pre-processing:
- `read_mpc_data` reads the MPC 80-column records online (`use_mpc80_format`) for 2000-01-01 to 2026-07-01 UTC
  (`observation_start`, `observation_end`: seconds since J2000), without the 11 excluded observatories
  (`observatories_exclude`), with VFCC17 weights, star-catalog corrections and ancillary data; the occultation
  astrometry (code 275) gets the script's 5 mas uncertainty of RA cos(dec) and Dec
  (`observatory_uncertainties`, used as weights instead of VFCC17). `read_jpl_radar_data` and
  `read_gaia_astrometry_data` as before.
- `get_tracking_data_interval`, on all tracking data: the estimation epoch (middle of the observations) and the
  propagation interval (two months of 31 days before and after).
- The interpolated SPICE ephemerides of the perturbing asteroids (`bodies/perturbing_asteroid.json`) cover this
  interval plus one Julian year (`buffer_time`) on each side.
- `translational_with_initial_states_from_environment` (in `propagator_settings.json`): the initial guess, from the target's Horizons
  ephemeris (body settings, `jpl_horizons`).
- `create_and_run_estimation`: with `prefit_filter.json`, observations with a residual above 5 sigma for the initial
  orbit are removed first, except those of Gaia (`excluded_link_ends`).
- `observation_models.json`: the models per observable type (angular position, range in UTC, Doppler), created for
  each link in the data, which `create_observation_dataset` adds to the workspace (`angular_position_links`,
  `range_links`, `doppler_links`); none for an observable without data.
- Earth GM: 3.986004415e14 m^3/s^2 (the default Earth field) times (1 - L_B) / (1 - L_G), with
  L_B = 1.550519768e-8 and L_G = 6.969290134e-10 (TT to TDB, IERS Conventions 2010, Sec. 1.2), written as the value
  398600435597417.56 m^3/s^2.
- `gaia_16_fpr.parquet` is the FPR archive of 16 (`tudat-monorepo/gaia_16_fpr.parquet`); for another target the
  reader downloads its archive.
Bodies following the same pattern share a template in `bodies/`, used as
`{"$ref": "bodies/<template>.json", "variables": {...}}`. The estimation output and observation dataset go to
`output/`.

Other objects: checked with 216 (Kleopatra: 4165 observations, residual rms 1.45e-6 rad, estimate 7.0 km from the
Horizons state; FPR archive `tudat-monorepo/gaia_216_fpr.parquet`) and 25143 (Itokawa: 1086 observations with JPL
radar range and Doppler on two links each; its FPR archive has no observations). For a target among the
perturbing asteroids, remove it from the perturbers (body and acceleration); the perturbers are those of the
script without 16, so for another target 16 is not a perturber (the script adds it).

## Deviations from the script
- The target has no gravity field. In the script, 16 gets its SPICE GM because it is in the script's list of
  perturbing asteroids (other targets get none); only this GM depends on the target's SPICE ID. Effect for 16: the GM
  of 16 (1.59e9 m^3/s^2) is no longer added to the Sun's GM in the central acceleration; the estimate changes by at
  most 3.9e-3 formal errors (1.3 m, 4.0e-8 m/s, 1.0e-17 m/s^2 in A2).
- The estimation epoch is the middle of the observations; the script takes J2000 if the middle is earlier, which
  cannot happen for observations after 2000-01-01.
- The shape model of the target (SBDB radius) is not set: only the Gaia photocenter correction uses it, which
  `read_gaia_astrometry_data` does not apply (see the blocker below).
- The prefit rejection uses the residuals of the propagated initial orbit; the script uses those of the Horizons
  orbit. Both reject the same 14 observations.
- Carpino rejection (`outlier_rejection.json`) and `reintegrate_variational_equations = false` are optional properties of
  `create_and_run_estimation`.
- The Horizons ephemeris of the target uses the existing `jpl_horizons` factory (same query as the script).
- Earth: central gravity field with the GM above, instead of the default spherical-harmonic field with that GM and
  the ITRS frame; only the GM enters (point-mass acceleration).
- **Blocker, Gaia corrections**: `read_gaia_astrometry_data` applies only the solar light deflection; the
  script also applies Jupiter's light deflection and the photocenter correction. Smallest fix: arguments
  `light_deflection_bodies=("Sun",)` and `photocenter_correction=False` of `read_gaia_astrometry_data`,
  passed to `GaiaAstrometry.to_tracking_data` (and in the contract `gaia.json`); the photocenter correction then
  needs the target's shape model (SBDB radius) in the body settings.
- **Blocker, step-size control**: `step_size_control_custom_blockwise_scalar_tolerance` with
  `standard_cartesian_state_element_blocks` takes a function. The setup uses the fixed blocks
  [[0, 0, 3, 1], [3, 0, 3, 1]], equal for the state-only propagations, but on the first STM column instead of
  the state column for the propagation with the variational equations. No noticeable effect here (see
  Verification): in the original runs, all but 7 (11) of 18894 (18896) steps are at the 43200 s maximum.
- Plots, the Gaia along-/cross-scan table and the orbit comparison with Horizons are post-processing.

## Verification
Against the earlier version with `preprocess.py` (80-column and ADES files, values in `variables.json`): same 2281
observations after the prefit rejection, same epochs and weights, observation values equal to 8.9e-16 rad (RA of
5 occultation observations, given in [0, 2pi) in the ADES file); same epochs (0.0 s) and initial guess (0.0 m,
0.0 m/s). With the target's GM, the estimate differs by at most 4.2e-5 formal errors (rounding: other order of the
observation sets) and the formal errors by 4.0e-13 (relative); without it (the setup), see the first deviation.
The table below is from the earlier version.

`mpc_radar_gaia_estimation_original.py` is the script with plots off, its key numbers and residual tables
saved to `output/` (`original_*`), `ObservationDataset.get_data` adapted to the `ObservationDataField` enum of
this tudatpy version, and `JSON_GAIA_CORRECTIONS=1` to apply only the solar light deflection to Gaia (as the
setup). `output/json_*` are the same numbers from the setup.

| Quantity | Original, solar deflection only | JSON | Difference |
|---|---|---|---|
| Estimation / first / final epoch | 426056170.73520106 s / 18058478.070371985 s / 834053863.4000301 s | same | 0.0 s |
| Initial guess | Horizons state | same | 0.0 m, 0.0 m/s |
| Observations loaded / after prefit rejection / rejected (Carpino) | 2295 / 2281 / 267 | same | 0 |
| Active scalar residuals: MPC ground / code 275 / Gaia | 3836 / 14 / 178 | same (same observations) | 0 |
| Position x, y, z | -2.5553539932295e11 m, -3.8126819677153e11 m, -1.3710759979925e11 m | | 1.5e-3 m, 4.5e-3 m, 1.6e-3 m |
| Velocity x, y, z | 14147.471048957 m/s, -6497.580745581 m/s, -2866.883156529 m/s | | 2.4e-11 m/s, -1.2e-10 m/s, -4.6e-11 m/s |
| A2 | -1.28472474e-12 m/s^2 | -1.28472793e-12 m/s^2 | -3.2e-18 m/s^2 |
| Difference / formal error (max) | | | 1.7e-5 (no unit) |
| Formal errors position | 592.891 m, 440.049 m, 266.550 m | same | relative 5.1e-13 (max) |
| Formal errors velocity, A2 | 1.0380e-5 m/s, 1.8248e-5 m/s, 1.3663e-5 m/s, 1.8512e-13 m/s^2 | same | relative 5.1e-13 (max) |
| Residual rms MPC ground RA, Dec | 488.997489 mas, 527.152041 mas | 488.997477 mas, 527.152039 mas | 1.2e-5 mas (max) |
| Residual rms code 275 RA, Dec | 6.529942 mas, 6.359379 mas | 6.529961 mas, 6.359383 mas | 1.9e-5 mas (max) |
| Residual rms Gaia RA, Dec | 3.336683 mas, 2.041863 mas | 3.336687 mas, 2.041859 mas | 4.0e-6 mas (max) |
| Residual per observation | | | 2.6e-4 mas (max) |

Table: original script with the Gaia corrections of the setup vs JSON setup (last iteration; RA residuals
not multiplied by cos(dec), as in the script).

Effect of the Gaia blocker (original script as is vs JSON): position -1.18e4 m, 7.83e3 m, 5.89e3 m
(8.4 to 14.6 times the original's formal errors of 814 m, 934 m, 403 m), A2 -2.23e-12 m/s^2 (formal error
5.4e-13 m/s^2) vs -1.28e-12 m/s^2 (formal error 1.9e-13 m/s^2), 148 vs 89 active Gaia CCD observations,
210 vs 267 rejected observations.
