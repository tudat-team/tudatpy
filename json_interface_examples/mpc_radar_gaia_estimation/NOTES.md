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

## Manual steps
1. Set the target in `variables.json` (`"target"`), then `python preprocess.py` (internet; astroquery caches
   the MPC and Horizons queries). It writes `mpc_<target>_observations.txt` (MPC 80-column records of the
   period, without the excluded observatories and the occultation records), `mpc_<target>_occultations.xml`
   (the occultation observations as ADES records with rmsRA = rmsDec = 0.005 arcsec),
   and the computed values
   in `variables.json`: SPICE ID, observation period, epochs, initial state (Horizons state at the estimation
   epoch), perturber ephemeris interval, target radius (SBDB, for the photocenter correction) and the Earth
   GM converted to TDB. The JSON files use these values as `${name}`. `gaia_16_fpr.parquet` is the existing
   FPR archive of 16 (`tudat-monorepo/gaia_16_fpr.parquet`); for another target, its archive is needed.
2. `run_setup("setup.json")` (internet for Horizons, JPL radar and the MPC observatory list); about 70 s.
   The radar and Gaia epoch bounds (`observation_start`, `observation_end`) are 2000-01-01 and 2026-07-01 as
   seconds since J2000 (UTC for radar, TDB for Gaia, as in the script).
   The observation models are created at run time for each link in the loaded data
   (step `create_observation_models` with `observations` and `observable_type`). Bodies following the same pattern share a template in `bodies/`, used as
   `{"$ref": "bodies/<template>.json", "variables": {...}}`.
   The estimation output and observation dataset go to `output/`.

## Deviations from the script
- MPC selection (period, excluded observatories) is done in `preprocess.py`: `read_80_column_data` has no
  epoch or observatory filter.
- The 5 mas weights of the occultation observations (`set_weight_block` with diag(cos^2 dec, 1)/sigma^2 in the
  script) come from the ADES uncertainties (`read_ades_data` with `ades_weights`, rmsRA is the uncertainty of
  RA cos(dec)). Same weights to 1.6e-16 (relative).
- The prefit rejection is the new runner step `reject_outliers` (Gaia excluded with `excluded_link_ends`);
  Carpino rejection and `reintegrate_variational_equations = false` are new optional properties of `estimate`.
- The Horizons ephemeris of 16 uses the existing `jpl_horizons` factory (same query as the script).
- Earth: central gravity field with the GM of the default Earth field (3.986004415e14 m^3/s^2) converted to
  TDB, instead of the default spherical-harmonic field with that GM and the ITRS frame; only the GM enters
  (point-mass acceleration).
- **Blocker, Gaia corrections**: `read_gaia_astrometry_data` applies only the solar light deflection; the
  script also applies Jupiter's light deflection and the photocenter correction. Smallest fix: arguments
  `light_deflection_bodies=("Sun",)` and `photocenter_correction=False` of `read_gaia_astrometry_data`,
  passed to `GaiaAstrometry.to_tracking_data` (and in the contract `gaia.json`).
- **Blocker, step-size control**: `step_size_control_custom_blockwise_scalar_tolerance` with
  `standard_cartesian_state_element_blocks` takes a function. The setup uses the fixed blocks
  [[0, 0, 3, 1], [3, 0, 3, 1]], equal for the state-only propagations, but on the first STM column instead of
  the state column for the propagation with the variational equations. No noticeable effect here (see
  Verification): in the original runs, all but 7 (11) of 18894 (18896) steps are at the 43200 s maximum.
- Plots, the Gaia along-/cross-scan table and the orbit comparison with Horizons are post-processing.

## Verification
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
