# Juno PJ03/PJ06 gravity estimation from DSN X-band Doppler (JSON setup)

Hybrid-arc estimation of the Jupiter system barycenter state (one arc), Juno's state at perijoves 3 and 6 (one arc
each), Jupiter's GM, C20-C24,0, C21, C22, S21, S22, pole and pole rate, and k22, from the X-band Doppler in the ODF
files (X/X, DSS-25 two-way at both perijoves, DSS-25 to DSS-43 three-way and DSS-43 two-way at perijove 3). Models,
parameters and a priori uncertainties of run 61 of `/home/dominic/Tudat/tudat-monorepo/juno_hybrid_experiments/`
(Ka-band); the data are X-band only, read directly from the ODF files (no band-specific rewriting).

    python preprocess.py --mirror /home/dominic/Tudat/tudat-monorepo/juno_hybrid/data   # once; without --mirror: download
    python -c 'from tudatpy.json_interface import run_setup; run_setup("setup.json")'   # 5 min, 0.6 GB

Jupiter's `iau_rotation_model` gives `pole_periodic_terms` as `{}`; its contract type is the tuple
type `(float[2],float){float}`.

## Files

- `setup.json`: steps (kernels, bodies, ODF data, compression to 60 s, 2 mHz weights, spin bias,
  hybrid propagator, parameters, estimator, prefit outlier rejection, estimation with 5
  iterations, results in `output/`). Its variables are
  the arc epochs (TDB, seconds since J2000): perijoves 3 and 6 at 2016-12-11 17:04:48.848 and
  2017-05-19 06:01:56.130 (`perijove_epochs`); Juno arcs from 14 h before perijove to 2 h after the end of
  the observation window (`arc_start_times`, `arc_end_times`; window ends 2016-12-11 23:43:15.346 and
  2017-05-19 12:30:22.575: one Doppler count before the reception of the first thruster event after perijove,
  GRV_JUGR_2011217_2026172_V01.SFF); barycenter arc from 1 day before the PJ03 window (12 h before perijove) to
  1 day after the PJ06 window end. The interpolated SPICE ephemerides cover the barycenter arc plus 1 day on each
  side (`ephemeris_start`, `ephemeris_end`).
- `body_list_settings.json`, `bodies/`: as run 61 (interpolated SPICE, 300 s; Jupiter and moons w.r.t.
  `Jupiter_barycenter`), but with SPICE ephemerides instead of empty ones for the propagated barycenter (interpolated) and
  Juno (one arc): they give the initial states, and the propagation replaces them. Juno X/X turnaround
  ratio 880/749 (variable `turnaround_ratio`). All interpolated ephemerides use the template
  `bodies/spice_ephemeris.json`.
- `bodies/jupiter_gravity_field.json`: Serra et al. (2019) ORBIT14 field, normalized to degree and order 24
  (`normalize_spherical_harmonic_coefficients` of the unnormalized values): J2-J12 = 14696.575, -0.048, -586.608,
  -0.072, 34.202, 0.117, -2.421, -0.115, 0.175, 0.020, 0.051 (1e-6), C21 = -0.006, S21 = -0.017, C22 = 0.002,
  S22 = 0.008 (1e-6), GM 1.26686533e17 m^3/s^2, reference radius 71492000.0 m.
- `bodies/jupiter.json`: IAU rotation model with the pole and pole rate referenced to 2017-01-01 12:00 TDB
  (536544000.0 s): pole 268.0570781451589 deg, 64.4958232029158 deg at J2000 plus the pole rate
  -0.006554328185586419 deg, 0.002476496988122852 deg per Julian century times the epoch; meridian
  284.95 deg + 870.536 deg/day times the epoch; values in radians.
- `apriori_sigmas.json`: a priori uncertainties in the order of the parameter vector (0: unconstrained):
  barycenter state 1 km, 0.1 mm/s; Juno arcs unconstrained; GM 2.0e9 m^3/s^2; J2-J12, C21, C22, S21, S22 100 times
  Serra's 1-sigma (quoted 3-sigma / 3: 0.015, 0.012, 0.004, 0.009, 0.010, 0.018, 0.027, 0.046, 0.074, 0.119,
  0.187; 0.025, 0.010, 0.029, 0.012; 1e-6, normalized); J13-J24 normalized 1.01e-5, 1.39e-5, 1.79e-5, 2.31e-5,
  2.54e-5, 3.00e-5, 2.68e-5, 2.84e-5, 1.87e-5, 1.75e-5, 6.47e-6, 5.31e-6; pole 1e-4 rad, pole rate 1e-12 rad/s;
  k22 100 / 3 times 0.027.
- `propagator_settings.json` (hybrid arc; the Juno arcs from the template `juno_arc.json`), `juno_accelerations.json`,
  `moon_mutual_gravity.json`, `barycenter_accelerations.json`, `juno_integrator.json`, `parameter_settings.json`,
  `observation_models.json`, `observation_weights.json`, `prefit_filter.json`.
- `steps.py`, `steps.json`: the custom step `get_spin_doppler_biases`.

## Steps without pre-processing

- `translational_with_initial_states_from_environment` (in `propagator_settings.json` and `juno_arc.json`): initial states of the Juno arcs (Juno w.r.t. Jupiter at
  perijove) and of the barycenter arc (Jupiter barycenter w.r.t. the SSB), from the SPICE ephemerides of the bodies.
- `read_odf_data` (two readers, one per perijove, from one `$for_each`): the X-band Doppler of the four ODF files within the observation
  windows (`observable_types`, `frequency_bands`, `epoch_start`, `epoch_end`; the window bounds above converted to
  UTC: 534704620.665 s to 534771727.163 s and 548402446.945 s to 548468953.39 s). With `frequency_bands`, the reader
  also keeps only the X-band ramps: DSS-25 transmits X and Ka band, and its ramp table holds both (with all ramps,
  the X-band prefit residuals of DSS-25 are 2e10 Hz). With `doppler_count_time`, the 1 s (DSS-25) and 5 s (DSS-43)
  counts are compressed to 60 s counts (1262 counts) in `create_observation_dataset`.
- `read_dsn_amc_zenith_delays` (in `observation_models.json`): the valid AWVR zenith delays of the DSS-25 AMC files,
  for the measured tropospheric correction (TRO files for DSS-43).
- `get_spin_doppler_biases` (custom step, `steps.py`): the X-band Doppler bias of Juno's spin per arc, minus
  (1 + 880/749) times the spin rate (from the SPICE attitude, central differences over 0.1 s) averaged over the counts
  of the arc: -71.690 mHz (PJ03), -71.804 mHz (PJ06). A custom step because it is specific to Juno.
- `prefit_filter.json` (`create_and_run_estimation`): counts with a residual above 0.5 Hz (250 times the 2 mHz
  uncertainty) for the orbit propagated from the SPICE states are removed: 1 count (DSS-43).

## Manual pre-processing (`preprocess.py`)

Input files linked from a mirror directory or downloaded (PDS jnogrv_1001, NAIF), text kernels from the Tudat
resources: no reader fetches them.

## Deviations from run 61

1. X-band Doppler only (run 61: DSS-25 Ka-band Doppler and X-band range), not calibrated for the Io plasma torus,
   which biases X-band J2-J4 (Iess et al. 2018). No band selection is needed in the reader beyond
   `frequency_bands`; the Ka-band workarounds of run 61 (EarthKa stations, DSS-25 Ka-band delays) are not needed.
2. Observation selection: the windows only. Run 61 also removes the first hour of each pass and the counts across
   AWVR/TSAC switches, and uses only DSS-25 (no DSS-43 data in its Ka-band set).
3. Double kernel (PR 905), not long double. One estimation with the constant 2 mHz weight (run 61: a second
   estimation with per-pass weights).
4. Barycenter state a priori 1 km / 0.1 mm/s (no range data, see the a priori uncertainties).
5. Station tides (IERS 2010 solid Earth and pole tide) included.
6. No HGA reference point: a reference point with an ephemeris on a spacecraft cannot be created from settings
   (`VehicleSystems.set_reference_point` is runtime-only).
7. Spin effect as a fixed arc-wise Doppler bias (see above), not a per-count correction.
8. Earth gravity `central_spice` (only its GM is used; the default field's frame is not the ITRS of `gcrs_to_itrs`).
9. Interpolated SPICE over the barycenter arc plus one day. Direct SPICE (the default) must not be
   used for the Earth: evaluated at double-precision epochs it adds 2 mHz of white noise to the Doppler.

## Results (best iteration 3 of 0-4, Doppler RMS 1.73 mHz for 1261 counts)

No X-band-only experiment exists in `juno_hybrid_experiments` (its X-band runs combine X- and Ka-band Doppler), so
the results are compared with the earlier Ka-band version of this setup (DSS-25 Ka-band Doppler only, 766 counts,
same models and priors, Doppler RMS 1.80 mHz, best iteration 4 of 0-4).
J_n unnormalized [1e-6]; difference in units of the combined formal error sqrt(sigma_X^2 + sigma_Ka^2).

| quantity | X-band | sigma X | Ka-band | sigma Ka | difference / combined sigma |
|---|---|---|---|---|---|
| J2 | 14696.5357 | 0.0068 | 14696.5430 | 0.0058 | -0.81 |
| J3 | -0.1056 | 0.0142 | -0.0677 | 0.0080 | -2.32 |
| J4 | -586.5901 | 0.0050 | -586.5989 | 0.0025 | +1.58 |
| J5 | -0.0876 | 0.0105 | -0.0832 | 0.0046 | -0.39 |
| J6 | 34.2237 | 0.0118 | 34.2094 | 0.0051 | +1.11 |
| J7 | 0.0568 | 0.0231 | 0.1039 | 0.0096 | -1.88 |
| J8 | -2.3791 | 0.0332 | -2.4066 | 0.0128 | +0.77 |
| J9 | -0.2090 | 0.0600 | -0.1478 | 0.0233 | -0.95 |
| J10 | 0.2127 | 0.0942 | 0.2129 | 0.0344 | -0.00 |
| J11 | -0.0337 | 0.1542 | -0.0577 | 0.0575 | +0.15 |
| J12 | 0.0130 | 0.2420 | 0.1371 | 0.0858 | -0.48 |
| pole RA, Dec [rad] | X - Ka: +4.85e-5, -7.16e-5 | 7.7e-6, 1.0e-5 | | 1.2e-5, 1.7e-5 | +3.36, -3.58 |
| pole rate RA, Dec [rad/s] | X - Ka: +2.36e-12, -1.39e-12 | 6.5e-13, 7.6e-13 | | 6.4e-13, 7.6e-13 | +2.58, -1.29 |
| k22 [-] | 0.331 | 0.103 | 0.429 | 0.086 | -0.73 |

Table: X-band setup vs Ka-band setup (best iterations).

The zonals agree within 2.3 combined sigma (J3; the others within 1.9). The X-band formal errors of J3-J12 are 1.8 to
2.8 times the Ka-band ones, J2 1.2 times. The pole differs by 3.4 and 3.6 combined sigma: with the barycenter
held near DE440 by its prior, the pole absorbs orbit and data differences (in the Ka-band version it differed from run
61 by up to 2 sigma for the same reason); the barycenter states differ by (363, -910, -292) m. Expected sources of the
differences: the uncalibrated Io plasma torus effect on X-band, the different data (DSS-43 at PJ03, no first-hour or
AWVR-switch removal), and the spin bias, which is 33 times larger at X-band.
