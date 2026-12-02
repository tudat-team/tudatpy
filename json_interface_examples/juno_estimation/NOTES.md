# Juno PJ03/PJ06 gravity estimation from DSN Ka-band Doppler (JSON setup)

Hybrid-arc estimation of the Jupiter system barycenter state (one arc), Juno's state at perijoves 3 and 6 (one arc
each), Jupiter's GM, C20-C24,0, C21, C22, S21, S22, pole and pole rate, and k22, from the DSS-25 Ka-band two-way
Doppler (ODF). Reference: run 61 of `/home/dominic/Tudat/tudat-monorepo/juno_hybrid_experiments/`.

    python preprocess.py --mirror /home/dominic/Tudat/tudat-monorepo/juno_hybrid/data   # once; without --mirror: download
    python -c 'from tudatpy.json_interface import run_setup; run_setup("setup.json")'   # 3.5 min, 0.6 GB

Jupiter's `iau_rotation_model` gives `pole_periodic_terms` as `{}`; its contract type is the tuple
type `(float[2],float){float}`.

## Files

- `setup.json`: steps (kernels, bodies, Juno Ka/Ka turnaround ratio 3360/3599, ODF data, 2 mHz weights, hybrid
  propagator, parameters, estimator, estimation with 5 iterations, results in `output/`).
- `body_list_settings.json`, `bodies/`: as run 61 (interpolated SPICE, 300 s; Jupiter and moons w.r.t.
  `Jupiter_barycenter`; empty tabulated ephemerides for the propagated barycenter and Juno).
- `propagator_settings.json` (hybrid arc), `juno_accelerations.json`, `moon_mutual_gravity.json`,
  `barycenter_accelerations.json`, `juno_integrator.json`, `parameter_settings.json`, `observation_models.json`.
- `generated/` (written by `preprocess.py`): Juno and barycenter arcs (initial states from SPICE), interval of the
  interpolated ephemerides, Jupiter gravity field (Serra et al. 2019, normalized) and rotation model (pole referenced
  to 2017-01-01 12:00 TDB), a priori uncertainties, AWVR zenith delays, spin-effect bias.

## Manual pre-processing (`preprocess.py`)

- Input files linked from a mirror directory or downloaded (PDS jnogrv_1001, NAIF), text kernels from the Tudat
  resources.
- `data/odf/*_KA60.ODF`: the DSS-25 Ka-band two-way Doppler as 60 s counts with run 61's selection (windows from 12 h
  before perijove to one count before the first thruster event; first hour of each pass and counts across AWVR/TSAC
  switches removed), the Ka-band ramps only and the DSS-25 Ka-band delays of Buccino et al. (2021) (99.5 µs transmit,
  75.5 µs receive). Needed because the ODF reader cannot select a band and the DSS-25 ramp table of the original files
  mixes X- and Ka-band ramps (DSS-25 transmits both). Result: 338 + 428 counts, as run 61. Times identical and values
  within 7e-10 Hz of Tudat's own compression of the 1 s data (`create_count_time_compressed_doppler_dataset`), and
  identical to run 61's observation preparation run on this kernel, apart from run 61's spin correction (-2.19 mHz,
  here a model bias).

## Deviations from run 61

1. Double kernel (PR 905), not long double: 0.4 mHz numerical noise per count (measured), iterations wobble by a few
   0.01 mHz.
2. No X-band range (run 61: 223 points, 10 m noise, three range biases): every observation has the 2 mHz weight.
   Without range the barycenter state is not determined: unconstrained, the iterations diverge (RMS 13, 18, 23,
   32 mHz; barycenter z -3500 km); with 10 km / 1 mm/s a priori RMS 13.7, 3.3, 2.4, 1.8 mHz (not converged after
   5 iterations, J2-J8 3 sigma from run 61). Used: 1 km / 0.1 mm/s a priori (on each update, as all priors of run 61).
3. One estimation with the constant 2 mHz weight, not run 61's second estimation with per-pass weights: compared with
   run 61's first estimation.
4. Station tides (IERS 2010 solid Earth and pole tide) included, not in run 61 (RMS changes by < 0.01 mHz).
5. No HGA reference point: a reference point with an ephemeris on a spacecraft cannot be created from settings
   (`VehicleSystems.set_reference_point` is runtime-only). Effect: <= 0.6 mHz per count (prefit difference with and
   without it, including numerical noise).
6. Spin effect as a fixed arc-wise Doppler bias (-2.1890 mHz PJ03, -2.1923 mHz PJ06): mean of run 61's per-count
   correction, which varies by at most 0.0015 mHz within a pass. Not estimated.
7. Ka-band links on `Earth` (no X-band data, so no `EarthKa` copy).
8. Earth gravity `central_spice` (only its GM is used; the default field's frame is not the ITRS of `gcrs_to_itrs`).
9. Interpolated SPICE over the barycenter arc plus one day (run 61: tracking data plus one day, which began 7.5 h
   after its barycenter arc). Direct SPICE (the `body_settings` defaults) must not be used for the Earth: evaluated at
   double-precision epochs it adds 2 mHz of white noise to the Ka-band Doppler (RMS 2.66 instead of 1.78 mHz).

## Results (best iteration 4 of 0-4, Doppler RMS 1.80 mHz, chi2 617 for 766 counts)

J_n unnormalized [1e-6]; pole and pole rate: corrections [rad], [rad/s]. Run 61: its first estimation (2 mHz weight,
long double), from the printed parameter updates; sigma (b): printed formal errors of its second estimation
(per-pass weights); sigma (c): run 61's scripts on this kernel, first estimation (same weights as the JSON setup).

| quantity | run 61 | JSON | difference | JSON sigma | run 61 sigma (b) | run 61 sigma (c) |
|---|---|---|---|---|---|---|
| J2 | 14696.5491 | 14696.5430 | -0.0060 | 0.006 | 0.015 | 0.016 |
| J3 | -0.0649 | -0.0677 | -0.0028 | 0.008 | 0.007 | 0.008 |
| J4 | -586.5971 | -586.5989 | -0.0019 | 0.003 | 0.003 | 0.004 |
| J5 | -0.0854 | -0.0832 | +0.0022 | 0.005 | 0.006 | 0.006 |
| J6 | 34.2120 | 34.2094 | -0.0026 | 0.005 | 0.006 | 0.007 |
| J7 | 0.1028 | 0.1039 | +0.0011 | 0.010 | 0.010 | 0.011 |
| J8 | -2.4025 | -2.4066 | -0.0041 | 0.013 | 0.014 | 0.016 |
| J9 | -0.1493 | -0.1478 | +0.0015 | 0.023 | 0.022 | 0.026 |
| J10 | 0.2190 | 0.2129 | -0.0061 | 0.034 | 0.034 | 0.041 |
| J11 | -0.0592 | -0.0577 | +0.0015 | 0.058 | 0.053 | 0.063 |
| J12 | 0.1458 | 0.1371 | -0.0087 | 0.086 | 0.081 | 0.097 |
| pole RA [rad] | -4.12e-5 | 8.8e-6 | +5.0e-5 | 1.2e-5 | 2.8e-5 | 3.0e-5 |
| pole Dec [rad] | 1.016e-4 | 4.17e-5 | -6.0e-5 | 1.7e-5 | 3.5e-5 | 3.8e-5 |
| pole rate RA [rad/s] | -6.5e-13 | -2.35e-12 | -1.70e-12 | 6.4e-13 | 8.8e-13 | 8.9e-13 |
| pole rate Dec [rad/s] | 3.4e-13 | 2.09e-12 | +1.75e-12 | 7.6e-13 | 9.5e-13 | 9.5e-13 |
| k22 [-] | 0.496 | 0.429 | -0.067 | 0.086 | 0.083 | 0.096 |
| Doppler RMS [mHz] | 1.707 | 1.796 | +0.089 | | | |

The zonals agree within 0.62 sigma (b) (J4; the others within 0.43 sigma). Pole, pole rate and k22 differ by up to 2 sigma: in run 61 range and Doppler
moved the barycenter by (-11, 8, 76) km, here the prior keeps it within (-0.5, 1.1, 0.4) km of DE440, and the pole
trades off with the barycenter. The same constraint makes the J2 and pole sigmas smaller. Run 61's scripts on this
double kernel do not converge in the hybrid case (best iteration 1, J8 and J10 2-3 sigma from run 61), so (c) is used
for its sigmas only.

Same-kernel check (run 61's scripts with its `doppler_only` modification, i.e. barycenter from SPICE and no range,
vs this setup with the same changes and without station tides): J2-J12 within 0.012e-6 (0.14 sigma), pole and pole
rate within 0.06 sigma, k22 0.420 vs 0.413 (0.08 sigma), formal errors equal to 3 digits, RMS 1.781 vs 1.761 mHz
(deviation 5).
