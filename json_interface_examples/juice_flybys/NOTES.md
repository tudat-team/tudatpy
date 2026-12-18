# JUICE flybys (JSON setup)

JSON version of the tudatpy example `juice_flybys.py`: multi-arc propagation of JUICE around each Ganymede
flyby (one arc per flyby, from closest approach one hour backwards and forwards), RKF7(8) with blockwise
step-size control.

Run: `python preprocess.py` once in this directory (kernel download), then `run_setup("setup.json")`. Results go
to `output/`.

## Steps
- `preprocess.py` only downloads `kernel_juice.bsp` and `kernel_noe.bsp` (the example's `../kernels/`) from the
  tudatpy-examples repository into `kernels/`, if they are not there yet: no reader fetches these files.
- `find_flyby_arcs` (custom step, `steps.py` with its contract `steps.json`): the flyby search of the original
  (`find_closest_approaches`: closest approaches of JUICE, NAIF ID -28, to Ganymede below 2.0e7 m between 32.0 and
  34.5 Julian years after J2000; 7 flybys). It returns three lists, named in `setup.json`: the epochs of closest
  approach (`flyby_times`) and the arc ends one hour before and after (`arc_start_times`, `arc_end_times`). A
  custom step because the search
  algorithm is the example's own.
- `create_and_run_propagation`: `propagator_settings.json` repeats the single-arc settings in `arc_settings.json`
  for each flyby (`$for_each` over the three lists, which names their values `${initial_time}`, `${start_time}`
  and `${end_time}`). The initial states are
  taken from the SPICE ephemeris of JUICE in `body_list_settings.json` (`translational_with_initial_states_from_environment`).

## Deviations from the original
- Kernels: the original replaces the standard ephemeris kernels by the two JUICE kernels
  (`load_standard_kernels(kernels)`); the setup loads the standard kernels and then the two files
  (`load_spice_kernels.kernel_files`). The later kernels take priority; the propagated states are identical.
- `step_size_control_custom_blockwise_scalar_tolerance(standard_cartesian_state_element_blocks, ...)` is
  replaced by `step_size_control_blockwise_scalar_tolerance` with `block_indices` [[0, 0, 3, 1], [3, 0, 3, 1]],
  the blocks that function returns for a 6-element state (identical results).
- `constant_mass = 5.0e3` is replaced by `constant_rigid_body_properties` with mass 5000.0 kg.
- Acceleration models are created by `translational_with_initial_states_from_environment` (see the solar system
  example's notes): the summation order of the accelerations differs from the original, and the step-size
  control turns these last-bit differences into arc end epochs shifted by up to 1.07 s. Passing the
  original's Python settings to `translational_from_acceleration_settings` reproduces the JSON results
  exactly at every epoch (0.0 m difference).
- The flyby-altitude printout and the plots are not reproduced (latitude, longitude and altitude are saved
  as dependent variables).

## Verification
The 7 propagated arcs are identical to those of the earlier version with the arcs written by `preprocess.py`:
same epochs, state differences 0.0 m and 0.0 m/s.
