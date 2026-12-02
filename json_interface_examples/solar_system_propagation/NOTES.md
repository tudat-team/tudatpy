# Solar system propagation (JSON setup)

JSON version of the tudatpy example `solar_system_propagation.py`: Moon, Earth, Mars, Venus, Mercury and
Sun propagated under their mutual point-mass gravity (RK4, 3600 s step, 5 Julian years), once with all
bodies relative to the SSB and once hierarchically (Moon w.r.t. Earth, planets w.r.t. Sun, Sun w.r.t. SSB).
Both propagations are in one setup: one system of bodies, two propagator settings, two `propagate` steps.

Run: `run_setup("setup.json")`. Results go to `output/`.

The initial states are computed at run time from the default (SPICE) ephemerides by two `get_initial_states`
steps (`propagation.get_initial_state_of_bodies`, as in the original) and used in the propagator settings as
`${initial_states_barycentric}` and `${initial_states_hierarchical}`. The bodies, central bodies and initial
time are setup variables, used by both. Epochs are numbers: initial time 9936000.0 s
(`DateTime(2000, 4, 25).to_epoch()`), termination time 167724000.0 s (initial time + 5 Julian years).

## Deviations from the original
- The acceleration models are created by `translational_from_acceleration_settings` instead of
  `create_acceleration_models` + `translational`. The models are the same, but the original passes the
  acceleration-model map through Python, which changes the summation order of the accelerations. The results
  first differ at step 157 (in the last bit of one state component) and the final positions after 5 years differ by
  up to 1.2 m (Moon, barycentric). Passing the original's Python settings to
  `translational_from_acceleration_settings` reproduces the JSON results exactly (0.0 m difference).
- Plots are not reproduced.
