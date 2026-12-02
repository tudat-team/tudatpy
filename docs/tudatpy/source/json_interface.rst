.. _json_interface:

``json_interface``
==================

This module creates Tudat settings objects from JSON documents governed by the
packaged contracts. A JSON object of the form ``{"factory_name": {...}}`` invokes
the corresponding settings factory after its inputs have been validated. The
same compact syntax applies to every supported contract. A factory with no
explicitly supplied inputs may be written as ``"factory_name"``,
``{"factory_name": {}}``, or ``{"factory_name": null}``. When a contract expects
a variable-length array, one item may be supplied directly without enclosing it
in an array. Fixed-size arrays, including vectors and matrices, retain their
explicit array shape. A tuple, such as a vector paired with a scalar, is written as
an array with one entry per tuple element. For inputs keyed by an enum, such as link ends keyed by
``LinkEndType``, the JSON object keys are the names of the enum members.
Optional properties omitted from a document are passed to the Tudat factory using
the default recorded in the contract. A ``null`` contract default delegates to the
factory default, for settings that are absent or defaults that JSON cannot represent.
Inputs listed in a factory's ``unsupported`` array remain part of the API contract
but cannot yet be supplied through JSON. Optional unsupported inputs always use
their default; a factory with a required unsupported input cannot yet be loaded.

The special object ``{"$ref": "relative/path.json"}`` includes another JSON
document. Paths are resolved relative to the file containing the reference.

For translational propagation, the JSON document contains acceleration settings
rather than acceleration models. The system of bodies is supplied as runtime
context, and the acceleration models are created before the ordinary
translational propagator factory is called:

.. code-block:: python

   from tudatpy import dynamics
   from tudatpy.json_interface import (
       load_body_list_settings,
       load_translational_propagator_settings,
   )

   body_list_settings = load_body_list_settings("body_list_settings.json")
   bodies = dynamics.environment_setup.create_system_of_bodies(body_list_settings)
   propagator_settings = load_translational_propagator_settings(
       "propagator_settings.json", bodies
   )
   dynamics_simulator = dynamics.simulator.create_dynamics_simulator(
       bodies, propagator_settings
   )

Running a setup
---------------

A self-contained setup is a JSON document ``{"steps": [...]}``, run by
:func:`~tudatpy.json_interface.run_setup`. Each step is a one-key object naming
one of the step functions below, with its properties as arguments; the contract
``contracts/json_interface/runner.json`` defines the allowed inputs of each step.
A step's ``output`` property names its result, and later steps refer to that
result by name (these inputs are typed with the tudatpy class in the contract,
such as ``SystemOfBodies``, and the loader checks the class of the named
result), so that, for instance, separate systems of bodies can be used to
simulate observations and to estimate. Relative file paths are resolved relative
to the setup file.

A setup may define ``"variables"``; each ``${name}`` in the setup (and in the
files it includes) is replaced by the variable's value. ``${name}`` may also
refer to the result of an earlier step by its ``output`` name, for instance an
initial state from :func:`~tudatpy.json_interface.runner.get_initial_states`;
it is inserted when the step that uses it runs. A name may not be both a
variable and an output.

Logic that is specific to one setup, and that no built-in step provides, may be
written as custom steps: ``"custom_steps": {"module": "steps.py", "contract":
"steps.json"}`` (paths relative to the setup file) adds the functions of
``steps.py`` named in ``steps.json``, a contract in the format of the runner
contract. Custom steps are used like built-in steps, whose names they may not
take. Use them sparingly: built-in steps keep a setup readable by others.

.. code-block:: json

   {
     "steps": [
       "load_spice_kernels",
       {"create_bodies": {"output": "bodies", "settings": {"$ref": "body_list_settings.json"}}},
       {"create_propagator_settings": {"output": "propagator_settings", "bodies": "bodies",
                                       "settings": {"$ref": "propagator_settings.json"}}},
       {"propagate": {"output": "propagation", "bodies": "bodies",
                      "propagator_settings": "propagator_settings"}},
       {"save_results": {"objects": ["propagation"], "directory": "output"}}
     ]
   }

.. autofunction:: tudatpy.json_interface.run_setup

.. autofunction:: tudatpy.json_interface.runner.load_spice_kernels

.. autofunction:: tudatpy.json_interface.runner.create_bodies

.. autofunction:: tudatpy.json_interface.runner.create_propagator_settings

.. autofunction:: tudatpy.json_interface.runner.create_multi_arc_propagator_settings

.. autofunction:: tudatpy.json_interface.runner.get_initial_states

.. autofunction:: tudatpy.json_interface.runner.get_ephemeris_state

.. autofunction:: tudatpy.json_interface.runner.get_regular_epochs

.. autofunction:: tudatpy.json_interface.runner.propagate

.. autofunction:: tudatpy.json_interface.runner.create_parameters

.. autofunction:: tudatpy.json_interface.runner.perturb_parameters

.. autofunction:: tudatpy.json_interface.runner.create_observation_models

.. autofunction:: tudatpy.json_interface.runner.create_estimator

.. autofunction:: tudatpy.json_interface.runner.simulate_observations

.. autofunction:: tudatpy.json_interface.runner.read_tracking_data

.. autofunction:: tudatpy.json_interface.runner.get_tracking_data_interval

.. autofunction:: tudatpy.json_interface.runner.create_observation_dataset

.. autofunction:: tudatpy.json_interface.runner.compress_doppler_data

.. autofunction:: tudatpy.json_interface.runner.read_dsn_amc_zenith_delays

.. autofunction:: tudatpy.json_interface.runner.set_observation_weights

.. autofunction:: tudatpy.json_interface.runner.reject_outliers

.. autofunction:: tudatpy.json_interface.runner.estimate

.. autofunction:: tudatpy.json_interface.runner.save_results

Functions
---------

.. autofunction:: tudatpy.json_interface.load_body_list_settings

.. autofunction:: tudatpy.json_interface.load_acceleration_settings

.. autofunction:: tudatpy.json_interface.load_translational_propagator_settings

.. autofunction:: tudatpy.json_interface.load_settings

.. autofunction:: tudatpy.json_interface.validate_contract_against_module

.. autofunction:: tudatpy.json_interface.validate_all_contracts
