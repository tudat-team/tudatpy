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
rather than acceleration models. It refers to the system of bodies with which the
models are created by name, for instance ``"bodies": "${bodies}"``. The objects are
given by name when loading the settings:

.. code-block:: python

   from tudatpy import dynamics
   from tudatpy.json_interface import (
       load_body_list_settings,
       load_translational_propagator_settings,
   )

   body_list_settings = load_body_list_settings("body_list_settings.json")
   bodies = dynamics.environment_setup.create_system_of_bodies(body_list_settings)
   propagator_settings = load_translational_propagator_settings(
       "propagator_settings.json", {"bodies": bodies}
   )
   dynamics_simulator = dynamics.simulator.create_dynamics_simulator(
       bodies, propagator_settings
   )

Running a setup
---------------

A self-contained setup is a JSON document ``{"steps": [...]}``, run by
:func:`~tudatpy.json_interface.run_setup`. Each step is a one-key object naming
one of the step functions below, with its properties as arguments. A step's
``output`` property names its result, which later steps refer to as ``${name}``
(for instance ``"bodies": "${bodies}"``), so that, for instance, separate systems of
bodies can be used to simulate observations and to estimate. A step with several
results names them in a list, in which ``null`` discards a result. Relative file paths
are resolved relative to the setup file.

The contract ``contracts/json_interface/runner.json`` defines each step:
``properties`` and ``optional`` hold its inputs, their types and defaults, ``returns``
its results by name, and ``modifies`` the inputs that the step changes, such as the
bodies, whose ephemerides are replaced by the propagated orbit.

A step can also add variables to the workspace besides its results, but only if the setup asks
for it and gives them a name. ``workspace_variables`` in the contract lists the variables that a
step can add, with their types: inputs of the step, converted to Tudat objects, or other objects
such as the link definitions in a data set. The ``add_to_workspace`` property of the step gives
the names:

.. code-block:: json

   {
     "create_and_run_estimation": {
       "output": "estimation_output",
       "add_to_workspace": {
         "observation_model_settings": "observation_models"
       },
       "bodies": "${bodies}",
       "prefit_filter_settings": {
         "reject_outliers": {
           "observations": "${observations}",
           "bodies": "${bodies}",
           "observation_models": "${observation_models}",
           "sigma_limit": 5.0
         }
       }
     }
   }

From then on, they can be used like any other variable, also by the next inputs of the same step
(in the order of the contract). If the type has a key, such as
``"LinkDefinition[]{ObservableType}"``, a name is given for each key:
``{"link_definitions": {"angular_position_type": "links"}}``.

The contract of a class, such as ``contracts/dynamics/environment_setup/BodySettings.json``,
lists the members of that class that can be given by name, for instance the models of each
body in :func:`~tudatpy.dynamics.environment_setup.body_list_settings_from_defaults`.

Before the first step runs, :func:`~tudatpy.json_interface.validate_setup` checks the
complete setup with all its files, and reports all problems together. If a step fails while
it runs, the exception gives the step and the original (Tudat) exception.

A setup may define ``"variables"``; each ``${name}`` in the setup (and in the
files it includes) is replaced by the variable's value. ``${name}`` may also
refer to the result of an earlier step by its ``output`` name: an object such as the
bodies, or values such as the epochs from :func:`~tudatpy.json_interface.runner.get_tracking_data_interval`;
it is inserted when the step that uses it runs. A name may not be both a
variable and an output.

In place of a list, ``{"$for_each": entries, "settings": ...}`` gives the settings
once for each entry, for instance for each link or each arc. The entries are an object with
a list of values for each ``${name}`` in these settings, such as
``{"link_ends": "${links}"}``, or a list of objects with one value for each name. These names
may not be those of a variable or an output. The values may be the result of an earlier step,
whose contract then gives their names if it is a list of objects
(``"returns": {"arcs": [{"start_time": "float", "end_time": "float"}]}``), so that their
number does not need to be known beforehand. In a list, the repeated settings become separate
items of that list.

If the name of an entry contains one of the repeated names, the settings become separate
entries of the object that contains it:

.. code-block:: json

   {
     "${planet}": {
       "$for_each": {"planet": ["Mars", "Jupiter"]},
       "settings": {
         "gravity_field_settings": {"central_spice": {"body_name_to_use": "${planet} Barycenter"}}
       }
     }
   }

An optional ``"except"`` gives a value, or a list of values, to leave out. With it, each body in
this example is attracted by all others:

.. code-block:: json

   {
     "${body}": {
       "$for_each": {"body": ["Earth", "Moon", "Sun"]},
       "settings": {
         "${other_body}": {
           "$for_each": {"other_body": ["Earth", "Moon", "Sun"]},
           "except": "${body}",
           "settings": "point_mass_gravity"
         }
       }
     }
   }

A value can be inserted in a Python format with ``${name:format}``. For instance, the SPICE ID
of asteroid 704 is ``"2${asteroid:06d}"``, which gives ``"2000704"``.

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
       {
         "create_bodies": {
           "output": "bodies",
           "settings": {"$ref": "body_list_settings.json"}
         }
       },
       {
         "create_and_run_propagation": {
           "output": "propagation",
           "bodies": "${bodies}",
           "propagator_settings": {"$ref": "propagator_settings.json"}
         }
       },
       {
         "save_results": {
           "objects": {
             "propagation": "${propagation}"
           },
           "directory": "output"
         }
       }
     ]
   }

.. autofunction:: tudatpy.json_interface.run_setup

.. autofunction:: tudatpy.json_interface.validate_setup

.. autofunction:: tudatpy.json_interface.runner.load_spice_kernels

.. autofunction:: tudatpy.json_interface.runner.create_bodies

.. autofunction:: tudatpy.json_interface.runner.create_propagator_settings

.. autofunction:: tudatpy.json_interface.runner.propagate

.. autofunction:: tudatpy.json_interface.runner.create_parameters

.. autofunction:: tudatpy.json_interface.runner.perturb_parameters

.. autofunction:: tudatpy.json_interface.runner.create_observation_models

.. autofunction:: tudatpy.json_interface.runner.create_estimator

.. autofunction:: tudatpy.json_interface.runner.simulate_observations

.. autofunction:: tudatpy.json_interface.runner.read_tracking_data

.. autofunction:: tudatpy.json_interface.runner.get_tracking_data_interval

.. autofunction:: tudatpy.json_interface.runner.create_observation_dataset

.. autofunction:: tudatpy.json_interface.runner.set_observation_weights

.. autofunction:: tudatpy.json_interface.runner.reject_outliers

.. autofunction:: tudatpy.json_interface.runner.estimate

.. autofunction:: tudatpy.json_interface.runner.create_and_run_propagation

.. autofunction:: tudatpy.json_interface.runner.create_and_run_observation_simulation

.. autofunction:: tudatpy.json_interface.runner.create_and_run_estimation

.. autofunction:: tudatpy.json_interface.runner.create_and_run_self_consistent_estimation

.. autofunction:: tudatpy.json_interface.runner.save_results

Functions
---------

.. autofunction:: tudatpy.json_interface.load_body_list_settings

.. autofunction:: tudatpy.json_interface.load_acceleration_settings

.. autofunction:: tudatpy.json_interface.load_translational_propagator_settings

.. autofunction:: tudatpy.json_interface.load_settings

.. autofunction:: tudatpy.json_interface.validate_contract_against_module

.. autofunction:: tudatpy.json_interface.validate_all_contracts
