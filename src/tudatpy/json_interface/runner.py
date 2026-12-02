"""Run a self-contained JSON setup as a sequence of steps.

A setup document has the form ``{"steps": [{"step_name": {...}}, ...]}``. Each step
is a one-key object, like a settings factory, whose allowed inputs are defined in
the contract ``contracts/json_interface/runner.json``. A step may store its result
under the name given by ``output``; later steps refer to that result by name.
Several objects of the same kind may therefore coexist, for instance one system of
bodies for simulating observations and another for the estimation. Relative file
paths in the setup are resolved relative to the setup file, as for ``$ref`` objects.
"""

from __future__ import annotations

import os
import pickle
from importlib import import_module
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ._contract import (
    CONTRACT_ROOT,
    DEFAULT_TYPE_MODULE_NAMES,
    OBJECTS_CONTEXT_KEY,
    JSONSettingsValidationError,
    convert_settings,
    create_settings_object,
    load_contract,
    read_json_document,
    read_json_object,
    substitute_variables,
)
from ._environment import body_list_settings_context
from ._propagator import propagator_settings_context

if TYPE_CHECKING:
    from tudatpy.data_input.tracking_data import TrackingData, TrackingSupplementaryData
    from tudatpy.dynamics.environment import SystemOfBodies
    from tudatpy.dynamics.environment_setup.ephemeris import EphemerisSettings
    from tudatpy.dynamics.parameters import EstimatableParameterSet
    from tudatpy.dynamics.simulator import DynamicsSimulator
    from tudatpy.dynamics.propagation_setup.propagator import PropagatorSettings
    from tudatpy.estimation.estimation_analysis import (
        EstimationOutput,
        Estimator,
        OutlierRejectionSettings,
    )
    from tudatpy.estimation.observable_models_setup.links import LinkEndId, LinkEndType
    from tudatpy.estimation.observable_models_setup.model_settings import (
        ObservableType,
        ObservationModelSettings,
    )
    from tudatpy.estimation.observations import ObservationDataset

    ObservationModels = list[ObservationModelSettings | list[ObservationModelSettings]]

RUNNER_CONTRACT_PATH = CONTRACT_ROOT / "json_interface" / "runner.json"

_PROPAGATOR_SETTINGS_TYPE = "|".join(
    f"dynamics.propagation_setup.propagator.{name}"
    for name in (
        "single_arc_propagator_settings",
        "multi_arc_propagator_settings",
        "hybrid_arc_propagator_settings",
    )
)
_PARAMETER_SETTINGS_TYPE = (
    "dynamics.parameters_setup.estimatable_parameter_settings"
    "|dynamics.parameters_setup.estimatable_parameter_settings_list"
)
_MODEL_SETTINGS_TYPE = "estimation.observable_models_setup.model_settings"
_SIMULATION_SETTINGS_TYPE = (
    "estimation.observations_setup.observations_simulation_settings.observation_simulation_settings"
    "|estimation.observations_setup.observations_simulation_settings.observation_simulation_settings_list"
)
# Every contract below data_input/tracking_data defines readers that return
# tracking data, so a reader may be taken from any of them.
_TRACKING_DATA_TYPE = "|".join(
    "data_input.tracking_data." + path.stem
    for path in sorted((CONTRACT_ROOT / "data_input" / "tracking_data").glob("*.json"))
)


def _flatten(items: list[Any]) -> list[Any]:
    """Flatten a list whose entries are objects or lists of objects."""

    return [item for entry in items for item in (entry if isinstance(entry, list) else [entry])]


def _convert_list(
    values: Any,
    type_expression: str,
    path: str,
    factory_context: dict[str, dict[str, Any]] | None = None,
) -> list[Any]:
    """Convert each list item, flattening items whose factory returns a list."""

    converted = []
    for index, value in enumerate(values if isinstance(values, list) else [values]):
        item = convert_settings(value, type_expression, f"{path}[{index}]", factory_context)
        converted.extend(item if isinstance(item, list) else [item])
    return converted


def load_spice_kernels(standard_kernels: bool = True, kernel_files: list[str] = []) -> None:
    """Load the standard SPICE kernels and/or additional kernel files."""

    from tudatpy.data_input.environment_data import spice

    if standard_kernels:
        spice.load_standard_kernels()
    for kernel_file in kernel_files:
        spice.load_kernel(kernel_file)


def create_bodies(settings: Any) -> SystemOfBodies:
    """Create a system of bodies from a ``body_list_settings`` definition."""

    from tudatpy.dynamics import environment_setup

    return environment_setup.create_system_of_bodies(
        convert_settings(
            settings,
            "dynamics.environment_setup.body_list_settings",
            "settings",
            body_list_settings_context(settings),
        )
    )


def create_propagator_settings(bodies: SystemOfBodies, settings: Any) -> PropagatorSettings:
    """Create single-, multi- or hybrid-arc propagator settings, with models created on the given bodies."""

    return convert_settings(
        settings, _PROPAGATOR_SETTINGS_TYPE, "settings", propagator_settings_context(bodies)
    )


def create_multi_arc_propagator_settings(
    bodies: SystemOfBodies, arc_settings: str, arc_variables: dict[str, list[Any]]
) -> PropagatorSettings:
    """Create multi-arc propagator settings with one arc per entry of the lists in ``arc_variables``, from the
    single-arc settings in the JSON file ``arc_settings``, in which ``${name}`` is replaced by entry i of
    ``arc_variables[name]`` for arc i (for instance the initial time and state of each arc)."""

    from tudatpy.dynamics.propagation_setup import propagator

    numbers_of_arcs = {len(values) for values in arc_variables.values()}
    if len(numbers_of_arcs) != 1:
        raise JSONSettingsValidationError("The lists in 'arc_variables' must have the same length")
    template = read_json_document(arc_settings)
    return propagator.multi_arc(
        [
            create_propagator_settings(
                bodies,
                substitute_variables(
                    template,
                    {name: values[index] for name, values in arc_variables.items()},
                    f"{arc_settings} (arc {index})",
                    strict=True,
                ),
            )
            for index in range(numbers_of_arcs.pop())
        ]
    )


def get_initial_states(
    bodies: SystemOfBodies, bodies_to_propagate: list[str], central_bodies: list[str], epoch: float
) -> list[float]:
    """Return the Cartesian states of the bodies to propagate with respect to their central bodies at an epoch,
    from the ephemerides of the bodies, in the order of a translational propagation's initial states (see
    :func:`~tudatpy.dynamics.propagation.get_initial_state_of_bodies`)."""

    from tudatpy.dynamics import propagation

    return propagation.get_initial_state_of_bodies(
        bodies_to_propagate, central_bodies, bodies, epoch
    ).tolist()


def propagate(bodies: SystemOfBodies, propagator_settings: PropagatorSettings) -> DynamicsSimulator:
    """Propagate the dynamics and return the dynamics simulator, which holds the propagation results."""

    from tudatpy.dynamics import simulator

    return simulator.create_dynamics_simulator(bodies, propagator_settings)


def create_parameters(
    bodies: SystemOfBodies, propagator_settings: PropagatorSettings, settings: Any
) -> EstimatableParameterSet:
    """Create the set of parameters to estimate."""

    from tudatpy.dynamics import parameters_setup

    parameter_settings = _convert_list(
        settings,
        _PARAMETER_SETTINGS_TYPE,
        "settings",
        {"initial_states": {"bodies": bodies, "propagator_settings": propagator_settings}},
    )
    return parameters_setup.create_parameter_set(parameter_settings, bodies, propagator_settings)


def perturb_parameters(parameters: EstimatableParameterSet, offsets: list[float]) -> None:
    """Add offsets to the current values of a parameter set, for instance to start an estimation away from the truth."""

    if len(offsets) != parameters.parameter_set_size:
        raise JSONSettingsValidationError(
            f"The parameter set has {parameters.parameter_set_size} entries, but {len(offsets)} offsets are given"
        )
    parameters.parameter_vector = parameters.parameter_vector + offsets


def create_observation_models(
    settings: Any,
    observations: ObservationDataset | None = None,
    observable_type: ObservableType | None = None,
) -> list[ObservationModelSettings]:
    """Create a list of observation model settings. If ``observations`` and ``observable_type`` are given, each
    entry of ``settings`` is created for every link of that observable type in the observation dataset, with the
    factory's ``link_ends`` taken from the data, so that the links are not written in the setup."""

    if (observations is None) != (observable_type is None):
        raise JSONSettingsValidationError(
            "Give both or neither of 'observations' and 'observable_type'"
        )
    if observations is None:
        return _convert_list(settings, _MODEL_SETTINGS_TYPE, "settings")
    models = []
    for link_definition in observations.link_definitions_for_observable(observable_type):
        for index, model in enumerate(settings if isinstance(settings, list) else [settings]):
            factory_name = next(iter(model)) if isinstance(model, dict) else model
            models.append(
                convert_settings(
                    model,
                    _MODEL_SETTINGS_TYPE,
                    f"settings[{index}]",
                    {factory_name: {"link_ends": link_definition}},
                )
            )
    return models


def create_estimator(
    bodies: SystemOfBodies,
    parameters: EstimatableParameterSet,
    propagator_settings: PropagatorSettings,
    observation_models: ObservationModels,
) -> Estimator:
    """Create an estimator, which also creates the observation simulators."""

    from tudatpy.estimation import estimation_analysis

    return estimation_analysis.Estimator(
        bodies, parameters, _flatten(observation_models), propagator_settings
    )


def simulate_observations(
    bodies: SystemOfBodies,
    settings: Any,
    estimator: Estimator | None = None,
    observation_models: ObservationModels | None = None,
    gaussian_noise: dict[ObservableType, float] = {},
) -> ObservationDataset:
    """Simulate an observation dataset with the observation simulators of an estimator or, if
    ``observation_models`` are given instead, with simulators created on the bodies."""

    from tudatpy.estimation import observations
    from tudatpy.estimation.observations_setup import observations_simulation_settings, random_noise

    if (estimator is None) == (observation_models is None):
        raise JSONSettingsValidationError(
            "Give exactly one of 'estimator' and 'observation_models'"
        )
    if estimator is None:
        observation_simulators = observations_simulation_settings.create_observation_simulators(
            _flatten(observation_models), bodies
        )
    else:
        observation_simulators = estimator.observation_simulators
    simulation_settings = _convert_list(settings, _SIMULATION_SETTINGS_TYPE, "settings")
    for observable_type, noise_amplitude in gaussian_noise.items():
        random_noise.add_gaussian_noise_to_observable(
            simulation_settings, noise_amplitude, observable_type
        )
    return observations.simulate_observation_dataset(
        simulation_settings, observation_simulators, bodies
    )


def read_tracking_data(
    tracking_data: Any,
) -> tuple[list[TrackingData], list[TrackingSupplementaryData]]:
    """Read tracking data with one or more tracking-data readers, without a system of bodies. Returns the tracking
    data and the supplementary data that the readers provide (for
    :func:`~tudatpy.json_interface.runner.create_observation_dataset`)."""

    data = []
    supplementary_data = []
    for reader_output in _convert_list(tracking_data, _TRACKING_DATA_TYPE, "tracking_data"):
        # Readers return tracking data, or a tuple of tracking data and supplementary data
        if isinstance(reader_output, tuple):
            reader_output, supplementary = reader_output
            supplementary_data.extend(supplementary)
        data.extend(reader_output if isinstance(reader_output, list) else [reader_output])
    return data, supplementary_data


def get_tracking_data_interval(
    tracking_data: list[TrackingData | list[TrackingData]], buffer: float = 0.0
) -> tuple[float, float, float]:
    """Return the first observation epoch of the tracking data minus ``buffer``, the middle of the observation
    interval, and the last observation epoch plus ``buffer``, in TDB seconds since J2000 (see
    :func:`~tudatpy.data_input.tracking_data.get_tracking_data_epoch_bounds`), for instance as the epochs of
    a propagation."""

    from tudatpy.data_input.tracking_data import get_tracking_data_epoch_bounds

    first_epoch, last_epoch = (
        float(epoch) for epoch in get_tracking_data_epoch_bounds(_flatten(tracking_data))
    )
    return first_epoch - buffer, 0.5 * (first_epoch + last_epoch), last_epoch + buffer


def create_observation_dataset(
    bodies: SystemOfBodies,
    tracking_data: list[TrackingData | list[TrackingData]],
    supplementary_data: list[TrackingSupplementaryData | list[TrackingSupplementaryData]] = [],
    apply_corrections: bool = False,
) -> ObservationDataset:
    """Store the supplementary data in the bodies and create an observation dataset from the tracking data (see
    :func:`~tudatpy.estimation.observations.create_observation_dataset_from_tracking_data`)."""

    from tudatpy.estimation import observations

    if supplementary_data:
        observations.set_tracking_supplementary_data_in_bodies(bodies, _flatten(supplementary_data))
    return observations.create_observation_dataset_from_tracking_data(
        _flatten(tracking_data), bodies, apply_corrections
    )


def compress_doppler_data(
    observations: ObservationDataset,
    bodies: SystemOfBodies,
    count_time: float,
    minimum_number_of_observations: int = 10,
    max_arc_gap: float = 300.0,
) -> ObservationDataset:
    """Return an observation dataset with the DSN averaged Doppler observations compressed to the given count time
    (see :func:`~tudatpy.estimation.observations.create_count_time_compressed_doppler_dataset`); the other
    observations are copied."""

    from tudatpy.estimation.observations import create_count_time_compressed_doppler_dataset

    return create_count_time_compressed_doppler_dataset(
        observations, bodies, count_time, minimum_number_of_observations, max_arc_gap
    )


def read_dsn_amc_zenith_delays(
    file_names: dict[str, list[str]],
) -> dict[str, dict[float, list[float]]]:
    """Read the valid zenith [dry, wet] path delays [m] of DSN Advanced Media Calibration (AMC) files, given per
    station (see :func:`~tudatpy.data_input.environment_data.get_valid_dsn_amc_zenith_delays`), for instance for
    :func:`~tudatpy.estimation.observable_models_setup.light_time_corrections.measured_tropospheric_light_time_correction`.
    """

    from tudatpy.data_input.environment_data import (
        get_valid_dsn_amc_zenith_delays,
        read_dsn_amc_file,
    )

    return {
        station: {
            time: delays.flatten().tolist()
            for file_name in station_file_names
            for time, delays in get_valid_dsn_amc_zenith_delays(
                read_dsn_amc_file(file_name)
            ).items()
        }
        for station, station_file_names in file_names.items()
    }


def get_ephemeris_state(
    ephemeris_settings: EphemerisSettings, body: str, epoch: float
) -> list[float]:
    """Return the Cartesian state of a body at an epoch from an ephemeris created from the given ephemeris settings
    (see :func:`~tudatpy.dynamics.environment_setup.create_body_ephemeris`), for instance from a TLE (``sgp4``) or
    from SPICE (``direct_spice``)."""

    from tudatpy.dynamics import environment_setup

    return (
        environment_setup.create_body_ephemeris(ephemeris_settings, body)
        .cartesian_state(epoch)
        .tolist()
    )


def get_regular_epochs(start_epoch: float, end_epoch: float, step: float) -> list[float]:
    """Return the epochs from ``start_epoch`` up to, but not including, ``end_epoch`` with a constant step, for
    instance as the times of simulated observations."""

    import numpy as np

    return np.arange(start_epoch, end_epoch, step).tolist()


def set_observation_weights(
    observations: ObservationDataset, weights: dict[ObservableType, float]
) -> None:
    """Set a constant weight for all observations of each given observable type."""

    from tudatpy.estimation.observations import ObservationSelectionCondition

    for observable_type, weight in weights.items():
        observations.set_constant_single_observation_scalar_weight(
            ObservationSelectionCondition.observable_type(observable_type), weight
        )


def reject_outliers(
    observations: ObservationDataset,
    bodies: SystemOfBodies,
    observation_models: ObservationModels,
    sigma_limit: float,
    excluded_link_ends: dict[LinkEndType, list[LinkEndId]] = {},
) -> None:
    """Compute the residuals of an observation dataset with the given observation models and bodies, and remove
    the observations with a residual component larger than ``sigma_limit`` times its standard deviation (see
    :meth:`~tudatpy.estimation.observations.ObservationDataset.reject_observations`). Observations with one of
    the ``excluded_link_ends`` (given per link end type) are not checked."""

    from tudatpy.estimation.observations import (
        ObservationSelectionCondition,
        compute_residuals_and_dependent_variables,
    )
    from tudatpy.estimation.observations_setup import observations_simulation_settings

    compute_residuals_and_dependent_variables(
        observations,
        observations_simulation_settings.create_observation_simulators(
            _flatten(observation_models), bodies
        ),
        bodies,
    )
    condition = ObservationSelectionCondition.all()
    for link_end_type, link_end_ids in excluded_link_ends.items():
        for link_end_id in link_end_ids:
            condition = condition & ~ObservationSelectionCondition.link_end(
                link_end_type, link_end_id
            )
    observations.reject_observations(condition, sigma_limit)
    observations.delete_rejected_observations()


def estimate(
    estimator: Estimator,
    observations: ObservationDataset,
    maximum_iterations: int = 5,
    apriori_sigmas: list[float] = [],
    outlier_rejection_settings: OutlierRejectionSettings | None = None,
    reintegrate_variational_equations: bool = True,
) -> EstimationOutput:
    """Perform the estimation and return the estimation output (see
    :func:`~tudatpy.estimation.estimation_analysis.estimate`)."""

    from tudatpy.estimation import estimation_analysis

    return estimation_analysis.estimate(
        estimator,
        observations,
        maximum_iterations,
        apriori_sigmas,
        outlier_rejection_settings,
        reintegrate_variational_equations,
    )


def save_results(workspace: dict[str, Any], objects: list[str], directory: str = ".") -> None:
    """Write the named results of earlier steps to files: ``<name>.tudat`` in Tudat's binary format where
    available, ``<name>.pkl`` otherwise; for a dynamics simulator, its propagation results are written.
    ``workspace`` holds the results of all earlier steps and is supplied by the runner."""

    Path(directory).mkdir(parents=True, exist_ok=True)
    for name in objects:
        if name not in workspace:
            raise JSONSettingsValidationError(f"No earlier step has the output {name!r}")
        value = getattr(workspace[name], "propagation_results", workspace[name])
        if hasattr(value, "save_to_binary"):
            value.save_to_binary(str(Path(directory) / name))
        else:
            with open(Path(directory) / f"{name}.pkl", "wb") as file:
                pickle.dump(value, file)


def run_setup(setup_path: str | Path) -> dict[str, Any]:
    """Run all steps of a JSON setup.

    Parameters
    ----------
    setup_path : str or pathlib.Path
        JSON document of the form ``{"variables": {...}, "steps": [...]}``.
        Each ``${name}`` in a string of the steps, object keys included, is
        replaced by the variable ``name``, or, if ``name`` is the ``output`` of
        a step, by that step's result when the step using it runs; a name may
        not be both. ``variables`` is optional. ``$ref``
        objects are resolved relative to the file containing them, and relative
        file paths used by the steps relative to the setup file. The optional
        ``"custom_steps": {"module": "steps.py", "contract": "steps.json"}``
        adds the step functions of a Python file, with their contract in the
        format of the runner contract; their names may not be those of
        built-in steps.

    Returns
    -------
    dict[str, Any]
        Workspace: the results of the steps that have an ``output`` name, by that name.

    Raises
    ------
    JSONSettingsValidationError
        If the setup or a step definition is invalid, or a step refers to a
        result that no earlier step created.
    """

    setup_path = Path(setup_path).resolve()
    document = read_json_object(setup_path, "setup")
    custom_steps = document.get("custom_steps")
    if (
        not document.keys() <= {"variables", "custom_steps", "steps"}
        or not isinstance(document.get("steps"), list)
        or not isinstance(document.get("variables", {}), dict)
        or custom_steps is not None
        and (
            not isinstance(custom_steps, dict)
            or custom_steps.keys() != {"module", "contract"}
            or not all(isinstance(value, str) for value in custom_steps.values())
        )
    ):
        raise JSONSettingsValidationError(
            "setup must contain a 'steps' array and optionally a 'variables' object and a "
            "'custom_steps' object with the file names 'module' and 'contract'"
        )
    variables = document.get("variables", {})
    steps = substitute_variables(document["steps"], variables, "setup.steps")
    # Names of step results, which ${name} may also refer to: they are inserted when the step using them runs.
    outputs = {
        name
        for step in steps
        if isinstance(step, dict)
        for arguments in step.values()
        if isinstance(arguments, dict)
        for name in (
            arguments.get("output")
            if isinstance(arguments.get("output"), list)
            else [arguments.get("output")]
        )
        if isinstance(name, str)
    }
    clashes = outputs & variables.keys()
    if clashes:
        raise JSONSettingsValidationError(
            f"setup uses {sorted(clashes)} both as variables and as step outputs"
        )
    # Any other ${name} is undefined
    substitute_variables(
        steps, {name: f"${{{name}}}" for name in outputs}, "setup.steps", strict=True
    )

    runner_module = import_module(__name__)
    type_modules = tuple(import_module(name) for name in DEFAULT_TYPE_MODULE_NAMES)
    contract = load_contract(RUNNER_CONTRACT_PATH, runner_module, type_modules)
    # Module and contract of each step
    step_sources = dict.fromkeys(contract, (runner_module, contract))
    if custom_steps is not None:
        spec = spec_from_file_location("custom_steps", setup_path.parent / custom_steps["module"])
        custom_module = module_from_spec(spec)
        spec.loader.exec_module(custom_module)
        custom_contract = load_contract(
            setup_path.parent / custom_steps["contract"], custom_module, type_modules
        )
        clashes = custom_contract.keys() & contract.keys()
        if clashes:
            raise JSONSettingsValidationError(
                f"custom steps {sorted(clashes)} have the names of built-in steps"
            )
        step_sources.update(dict.fromkeys(custom_contract, (custom_module, custom_contract)))
    workspace: dict[str, Any] = {}
    context = {OBJECTS_CONTEXT_KEY: workspace, "save_results": {"workspace": workspace}}

    current_directory = os.getcwd()
    os.chdir(setup_path.parent)
    try:
        for index, step in enumerate(steps):
            path = f"setup.steps[{index}]"
            if isinstance(step, str):
                step = {step: {}}
            if (
                not isinstance(step, dict)
                or len(step) != 1
                or not isinstance(next(iter(step.values())) or {}, dict)
            ):
                raise JSONSettingsValidationError(f"{path} must contain exactly one step")
            ((step_name, arguments),) = step.items()
            # The output name belongs to the runner, not to the step function.
            arguments = substitute_variables(
                dict(arguments or {}),
                {
                    name: value.tolist() if hasattr(value, "tolist") else value
                    for name, value in workspace.items()
                },
                f"{path}.{step_name}",
                strict=True,
            )
            # A step returning several results may name them in a list (null discards a result)
            output = arguments.pop("output", None)
            names = output if isinstance(output, list) else [output]
            if any(
                name is not None and (not isinstance(name, str) or name in workspace)
                for name in names
            ):
                raise JSONSettingsValidationError(
                    f"{path}.{step_name}.output must contain new names, got {output!r}"
                )
            step_module, step_contract = step_sources.get(step_name, (runner_module, contract))
            try:
                result = create_settings_object(
                    {step_name: arguments},
                    step_contract,
                    step_module,
                    type_modules,
                    path,
                    factory_context=context,
                )
            except JSONSettingsValidationError as error:
                if str(error).startswith(path):
                    raise
                raise JSONSettingsValidationError(f"{path}.{step_name}: {error}") from error
            if isinstance(output, list):
                if not isinstance(result, (tuple, list)) or len(result) != len(output):
                    raise JSONSettingsValidationError(
                        f"{path}.{step_name} does not return the {len(output)} results named in its output"
                    )
                workspace.update(
                    {name: value for name, value in zip(output, result) if name is not None}
                )
            elif output is not None:
                if result is None:
                    raise JSONSettingsValidationError(
                        f"{path}.{step_name} has no result to store as {output!r}"
                    )
                workspace[output] = result
    finally:
        os.chdir(current_directory)
    return workspace
