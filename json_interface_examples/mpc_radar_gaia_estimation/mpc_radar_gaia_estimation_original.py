import datetime
import json
import os
from dataclasses import dataclass
from functools import lru_cache
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from tudatpy import constants
from tudatpy.astro.frame_conversion import inertial_to_rsw_rotation_matrix
from tudatpy.astro import time_representation
from tudatpy.data_input.environment_data import spice
from tudatpy.data_input.environment_data.horizons import HorizonsQuery
from tudatpy.data_input.environment_data.sbdb import SBDBquery
from tudatpy.data_input.tracking_data import get_tracking_data_epoch_bounds
from tudatpy.data_input.tracking_data.gaia import GaiaAstrometry
from tudatpy.data_input.tracking_data.jpl_radar import JPLRadarQuery
from tudatpy.data_input.tracking_data.mpc import BatchMPC
from tudatpy.data_input.tracking_data.optical_utilities import optical_table_to_tracking_data
from tudatpy.data_input.tracking_data.radar_utilities import (
    radar_data_to_tracking_data,
)
from tudatpy.dynamics import (
    environment_setup,
    parameters_setup,
    propagation_setup,
)
from tudatpy.estimation import estimation_analysis, observable_models_setup, observations
from tudatpy.estimation.observations_setup import observations_simulation_settings
from tudatpy.math import interpolators

TARGET = "16"
HORIZONS_TARGET = f"{TARGET};"
# Light-time geometry uses barycentric positions at emission and reception.
GLOBAL_FRAME_ORIGIN = "SSB"
PROPAGATION_CENTRAL_BODY = "Sun"
HORIZONS_ORIGIN = "500@10"
FRAME_ORIENTATION = "J2000"

OBSERVATION_START = datetime.datetime(2000, 1, 1)
OBSERVATION_END = datetime.datetime(2026, 7, 1)
PROPAGATION_BUFFER = 2.0 * 31.0 * constants.JULIAN_DAY
ASTEROID_EPHEMERIS_STEP = 14.0 * constants.JULIAN_DAY
ASTEROID_EPHEMERIS_BUFFER = constants.JULIAN_YEAR
ASTEROID_EPHEMERIS_INTERPOLATION_POINTS = 10
INTEGRATOR_MAXIMUM_STEP = 12.0 * 3600.0
INTEGRATOR_TOLERANCE = 1.0e-14
NUMBER_OF_ESTIMATION_ITERATIONS = 10
ESTIMATE_YARKOVSKY = True
ESTIMATE_BETA = False
RUN_ONLY_LAST_SETUP = True
USE_GAIA = True

# Read the target's FPR archive, or query AIP and save it for subsequent runs.
GAIA_ARCHIVE_PATH = Path(__file__).with_name(f"gaia_{TARGET}_fpr.parquet")
# Fallback radius [m], used only when the JPL SBDB diameter is unavailable.
PHOTOCENTER_RADIUS = 100
MPC_275_UNCERTAINTY_MAS = 5.0

OUTPUT_STEM = Path(__file__).stem
PLOT_PATH = Path(__file__).with_name(f"{OUTPUT_STEM}_4.pdf")
# Verification copy: outputs in output/; with JSON_GAIA_CORRECTIONS=1, only the Gaia corrections that
# read_gaia_astrometry_data applies (solar light deflection, no photocenter correction).
OUTPUT_DIRECTORY = Path(__file__).with_name("output")
JSON_GAIA_CORRECTIONS = os.environ.get("JSON_GAIA_CORRECTIONS") == "1"
RESULT_NAME = "original_json_gaia_corrections" if JSON_GAIA_CORRECTIONS else "original"
GAIA_CSV_PATH = OUTPUT_DIRECTORY / f"{RESULT_NAME}_gaia_residuals.csv"
KEY_NUMBERS = {}
ARCSEC_PER_RADIAN = 180.0 / np.pi * 3600.0
MAS_PER_RADIAN = ARCSEC_PER_RADIAN * 1000.0
DISPLAY_UNITS = {
    "angular": (ARCSEC_PER_RADIAN, "arcsec"),
    "range": (1.0, "m"),
    "doppler": (1.0, "Hz"),
}
OBSERVABLE_KINDS = {
    observable_models_setup.model_settings.angular_position_type: "angular",
    observable_models_setup.model_settings.n_way_range_type: "range",
    observable_models_setup.model_settings.doppler_measured_frequency_type: "doppler",
}
RESIDUAL_PANELS = {
    "MPC ground astrometry": (("angular", 0, "Right ascension"), ("angular", 1, "Declination")),
    "MPC space astrometry": (("angular", 0, "Right ascension"), ("angular", 1, "Declination")),
    "Radar": (("range", 0, "Range"), ("doppler", 0, "Doppler")),
}
ORBIT_COMPARISON_EPOCHS = 300
ORBIT_COMPARISON_MARGIN = 10.0 * INTEGRATOR_MAXIMUM_STEP


@dataclass
class EstimationResult:
    output: object
    estimator: object
    residuals: pd.DataFrame
    gaia_residuals: pd.DataFrame | None


ASTEROID_PERTURBERS = [
    (1, "Ceres"),
    (4, "Vesta"),
    (2, "Pallas"),
    (10, "Hygiea"),
    (704, "Interamnia"),
    (15, "Eunomia"),
    (511, "Davida"),
    (3, "Juno"),
    (52, "Europa"),
    (16, "Psyche"),
    (65, "Cybele"),
    (87, "Sylvia"),
    (31, "Euphrosyne"),
    (7, "Iris"),
    (29, "Amphitrite"),
    (6, "Hebe"),
]

#####################################################################
#################   RETRIEVE/PROCESS DATA    ########################
#####################################################################


def load_tracking_data():
    """Load observations and assemble comparison fits with a common TDB interval."""

    # Load MPC data
    batch = BatchMPC()
    batch.get_observations([TARGET], use_mpc80_format=True)
    batch.filter(
        epoch_start=OBSERVATION_START,
        epoch_end=OBSERVATION_END,
        observatories_exclude=[
            "C57",
            "C51",
            "786",
            "258",
            "704",
            "S04",
            "C53",
            "E54",
            "R39",
            "V55",
            "X26",
        ],
    )
    if batch.table.empty:
        raise RuntimeError("The selected interval contains no MPC astrometry.")

    print(f"Loaded {len(batch.table)} MPC optical observations.", flush=True)
    tracking_data, supplementary_data = optical_table_to_tracking_data(
        batch.table,
        vfcc17_weights=True,
        add_star_catalog_corrections=True,
        add_ancillary_data=True,
    )
    setups = {"MPC astrometry": (tracking_data, supplementary_data)}

    # Load JPL radar data
    radar_query = JPLRadarQuery(TARGET, timeout=60.0)
    radar_table = radar_query.to_radar_data(
        target_body=TARGET,
        epoch_start=OBSERVATION_START,
        epoch_end=OBSERVATION_END,
        target_point="C",
    )
    if radar_table.empty:
        print("No JPL radar observations found.")
    else:
        radar_tracking_data, radar_supplementary_data = radar_data_to_tracking_data(radar_table)
        print(f"Loaded {len(radar_table)} JPL center-of-mass radar observations.")
        tracking_data = tracking_data + radar_tracking_data
        supplementary_data = supplementary_data + radar_supplementary_data
        setups["MPC astrometry and JPL radar"] = (tracking_data, supplementary_data)

    # Load Gaia data
    gaia_astrometry = load_gaia_astrometry() if USE_GAIA else None
    if gaia_astrometry is not None:
        # Transit IDs need not follow epoch order; group them for covariance assembly.
        gaia_astrometry = GaiaAstrometry(
            gaia_astrometry.table.sort_values(["number_mp", "transit_id", "epoch"], kind="stable")
        )
        # The photocenter correction uses the shape model of the target (see create_bodies).
        gaia_tracking_data, gaia_supplementary_data = gaia_astrometry.to_tracking_data(
            light_deflection_bodies=("Sun",) if JSON_GAIA_CORRECTIONS else ("Sun", "Jupiter"),
            photocenter_correction=not JSON_GAIA_CORRECTIONS,
        )
        tracking_data = tracking_data + gaia_tracking_data
        supplementary_data = supplementary_data + gaia_supplementary_data
        label = (
            "MPC astrometry and Gaia" if radar_table.empty else "MPC astrometry, JPL radar and Gaia"
        )
        setups[label] = (tracking_data, supplementary_data)
    else:
        print("No Gaia data available; skipping the Gaia-inclusive run.", flush=True)

    # Get data bounds and return full tracking data and supplementary data
    first_epoch, last_epoch = get_tracking_data_epoch_bounds(tracking_data)
    return setups, float(first_epoch), float(last_epoch)


def load_gaia_astrometry():
    """Read the target's FPR archive (or query AIP and save it), and keep the good observations in the interval."""
    try:
        if GAIA_ARCHIVE_PATH.is_file():
            gaia_astrometry = GaiaAstrometry.from_parquet(int(TARGET), GAIA_ARCHIVE_PATH)
        else:
            gaia_astrometry = GaiaAstrometry.from_aip(
                int(TARGET), save_to_parquet=GAIA_ARCHIVE_PATH
            )
        gaia_astrometry.apply_filters(
            exclude_poor_observations=True,
            epoch_start=time_representation.DateTime.from_python_datetime(
                OBSERVATION_START
            ).to_epoch(),
            epoch_end=time_representation.DateTime.from_python_datetime(OBSERVATION_END).to_epoch(),
        )
    except RuntimeError as error:
        if str(error).startswith(("No observations found", "No observations left")):
            return None
        raise
    return gaia_astrometry


@lru_cache(maxsize=1)
def target_radius():
    """Radius [m] of the target's spherical shape model, from the SBDB diameter if available."""
    try:
        return sbdb_photocenter_radius(TARGET)
    except ValueError:
        if PHOTOCENTER_RADIUS is None:
            raise
        return PHOTOCENTER_RADIUS


def sbdb_photocenter_radius(target):
    """Read the same SBDB diameter even when Astroquery drops its unit on asymmetric errors."""
    query = SBDBquery(str(target))
    try:
        return 0.5 * query.diameter
    except ValueError:
        from astroquery.jplsbdb import SBDB
        from astropy import units as u

        parameters = SBDB.query_async(str(target), phys=True).json().get("phys_par", [])
        diameter = next((p for p in parameters if p["name"] == "diameter"), None)
        if diameter is None or diameter["value"] is None or not diameter["units"]:
            raise ValueError(
                f"SBDB has no diameter for {target}; supply its photocenter radius [m]."
            ) from None
        return 0.5 * (float(diameter["value"]) * u.Unit(diameter["units"])).to_value(u.m)


#####################################################################
#################   CREATE ENVIRONMENT   ############################
#####################################################################


def asteroid_ephemeris_settings(number, first_epoch, final_epoch):
    """Tabulate a perturber from SPICE or a cached Horizons reference."""

    start = float(first_epoch) - ASTEROID_EPHEMERIS_BUFFER
    end = float(final_epoch) + ASTEROID_EPHEMERIS_BUFFER
    interpolation = interpolators.lagrange_interpolation(ASTEROID_EPHEMERIS_INTERPOLATION_POINTS)
    return environment_setup.ephemeris.interpolated_spice(
        start,
        end,
        ASTEROID_EPHEMERIS_STEP,
        GLOBAL_FRAME_ORIGIN,
        FRAME_ORIENTATION,
        interpolation,
        spice.asteroid_spice_id(number),
    )


@lru_cache(maxsize=10)
def load_reference_state_history(target, first_epoch, final_epoch, epoch_step="24h"):
    """Reuse each target's Horizons reference across the comparison fits."""
    states = HorizonsQuery(
        query_id=f"{target};",
        location=HORIZONS_ORIGIN,
        epoch_start=float(first_epoch),
        epoch_end=float(final_epoch),
        epoch_step=epoch_step,
        extended_query=True,
    ).cartesian(frame_orientation=FRAME_ORIENTATION)
    return dict(zip(states[:, 0], states[:, 1:]))


def create_bodies(first_epoch, final_epoch):
    """Create the estimation environment and Earth observing stations."""
    estimated_bodies = [TARGET]

    body_names = [
        "Sun",
        "Mercury",
        "Venus",
        "Earth",
        "Moon",
        "Mars",
        "Jupiter",
        "Saturn",
        "Uranus",
        "Neptune",
    ]
    body_settings = environment_setup.get_default_body_settings(
        body_names,
        GLOBAL_FRAME_ORIGIN,
        FRAME_ORIENTATION,
    )

    for body_name in ["Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]:
        barycenter_name = f"{body_name} Barycenter"
        settings = body_settings.get(body_name)
        settings.ephemeris_settings = environment_setup.ephemeris.direct_spice(
            GLOBAL_FRAME_ORIGIN,
            FRAME_ORIENTATION,
            barycenter_name,
        )
        settings.gravity_field_settings = environment_setup.gravity_field.central_spice(
            barycenter_name
        )

    # Radar residuals are sensitive to station positions and Earth rotation.
    earth_settings = body_settings.get("Earth")
    # Convert the Earth gravity model's TT-compatible GM to TDB (IERS §1.2).
    l_b, l_g = 1.550519768e-8, 6.969290134e-10
    earth_settings.gravity_field_settings.gravitational_parameter *= (1.0 - l_b) / (1.0 - l_g)
    earth_settings.shape_settings = environment_setup.shape.oblate_spherical(
        6378137.0,
        1.0 / 298.257223563,
    )
    earth_settings.rotation_model_settings = environment_setup.rotation_model.gcrs_to_itrs(
        environment_setup.rotation_model.iau_2006,
        FRAME_ORIENTATION,
    )
    earth_settings.gravity_field_settings.associated_reference_frame = "ITRS"
    earth_settings.ground_station_settings = (
        environment_setup.ground_station.optical_telescope_stations()
    )

    for body in estimated_bodies:
        body_settings.add_empty_settings(body)
        body_settings.get(body).ephemeris_settings = environment_setup.ephemeris.tabulated(
            load_reference_state_history(body, first_epoch, final_epoch),
            PROPAGATION_CENTRAL_BODY,
            FRAME_ORIENTATION,
        )
        # Shape model used by the Gaia photocenter correction
        body_settings.get(body).shape_settings = environment_setup.shape.spherical(target_radius())
    for number, _ in ASTEROID_PERTURBERS:
        body_name = str(number)
        selected = body_name in estimated_bodies
        spice_id = spice.asteroid_spice_id(number)
        if not selected:
            body_settings.add_empty_settings(body_name)
        settings = body_settings.get(body_name)
        if not selected:
            settings.ephemeris_settings = asteroid_ephemeris_settings(
                number,
                first_epoch,
                final_epoch,
            )
        if spice.check_body_property_in_kernel_pool(spice_id, "GM"):
            settings.gravity_field_settings = environment_setup.gravity_field.central_spice(
                spice_id
            )
        else:
            raise RuntimeError("Mass not known from spice for body ." + number)

    return environment_setup.create_system_of_bodies(body_settings)


#####################################################################
#################   ESTIMATION MODEL SETTINGS  ######################
#####################################################################


def acceleration_settings(estimate_yarkovsky, estimated_bodies=None):
    """Return the force model used for the configured target."""
    estimated_bodies = [TARGET] if estimated_bodies is None else list(estimated_bodies)
    sun_accelerations = [
        propagation_setup.acceleration.point_mass_gravity(),
        propagation_setup.acceleration.relativistic_correction(use_schwarzschild=True),
    ]
    if estimate_yarkovsky:
        sun_accelerations.append(propagation_setup.acceleration.yarkovsky(0.0))

    target_accelerations = {
        "Sun": sun_accelerations,
        "Mercury": [propagation_setup.acceleration.point_mass_gravity()],
        "Venus": [propagation_setup.acceleration.point_mass_gravity()],
        "Earth": [propagation_setup.acceleration.point_mass_gravity()],
        "Moon": [propagation_setup.acceleration.point_mass_gravity()],
        "Mars": [propagation_setup.acceleration.point_mass_gravity()],
        "Jupiter": [propagation_setup.acceleration.point_mass_gravity()],
        "Saturn": [propagation_setup.acceleration.point_mass_gravity()],
        "Uranus": [propagation_setup.acceleration.point_mass_gravity()],
        "Neptune": [propagation_setup.acceleration.point_mass_gravity()],
    }
    models = {}
    for target in estimated_bodies:
        models[target] = dict(target_accelerations)
        models[target].update(
            {
                str(number): [propagation_setup.acceleration.point_mass_gravity()]
                for number, _ in ASTEROID_PERTURBERS
                if str(number) != target
            }
        )
    return models


def observation_model_settings(observation_dataset):
    """Create observation models for every link present in the dataset."""
    settings = []
    corrections = [
        observable_models_setup.light_time_corrections.first_order_relativistic_light_time_correction(
            ["Sun"]
        )
    ]

    added_links = set()
    for metadata in observation_dataset.observation_set_metadata:
        observable_type = metadata.observable_type
        link_id = metadata.link_definition_id
        if (observable_type, link_id) in added_links:
            continue
        link = observation_dataset.link_definition(link_id)

        if observable_type == observable_models_setup.model_settings.angular_position_type:
            settings.append(
                observable_models_setup.model_settings.angular_position(
                    link,
                    corrections,
                )
            )
        elif observable_type == observable_models_setup.model_settings.n_way_range_type:
            settings.append(
                observable_models_setup.model_settings.n_way_range(
                    link,
                    corrections,
                    time_scale_for_observable=time_representation.utc_scale,
                )
            )
        elif (
            observable_type
            == observable_models_setup.model_settings.doppler_measured_frequency_type
        ):
            settings.append(
                observable_models_setup.model_settings.doppler_measured_frequency(
                    link,
                    corrections,
                )
            )
        else:
            continue
        added_links.add((observable_type, link_id))
    return settings


#####################################################################
#################   CORE ESTIMATION FUNCTION   ######################
#####################################################################


def perform_estimation(
    tracking_data,
    supplementary_data,
    observation_start_epoch,
    observation_end_epoch,
):
    """Estimate state of target asteroid."""

    # Use the observation-interval midpoint or J2000, whichever is later.
    estimation_epoch = max(0.0, 0.5 * (observation_start_epoch + observation_end_epoch))

    # Extend both ends by the configured propagation buffer.
    first_epoch = observation_start_epoch - PROPAGATION_BUFFER
    final_epoch = observation_end_epoch + PROPAGATION_BUFFER
    KEY_NUMBERS.update(
        estimation_epoch=estimation_epoch, first_epoch=first_epoch, final_epoch=final_epoch
    )

    # Create bodies
    bodies = create_bodies(first_epoch, final_epoch)
    initial_state = bodies.get(TARGET).ephemeris.cartesian_state(float(estimation_epoch))

    # This installs transmitter-frequency histories, identifies the passive
    # radar reflector, and creates the space-telescope bodies and ephemerides.
    observations.set_tracking_supplementary_data_in_bodies(
        bodies,
        supplementary_data,
    )
    acceleration_models = propagation_setup.create_acceleration_models(
        bodies,
        acceleration_settings(ESTIMATE_YARKOVSKY),
        [TARGET],
        [PROPAGATION_CENTRAL_BODY],
    )
    # Apply tolerances to position and velocity blocks, including when
    # the state is propagated together with the variational equations.
    step_size_control_settings = propagation_setup.integrator.step_size_control_custom_blockwise_scalar_tolerance(
        block_indices_function=propagation_setup.integrator.standard_cartesian_state_element_blocks,
        relative_error_tolerance=INTEGRATOR_TOLERANCE,
        absolute_error_tolerance=INTEGRATOR_TOLERANCE,
    )
    step_size_validation_settings = propagation_setup.integrator.step_size_validation(
        minimum_step=1.0e-3,
        maximum_step=INTEGRATOR_MAXIMUM_STEP,
    )
    integrator_settings = propagation_setup.integrator.runge_kutta_variable_step(
        initial_time_step=time_representation.Time(0.1 * INTEGRATOR_MAXIMUM_STEP),
        coefficient_set=propagation_setup.integrator.CoefficientSets.rkf_56,
        step_size_control_settings=step_size_control_settings,
        step_size_validation_settings=step_size_validation_settings,
    )
    termination_settings = propagation_setup.propagator.non_sequential_termination(
        propagation_setup.propagator.time_termination(final_epoch),
        propagation_setup.propagator.time_termination(first_epoch),
    )
    propagator_settings = propagation_setup.propagator.translational(
        central_bodies=[PROPAGATION_CENTRAL_BODY],
        acceleration_models=acceleration_models,
        bodies_to_integrate=[TARGET],
        initial_states=initial_state,
        initial_time=estimation_epoch,
        integrator_settings=integrator_settings,
        termination_settings=termination_settings,
    )

    print("Creating and populating observation dataset.", flush=True)
    observation_dataset = observations.create_observation_dataset_from_tracking_data(
        tracking_data, bodies, apply_corrections=True
    )

    query = observations.observation_query
    station_275 = (
        query.observable_type == observable_models_setup.model_settings.angular_position_type
    ) & (
        (query.receiver == observable_models_setup.links.LinkEndId("Earth", "275"))
        | (query.receiver == observable_models_setup.links.LinkEndId("275", ""))
    )
    sigma = MPC_275_UNCERTAINTY_MAS / MAS_PER_RADIAN
    for observation_id in observation_dataset.get_observation_ids(station_275):
        declination = observation_dataset.observation_value(observation_id)[1]
        observation_dataset.set_weight_block(
            [observation_id], [observation_id], np.diag([np.cos(declination) ** 2, 1.0]) / sigma**2
        )

    # Use the installed Horizons ephemeris before propagation replaces it.
    simulators = observations_simulation_settings.create_observation_simulators(
        observation_model_settings(observation_dataset), bodies
    )
    observations.compute_residuals_and_dependent_variables(observation_dataset, simulators, bodies)
    observation_dataset.reject_observations(
        observations.observation_query.receiver
        != observable_models_setup.links.LinkEndId("Gaia", ""),
        sigma_limit=5.0,
        reason="Horizons prefit residual > 5σ",
    )
    print(
        f"Horizons prefit rejection: {len(observation_dataset.get_observation_ids(observations.observation_query.rejected))} "
        f"out of {len(observation_dataset.get_observation_ids())} observations (prefit >5σ).",
        flush=True,
    )
    KEY_NUMBERS["prefit_rejected"] = len(
        observation_dataset.get_observation_ids(observations.observation_query.rejected)
    )
    observation_dataset.delete_rejected_observations()

    print("Initializing the estimator and propagating variational equations.", flush=True)
    parameter_settings = parameters_setup.initial_states(propagator_settings, bodies)
    if ESTIMATE_YARKOVSKY:
        parameter_settings.append(parameters_setup.yarkovsky_parameter(TARGET, "Sun"))
    if ESTIMATE_BETA:
        parameter_settings.append(parameters_setup.ppn_parameter_beta())
    parameters_to_estimate = parameters_setup.create_parameter_set(
        parameter_settings,
        bodies,
        propagator_settings,
    )
    estimator = estimation_analysis.Estimator(
        bodies=bodies,
        estimated_parameters=parameters_to_estimate,
        observation_settings=observation_model_settings(observation_dataset),
        propagator_settings=propagator_settings,
        integrate_on_creation=True,
    )
    estimation_input = estimation_analysis.EstimationInput(
        observation_dataset=observation_dataset,
        outlier_rejection_settings=estimation_analysis.carpino_outlier_rejection_settings(
            chi2_rejection_threshold=9.0,
            chi2_recovery_threshold=4.0,
            maximum_rejected_fraction=1.0,
            first_iteration_with_rejection=1,
        ),
        convergence_checker=estimation_analysis.estimation_convergence_checker(
            maximum_iterations=NUMBER_OF_ESTIMATION_ITERATIONS,
        ),
    )
    estimation_input.define_estimation_settings(
        reintegrate_variational_equations=False,
        reintegrate_equations_on_first_iteration=False,
        print_output_to_terminal=True,
        save_residuals_and_parameters_per_iteration=True,
        save_state_history_per_iteration=True,
    )

    print("Starting estimation; iteration output follows.", flush=True)
    output = estimator.perform_estimation(estimation_input)
    print(
        f"Using last evaluated iteration {output.residual_history.shape[1] - 1} "
        f"for diagnostics (best: {output.best_iteration}; zero-based indices).",
        flush=True,
    )
    return output, observation_dataset, estimator


#####################################################################
#################   OUTPUT SUMMARY   ################################
#####################################################################


def epoch_to_year(epochs):
    """Convert TDB seconds since J2000 to the year scale used in the figures."""
    return 2000.0 + np.asarray(epochs, dtype=float) / constants.JULIAN_YEAR


def final_residuals(output, vector_data, scalar_components):
    """Select last-iteration residuals by stable scalar observation IDs."""
    indices = [
        vector_data.vector_row(observation_id, component)
        for observation_id, component in scalar_components
    ]
    return np.asarray(output.residual_history)[indices, -1]


def last_iteration_parameters(output):
    """Select the parameters used to evaluate the last residuals and orbit."""
    # The final parameter-history column can contain an unpropagated correction.
    last_iteration = np.asarray(output.residual_history).shape[1] - 1
    return np.asarray(output.parameter_history)[:, last_iteration]


def describe_link(link_definition):
    """Return the existing TX → RX station label and the receiver body."""
    link_ends = link_definition.link_ends
    receiver = link_ends[observable_models_setup.links.receiver]
    stations = [
        link_ends[role].reference_point
        for role in (
            observable_models_setup.links.transmitter,
            observable_models_setup.links.receiver,
        )
        if role in link_ends
        and link_ends[role].body_name == "Earth"
        and link_ends[role].reference_point
    ]
    return " → ".join(dict.fromkeys(stations)) or receiver.body_name, receiver.body_name


def get_data(observation_dataset, condition, fields, ordering):
    """ObservationDataset.get_data with field names (this tudatpy version takes ObservationDataField members)."""
    data = observation_dataset.get_data(
        condition,
        fields=[getattr(observations.ObservationDataField, field) for field in fields],
        ordering=ordering,
    )
    return {field.name: value for field, value in data.items()}


def residual_table(output, observation_dataset):
    """One row per active scalar observation, in the estimator's ordering."""
    data = get_data(
        observation_dataset,
        observations.observation_query.active,
        fields=(
            "times",
            "observation_ids",
            "set_ids",
            "metadata",
            "scalar_components",
            "weight_diagonal",
        ),
        ordering="estimation",
    )
    event_indices = {
        observation_id: index for index, observation_id in enumerate(data["observation_ids"])
    }
    scalar_events = np.array(
        [event_indices[observation_id] for observation_id, _ in data["scalar_components"]],
        dtype=int,
    )
    set_ids = [data["set_ids"][index] for index in scalar_events]
    links = {
        set_id: describe_link(metadata["link_definition"])
        for set_id, metadata in data["metadata"].items()
    }
    epochs = np.array([float(epoch) for epoch in data["times"]])[scalar_events]
    table = pd.DataFrame(
        {
            "epoch": epochs,
            "year": epoch_to_year(epochs),
            "component": [component for _, component in data["scalar_components"]],
            "kind": [
                OBSERVABLE_KINDS[data["metadata"][set_id]["observable_type"]] for set_id in set_ids
            ],
            "station": [links[set_id][0] for set_id in set_ids],
            "receiver": [links[set_id][1] for set_id in set_ids],
            "residual": final_residuals(
                output,
                observation_dataset.observation_vector_data(include_rejected=True),
                data["scalar_components"],
            ),
            "weight": np.asarray(data["weight_diagonal"]).reshape(-1),
        }
    )
    table["normalized"] = table["residual"].to_numpy() * np.sqrt(table["weight"].to_numpy())
    # MPC code 258 is excluded at load time: a Gaia receiver means Gaia FPR data.
    table["source"] = np.select(
        [
            table["kind"].isin(("range", "doppler")),
            table["receiver"] == "Gaia",
            table["receiver"] == "Earth",
        ],
        ["Radar", "Gaia", "MPC ground astrometry"],
        default="MPC space astrometry",
    )
    return table


def print_estimated_parameters(output):
    """Print optional A2 and beta values using the evaluated parameter vector."""
    values = last_iteration_parameters(output)
    covariance = np.asarray(output.covariance)
    index = 6
    if ESTIMATE_YARKOVSKY:
        a2_si = float(values[index])
        sigma_si = float(np.sqrt(covariance[index, index]))
        si_to_au_per_day_squared = constants.JULIAN_DAY**2 / constants.ASTRONOMICAL_UNIT
        print(
            "  Estimated Yarkovsky A2: "
            f"({a2_si:.9g} ± {sigma_si:.3g}) m/s² = "
            f"({a2_si * si_to_au_per_day_squared:.9g} ± "
            f"{sigma_si * si_to_au_per_day_squared:.3g}) au/day²"
        )
        index += 1
    if ESTIMATE_BETA:
        beta = float(values[index])
        sigma = float(np.sqrt(covariance[index, index]))
        print(f"  Estimated PPN beta: {beta:.12g} ± {sigma:.3g}")


def print_residual_summary(label, residuals, gaia_residuals):
    """Report physical residual RMS by source and observable family."""
    print(f"\n{label}")
    for (source, kind), panel in residuals.groupby(["source", "kind"], sort=False):
        scale, unit = DISPLAY_UNITS[kind]
        values = panel["residual"].to_numpy() * scale
        rms = np.sqrt(np.mean(values**2))
        print(f"  {source} / {kind}: {len(values)} scalar residuals, RMS = {rms:.6g} {unit}")
    if gaia_residuals is not None:
        for prefix, name in (("al", "Along-scan (AL)"), ("ac", "Cross-scan (AC)")):
            values = gaia_residuals[f"{prefix}_residual_mas"].to_numpy()
            normalized = gaia_residuals[f"{prefix}_normalized_residual"].to_numpy()
            print(
                f"  Gaia {name}: {len(values)} CCD residuals, RMS {np.sqrt(np.mean(values**2)):.6g} mas, "
                f"normalized RMS {np.sqrt(np.mean(normalized**2)):.6g}."
            )


def last_state_history(output):
    """Return the propagated state history from the last evaluated iteration."""
    return output.simulation_results_per_iteration[-1].dynamics_results.state_history_float


def scatter_by_station(axis, panel, column):
    """Plot the ten busiest stations, drawing the grey remainder first."""
    # Stable ties retain Counter's first-occurrence ordering and station colours.
    counts = panel["station"].value_counts(sort=False).sort_values(ascending=False, kind="stable")
    top_labels = counts.index[:10]
    other = panel.loc[~panel["station"].isin(top_labels)]
    if not other.empty:
        axis.scatter(
            other["year"],
            other[column],
            s=9,
            alpha=0.55,
            color="lightgrey",
            label=f"Other ({len(other)})",
        )
    colors = plt.get_cmap("tab10")
    for index, station in enumerate(top_labels):
        selected = panel.loc[panel["station"] == station]
        axis.scatter(
            selected["year"],
            selected[column],
            s=11,
            alpha=0.8,
            color=colors(index),
            label=f"{station} ({len(selected)})",
        )


def finish_figure(figure, axes):
    """Apply the shared zero lines, grids, bottom-row labels and layout."""
    for axis in np.asarray(axes).flat:
        axis.axhline(0.0, color="black", linewidth=0.8)
        axis.grid(alpha=0.3)
    for axis in axes[-1]:
        axis.set_xlabel("Year")
    figure.tight_layout()


def project_gaia_residuals(residuals, covariance, declinations, scan_angles):
    """Project unstarred RA/Dec and marginal covariance into Gaia AL/AC.

    AL = sin(theta) * dRA*cos(dec) + cos(theta) * dDec;
    AC = cos(theta) * dRA*cos(dec) - sin(theta) * dDec.
    FPR scan angle is zero towards North and pi/2 towards increasing RA.
    AC is the perpendicular tangent-plane projection; aberration makes Gaia's
    actual AC direction slightly nonorthogonal to AL (see the FPR data model).
    https://gea.esac.esa.int/archive/documentation/FPR/chap_datamodel/sec_dm_focused_product_release/ssec_dm_sso_observation.html
    """
    s, c, cd = np.sin(scan_angles), np.cos(scan_angles), np.cos(declinations)
    jacobian = np.array([[s * cd, c], [c * cd, -s]]).transpose(2, 0, 1)
    projected = np.einsum("nij,nj->ni", jacobian, residuals)
    variances = np.einsum("nii->ni", jacobian @ covariance @ jacobian.transpose(0, 2, 1))
    sigmas = np.sqrt(variances)
    if not np.all(np.isfinite(projected)) or not np.all(np.isfinite(sigmas) & (sigmas > 0)):
        raise RuntimeError("Invalid Gaia scan residuals or marginal uncertainties.")
    return projected, sigmas


def gaia_scan_residual_table(output, observation_dataset):
    """Compute the Gaia CCD scan residual table, with the existing CSV columns."""
    query = observations.observation_query
    condition = (
        query.active
        & (query.receiver == observable_models_setup.links.LinkEndId("Gaia", ""))
        & (query.transmitter == observable_models_setup.links.LinkEndId(TARGET, ""))
    )
    data = get_data(
        observation_dataset,
        condition,
        fields=("times", "observations", "observation_ids", "scalar_components"),
        ordering="estimation",
    )
    observation_ids = data["observation_ids"]
    if not observation_ids:
        return None
    vector_data = observation_dataset.observation_vector_data(include_rejected=True)
    residuals = final_residuals(output, vector_data, data["scalar_components"]).reshape(-1, 2)
    covariance = np.array(
        [
            vector_data.inverse_weight_matrix_for_observation(observation_id)
            for observation_id in observation_ids
        ]
    )
    scan_angles = observation_dataset.get_numerical_observation_metadata(
        "along_scan_angle", observation_ids
    )
    angles = np.asarray(data["observations"])
    scan_residuals, scan_sigmas = project_gaia_residuals(
        residuals, covariance, angles[:, 1], scan_angles
    )
    table = pd.DataFrame(
        {
            "observation_id": observation_ids,
            "epoch": [float(epoch) for epoch in data["times"]],
            "ra": angles[:, 0],
            "dec": angles[:, 1],
            "along_scan_angle": scan_angles,
        }
    )
    for component, prefix in enumerate(("al", "ac")):
        values = scan_residuals[:, component] * MAS_PER_RADIAN
        sigmas = scan_sigmas[:, component] * MAS_PER_RADIAN
        table[f"{prefix}_residual_mas"] = values
        table[f"{prefix}_sigma_mas"] = sigmas
        table[f"{prefix}_normalized_residual"] = values / sigmas
    return table


def plot_gaia_residuals(setup_label, table):
    """Plot precomputed Gaia AL/AC residuals and marginal normalizations."""
    if table is None:
        return
    years = epoch_to_year(table["epoch"].to_numpy())
    figure, axes = plt.subplots(2, 2, figsize=(11.7, 8.5), sharex=True)
    figure.suptitle(f"{setup_label}: {TARGET}, {len(years)} Gaia CCD observations")
    for component, (prefix, name) in enumerate(
        (("al", "Along-scan (AL)"), ("ac", "Cross-scan (AC)"))
    ):
        values = table[f"{prefix}_residual_mas"].to_numpy()
        normalized = table[f"{prefix}_normalized_residual"].to_numpy()
        axes[component, 0].scatter(years, values, s=9, alpha=0.7)
        axes[component, 1].scatter(years, normalized, s=9, alpha=0.7)
        axes[component, 0].set_ylabel(f"{name} residual [mas]")
        axes[component, 1].set_ylabel(f"{name} residual / marginal σ")
        axes[component, 0].set_title(f"RMS = {np.sqrt(np.mean(values**2)):.4g} mas")
        axes[component, 1].set_title(f"Normalized RMS = {np.sqrt(np.mean(normalized**2)):.4g}")
    finish_figure(figure, axes)


def plot_residuals(setup_label, residuals):
    """Plot the same ground, space and radar panels from the scalar table."""
    for source, components in RESIDUAL_PANELS.items():
        selected = residuals.loc[residuals["source"] == source]
        if selected.empty:
            continue
        figure, axes = plt.subplots(2, 2, figsize=(11.7, 8.5), sharex=True)
        figure.suptitle(f"{setup_label}: {source}")
        for row, (kind, component, name) in enumerate(components):
            scale, unit = DISPLAY_UNITS[kind]
            panel = selected.loc[(selected["kind"] == kind) & (selected["component"] == component)]
            panel = panel.assign(display_residual=panel["residual"].to_numpy() * scale)
            for column, field in enumerate(("display_residual", "normalized")):
                axis = axes[row, column]
                if not panel.empty:
                    scatter_by_station(axis, panel, field)
                    rms = np.sqrt(np.mean(panel[field].to_numpy() ** 2))
                    axis.set_title(
                        f"RMS = {rms:.4g} {unit}" if column == 0 else f"Normalized RMS = {rms:.4g}"
                    )
                    if column == 0:
                        axis.legend(loc="best", fontsize=7)
                else:
                    axis.set_title(f"No {name.lower()} observations")
                axis.set_ylabel(
                    f"{name} residual [{unit}]"
                    if column == 0
                    else f"{name} residual / 1σ uncertainty"
                )
                if column == 1 and source == "Radar":
                    axis.axhline(3.0, color="black", linestyle="--", linewidth=0.8)
                    axis.axhline(-3.0, color="black", linestyle="--", linewidth=0.8)
        finish_figure(figure, axes)


def orbit_difference_rsw(result, epochs, horizons_states):
    """Return interpolated R/S/W differences and propagated 1σ values in km."""
    state_interpolator = interpolators.create_one_dimensional_vector_interpolator(
        last_state_history(result.output),
        interpolators.lagrange_interpolation(
            8,
            boundary_interpolation=interpolators.throw_exception_at_boundary,
            lagrange_boundary_handling=interpolators.lagrange_no_boundary_interpolation,
        ),
    )
    # Orbit/residuals use the last iteration; retain the returned covariance.
    propagated_covariances = estimation_analysis.propagate_covariance(
        result.output.covariance,
        result.estimator.state_transition_interface,
        list(epochs),
    )
    differences = np.empty((len(epochs), 3))
    sigmas = np.empty_like(differences)
    for index, (epoch, horizons_state) in enumerate(zip(epochs, horizons_states)):
        rotation = inertial_to_rsw_rotation_matrix(horizons_state)
        differences[index] = rotation @ (
            np.asarray(state_interpolator.interpolate(float(epoch)))[:3] - horizons_state[:3]
        )
        position_covariance = np.asarray(propagated_covariances[epoch])[:3, :3]
        covariance_rsw = rotation @ position_covariance @ rotation.T
        sigmas[index] = np.sqrt(np.clip(np.diag(covariance_rsw), 0.0, None))
    return differences / 1000.0, sigmas / 1000.0


def plot_orbit_difference(label, years, differences, sigmas):
    """Plot precomputed R/S/W differences and formal normalizations."""
    figure, axes = plt.subplots(3, 2, figsize=(11.7, 10.5), sharex=True)
    for component, name in enumerate("RSW"):
        difference = differences[:, component]
        sigma = sigmas[:, component]
        normalized = np.divide(
            difference, sigma, out=np.full_like(difference, np.nan), where=sigma > 0.0
        )
        axes[component, 0].plot(years, difference, color="tab:blue")
        axes[component, 1].plot(years, normalized, color="tab:orange")
        axes[component, 0].set_ylabel(f"{name} [km]")
        axes[component, 1].set_ylabel(f"{name} / σ{name}")
    axes[0, 0].set_title("Estimate − Horizons")
    axes[0, 1].set_title("Orbit difference / formal uncertainty")
    figure.suptitle(f"{label}\n{TARGET} orbit difference with respect to JPL Horizons")
    finish_figure(figure, axes)


def plot_time_steps(setup_label, output):
    """Plot accepted time-step magnitudes from the last evaluated iteration."""
    epochs = np.sort(np.fromiter(last_state_history(output), float))
    time_steps = np.diff(epochs)
    years = epoch_to_year(0.5 * (epochs[:-1] + epochs[1:]))
    figure, axis = plt.subplots(figsize=(11.7, 5.0))
    axis.plot(years, time_steps / 3600.0, color="tab:blue")
    axis.set(
        xlabel="Year",
        ylabel="Time step [h]",
        title=f"{setup_label}\nIntegration time steps (last evaluated iteration)",
    )
    axis.grid(alpha=0.3)
    figure.tight_layout()


def orbit_comparison_epochs(results):
    """Sample the shared integration interval, excluding both buffered edges."""
    histories = [last_state_history(result.output) for result in results.values()]
    first_epoch = max(min(history) for history in histories) + ORBIT_COMPARISON_MARGIN
    final_epoch = min(max(history) for history in histories) - ORBIT_COMPARISON_MARGIN
    if first_epoch >= final_epoch:
        raise RuntimeError(
            "The estimated state histories have no common plotting interval "
            "after trimming the integration boundaries."
        )
    return np.linspace(first_epoch, final_epoch, ORBIT_COMPARISON_EPOCHS)


def horizons_states_at(epochs):
    """Query the shared Horizons states used for the orbit comparisons."""
    print(f"Querying Horizons at {len(epochs)} epochs for orbit-difference plots...", flush=True)
    return HorizonsQuery(
        query_id=HORIZONS_TARGET,
        location=HORIZONS_ORIGIN,
        epoch_list=list(epochs),
        extended_query=True,
    ).cartesian(frame_orientation=FRAME_ORIENTATION)[:, 1:]


def show_or_save_figures():
    """Write every figure to the same PDF under Agg, or display interactively."""
    if plt.get_backend().lower() == "agg":
        with PdfPages(PLOT_PATH) as pdf:
            for number in plt.get_fignums():
                pdf.savefig(plt.figure(number))
        plt.close("all")
        print(f"Saved diagnostics to {PLOT_PATH}")
    else:
        print("Displaying figures; close the plot windows to finish.", flush=True)
        plt.show()


def plot_results(results):
    """Plot cached residual tables and interpolated orbit comparisons."""
    last_label = next(reversed(results))
    plot_time_steps(last_label, results[last_label].output)
    epochs = orbit_comparison_epochs(results)
    horizons_states = horizons_states_at(epochs)
    years = epoch_to_year(epochs)
    for label, result in results.items():
        print(f"Creating residual and orbit-difference figures: {label}...", flush=True)
        plot_residuals(label, result.residuals)
        plot_gaia_residuals(label, result.gaia_residuals)
        differences, sigmas = orbit_difference_rsw(result, epochs, horizons_states)
        plot_orbit_difference(label, years, differences, sigmas)
    show_or_save_figures()


def main():
    """Compare MPC and MPC/Gaia estimation, including any available radar."""
    print(f"Starting estimation of {TARGET}", flush=True)
    spice.load_standard_kernels()
    setups, observation_start_epoch, observation_end_epoch = load_tracking_data()
    if RUN_ONLY_LAST_SETUP:
        last_label = next(reversed(setups))
        setups = {last_label: setups[last_label]}
    results = {}
    for label, (tracking_data, supplementary_data) in setups.items():
        print(f"\nRunning estimation for: {label}...", flush=True)
        output, dataset, estimator = perform_estimation(
            tracking_data,
            supplementary_data,
            observation_start_epoch,
            observation_end_epoch,
        )
        result = EstimationResult(
            output,
            estimator,
            residual_table(output, dataset),
            gaia_scan_residual_table(output, dataset),
        )
        if result.gaia_residuals is not None:
            result.gaia_residuals.to_csv(GAIA_CSV_PATH, index=False)
        print_residual_summary(label, result.residuals, result.gaia_residuals)
        print_estimated_parameters(output)
        results[label] = result
        save_key_numbers(output, dataset, result.residuals, RESULT_NAME)


def save_key_numbers(output, dataset, residuals, name):
    """Save the estimated parameters, formal errors, residual statistics and residual table (verification)."""
    OUTPUT_DIRECTORY.mkdir(exist_ok=True)
    residuals.to_csv(OUTPUT_DIRECTORY / f"{name}_residuals.csv", index=False)
    statistics = {
        f"{source} / {kind} / {component}": {
            "number": len(group),
            "rms": float(np.sqrt(np.mean(group["residual"] ** 2))),
            "normalized_rms": float(np.sqrt(np.mean(group["normalized"] ** 2))),
        }
        for (source, kind, component), group in residuals.groupby(["source", "kind", "component"])
    }
    key_numbers = dict(
        KEY_NUMBERS,
        initial_parameters=np.asarray(output.parameter_history)[:, 0].tolist(),
        parameters=last_iteration_parameters(output).tolist(),
        formal_errors=np.sqrt(np.diag(np.asarray(output.covariance))).tolist(),
        best_iteration=int(output.best_iteration),
        iterations=int(np.asarray(output.residual_history).shape[1]),
        observations_in_dataset=int(dataset.number_of_observations),
        rejected_in_dataset=len(
            dataset.get_observation_ids(observations.observation_query.rejected)
        ),
        residual_statistics=statistics,
    )
    if (
        hasattr(output, "simulation_results_per_iteration")
        and output.simulation_results_per_iteration
    ):
        steps = np.diff(np.sort(np.fromiter(last_state_history(output), float)))
        key_numbers["last_iteration_time_steps"] = {
            "minimum": float(steps.min()),
            "maximum": float(steps.max()),
            "number": len(steps),
            "number_below_maximum": int(np.sum(steps < 0.999999 * INTEGRATOR_MAXIMUM_STEP)),
        }
    with open(OUTPUT_DIRECTORY / f"{name}_results.json", "w") as file:
        json.dump(key_numbers, file, indent=2)


if __name__ == "__main__":
    # Keep Python progress visible in terminals, IDE consoles and redirected logs.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(line_buffering=True)
    main()
