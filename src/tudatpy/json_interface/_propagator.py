"""Load propagator settings from contract-driven JSON input."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from ._contract import load_settings

if TYPE_CHECKING:
    from tudatpy.dynamics.environment import SystemOfBodies

SINGLE_ARC_PROPAGATOR_CONTRACT_PATH = (
    Path(__file__).parent
    / "contracts"
    / "dynamics"
    / "propagation_setup"
    / "propagator"
    / "single_arc_propagator_settings.json"
)


def load_single_arc_propagator_settings(
    settings_path,
    workspace,
    contract_path=SINGLE_ARC_PROPAGATOR_CONTRACT_PATH,
):
    """Create single-arc propagator settings from a JSON document.

    Parameters
    ----------
    settings_path : str or pathlib.Path
        Path to a JSON definition using a supported single-arc propagator
        factory. Translational, rotational, and mass propagation can supply
        settings rather than already-created runtime models.
    workspace : dict[str, Any]
        Objects to which the document refers as ``${name}``, by name, such as the
        system of bodies with which the models are created.
    contract_path : str or pathlib.Path, optional
        Contract governing single-arc propagator settings. The packaged
        single-arc contract is used by default.

    Returns
    -------
    tudatpy.dynamics.propagation_setup.propagator.SingleArcPropagatorSettings
        Fully composed translational, rotational, mass, or multitype propagator
        settings ready for ``simulator.create_dynamics_simulator``.

    Raises
    ------
    JSONSettingsValidationError
        If JSON validation or nested factory construction fails.
    RuntimeError
        If Tudat cannot create the requested models from the supplied body
        system and contracted settings.
    """

    return load_settings(settings_path, contract_path, workspace=workspace)


def load_translational_propagator_settings(
    settings_path,
    workspace,
    contract_path=SINGLE_ARC_PROPAGATOR_CONTRACT_PATH,
):
    """Create translational propagator settings from a JSON document.

    Parameters
    ----------
    settings_path : str or pathlib.Path
        Path to a JSON ``translational_from_acceleration_settings`` definition.
    workspace : dict[str, Any]
        Objects to which the document refers as ``${name}``, by name, such as the
        system of bodies with which the models are created.
    contract_path : str or pathlib.Path, optional
        Contract governing single-arc propagator settings.

    Returns
    -------
    tudatpy.dynamics.propagation_setup.propagator.TranslationalStatePropagatorSettings
        Fully composed translational propagator settings.

    Raises
    ------
    JSONSettingsValidationError
        If JSON validation or nested factory construction fails.
    RuntimeError
        If Tudat cannot create acceleration models from the supplied settings.
    """

    return load_single_arc_propagator_settings(settings_path, workspace, contract_path)
