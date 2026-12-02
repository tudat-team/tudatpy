"""Load body-list settings from contract-driven JSON input."""

from pathlib import Path
from typing import Any

from ._contract import load_settings, read_json_object

BODY_LIST_SETTINGS_CONTRACT_PATH = (
    Path(__file__).parent
    / "contracts"
    / "dynamics"
    / "environment_setup"
    / "body_list_settings.json"
)


def load_body_list_settings(settings_path, contract_path=BODY_LIST_SETTINGS_CONTRACT_PATH):
    """Create Tudat body-list settings from linked JSON environment models.

    Parameters
    ----------
    settings_path : str or pathlib.Path
        Path to a JSON document containing one ``body_list_settings`` factory.
        Per-body definitions and their model settings may be included through
        relative ``$ref`` objects.
    contract_path : str or pathlib.Path, optional
        Contract governing the body-list document. The packaged body-list
        contract is used by default.

    Returns
    -------
    tudatpy.dynamics.environment_setup.BodyListSettings
        Settings ready for
        ``environment_setup.create_system_of_bodies``.

    Raises
    ------
    JSONSettingsValidationError
        If the document or a linked file is invalid, does not satisfy its
        contract, or a contracted Tudat factory rejects its arguments.
    """

    document = read_json_object(settings_path, "settings")
    return load_settings(
        settings_path, contract_path, factory_context=body_list_settings_context(document)
    )


def body_list_settings_context(document: Any) -> dict[str, dict[str, str]]:
    """Return the runtime context for creating body-list settings from a JSON document.

    Parameters
    ----------
    document : Any
        JSON document holding one ``body_list_settings`` factory.

    Returns
    -------
    dict[str, dict[str, str]]
        Global frame origin and orientation for every nested ``body_settings``
        call, or an empty context if the document does not define them.
    """

    # A default body is constructed before the enclosing BodyListSettings
    # object exists. Its default ephemeris and rotation settings must already
    # use the global frame declared at the body-list level. These two values are
    # therefore injected into every nested body_settings call as context instead
    # of duplicating them in each body JSON document.
    arguments = document.get("body_list_settings", {}) if isinstance(document, dict) else {}
    if isinstance(arguments, dict):
        origin = arguments.get("global_frame_origin")
        orientation = arguments.get("global_frame_orientation")
        if isinstance(origin, str) and isinstance(orientation, str):
            return {
                "body_settings": {
                    "base_frame_origin": origin,
                    "base_frame_orientation": orientation,
                }
            }
    return {}
