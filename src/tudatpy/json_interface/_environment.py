"""Load body-list settings from contract-driven JSON input."""

from ._contract import CONTRACT_ROOT, load_settings

BODY_LIST_SETTINGS_CONTRACT_PATH = (
    CONTRACT_ROOT / "dynamics" / "environment_setup" / "body_list_settings.json"
)


def load_body_list_settings(
    settings_path, contract_path=BODY_LIST_SETTINGS_CONTRACT_PATH, workspace=None
):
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
    workspace : dict[str, Any] or None, optional
        Values to which the document refers as ``${name}``, by name, such as the
        variables of a setup.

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

    return load_settings(settings_path, contract_path, workspace=workspace)
