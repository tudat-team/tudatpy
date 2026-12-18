"""Generic contract parsing, validation, and Tudat settings construction."""

from __future__ import annotations

import ast
import json
import math
import re
from dataclasses import dataclass
from functools import partial
from importlib import import_module
from inspect import Parameter, signature
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping, Sequence


class JSONSettingsValidationError(ValueError):
    """Report invalid contracts, JSON settings, references, or factory input.

    This single public exception type gives callers one error boundary for
    failures detected by the JSON layer. The original Tudat ``TypeError`` or
    ``ValueError`` is retained as the exception cause when a factory rejects
    arguments after contract validation.
    """


class _RejectedByTudat(JSONSettingsValidationError):
    """Report that a Tudat function was called with inputs that agree with its contract, but raised an exception."""


@dataclass(frozen=True)
class ContractEntry:
    """Store the validated contract for one settings factory.

    Attributes
    ----------
    properties : dict[str, str]
        Mapping from exposed factory argument names to contract type
        expressions.
    optional : dict[str, Any]
        Mapping of optional property names to their JSON-representable defaults.
        A ``None`` value delegates to the Tudat factory default.
    unsupported : frozenset[str]
        Declared factory inputs that remain part of the shared data model but
        cannot currently be supplied through the JSON interface.
    """

    properties: dict[str, str]
    optional: dict[str, Any]
    unsupported: frozenset[str]


_TYPE_PATTERN = re.compile(
    r"^(?P<base>[A-Za-z_][A-Za-z0-9_.]*)(?P<containers>(?:\[\d*\]|\{(?:[A-Za-z_]\w*)?\})*)$"
)
_CONTAINER_PATTERN = re.compile(r"\[(?P<size>\d*)\]|\{(?P<key>\w*)\}")
# "${name}", or "${name:format}" for a value that is formatted as in Python, such as "${number:06d}"
_VARIABLE_PATTERN = re.compile(r"\$\{(\w+)(?::([^{}]+))?\}")
_BUILTIN_TYPES = {"any", "bool", "complex", "float", "int", "null", "string"}
# Sections of a contract entry. The last three are for runner steps: the results by name, the inputs that the step
# changes, and the variables that it can add to the workspace.
_CONTRACT_SECTIONS = {"properties", "optional", "unsupported"} | {
    "returns",
    "modifies",
    "workspace_variables",
}
# An editable install only links the Python files, so the contracts are found from the linked file
CONTRACT_ROOT = Path(__file__).resolve().parent / "contracts"
DEFAULT_TYPE_MODULE_NAMES = (
    "tudatpy.dynamics",
    "tudatpy.estimation",
    "tudatpy.math",
    "tudatpy.astro",
    "tudatpy.data_input",
)


def _reject_non_finite(value: str) -> None:
    """Reject a non-finite number (``NaN``, ``Infinity``), which is not standard JSON."""

    raise JSONSettingsValidationError(f"Non-finite JSON number {value!r} is not permitted")


def _read_json_value(path: Path) -> Any:
    """Read one JSON document, with any type of root value, without resolving its references."""

    try:
        with path.open("r", encoding="utf-8") as stream:
            return json.load(stream, parse_constant=_reject_non_finite)
    except OSError as error:
        raise JSONSettingsValidationError(f"Cannot read JSON file {path}: {error}") from error
    except json.JSONDecodeError as error:
        raise JSONSettingsValidationError(
            f"Invalid JSON in {path}: line {error.lineno}, column {error.colno}: " f"{error.msg}"
        ) from error


def substitute_variables(
    value: Any, variables: dict[str, Any], path: str = "settings", strict: bool = False
) -> Any:
    """Replace ``${name}`` references in all strings of a JSON value, object keys included.

    Parameters
    ----------
    value : Any
        Decoded JSON value.
    variables : dict[str, Any]
        Variable values by name. A string that consists of a single reference
        is replaced by the value itself, keeping its JSON type; otherwise the
        value is inserted as text, with ``${name:format}`` in the given Python
        format.
    path : str, optional
        Logical location of ``value`` used in validation errors.
    strict : bool, optional
        Whether a reference to a name not in ``variables`` is an error. If
        false, such references are kept, to be substituted by an outer scope.

    Returns
    -------
    Any
        Value with the references replaced.

    Raises
    ------
    JSONSettingsValidationError
        If ``strict`` is true and a reference names an undefined variable, or
        if a value does not have the given format.
    """

    def replace_in_text(text: str, location: str) -> str:
        def replace(match: re.Match) -> str:
            if match.group(1) in variables:
                value = variables[match.group(1)]
                try:
                    return format(value, match.group(2)) if match.group(2) else str(value)
                except (TypeError, ValueError) as error:
                    raise JSONSettingsValidationError(
                        f"{location} cannot insert {value!r} as {match.group(0)}: {error}"
                    ) from error
            if strict:
                raise JSONSettingsValidationError(
                    f"{location} uses undefined variable {match.group(1)!r}"
                )
            return match.group(0)

        return _VARIABLE_PATTERN.sub(replace, text)

    if isinstance(value, list):
        items = []
        for index, item in enumerate(value):
            substituted = substitute_variables(item, variables, f"{path}[{index}]", strict)
            # Settings repeated with $for_each become separate items of the list
            repeated = isinstance(item, dict) and "$for_each" in item
            items += substituted if repeated and isinstance(substituted, list) else [substituted]
        return items
    if isinstance(value, dict) and "$for_each" in value:
        return _substitute_for_each(value, variables, path, strict)
    if isinstance(value, dict):
        entries = []
        for key, item in value.items():
            location = f"{path}.{key}"
            if not repeats_entry(key, item, variables):
                substituted = substitute_variables(item, variables, location, strict)
                entries.append((replace_in_text(key, path), substituted))
                continue
            # Repeat the key together with its settings
            item = item | {"settings": {key: item["settings"]}}
            repeated = _substitute_for_each(item, variables, location, strict)
            if isinstance(repeated, list):
                entries += [entry for settings in repeated for entry in settings.items()]
            else:
                ((key, settings),) = repeated["settings"].items()
                entries.append((key, repeated | {"settings": settings}))
        names = [name for name, _ in entries]
        repeated_names = sorted({name for name in names if names.count(name) > 1})
        if repeated_names:
            raise JSONSettingsValidationError(f"{path} has several entries for {repeated_names}")
        return dict(entries)
    if isinstance(value, str):
        match = _VARIABLE_PATTERN.fullmatch(value)
        if match is not None and match.group(1) in variables and not match.group(2):
            return variables[match.group(1)]
        return replace_in_text(value, path)
    return value


def repeats_entry(key: str, value: Any, variables: dict[str, Any] = {}) -> bool:
    """Whether ``value`` is a ``$for_each`` with one of its names in ``key``, as in
    ``"${planet}": {"$for_each": {"planet": ["Mars", "Jupiter"]}, "settings": ...}``. It then gives several entries of
    the object that contains it, instead of one entry with a list."""

    if not isinstance(value, dict) or not {"$for_each", "settings"} <= value.keys():
        return False
    repeated = substitute_variables(value["$for_each"], variables)
    repeated = repeated if isinstance(repeated, list) else [repeated]
    names = {name for item in repeated if isinstance(item, dict) for name in item}
    return any(match.group(1) in names for match in _VARIABLE_PATTERN.finditer(key))


def _substitute_for_each(
    value: dict[str, Any], variables: dict[str, Any], path: str, strict: bool
) -> Any:
    """Replace ``{"$for_each": entries, "settings": ...}`` by the list with the settings for each entry. The entries
    are an object with a list of values for each ``${name}`` in the settings, such as ``{"link_ends": "${links}"}``,
    or a list of objects with one value for each name. Entries with the value, or one of the values, of the optional
    ``"except"`` are left out. If any of these are the result of a step that has not run yet, only ``variables`` are
    substituted."""

    if not {"$for_each", "settings"} <= value.keys() <= {"$for_each", "except", "settings"}:
        raise JSONSettingsValidationError(
            f"{path} must contain '$for_each' and 'settings', and optionally 'except'"
        )
    entries = substitute_variables(value["$for_each"], variables, path, strict)
    excluded = substitute_variables(value.get("except", []), variables, path, strict)
    excluded = excluded if isinstance(excluded, list) else [excluded]
    names = entries.keys() if isinstance(entries, dict) else set()
    lists = entries.values() if isinstance(entries, dict) else [entries]
    if any(
        isinstance(item, str) and _VARIABLE_PATTERN.fullmatch(item) for item in [*lists, *excluded]
    ):
        settings = value["settings"]
        if not variables.keys() & names:
            settings = substitute_variables(settings, variables, path)
        return {"$for_each": entries, "except": excluded, "settings": settings}
    if isinstance(entries, dict):
        if not all(
            hasattr(item, "__iter__") and not isinstance(item, (str, dict)) for item in lists
        ):
            raise JSONSettingsValidationError(f"{path}.$for_each must give a list for each name")
        if len({len(item) for item in lists if isinstance(item, list)}) > 1:
            raise JSONSettingsValidationError(f"{path}.$for_each has lists of different lengths")
        entries = [dict(zip(names, values)) for values in zip(*lists)]
    if not isinstance(entries, list) or not all(isinstance(entry, dict) for entry in entries):
        raise JSONSettingsValidationError(
            f"{path}.$for_each must be a list of objects; if it is the result of a step, the contract of "
            "the step must give the names of their values in 'returns'"
        )
    clashes = variables.keys() & {*names, *(name for entry in entries for name in entry)}
    if clashes:
        raise JSONSettingsValidationError(
            f"{path}.$for_each uses names that are already defined: {sorted(clashes)}"
        )
    entries = [entry for entry in entries if not any(item in excluded for item in entry.values())]
    return [
        substitute_variables(value["settings"], variables | entry, f"{path}[{index}]", strict)
        for index, entry in enumerate(entries)
    ]


def _resolve_references(value: Any, source: Path, active: frozenset[Path]) -> Any:
    """Recursively replace ``$ref`` objects by the contents of their file, relative to the file ``source``, with
    the optional ``"variables"`` of the reference inserted. ``active`` holds the files being resolved, to detect
    circular references."""

    if isinstance(value, list):
        return [_resolve_references(item, source, active) for item in value]
    if not isinstance(value, dict):
        return value
    if "$ref" in value:
        # A reference replaces its complete object. Other sibling keys would make
        # the merge semantics ambiguous, so they are deliberately forbidden.
        variables = value.get("variables", {})
        if (
            not set(value) <= {"$ref", "variables"}
            or not isinstance(value["$ref"], str)
            or not isinstance(variables, dict)
        ):
            raise JSONSettingsValidationError(
                f"A JSON reference in {source} must contain a string $ref "
                "and optionally a variables object"
            )
        referenced = (source.parent / value["$ref"]).resolve()
        if referenced in active:
            raise JSONSettingsValidationError(f"Circular JSON reference to {referenced}")
        resolved = _resolve_references(
            _read_json_value(referenced), referenced, active | {referenced}
        )
        return substitute_variables(resolved, variables, str(referenced))
    return {key: _resolve_references(item, source, active) for key, item in value.items()}


def read_json_document(path: str | Path) -> Any:
    """Read any JSON value and resolve every relative file reference.

    Parameters
    ----------
    path : str or pathlib.Path
        Root JSON document to read.

    Returns
    -------
    Any
        Fully resolved JSON value. The root may be an object, array, string,
        number, boolean, or null.

    Raises
    ------
    JSONSettingsValidationError
        If reading or reference resolution fails.
    """

    path = Path(path).resolve()
    return _resolve_references(_read_json_value(path), path, frozenset({path}))


def read_json_object(path: str | Path, document_name: str) -> dict[str, Any]:
    """Read a JSON object and resolve every relative file reference.

    Parameters
    ----------
    path : str or pathlib.Path
        Root JSON document to read.
    document_name : str
        Human-readable name inserted into validation errors, such as
        ``"contract"`` or ``"settings"``.

    Returns
    -------
    dict[str, Any]
        Fully resolved root object.

    Raises
    ------
    JSONSettingsValidationError
        If reading or reference resolution fails, or the resolved root value is
        not a JSON object.
    """

    return expect_object(read_json_document(path), document_name)


def expect_object(value: Any, path: str) -> dict[str, Any]:
    """Require a value to be a JSON object.

    Parameters
    ----------
    value : Any
        Decoded JSON value to check.
    path : str
        Logical location included in a validation error.

    Returns
    -------
    dict[str, Any]
        The original value, narrowed to an object.

    Raises
    ------
    JSONSettingsValidationError
        If ``value`` is not a dictionary.
    """

    if not isinstance(value, dict):
        raise JSONSettingsValidationError(f"{path} must be an object, got {type(value).__name__}")
    return value


def _split_top_level(type_expression: str, separator: str) -> list[str]:
    """Split a type expression at a separator (``|`` or ``,``) that is not inside a tuple type."""

    parts = [""]
    depth = 0
    for character in type_expression:
        depth += {"(": 1, ")": -1}.get(character, 0)
        if character == separator and depth == 0:
            parts.append("")
        else:
            parts[-1] += character
    return parts


def _parse_type(type_name: Any, path: str) -> tuple[str, list[int | None | str]]:
    """Split a type expression, such as ``float[3]{string}``, into its base type and containers: the length of an
    array, ``None`` for an array of any length, or the key type of an object (``string`` for ``{}``).
    """

    if not isinstance(type_name, str):
        raise JSONSettingsValidationError(f"{path} must contain a type name as a string")

    # A tuple base type ends at its matching closing parenthesis; only the
    # containers after it are parsed with the ordinary pattern.
    tuple_base = ""
    if type_name.startswith("("):
        depth = 0
        for index, character in enumerate(type_name):
            depth += {"(": 1, ")": -1}.get(character, 0)
            if depth == 0:
                tuple_base, type_name = type_name[: index + 1], "tuple" + type_name[index + 1 :]
                break
    match = _TYPE_PATTERN.fullmatch(type_name)
    if match is None or tuple_base == "()":
        raise JSONSettingsValidationError(
            f"{path} contains unsupported type expression {type_name!r}"
        )

    containers = [
        (
            (container.group("key") or "string")
            if container.group(0).startswith("{")
            else (int(container.group("size")) if container.group("size") else None)
        )
        for container in _CONTAINER_PATTERN.finditer(match.group("containers"))
    ]
    return tuple_base or match.group("base"), containers


def is_class_contract(type_name: str) -> bool:
    """Return whether a dotted type is the contract of a class, such as ``dynamics.environment_setup.BodySettings``.
    Its value is an object with members of that class by name, instead of a call to a factory."""

    return "." in type_name and type_name.rsplit(".", 1)[-1][0].isupper()


def _find_named_type(type_name: str, type_modules: tuple[ModuleType, ...]) -> Any:
    """Find the enum or other type with a given name in the modules and their submodules."""

    matches: list[Any] = []
    pending = list(type_modules)
    visited: set[int] = set()
    while pending:
        type_module = pending.pop()
        if id(type_module) in visited:
            continue
        visited.add(id(type_module))
        # Module globals are read directly so that lazy module __getattr__
        # hooks, such as deprecated aliases, are never triggered.
        attributes = vars(type_module)
        candidate = attributes.get(type_name)
        if candidate is not None:
            matches.append(candidate)

        for attribute in attributes.values():
            if isinstance(attribute, ModuleType) and attribute.__name__.startswith("tudatpy"):
                pending.append(attribute)

    # Public Tudat modules often re-export the same enum object. Identity-based
    # de-duplication accepts those aliases while still detecting distinct types
    # that happen to share a name.
    unique_matches = {id(match): match for match in matches}
    if not unique_matches:
        raise JSONSettingsValidationError(
            f"Type {type_name!r} is not exposed in the configured Tudat modules"
        )
    if len(unique_matches) > 1:
        raise JSONSettingsValidationError(
            f"Type {type_name!r} is ambiguous in the configured Tudat modules"
        )
    return next(iter(unique_matches.values()))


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


def _convert_scalar(
    value: Any,
    type_name: str,
    path: str,
    type_modules: tuple[ModuleType, ...],
    contract_root: Path,
    factory_context: Mapping[str, Mapping[str, Any]] | None,
) -> Any:
    """Check and convert a value without containers: a built-in type, enum member, tuple or settings factory."""

    if value is None:
        if type_name in {"any", "null"}:
            return None
        raise JSONSettingsValidationError(f"{path} must not be null")
    if type_name.startswith("("):
        entry_types = _split_top_level(type_name[1:-1], ",")
        if len(entry_types) == 1:
            # Parentheses around one type only group it, as in "(A|B)[]"
            return _convert_value(
                value, entry_types[0], path, type_modules, contract_root, factory_context
            )
        if not isinstance(value, list) or len(value) != len(entry_types):
            raise JSONSettingsValidationError(
                f"{path} must be an array with {len(entry_types)} entries for {type_name}"
            )
        return tuple(
            _convert_value(
                item,
                entry_type,
                f"{path}[{index}]",
                type_modules,
                contract_root,
                factory_context,
            )
            for index, (item, entry_type) in enumerate(zip(value, entry_types))
        )
    if type_name == "any":
        return value
    if type_name == "null":
        raise JSONSettingsValidationError(f"{path} must be null")
    if type_name == "int":
        if type(value) is not int:
            raise JSONSettingsValidationError(f"{path} must be an int, got {type(value).__name__}")
        return value

    if type_name == "float":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise JSONSettingsValidationError(f"{path} must be a float, got {type(value).__name__}")
        converted = float(value)
        if not math.isfinite(converted):
            raise JSONSettingsValidationError(f"{path} must be finite")
        return converted

    if type_name == "bool":
        if type(value) is not bool:
            raise JSONSettingsValidationError(f"{path} must be a bool, got {type(value).__name__}")
        return value

    if type_name == "string":
        if not isinstance(value, str):
            raise JSONSettingsValidationError(
                f"{path} must be a string, got {type(value).__name__}"
            )
        return value

    if type_name == "complex":
        if (
            not isinstance(value, list)
            or len(value) != 2
            or any(isinstance(item, bool) or not isinstance(item, (int, float)) for item in value)
        ):
            raise JSONSettingsValidationError(f"{path} must be a [real, imaginary] number pair")
        converted = complex(value[0], value[1])
        if not math.isfinite(converted.real) or not math.isfinite(converted.imag):
            raise JSONSettingsValidationError(f"{path} must be finite")
        return converted

    if "." in type_name:
        # A dotted type identifies another contract, not a Python class name.
        # Its value is therefore another one-key settings factory definition.
        contract_path = contract_root.joinpath(*type_name.split(".")).with_suffix(".json")
        factory_module = import_module(module_name_from_contract(contract_path))
        contract = load_contract(contract_path, factory_module, type_modules)
        if is_class_contract(type_name):
            members = contract[contract_path.stem].properties
            unknown = expect_object(value, path).keys() - members.keys()
            if unknown:
                raise JSONSettingsValidationError(
                    f"{path} contains undeclared properties: {', '.join(sorted(unknown))}"
                )
            return {
                name: _convert_value(
                    item,
                    members[name],
                    f"{path}.{name}",
                    type_modules,
                    contract_root,
                    factory_context,
                )
                for name, item in value.items()
                if item is not None
            }
        if type_name.startswith("json_interface."):
            # A step given as input of another step, which runs it at the right moment
            step_function, arguments = prepare_call(
                value, contract, factory_module, type_modules, path, contract_root
            )
            return partial(step_function, **arguments)
        if type_name == "dynamics.environment_setup.body_list_settings":
            factory_context = body_list_settings_context(value)
        return create_settings_object(
            value,
            contract,
            factory_module,
            type_modules,
            path,
            contract_root,
            factory_context,
        )

    named_type = _find_named_type(type_name, type_modules)
    if not hasattr(named_type, "__members__"):
        # A class, such as a system of bodies: ${name} has been replaced by the object, or by a list of them
        items = value if isinstance(value, list) else [value]
        if not all(isinstance(item, named_type) for item in items):
            raise JSONSettingsValidationError(
                f"{path} must be an object of type {type_name} from the workspace, given as ${{name}}"
            )
        return value
    if not isinstance(value, str):
        raise JSONSettingsValidationError(f"{path} must name a {type_name} member as a string")
    try:
        return getattr(named_type, value)
    except AttributeError as error:
        raise JSONSettingsValidationError(
            f"{path} contains unknown {type_name} member {value!r}"
        ) from error


def _convert_key(key: str, key_type: str, path: str, *arguments: Any) -> Any:
    """Convert a JSON object key, which is always a string, to the key type in the contract."""

    if key_type in {"float", "int"}:
        try:
            number = float(key) if key_type == "float" else int(key)
        except ValueError as error:
            raise JSONSettingsValidationError(f"{path} key must be a {key_type}") from error
        if not math.isfinite(number):
            raise JSONSettingsValidationError(f"{path} key must be finite")
        return number
    return _convert_scalar(key, key_type, path, *arguments)


def _convert_value(
    value: Any,
    type_expression: Any,
    path: str,
    type_modules: tuple[ModuleType, ...],
    contract_root: Path = CONTRACT_ROOT,
    factory_context: Mapping[str, Mapping[str, Any]] | None = None,
) -> Any:
    """Convert a JSON value to a contract type, using the first of its ``|`` alternatives that accepts the value. A
    single value is accepted for an array of any length."""

    if isinstance(type_expression, str) and len(_split_top_level(type_expression, "|")) > 1:
        errors = []
        for alternative in _split_top_level(type_expression, "|"):
            try:
                return _convert_value(
                    value,
                    alternative,
                    path,
                    type_modules,
                    contract_root,
                    factory_context,
                )
            except _RejectedByTudat:
                raise  # The value is of this type, so the other alternatives do not apply
            except JSONSettingsValidationError as error:
                errors.append(str(error))
        raise JSONSettingsValidationError(
            f"{path} does not match {type_expression!r}: {'; '.join(errors)}"
        )

    type_name, dimensions = _parse_type(type_expression, path)

    def convert(
        current_value: Any,
        remaining_dimensions: list[int | None | str],
        current_path: str,
    ) -> Any:
        """Convert the containers recursively, from the outermost to the innermost."""

        if not remaining_dimensions:
            return _convert_scalar(
                current_value,
                type_name,
                current_path,
                type_modules,
                contract_root,
                factory_context,
            )

        expected_size = remaining_dimensions[-1]
        if isinstance(expected_size, str):
            if not isinstance(current_value, dict):
                raise JSONSettingsValidationError(
                    f"{current_path} must be an object, got {type(current_value).__name__}"
                )
            # Keys are strings in JSON; a numeric key type parses each key as a
            # number, and an enum key type converts it to the member it names.
            return {
                _convert_key(
                    key,
                    expected_size,
                    f"{current_path}.{key}",
                    type_modules,
                    contract_root,
                    factory_context,
                ): convert(item, remaining_dimensions[:-1], f"{current_path}.{key}")
                for key, item in current_value.items()
            }

        if not isinstance(current_value, list):
            # A variable-length array containing one value may omit its square
            # brackets. Fixed-size arrays retain their explicit JSON shape so
            # vectors and matrices remain unambiguous.
            if expected_size is None:
                current_value = [current_value]
            else:
                raise JSONSettingsValidationError(
                    f"{current_path} must be an array, " f"got {type(current_value).__name__}"
                )

        if expected_size is not None and len(current_value) != expected_size:
            raise JSONSettingsValidationError(
                f"{current_path} must contain {expected_size} elements, "
                f"got {len(current_value)}"
            )

        return [
            convert(item, remaining_dimensions[:-1], f"{current_path}[{index}]")
            for index, item in enumerate(current_value)
        ]

    return convert(value, dimensions, path)


def load_contract(
    contract_path: str | Path,
    factory_module: ModuleType,
    type_modules: tuple[ModuleType, ...],
) -> dict[str, ContractEntry]:
    """Load and structurally validate a contract for a Tudat factory module.

    Parameters
    ----------
    contract_path : str or pathlib.Path
        JSON contract containing factory names and their property definitions.
    factory_module : types.ModuleType
        Imported module that must expose every factory named by the contract.
    type_modules : tuple[types.ModuleType, ...]
        Root modules searched for enum types used by supported properties.

    Returns
    -------
    dict[str, ContractEntry]
        Validated entries keyed by factory name.

    Raises
    ------
    JSONSettingsValidationError
        If the contract structure, type expressions, defaults, unsupported lists,
        or factory names are invalid.
    """

    document = read_json_object(contract_path, "contract")
    contract: dict[str, ContractEntry] = {}

    for factory_name, raw_entry in document.items():
        entry_path = f"contract.{factory_name}"
        entry = expect_object(raw_entry, entry_path)
        unknown_sections = entry.keys() - _CONTRACT_SECTIONS
        if unknown_sections:
            names = ", ".join(sorted(unknown_sections))
            raise JSONSettingsValidationError(f"{entry_path} contains undeclared sections: {names}")

        properties = expect_object(entry.get("properties"), f"{entry_path}.properties")
        optional = expect_object(entry.get("optional", {}), f"{entry_path}.optional")
        unsupported = entry.get("unsupported", [])
        if (
            not isinstance(unsupported, list)
            or any(not isinstance(name, str) for name in unsupported)
            or len(unsupported) != len(set(unsupported))
        ):
            raise JSONSettingsValidationError(
                f"{entry_path}.unsupported must be an array of unique property names"
            )

        unknown_optional = optional.keys() - properties.keys()
        if unknown_optional:
            names = ", ".join(sorted(unknown_optional))
            raise JSONSettingsValidationError(
                f"{entry_path}.optional contains undeclared properties: {names}"
            )

        unknown_unsupported = set(unsupported) - properties.keys()
        if unknown_unsupported:
            names = ", ".join(sorted(unknown_unsupported))
            raise JSONSettingsValidationError(
                f"{entry_path}.unsupported contains undeclared properties: {names}"
            )

        typed_properties: dict[str, str] = {}
        for property_name, type_expression in properties.items():
            property_path = f"{entry_path}.properties.{property_name}"
            if not isinstance(type_expression, str):
                raise JSONSettingsValidationError(f"{property_path} must be a string")
            # Unsupported inputs retain their intended type in the shared
            # contract even when that type is outside the modules currently
            # understood by this JSON layer.
            pending = [] if property_name in unsupported else [type_expression]
            while pending:
                for alternative in _split_top_level(pending.pop(), "|"):
                    base_type, containers = _parse_type(alternative, property_path)
                    if base_type.startswith("("):
                        pending.extend(_split_top_level(base_type[1:-1], ","))
                    elif base_type not in _BUILTIN_TYPES and "." not in base_type:
                        _find_named_type(base_type, type_modules)
                    for key_type in containers:
                        # Object keys are strings, numbers, or names of an enum's members.
                        if isinstance(key_type, str) and key_type not in {"string", "float", "int"}:
                            if key_type in _BUILTIN_TYPES:
                                raise JSONSettingsValidationError(
                                    f"{property_path} uses unsupported key type {key_type!r}"
                                )
                            _find_named_type(key_type, type_modules)
            typed_properties[property_name] = type_expression

        for property_name, default_value in optional.items():
            # JSON null represents defaults that are None or not finite in
            # Python. Unsupported optional inputs use the Tudat default.
            if property_name not in unsupported and default_value is not None:
                _convert_value(
                    default_value,
                    typed_properties[property_name],
                    f"{entry_path}.optional.{property_name}",
                    type_modules,
                )

        factory = getattr(factory_module, factory_name, None)
        if factory is None or not callable(factory):
            raise JSONSettingsValidationError(
                f"Factory {factory_name!r} is not exposed by {factory_module.__name__}"
            )

        contract[factory_name] = ContractEntry(
            typed_properties,
            optional,
            frozenset(unsupported),
        )

    return contract


_UNKNOWN_DEFAULT = object()


def _default_from_text(text: str) -> Any:
    """Return a default value written in a pybind signature, with an enum member as its name, if it can be read."""

    enum_member = re.fullmatch(r"<\w+\.(\w+): -?\d+>", text)
    if enum_member is not None:
        return enum_member.group(1)
    try:
        default = ast.literal_eval(text)
    except (ValueError, SyntaxError):
        return _UNKNOWN_DEFAULT
    # "..." stands for a default that is not written out; JSON writes tuples as lists
    if default is ...:
        return _UNKNOWN_DEFAULT
    return list(default) if isinstance(default, tuple) else default


def _first_signature(factory: Any, factory_name: str) -> tuple[set[str], dict[str, Any]]:
    """Return the names of all arguments of the first overload of a factory, and the default values by name."""

    try:
        parameters = signature(factory).parameters.values()
    except (TypeError, ValueError):
        # Pybind functions do not always expose an inspectable signature. Their
        # generated first signature is then parsed from the docstring instead.
        documentation = getattr(factory, "__doc__", "") or ""
        prefix = (
            rf"(?:^|\n)\s*1\.\s*{re.escape(factory_name)}"
            if "Overloaded function." in documentation
            else rf"(?:^|\n)\s*{re.escape(factory_name)}"
        )
        match = re.search(
            rf"{prefix}\((.*?)\)\s*->",
            documentation,
            re.DOTALL,
        )
        if match is None:
            raise JSONSettingsValidationError(
                f"Cannot read the exposed signature of factory {factory_name!r}"
            )

        declarations: list[str] = []
        start = 0
        depth = 0
        for index, character in enumerate(match.group(1)):
            if character in "([{<":
                depth += 1
            elif character in ")]}>" and depth:
                depth -= 1
            elif character == "," and depth == 0:
                declarations.append(match.group(1)[start:index])
                start = index + 1
        declarations.append(match.group(1)[start:])

        names: set[str] = set()
        defaults: dict[str, Any] = {}
        for declaration in declarations:
            declaration = declaration.strip()
            if declaration in {"", "*", "/"}:
                continue
            name_match = re.match(r"[A-Za-z_][A-Za-z0-9_]*", declaration)
            if name_match is None:
                raise JSONSettingsValidationError(
                    f"Cannot parse the exposed signature of factory {factory_name!r}"
                )

            names.add(name_match.group())
            depth = 0
            for index, character in enumerate(declaration):
                if character in "([{<":
                    depth += 1
                elif character in ")]}>" and depth:
                    depth -= 1
                elif character == "=" and depth == 0:
                    text = declaration[index + 1 :].strip()
                    defaults[name_match.group()] = _default_from_text(text)
                    break
        return names, defaults

    names = set()
    defaults = {}
    for parameter in parameters:
        if parameter.kind in (Parameter.VAR_POSITIONAL, Parameter.VAR_KEYWORD):
            raise JSONSettingsValidationError(
                f"Factory {factory_name!r} has no finite named-parameter interface"
            )
        if parameter.kind is Parameter.POSITIONAL_ONLY:
            raise JSONSettingsValidationError(
                f"Factory {factory_name!r} exposes positional-only parameters"
            )
        names.add(parameter.name)
        if parameter.default is not Parameter.empty:
            # An enum member is compared by its name, as in the contract
            defaults[parameter.name] = getattr(parameter.default, "name", parameter.default)
    return names, defaults


def validate_contract_against_module(
    contract_path: str | Path,
    factory_module_name: str | None = None,
    type_module_names: Sequence[str] = (),
) -> int:
    """Compare an arbitrary JSON contract with an importable Tudatpy module.

    Parameters
    ----------
    contract_path : str or pathlib.Path
        Contract to validate.
    factory_module_name : str or None, optional
        Fully qualified module exposing the contracted factories. When omitted,
        the module is derived from the contract's location below the packaged
        contract root.
    type_module_names : collections.abc.Sequence[str], optional
        Fully qualified root modules searched for contracted enum types. By
        default, the public dynamics, mathematics, and astrodynamics modules are
        searched.

    Returns
    -------
    int
        Number of factory entries successfully validated.

    Raises
    ------
    JSONSettingsValidationError
        If contract properties, optional markers or default values differ from the
        first exposed factory signature, or structural contract validation fails.
    ModuleNotFoundError
        If a requested module cannot be imported.
    """

    factory_module_name = factory_module_name or module_name_from_contract(contract_path)
    factory_module = import_module(factory_module_name)
    default_type_modules = DEFAULT_TYPE_MODULE_NAMES
    type_modules = tuple(
        import_module(name) for name in (type_module_names or default_type_modules)
    )
    contract = load_contract(contract_path, factory_module, type_modules)
    compare_contract_with_module(contract, factory_module)
    return len(contract)


def compare_contract_with_module(
    contract: dict[str, ContractEntry], factory_module: ModuleType
) -> None:
    """Raise a :class:`JSONSettingsValidationError` if the inputs or defaults in a contract differ from those of the
    functions in a module."""

    for factory_name, entry in contract.items():
        factory = getattr(factory_module, factory_name)
        if isinstance(factory, type):
            unknown = entry.properties.keys() - set(dir(factory))
            if unknown:
                raise JSONSettingsValidationError(
                    f"Class {factory_name!r} has no members {sorted(unknown)}"
                )
            continue
        exposed, defaults = _first_signature(factory, factory_name)
        exposed_optional = defaults.keys()
        contracted = set(entry.properties)
        required = exposed - exposed_optional
        if not required <= contracted or not contracted <= exposed:
            raise JSONSettingsValidationError(
                f"Factory {factory_name!r} properties differ: contract-only "
                f"{sorted(contracted - exposed)}, module-only "
                f"{sorted(required - contracted)}"
            )
        contracted_optional = contracted & exposed_optional
        if set(entry.optional) != contracted_optional:
            raise JSONSettingsValidationError(
                f"Factory {factory_name!r} optional properties differ: "
                f"contract-only {sorted(set(entry.optional) - contracted_optional)}, "
                f"module-only {sorted(contracted_optional - set(entry.optional))}"
            )
        for name, default in entry.optional.items():
            # A null default in the contract leaves the default to Tudat
            if default is not None and defaults[name] not in (default, _UNKNOWN_DEFAULT):
                raise JSONSettingsValidationError(
                    f"Factory {factory_name!r}: the default of {name!r} is {default!r} in the "
                    f"contract, but {defaults[name]!r} in the module"
                )


def validate_all_contracts(contract_root: str | Path = CONTRACT_ROOT) -> int:
    """Validate every JSON contract found below a contract root.

    Parameters
    ----------
    contract_root : str or pathlib.Path, optional
        Directory searched recursively for ``*.json`` contracts. The packaged
        contract directory is used by default.

    Returns
    -------
    int
        Total number of validated factory entries across all discovered files.

    Raises
    ------
    JSONSettingsValidationError
        If any contract is invalid or differs from its corresponding Tudat API.
    ModuleNotFoundError
        If a corresponding factory module cannot be imported.
    """

    total = 0
    for contract_path in sorted(Path(contract_root).rglob("*.json")):
        total += validate_contract_against_module(contract_path)

    from .validator import ENUMS_PATH

    if (
        Path(contract_root).resolve() == CONTRACT_ROOT.resolve()
        and read_json_object(ENUMS_PATH, "enums") != enum_members_from_tudat()
    ):
        raise JSONSettingsValidationError(
            f"{ENUMS_PATH.name} differs from the enums in Tudat; rewrite it with "
            "'python -m tudatpy.json_interface.validate_contract --write-enums'"
        )
    return total


def enum_members_from_tudat() -> dict[str, list[str]]:
    """Return the members of the enums named in the contracts, from Tudat: the content of ``enums.json``, which
    the validator uses to check settings without Tudat.

    Returns
    -------
    dict[str, list[str]]
        Member names by enum name. Classes of workspace objects, such as ``SystemOfBodies``, are left out.
    """

    from .validator import enum_names_in

    type_modules = tuple(import_module(name) for name in DEFAULT_TYPE_MODULE_NAMES)
    names: set[str] = set()
    for contract_path in CONTRACT_ROOT.rglob("*.json"):
        for entry in read_json_object(contract_path, "contract").values():
            unsupported = set(entry.get("unsupported", []))
            for property_name, type_expression in entry["properties"].items():
                if property_name not in unsupported:
                    names |= enum_names_in(type_expression)
    enums = {}
    for name in sorted(names):
        enum = _find_named_type(name, type_modules)
        if hasattr(enum, "__members__"):
            enums[name] = list(enum.__members__)
    return enums


def create_settings_object(
    definition: Any,
    contract: dict[str, ContractEntry],
    factory_module: ModuleType,
    type_modules: tuple[ModuleType, ...],
    path: str,
    contract_root: Path = CONTRACT_ROOT,
    factory_context: Mapping[str, Mapping[str, Any]] | None = None,
) -> Any:
    """Validate one settings definition and invoke its contracted Tudat factory.

    Parameters
    ----------
    definition : Any
        JSON object containing exactly one factory name mapped to its arguments,
        or a bare factory-name string for a zero-argument call. A factory mapped
        to JSON null is also treated as a zero-argument call.
    contract : dict[str, ContractEntry]
        Validated contract entries available at this location in the settings
        tree.
    factory_module : types.ModuleType
        Module exposing the selected Tudat factory.
    type_modules : tuple[types.ModuleType, ...]
        Modules searched for enum members during argument conversion.
    path : str
        Logical settings location included in validation errors.
    contract_root : pathlib.Path, optional
        Root directory used to locate contracts for nested settings properties.
    factory_context : Mapping[str, Mapping[str, Any]] or None, optional
        Runtime-only keyword arguments keyed by qualified or unqualified factory
        name. Context arguments cannot also appear as JSON properties.

    Returns
    -------
    Any
        Tudat settings object returned by the selected factory. Generic test
        factories may return another Python value.

    Raises
    ------
    JSONSettingsValidationError
        If the definition is malformed, names an unknown factory, omits required
        properties, supplies undeclared or unsupported properties, conflicts with
        runtime context, fails conversion, or is rejected by Tudat.
    """

    factory, arguments = prepare_call(
        definition, contract, factory_module, type_modules, path, contract_root, factory_context
    )
    try:
        return factory(**arguments)
    except (TypeError, ValueError) as error:
        raise _RejectedByTudat(f"Tudat rejected {path}.{factory.__name__}: {error}") from error


def prepare_call(
    definition: Any,
    contract: dict[str, ContractEntry],
    factory_module: ModuleType,
    type_modules: tuple[ModuleType, ...],
    path: str,
    contract_root: Path = CONTRACT_ROOT,
    factory_context: Mapping[str, Mapping[str, Any]] | None = None,
) -> tuple[Any, dict[str, Any]]:
    """Return the function named in a settings definition and its converted arguments, without calling it; see
    :func:`create_settings_object`."""

    # A bare factory name is shorthand for a zero-argument invocation.
    if isinstance(definition, str):
        definition = {definition: {}}
    definition = expect_object(definition, path)
    if len(definition) != 1:
        raise JSONSettingsValidationError(f"{path} must contain exactly one settings factory")

    factory_name, arguments = next(iter(definition.items()))
    if factory_name not in contract:
        raise JSONSettingsValidationError(
            f"{path} contains unknown settings factory {factory_name!r}"
        )

    # JSON null is the valid explicit no-arguments spelling. A dangling colon
    # without a value is not JSON and is rejected by the JSON parser itself.
    if arguments is None:
        arguments = {}
    arguments = expect_object(arguments, f"{path}.{factory_name}")
    entry = contract[factory_name]

    qualified_name = f"{factory_module.__name__}.{factory_name}"
    # Runtime-only objects, such as SystemOfBodies, are injected separately and
    # cannot be overridden by an identically named JSON property.
    context_arguments = (factory_context or {}).get(
        qualified_name, (factory_context or {}).get(factory_name, {})
    )

    # A required unsupported property makes the factory unavailable unless the
    # runtime context supplies it. An optional one is accepted only when
    # omitted, so Tudat uses its default.
    supplied_unsupported = arguments.keys() & entry.unsupported
    required_unsupported = entry.unsupported - entry.optional.keys() - context_arguments.keys()
    unsupported = supplied_unsupported | required_unsupported
    if unsupported:
        names = ", ".join(sorted(unsupported))
        raise JSONSettingsValidationError(
            f"{path}.{factory_name} is not yet supported by the JSON interface; "
            f"unsupported properties: {names}"
        )

    missing = (
        entry.properties.keys()
        - entry.optional.keys()
        - arguments.keys()
        - context_arguments.keys()
    )
    if missing:
        names = ", ".join(sorted(missing))
        raise JSONSettingsValidationError(
            f"{path}.{factory_name} is missing required properties: {names}"
        )

    unknown = arguments.keys() - entry.properties.keys()
    if unknown:
        names = ", ".join(sorted(unknown))
        raise JSONSettingsValidationError(
            f"{path}.{factory_name} contains undeclared properties: {names}"
        )

    # Contract defaults are operational: supplied values override them before
    # conversion. Null and unsupported defaults are omitted from the call and
    # consequently delegate to the Tudat factory default.
    values = {**entry.optional, **arguments}
    converted_arguments = {
        name: _convert_value(
            value,
            entry.properties[name],
            f"{path}.{factory_name}.{name}",
            type_modules,
            contract_root,
            factory_context,
        )
        for name, value in values.items()
        if name not in entry.unsupported
        and (value is not None or name not in entry.optional or entry.optional[name] is not None)
    }

    factory = getattr(factory_module, factory_name)
    overlap = converted_arguments.keys() & context_arguments.keys()
    if overlap:
        raise JSONSettingsValidationError(
            f"Context duplicates JSON properties for {qualified_name}: {sorted(overlap)}"
        )
    return factory, {**converted_arguments, **context_arguments}


def module_name_from_contract(contract_path: str | Path) -> str:
    """Derive the owning Tudatpy factory module from a packaged contract path.

    Parameters
    ----------
    contract_path : str or pathlib.Path
        Contract located below ``CONTRACT_ROOT``. Its directory components mirror
        Tudatpy modules; a final settings-family filename need not be a module.

    Returns
    -------
    str
        Longest importable fully qualified module name represented by the path.

    Raises
    ------
    ValueError
        If the contract is outside the packaged contract root.
    JSONSettingsValidationError
        If no path prefix corresponds to an importable Tudatpy module.
    ModuleNotFoundError
        If importing a candidate fails because one of its own dependencies is
        missing rather than because the candidate module does not exist.
    """

    relative = Path(contract_path).resolve().relative_to(CONTRACT_ROOT.resolve())
    parts = relative.with_suffix("").parts
    # The contract tree mirrors the Tudatpy API. Contract filenames may name a
    # settings family below the module that owns its factories. Choose the
    # longest importable module prefix.
    for length in range(len(parts), 0, -1):
        candidate = "tudatpy." + ".".join(parts[:length])
        try:
            import_module(candidate)
        except ModuleNotFoundError as error:
            if error.name != candidate:
                raise
        else:
            return candidate
    raise JSONSettingsValidationError(f"No Tudatpy module corresponds to {contract_path}")


def _convert_settings_tree(
    value: Any,
    contract: dict[str, ContractEntry],
    factory_module: ModuleType,
    type_modules: tuple[ModuleType, ...],
    path: str,
    factory_expected: bool = False,
    factory_context: Mapping[str, Mapping[str, Any]] | None = None,
) -> Any:
    """Convert all settings factories in nested objects and lists, keeping the objects and lists themselves.
    ``factory_expected`` is true for list items, which must be factories."""

    if isinstance(value, list):
        # Lists in settings trees contain factory definitions, such as the
        # accelerations exerted by one body or dependent variables to save.
        return [
            _convert_settings_tree(
                item,
                contract,
                factory_module,
                type_modules,
                f"{path}[{index}]",
                True,
                factory_context,
            )
            for index, item in enumerate(value)
        ]
    if factory_expected or isinstance(value, str):
        return create_settings_object(
            value,
            contract,
            factory_module,
            type_modules,
            path,
            factory_context=factory_context,
        )
    if not isinstance(value, dict):
        return value
    if len(value) == 1 and next(iter(value)) in contract:
        # A recognized one-key object is a factory invocation. Other mappings
        # are structural dictionaries whose values are searched recursively.
        return create_settings_object(
            value,
            contract,
            factory_module,
            type_modules,
            path,
            factory_context=factory_context,
        )
    return {
        key: _convert_settings_tree(
            item,
            contract,
            factory_module,
            type_modules,
            f"{path}.{key}",
            factory_context=factory_context,
        )
        for key, item in value.items()
    }


def load_settings(
    settings_path: str | Path,
    contract_path: str | Path,
    module_name: str | None = None,
    factory_context: Mapping[str, Mapping[str, Any]] | None = None,
    workspace: Mapping[str, Any] | None = None,
) -> Any:
    """Resolve a JSON document and construct settings using an arbitrary contract.

    Parameters
    ----------
    settings_path : str or pathlib.Path
        Root settings JSON document. Relative ``$ref`` objects are resolved before
        contract conversion begins.
    contract_path : str or pathlib.Path
        Contract defining the permitted factory names, arguments, types, defaults,
        and unsupported inputs.
    module_name : str or None, optional
        Fully qualified module exposing the contracted factories. When omitted,
        it is derived from ``contract_path``.
    factory_context : Mapping[str, Mapping[str, Any]] or None, optional
        Runtime-only keyword arguments to inject into selected factories.
    workspace : Mapping[str, Any] or None, optional
        Values and objects, such as a system of bodies, to which the document refers
        as ``${name}``. A reference to any other name is an error.

    Returns
    -------
    Any
        Converted settings object or structural tree of settings objects matching
        the outer shape of the input document.

    Raises
    ------
    JSONSettingsValidationError
        If reading, reference resolution, contract loading, value conversion, or
        Tudat factory invocation fails.
    ModuleNotFoundError
        If the selected factory module cannot be imported.
    """

    factory_module = import_module(module_name or module_name_from_contract(contract_path))
    type_modules = tuple(import_module(name) for name in DEFAULT_TYPE_MODULE_NAMES)
    contract = load_contract(contract_path, factory_module, type_modules)
    # Unlike contracts, settings documents need not have an object root. A
    # bare factory-name string is the universal shorthand for invoking a
    # factory without explicitly supplied arguments.
    document = read_json_document(settings_path)
    document = substitute_variables(document, dict(workspace or {}), "settings", strict=True)
    return _convert_settings_tree(
        document,
        contract,
        factory_module,
        type_modules,
        "settings",
        factory_context=factory_context,
    )


def convert_settings(
    value: Any,
    type_expression: str,
    path: str = "settings",
) -> Any:
    """Convert an already-read JSON value to the type named by a contract type expression.

    Parameters
    ----------
    value : Any
        JSON value, with ``$ref`` objects already resolved.
    type_expression : str
        Contract type expression, such as
        ``"dynamics.environment_setup.body_list_settings"`` or
        ``"estimation.observable_models_setup.model_settings[]"``.
    path : str, optional
        Logical location of ``value`` used in validation errors.

    Returns
    -------
    Any
        Converted value.

    Raises
    ------
    JSONSettingsValidationError
        If the value does not match the type expression or a factory rejects it.
    """

    type_modules = tuple(import_module(name) for name in DEFAULT_TYPE_MODULE_NAMES)
    return _convert_value(value, type_expression, path, type_modules)
