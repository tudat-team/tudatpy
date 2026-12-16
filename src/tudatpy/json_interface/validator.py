"""Check JSON model definitions (settings) against their contracts, without Tudat.

The validator only needs the contracts and the list of enum members in ``enums.json``; it imports no Tudat
module and creates no settings. It reports all problems found, each with its location:

- unknown settings factories;
- missing required properties and undeclared properties;
- properties that cannot be given in JSON (``unsupported`` in the contract);
- values of the wrong type, arrays of the wrong length, and dictionary keys of the wrong type;
- unknown enum members.

A string ``${name}`` stands for a value that is only inserted later and is accepted for any type. Settings that are
repeated with ``$for_each`` are checked once, as a list with one entry.
"""

from __future__ import annotations

import json
import re
from functools import cache
from pathlib import Path
from typing import Any, Collection

from ._contract import (
    CONTRACT_ROOT,
    _VARIABLE_PATTERN,
    JSONSettingsValidationError,
    _parse_type,
    _split_top_level,
    read_json_document,
)

ENUMS_PATH = Path(__file__).parent / "enums.json"


def validate_settings_file(
    settings_path: str | Path, type_expression: str, supplied: Collection[str] = ()
) -> None:
    """Check a JSON settings file, with its ``$ref`` files, against a contract type.

    Parameters
    ----------
    settings_path : str or pathlib.Path
        JSON settings file.
    type_expression : str
        Contract type of the settings, such as ``"dynamics.environment_setup.body_list_settings"`` or
        ``"dynamics.propagation_setup.acceleration[]{}{}"`` for acceleration settings by body.
    supplied : Collection[str], optional
        Properties of the outer settings factories that are supplied when the settings are created, and are
        therefore not required in the file (for instance the ``link_ends`` of observation models created for
        each link in the data).

    Raises
    ------
    JSONSettingsValidationError
        If the file cannot be read as JSON, or listing all problems found in the settings.
    """

    validate_settings(read_json_document(settings_path), type_expression, "settings", supplied)


def validate_settings(
    value: Any, type_expression: str, path: str = "settings", supplied: Collection[str] = ()
) -> None:
    """Check a JSON value, with ``$ref`` objects resolved, against a contract type, and raise a
    :class:`JSONSettingsValidationError` listing all problems found; see :func:`validate_settings_file`.
    ``path`` is the location of the value used in the messages."""

    problems = find_settings_problems(value, type_expression, path, supplied)
    if problems:
        raise JSONSettingsValidationError(
            f"{len(problems)} problem(s) found:\n"
            + "\n".join(f"- {problem}" for problem in problems)
        )


def find_settings_problems(
    value: Any, type_expression: str, path: str = "settings", supplied: Collection[str] = ()
) -> list[str]:
    """Return all problems of a JSON value, with ``$ref`` objects resolved, against a contract type, each as a
    message starting with its location; see :func:`validate_settings_file`."""

    return _check_value(value, type_expression, path, frozenset(supplied))


def enum_names_in(type_expression: str) -> set[str]:
    """Return the names of the enums in a contract type expression."""

    # Other names are built-in types, contracts (with dots) and array lengths
    names = set(re.findall(r"[\w.]+", type_expression))
    return {name for name in names if not name.isdigit() and "." not in name} - _CHECKS.keys()


@cache
def _read(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


_CHECKS = {
    "int": lambda value: type(value) is int,
    "float": _is_number,
    "bool": lambda value: type(value) is bool,
    "string": lambda value: isinstance(value, str),
    "complex": lambda value: isinstance(value, list)
    and len(value) == 2
    and all(map(_is_number, value)),
    "null": lambda value: value is None,
    "any": lambda value: True,
    "json_object": lambda value: True,
}


def _check_value(value: Any, type_expression: str, path: str, supplied=frozenset()) -> list[str]:
    if isinstance(value, str) and _VARIABLE_PATTERN.fullmatch(value):
        return []
    if isinstance(value, dict) and "$for_each" in value:
        value = [value.get("settings")]
    alternatives = _split_top_level(type_expression, "|")
    if len(alternatives) > 1:
        problems = [
            _check_value(value, alternative, path, supplied) for alternative in alternatives
        ]
        # Report the problems of the alternative that the value matches at its own level (such as the
        # contract containing its factory), if any; they are then all inside the value.
        matching = [found for found in problems if not any(p.startswith(f"{path} ") for p in found)]
        if matching:
            return min(matching, key=len)
        return [f"{path} does not match {type_expression!r}: " + "; ".join(sum(problems, []))]

    base_type, containers = _parse_type(type_expression, path)
    if not containers:
        return _check_scalar(value, base_type, path, supplied)
    outer = containers[-1]
    inner_type = type_expression[: type_expression.rfind("{" if isinstance(outer, str) else "[")]
    if isinstance(outer, str):
        if not isinstance(value, dict):
            return [f"{path} must be an object, got {json.dumps(value)}"]
        return [
            problem
            for key, item in value.items()
            for problem in _check_key(key, outer, f"{path}.{key}")
            + _check_value(item, inner_type, f"{path}.{key}", supplied)
        ]
    if not isinstance(value, list):
        # A variable-length array with one entry may be given as that entry
        if outer is None:
            return _check_value(value, inner_type, path, supplied)
        return [f"{path} must be an array, got {json.dumps(value)}"]
    problems = [f"{path} must contain {outer} elements, got {len(value)}"]
    problems = problems if outer not in (None, len(value)) else []
    for index, item in enumerate(value):
        problems += _check_value(item, inner_type, f"{path}[{index}]", supplied)
    return problems


def _check_key(key: str, key_type: str, path: str) -> list[str]:
    if _VARIABLE_PATTERN.search(key):
        return []
    try:
        # Keys are strings in JSON; numeric keys are written as numbers
        key = json.loads(key) if key_type in {"int", "float"} else key
    except ValueError:
        pass
    return _check_scalar(key, key_type, f"{path} (key)")


def _check_scalar(value: Any, type_name: str, path: str, supplied=frozenset()) -> list[str]:
    if type_name in _CHECKS:
        if _CHECKS[type_name](value):
            return []
        return [f"{path} must be of type {type_name}, got {json.dumps(value)}"]
    if type_name.startswith("("):
        entry_types = _split_top_level(type_name[1:-1], ",")
        if len(entry_types) == 1:
            # Parentheses around one type only group it, as in "(A|B)[]"
            return _check_value(value, entry_types[0], path, supplied)
        if not isinstance(value, list) or len(value) != len(entry_types):
            return [f"{path} must be an array with {len(entry_types)} entries for {type_name}"]
        return [
            problem
            for index, (item, entry_type) in enumerate(zip(value, entry_types))
            for problem in _check_value(item, entry_type, f"{path}[{index}]", supplied)
        ]
    if "." in type_name:
        return _check_factory(value, type_name, path, supplied)
    if type_name not in _read(ENUMS_PATH):
        return [f"{path} must be a {type_name} from the workspace, given as ${{name}}"]
    if value not in _read(ENUMS_PATH)[type_name]:
        return [f"{path} contains unknown {type_name} member {value!r}"]
    return []


def _check_factory(
    definition: Any, type_name: str, path: str, supplied: frozenset[str]
) -> list[str]:
    contract = _read(CONTRACT_ROOT.joinpath(*type_name.split(".")).with_suffix(".json"))
    if isinstance(definition, str):
        definition = {definition: {}}
    if not isinstance(definition, dict) or len(definition) != 1:
        return [f"{path} must contain exactly one settings factory"]
    ((factory_name, arguments),) = definition.items()
    if factory_name not in contract:
        return [f"{path} contains unknown settings factory {factory_name!r}"]
    arguments, entry, path = arguments or {}, contract[factory_name], f"{path}.{factory_name}"
    if not isinstance(arguments, dict):
        return [f"{path} must be an object"]

    properties, unsupported = entry["properties"], set(entry.get("unsupported", []))
    required = properties.keys() - entry.get("optional", {}).keys() - unsupported - supplied
    checks = {
        "contains undeclared properties": arguments.keys() - properties.keys(),
        "contains properties that cannot be given in JSON": arguments.keys() & unsupported,
        "is missing required properties": required - arguments.keys(),
    }
    problems = [
        f"{path} {check}: {', '.join(sorted(names))}" for check, names in checks.items() if names
    ]
    # Only the outer factories have properties supplied when they are created
    for name in [name for name in arguments if name in properties]:
        problems += _check_value(arguments[name], properties[name], f"{path}.{name}")
    return problems
