"""Check JSON setups and model definitions (settings) against their contracts, without Tudat.

The validator only needs the contracts and the list of enum members in ``enums.json``; it imports no Tudat
module and creates no settings. It reports all problems found, each with its location:

- unknown settings factories;
- missing required properties and undeclared properties;
- properties that cannot be given in JSON (``unsupported`` in the contract);
- values of the wrong type, arrays of the wrong length, and dictionary keys of the wrong type;
- unknown enum members.

A string ``${name}`` stands for a value that is only inserted later and is accepted for any type. Settings that are
repeated with ``$for_each`` are checked once, as a list with one entry.

For a complete setup (:func:`validate_setup`), the steps are checked as well: their names and inputs, and whether
every ``${name}`` is a variable or the result of an earlier step, of the right type.
"""

from __future__ import annotations

import json
import re
from functools import cache
from itertools import zip_longest
from pathlib import Path
from typing import Any, Collection

from ._contract import (
    CONTRACT_ROOT,
    _VARIABLE_PATTERN,
    JSONSettingsValidationError,
    _parse_type,
    _split_top_level,
    is_class_contract,
    read_json_document,
    substitute_variables,
)

ENUMS_PATH = Path(__file__).parent / "enums.json"


def validate_setup(setup_path: str | Path) -> None:
    """Check a complete setup, with all files that it refers to, without running it.

    Parameters
    ----------
    setup_path : str or pathlib.Path
        Setup file, see :func:`~tudatpy.json_interface.run_setup`.

    Raises
    ------
    JSONSettingsValidationError
        If a file cannot be read as JSON, or listing all problems found in the setup.
    """

    document = read_json_document(setup_path)
    sections = {"steps": list, "variables": dict, "custom_steps": dict}
    if (
        not isinstance(document, dict)
        or "steps" not in document
        or not document.keys() <= sections.keys()
        or any(not isinstance(value, sections[key]) for key, value in document.items())
        or "custom_steps" in document
        and document["custom_steps"].keys() != {"module", "contract"}
    ):
        raise JSONSettingsValidationError(
            "setup must contain a 'steps' array and optionally a 'variables' object and a "
            "'custom_steps' object with the file names 'module' and 'contract'"
        )
    contract = _read(CONTRACT_ROOT / "json_interface" / "runner.json")
    if "custom_steps" in document:
        custom = read_json_document(Path(setup_path).parent / document["custom_steps"]["contract"])
        clashes = contract.keys() & custom.keys()
        if clashes:
            raise JSONSettingsValidationError(
                f"custom steps {sorted(clashes)} have the names of built-in steps"
            )
        contract = contract | custom
    variables = document.get("variables", {})
    _raise_problems(
        _check_steps(substitute_variables(document["steps"], variables), variables, contract)
    )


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

    _raise_problems(find_settings_problems(value, type_expression, path, supplied))


def _raise_problems(problems: list[str]) -> None:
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
}


def _check_steps(
    steps: list[Any], variables: dict[str, Any], contract: dict[str, Any]
) -> list[str]:
    """Return the problems of all steps, with the variables already inserted."""

    problems: list[str] = []
    results: dict[str, str | None] = {}  # Type of each result so far, None if it is not known
    for index, step in enumerate(steps):
        path = f"steps[{index}]"
        step = {step: {}} if isinstance(step, str) else step
        if not isinstance(step, dict) or len(step) != 1:
            problems.append(f"{path} must contain exactly one step")
            continue
        ((name, inputs),) = step.items()
        path, entry, inputs = f"{path}.{name}", contract.get(name), inputs or {}
        if not isinstance(inputs, dict):
            problems.append(f"{path} must be an object")
            continue
        outputs = inputs.get("output", [])
        outputs = outputs if isinstance(outputs, list) else [outputs]
        inputs = {key: value for key, value in inputs.items() if key != "output"}
        if entry is None:
            problems.append(f"{path} is not a step")
            entry = {"properties": dict.fromkeys(inputs, "any")}
        problems += [
            f"{path} uses ${{{used}}}, which is not a variable or the result of an earlier step"
            for used in sorted(_names_used(inputs) - results.keys())
        ]
        problems += _check_inputs(inputs, entry, path)
        for key, value in inputs.items():
            used = _VARIABLE_PATTERN.fullmatch(value) if isinstance(value, str) else None
            given = results.get(used.group(1)) if used else None
            accepted = re.findall(r"[\w.]+", entry["properties"].get(key, "any"))
            if given and "any" not in accepted and re.match(r"\w+", given).group() not in accepted:
                problems.append(
                    f"{path}.{key} must be of type {accepted[0]}, but {value} is {given}"
                )

        returned = entry.get("returns")
        if outputs and returned is not None and len(outputs) != len(returned):
            problems.append(
                f"{path} returns {len(returned)} result(s) ({', '.join(returned)}), but its output "
                f"names {len(outputs)}"
            )
        for output, type_expression in zip_longest(outputs, (returned or {}).values()):
            if output is None:
                continue
            if not isinstance(output, str) or output in results or output in variables:
                problems.append(f"{path}.output must be a new name, got {output!r}")
            else:
                results[output] = type_expression
    return problems


def _names_used(value: Any) -> set[str]:
    """Return the names of all ``${name}`` in a JSON value."""

    if isinstance(value, str):
        return set(_VARIABLE_PATTERN.findall(value))
    if isinstance(value, list):
        return set().union(*map(_names_used, value))
    if not isinstance(value, dict):
        return set()
    if "$for_each" in value:
        # The settings also use the names in the entries, which may be the result of a step
        entries = value["$for_each"]
        if isinstance(entries, str):
            return _names_used(entries)
        names = {name for entry in entries for name in entry}
        return _names_used(entries) | (_names_used(value.get("settings")) - names)
    return set().union(*map(_names_used, value), *map(_names_used, value.values()))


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
    if is_class_contract(type_name):
        if not isinstance(value, dict):
            return [f"{path} must be an object, got {json.dumps(value)}"]
        contract_path = CONTRACT_ROOT.joinpath(*type_name.split(".")).with_suffix(".json")
        members = _read(contract_path)[contract_path.stem]["properties"]
        return _check_inputs(
            value, {"properties": members, "optional": dict.fromkeys(members)}, path
        )
    if "." in type_name:
        return _check_factory(value, type_name, path, supplied)
    if type_name not in _read(ENUMS_PATH):
        return [
            f"{path} must be an object of type {type_name} from the workspace, given as ${{name}}"
        ]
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
    return _check_inputs(arguments, entry, path, supplied)


def _check_inputs(
    arguments: dict[str, Any], entry: dict[str, Any], path: str, supplied=frozenset()
) -> list[str]:
    """Return the problems of the inputs of a settings factory or step with the given contract entry."""

    properties, optional = entry["properties"], entry.get("optional", {})
    unsupported = set(entry.get("unsupported", []))
    required = properties.keys() - optional.keys() - supplied
    checks = {
        "contains undeclared properties": arguments.keys() - properties.keys(),
        "contains properties that cannot be given in JSON": arguments.keys() & unsupported,
        "is missing required properties": required - unsupported - arguments.keys(),
        "needs properties that cannot be given in JSON": required & unsupported,
    }
    problems = [
        f"{path} {check}: {', '.join(sorted(names))}" for check, names in checks.items() if names
    ]
    supplied_by_step = entry.get("supplied", {})
    for name, value in arguments.items():
        # Null may be given for an input that is null by default
        may_be_null = name in optional and optional[name] is None
        if name not in properties or value is None and may_be_null:
            continue
        # Only the outer factories have properties supplied when they are created
        inner = supplied_by_step.get(name, [])
        inner = inner + supplied_by_step.get(f"{name}{{}}", []) * isinstance(value, dict)
        problems += _check_value(value, properties[name], f"{path}.{name}", frozenset(inner))
    return problems
