# Copyright 2025 - Tudat Development Team
# This file is part of tudatpy.
"""Report on loading the compiled kernel, for errors such as the Windows error
"DLL load failed while importing kernel" (issue #746). tudatpy._kernel_loader adds this report
to such an error. Print it with ``python -m tudatpy._dll_report``, which does not import the
kernel."""

import collections
import json
import os
import platform
import struct
import sys
from importlib import metadata
from importlib.machinery import PathFinder

from . import __version__

# Conda packages that provide the kernel and the libraries it loads, or other copies of these
_PACKAGES = (
    "python",
    "vc14_runtime",
    "vs2015_runtime",
    "ucrt",
    "libstdcxx",
    "libstdcxx-ng",
    "libgcc",
    "libgcc-ng",
    "libcxx",
    "cspice",
    "nrlmsise-00",
    "tudatpy",
    "spiceypy",
)

# LoadLibraryExW flags with which Python loads extension modules: first the directory of the
# module, then the default directories (python.exe directory, os.add_dll_directory and conda
# directories, System32)
_SEARCH_DLL_LOAD_DIR = 0x100
_SEARCH_DEFAULT_DIRS = 0x1000

# SetErrorMode flag with which Python loads extension modules: no message box on a failure
_SEM_FAILCRITICALERRORS = 0x1


def report():
    """Return the report as text."""
    lines = ["Report on loading tudatpy.kernel (python -m tudatpy._dll_report):"]
    # A part that fails keeps the lines it added and leaves the other parts
    for part in (_add_interpreter, _add_kernel, _add_conda_packages, _add_other_packages):
        try:
            part(lines)
        except Exception as error:
            lines.append(f"{part.__name__} failed: {error!r}")
    return "\n".join(lines)


def _add_interpreter(lines):
    """Add the Python interpreter, the operating system and the tudatpy installation."""
    if os.name == "nt":  # not platform.platform(), whose WMI queries can be slow or fail
        version = sys.getwindowsversion()
        system = f"Windows {version.major}.{version.minor}.{version.build}"
    else:
        system = platform.platform()
    lines.append(f"Python {sys.version} on {system}")
    lines.append(f"executable: {sys.executable}")
    lines.append(f"sys.prefix: {sys.prefix}, CONDA_PREFIX: {os.environ.get('CONDA_PREFIX')}")
    lines.append(f"tudatpy {__version__} in {os.path.dirname(__file__)}")


def _add_kernel(lines):
    """Add the kernel file and, on Windows, the result of loading it and each DLL it imports
    with the search of the Python import system, and the imported functions missing from these."""
    spec = PathFinder.find_spec("tudatpy.kernel", sys.modules[__package__].__path__)
    if spec is None or spec.origin is None:
        lines.append("kernel: not found")
        return
    lines.append(f"kernel: {spec.origin}, {os.path.getsize(spec.origin)} bytes")
    if os.name != "nt":
        return
    import winreg

    try:
        key = r"SYSTEM\CurrentControlSet\Control\CI\Policy"
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, key) as policy:
            state = winreg.QueryValueEx(policy, "VerifiedAndReputablePolicyState")[0]
    except OSError:
        state = "not set"
    lines.append(f"Smart App Control (0 off, 1 on, 2 evaluation): {state}")

    import ctypes  # here, not at the top: ctypes needs a DLL of its own (libffi), which can fail

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.LoadLibraryExW.argtypes = (ctypes.c_wchar_p, ctypes.c_void_p, ctypes.c_uint32)
    kernel32.LoadLibraryExW.restype = ctypes.c_void_p
    kernel32.GetModuleHandleW.argtypes = (ctypes.c_wchar_p,)
    kernel32.GetModuleHandleW.restype = ctypes.c_void_p
    kernel32.GetModuleFileNameW.argtypes = (ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_uint32)
    kernel32.GetProcAddress.argtypes = (ctypes.c_void_p, ctypes.c_char_p)
    kernel32.GetProcAddress.restype = ctypes.c_void_p
    kernel32.FreeLibrary.argtypes = (ctypes.c_void_p,)
    kernel32.SetErrorMode.argtypes = (ctypes.c_uint32,)
    kernel32.SetErrorMode.restype = ctypes.c_uint32

    # Windows unloads what a failed load loaded, so a DLL that is loaded before the kernel is
    # loaded here was loaded by something else, and the kernel uses that copy whatever its path
    imports = _imports(spec.origin)
    loaded = {dll: kernel32.GetModuleHandleW(dll) for dll in imports}
    kernel_directory = os.path.dirname(spec.origin)
    error_mode = kernel32.SetErrorMode(_SEM_FAILCRITICALERRORS)
    try:
        handle, result = _load(kernel32, spec.origin, _SEARCH_DLL_LOAD_DIR | _SEARCH_DEFAULT_DIRS)
        if handle:
            kernel32.FreeLibrary(handle)
        lines.append(f"loading the kernel by its full path: {result}")

        path = ctypes.create_unicode_buffer(32768)
        for dll, functions in imports.items():
            handle, result = loaded[dll], "already loaded"
            if not handle:
                # Python searches the directory of the kernel first
                local = os.path.join(kernel_directory, dll)
                if os.path.isfile(local):
                    flags = _SEARCH_DLL_LOAD_DIR | _SEARCH_DEFAULT_DIRS
                    handle, result = _load(kernel32, local, flags)
                else:
                    handle, result = _load(kernel32, dll, _SEARCH_DEFAULT_DIRS)
            if handle:
                missing = [f.decode() for f in functions if not kernel32.GetProcAddress(handle, f)]
                kernel32.GetModuleFileNameW(handle, path, len(path))
                if not loaded[dll]:
                    kernel32.FreeLibrary(handle)
                if not missing and dll.lower().startswith("api-ms-win-"):
                    continue  # Windows API sets resolve to system DLLs: listed only on a problem
                result += f" from {path.value}"
                if missing:
                    result += f", {len(missing)} of {len(functions)} imported functions missing: "
                    result += ", ".join(missing[:5])
            lines.append(f"  {dll}: {result}")
    finally:
        kernel32.SetErrorMode(error_mode)


def _load(kernel32, name, flags):
    """Load a DLL; return its handle and "loads", or None and the Windows error."""
    import ctypes

    handle = kernel32.LoadLibraryExW(name, None, flags)
    if handle:
        return handle, "loads"
    code = ctypes.get_last_error()
    return None, f"Windows error {code}: {ctypes.FormatError(code).strip()}"


def _imports(path):
    """Return the names of the DLLs and functions imported by a 64-bit PE file."""
    with open(path, "rb") as file:
        data = file.read()
    header = struct.unpack_from("<I", data, 0x3C)[0]
    section_count, optional_header_size = struct.unpack_from("<H12xH", data, header + 6)
    # Address of the import directory, the second entry of the PE32+ data directories
    import_address = struct.unpack_from("<I", data, header + 24 + 120)[0]
    sections = [
        struct.unpack_from("<8x4I", data, header + 24 + optional_header_size + 40 * index)
        for index in range(section_count)
    ]
    imports = {}
    descriptor = _file_offset(sections, import_address)
    while True:
        lookup, _, _, name, thunks = struct.unpack_from("<5I", data, descriptor)
        if not name:
            return imports
        functions = []
        entry = _file_offset(sections, lookup or thunks)
        while thunk := struct.unpack_from("<Q", data, entry)[0]:
            if not thunk >> 63:  # imported by name, not by ordinal
                start = _file_offset(sections, thunk) + 2
                functions.append(data[start : data.index(b"\0", start)])
            entry += 8
        start = _file_offset(sections, name)
        imports[data[start : data.index(b"\0", start)].decode()] = functions
        descriptor += 20


def _file_offset(sections, address):
    """Return the file offset of a relative virtual address in a PE file."""
    for size, start, _, offset in sections:
        if start <= address < start + size:
            return offset + address - start
    raise ValueError(f"address {address:#x} outside the sections")


def _add_conda_packages(lines):
    """Add the conda packages relevant to the kernel and the number of packages per channel."""
    lines.append("conda packages in sys.prefix:")
    channels = collections.Counter()
    folder = os.path.join(sys.prefix, "conda-meta")
    for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        if not name.endswith(".json"):
            continue
        # A file that cannot be read, for example after an interrupted install, is listed
        try:
            with open(os.path.join(folder, name), encoding="utf-8") as file:
                package = json.load(file)
            # Channel URL without the platform subdirectory and the file name
            channel = (package.get("url") or "unknown").rsplit("/", 2)[0]
            channels[channel] += 1
            if package["name"] in _PACKAGES:
                lines.append(
                    f"  {package['name']} {package['version']} {package['build']} {channel}"
                )
        except Exception as error:
            lines.append(f"  {name}: {error!r}")
    counts = ", ".join(f"{channel} {count}" for channel, count in channels.most_common())
    lines.append(f"conda packages per channel: {counts or 'none'}")


def _add_other_packages(lines):
    """Add the distributions installed by pip or other tools than conda."""
    names = []
    for distribution in metadata.distributions():
        installer = (distribution.read_text("INSTALLER") or "").strip()
        if installer not in ("", "conda"):
            names.append(f"{distribution.metadata['Name']} ({installer})")
    lines.append(f"installed by other tools than conda: {', '.join(sorted(names)) or 'none'}")


if __name__ == "__main__":
    # Paths with characters outside the code page of a redirected output are escaped
    sys.stdout.reconfigure(errors="backslashreplace")
    print(report())
