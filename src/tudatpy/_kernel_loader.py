# Copyright 2025 - Tudat Development Team
# This file is part of tudatpy.
"""Adds a report to a failure to load the compiled kernel (issue #746).

On Windows, "DLL load failed while importing kernel" names neither the DLL nor the function that
failed. ``_KernelLoadReport``, placed in sys.meta_path just before the path finder, acts only on
tudatpy.kernel: the path finder finds the kernel, and if loading it raises an ImportError, the
report of tudatpy._dll_report is added to the message. Once the kernel is loaded, Python no
longer asks this finder.
"""

import sys
from importlib.machinery import PathFinder


class _KernelLoadReport:
    """Meta path finder that adds the report of tudatpy._dll_report to a failure to load
    tudatpy.kernel."""

    @staticmethod
    def find_spec(name, path, target=None):
        if name != "tudatpy.kernel":
            return None
        spec = PathFinder.find_spec(name, path)
        if spec is None or spec.loader is None:  # left to the path finder
            return None
        create_module = spec.loader.create_module

        def create_module_with_report(spec):
            try:
                return create_module(spec)
            except ImportError as error:
                if type(error) is not ImportError:  # such as a missing Python module
                    raise
                try:
                    from ._dll_report import report

                    details = report()
                except Exception as report_error:
                    details = f"tudatpy._dll_report failed: {report_error!r}"
                # The original message starts the new one, so its traceback is not repeated
                raise ImportError(
                    f"{error}\n\n{details}", name=error.name, path=error.path
                ) from None

        spec.loader.create_module = create_module_with_report
        return spec


if PathFinder in sys.meta_path:
    sys.meta_path.insert(sys.meta_path.index(PathFinder), _KernelLoadReport)
