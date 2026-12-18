"""Check the report added to a failure to load the kernel (issue #746)."""

import importlib.machinery
import importlib.util

import pytest

from tudatpy._kernel_loader import _KernelLoadReport


def test_kernel_load_report(tmp_path):
    """Verify that a kernel that fails to load raises an ImportError with the original message,
    followed by a report on the installed kernel in which no part fails."""
    (tmp_path / ("kernel" + importlib.machinery.EXTENSION_SUFFIXES[0])).touch()
    spec = _KernelLoadReport.find_spec("tudatpy.kernel", [str(tmp_path)])
    with pytest.raises(ImportError) as error:
        importlib.util.module_from_spec(spec)
    message, report = str(error.value).split("\n\n", 1)
    assert type(error.value) is ImportError
    assert message == str(error.value.__context__)
    assert report.startswith("Report on loading tudatpy.kernel")
    for problem in (" failed: ", "Windows error", "functions missing"):
        assert problem not in report
