"""Download the Mars Express kernel of the original example from the tudatpy-examples repository, if it is not there
yet."""

import urllib.request
from pathlib import Path

kernel = "ORMM_T19_031222180906_00052.BSP"
if not Path(kernel).exists():
    urllib.request.urlretrieve(
        "https://raw.githubusercontent.com/tudat-team/tudatpy-examples/master/estimation/" + kernel,
        kernel,
    )
