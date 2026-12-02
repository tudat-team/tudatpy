"""Download the two kernels of the original example (its ../kernels/) from the tudatpy-examples repository into
kernels/, if they are not there yet."""

import urllib.request
from pathlib import Path

for kernel in ("kernels/kernel_juice.bsp", "kernels/kernel_noe.bsp"):
    if not Path(kernel).exists():
        Path(kernel).parent.mkdir(exist_ok=True)
        urllib.request.urlretrieve(
            "https://raw.githubusercontent.com/tudat-team/tudatpy-examples/master/" + kernel, kernel
        )
