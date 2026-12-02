"""Pre-processing for setup.json (run once): the input files in data/.

    python preprocess.py [--mirror DIRECTORY]

The PDS Juno gravity science files (jnogrv_1001) and the NAIF kernels are linked from a local directory tree
containing them (--mirror), or downloaded; the generic text kernels are linked from the Tudat resources.
"""

import argparse
import ssl
import urllib.request
from pathlib import Path

from tudatpy.data_input import resource_paths

HERE = Path(__file__).parent
DATA = HERE / "data"

PDS = "https://atmos.nmsu.edu/PDS/data/jnogrv_1001/"
NAIF = "https://naif.jpl.nasa.gov/pub/naif/"
ODF_FILES = {
    3: ("GRV_JUGR_2016346_1050M25MC001V01.ODF", "GRV_JUGR_2016346_1740XMMMC005V01.ODF"),
    6: ("GRV_JUGR_2017138_2346M25MC001V01.ODF", "GRV_JUGR_2017139_1621XMMMC005V01.ODF"),
}
AMC_FILES = {3: "GRV_JUGR_2016346_2016346_01_V01.AMC", 6: "GRV_JUGR_2017139_2017139_01_V03.AMC"}
MEDIA_FILES = ("GRV_JUGR_2016336_2017001_V01", "GRV_JUGR_2017121_2017152_V01")
CK_FILES = (
    "juno_sc_rec_161210_161211_v01.bc",
    "juno_sc_rec_161211_161217_v01.bc",
    "juno_sc_rec_161218_161224_v01.bc",
    "juno_sc_rec_161225_161231_v01.bc",
    "juno_sc_rec_170101_170107_v01.bc",
    "juno_sc_rec_170108_170114_v01.bc",
    "juno_sc_rec_170115_170121_v01.bc",
    "juno_sc_rec_170122_170128_v01.bc",
    "juno_sc_rec_170129_170204_v01.bc",
    "juno_sc_rec_170514_170520_v01.bc",
    "juno_sc_rec_170518_170518_v01.bc",
    "juno_sc_rec_170518_170519_v02.bc",
)
INPUT_FILES = {
    **{f"odf/{name}": f"{PDS}DATA/ODF/{name}" for names in ODF_FILES.values() for name in names},
    **{f"amc/{name}": f"{PDS}ANCILLARY/AMC/{name}" for name in AMC_FILES.values()},
    **{f"tro/{name}.TRO": f"{PDS}ANCILLARY/TRO/{name}.TRO" for name in MEDIA_FILES},
    **{f"ion/{name}.ION": f"{PDS}ANCILLARY/ION/{name}.ION" for name in MEDIA_FILES},
    **{f"kernels/ck/{name}": f"{NAIF}JUNO/kernels/ck/{name}" for name in CK_FILES},
    "kernels/fk/juno_v12.tf": f"{NAIF}JUNO/kernels/fk/juno_v12.tf",
    "kernels/sclk/JNO_SCLKSCET.00212.tsc": f"{NAIF}JUNO/kernels/sclk/JNO_SCLKSCET.00212.tsc",
    "kernels/spk/juno_rec_orbit.bsp": f"{NAIF}JUNO/kernels/spk/juno_rec_orbit.bsp",
    "kernels/spk/de440s.bsp": f"{NAIF}generic_kernels/spk/planets/de440s.bsp",
    "kernels/spk/jup380s.bsp": f"{NAIF}generic_kernels/spk/satellites/jup380s.bsp",
}
RESOURCE_KERNELS = (
    "naif0012.tls",
    "pck00011.tpc",
    "inpop19a_TDB_m100_p100_spice.tpc",
    "NOE-5-2021.tpc",
    "gm_de440.tpc",
)


def collect_input_files(mirror):
    """Link the input files from the mirror directory (searched by file name) or download them."""
    for path, url in INPUT_FILES.items():
        target = DATA / path
        if target.exists():
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        source = next(mirror.rglob(target.name + "*"), None) if mirror else None
        if source is not None:
            target.symlink_to(source.resolve())
        else:
            # The atmos.nmsu.edu certificate chain cannot be verified
            context = ssl._create_unverified_context() if url.startswith(PDS) else None
            with urllib.request.urlopen(url, context=context, timeout=600) as response:
                target.write_bytes(response.read())
    for name in RESOURCE_KERNELS:
        target = DATA / "kernels" / "pck" / name
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(Path(resource_paths.get_spice_kernel_path()) / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--mirror", type=Path, help="directory tree containing the input files (else downloaded)"
    )
    collect_input_files(parser.parse_args().mirror)


if __name__ == "__main__":
    main()
