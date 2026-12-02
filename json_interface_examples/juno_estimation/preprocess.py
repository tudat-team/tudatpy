"""Pre-processing for setup.json (run once): input files in data/ and JSON fragments in generated/.

    python preprocess.py [--mirror DIRECTORY]

1. Input files: the PDS Juno gravity science files (jnogrv_1001) and the NAIF kernels are linked from a local
   directory tree containing them (--mirror), or downloaded; the generic text kernels are linked from the Tudat
   resources.
2. data/odf/*_KA60.ODF: the Ka-band two-way Doppler of DSS-25 at perijoves 3 and 6, compressed from 1 s to 60 s
   counts, with the observation selection of the reference set-up (select_counts), the Ka-band ramps only, and the
   DSS-25 Ka-band delays of Buccino et al. (2021).
3. generated/*.json: Juno arcs and barycenter arc (initial states from SPICE), interval of the interpolated SPICE
   ephemerides, Jupiter gravity field (normalized) and rotation model, a priori uncertainties, AWVR zenith delays and
   the Doppler spin-effect bias.
"""

import argparse
import json
import ssl
import urllib.request
from pathlib import Path

import numpy as np
from tudatpy.astro import gravitation
from tudatpy.astro import time_representation as tr
from tudatpy.astro.time_representation import DateTime
from tudatpy.data_input import resource_paths
from tudatpy.data_input.environment_data import (
    get_valid_dsn_amc_zenith_delays,
    read_dsn_amc_file,
    spice,
)
from tudatpy.data_input.tracking_data import odf

HERE = Path(__file__).parent
DATA = HERE / "data"
GENERATED = HERE / "generated"

PDS = "https://atmos.nmsu.edu/PDS/data/jnogrv_1001/"
NAIF = "https://naif.jpl.nasa.gov/pub/naif/"
PERIJOVES = (3, 6)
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

# Perijove epochs (TDB) and ends of the observation windows: one Doppler count before the reception of the first
# thruster event after perijove (GRV_JUGR_2011217_2026172_V01.SFF). The windows start 12 h before perijove.
PERIJOVE_EPOCHS = {3: "2016-12-11 17:04:48.848", 6: "2017-05-19 06:01:56.130"}
WINDOW_ENDS = {3: "2016-12-11 23:43:15.346", 6: "2017-05-19 12:30:22.575"}

COUNT_TIME = 60.0
# DSS-25 Ka-band transmit and receive delays [ns] before 2020-11-24 (Buccino et al. 2021)
DSS25_KA_DELAYS = (99500, 75500)
AWVR_MAXIMUM_GAP = 30.01
KA_BAND_TURNAROUND_RATIO = 3360.0 / 3599.0

# Serra et al. (2019) ORBIT14 solution: unnormalized J2-J12, C21, S21, C22, S22 [1e-6], and the 3-sigma uncertainties
# of these and of k22; a priori uncertainties are 100 times the 1-sigma values (J13-J24: normalized values)
SERRA_ZONALS = (
    14696.575,
    -0.048,
    -586.608,
    -0.072,
    34.202,
    0.117,
    -2.421,
    -0.115,
    0.175,
    0.020,
    0.051,
)
SERRA_TESSERALS = {"C21": -0.006, "S21": -0.017, "C22": 0.002, "S22": 0.008}
ZONAL_THREE_SIGMAS = (0.015, 0.012, 0.004, 0.009, 0.010, 0.018, 0.027, 0.046, 0.074, 0.119, 0.187)
TESSERAL_THREE_SIGMAS = {"C21": 0.025, "S21": 0.029, "C22": 0.010, "S22": 0.012}
K22_THREE_SIGMA = 0.027
HIGH_DEGREE_ZONAL_SIGMAS = (
    1.01e-5,
    1.39e-5,
    1.79e-5,
    2.31e-5,
    2.54e-5,
    3.00e-5,
    2.68e-5,
    2.84e-5,
    1.87e-5,
    1.75e-5,
    6.47e-6,
    5.31e-6,
)
APRIORI_SIGMA_FACTOR = 100.0 / 3.0
BARYCENTER_STATE_SIGMAS = [1.0e3, 1.0e3, 1.0e3, 1.0e-4, 1.0e-4, 1.0e-4]

ODF_EPOCH_OFFSET = 1577880000  # seconds from 1950-01-01 0h (ODF time tags) to J2000 (12h), UTC
RECORD_SIZE = 36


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


def tdb(time_utc):
    """TDB [s since J2000] from UTC [s since J2000], at the geocenter."""
    return tr.default_time_scale_converter().convert_time(tr.utc_scale, tr.tdb_scale, time_utc)


def epoch(iso_string):
    return DateTime.from_iso_string(iso_string).to_epoch()


def field(value, shift, bits):
    return (value >> shift) & ((1 << bits) - 1)


def read_odf_groups(path):
    """Records of an ODF file: file label and identifier groups, data records, ramp records per station, EOF."""
    data = Path(path).read_bytes()
    records = [data[index : index + RECORD_SIZE] for index in range(0, len(data), RECORD_SIZE)]
    groups = {"label": records[:5], "data": [], "ramps": {}}
    group = None
    for record in records[5:]:
        # Header records (TRK-2-18) have zero filler words
        if record[16:] == bytes(20):
            primary_key = int.from_bytes(record[:4], "big", signed=True)
            if primary_key != 2030:
                assert primary_key in (-1, 105), primary_key
                break
            group = groups["ramps"].setdefault(int.from_bytes(record[4:8], "big"), [])
        elif group is None:
            groups["data"].append(record)
        else:
            group.append(record)
    return groups


def compressed_ka_band_counts(path):
    """60 s counts of the valid Ka-band two-way Doppler, compressed as Tudat does (create_compressed_doppler_dataset).

    The records are grouped as the Tudat ODF reader groups them in observation sets (link ends and ancillary
    settings); within a set, blocks of consecutive 1 s counts (without gaps) are averaged.
    """
    sets = {}
    for record in read_odf_groups(path)["data"]:
        word5 = int.from_bytes(record[16:20], "big")
        data_type, downlink_band, uplink_band, validity = (
            field(word5, 7, 6),
            field(word5, 5, 2),
            field(word5, 3, 2),
            field(word5, 0, 1),
        )
        if data_type != 12 or (downlink_band, uplink_band) != (3, 3) or validity != 0:
            continue
        specific = int.from_bytes(record[20:], "big")
        assert field(specific, 22, 22) == 100  # 1 s counts
        # Link ends, bands, count time, reference frequency and delays define the observation set
        key = (
            field(word5, 1, 31),
            field(specific, 64, 46),
            field(specific, 0, 22),
            field(int.from_bytes(record[4:8], "big"), 0, 22),
        )
        time_ms = int.from_bytes(record[:4], "big") * 1000 + field(
            int.from_bytes(record[4:8], "big"), 22, 10
        )
        value_nhz = int.from_bytes(record[8:12], "big", signed=True) * 1000000000 + int.from_bytes(
            record[12:16], "big", signed=True
        )
        sets.setdefault(key, []).append((time_ms, value_nhz, record))

    counts = []
    ratio = round(COUNT_TIME)
    for records in sets.values():
        records.sort(key=lambda entry: entry[0])
        times = np.array([entry[0] for entry in records])
        run_starts = np.concatenate(
            ([0], np.flatnonzero(np.abs(np.diff(times) - 1000) > 10) + 1, [len(times)])
        )
        for run_start, run_end in zip(run_starts[:-1], run_starts[1:]):
            for block_start in range(run_start, run_end - ratio + 1, ratio):
                block = records[block_start : block_start + ratio]
                time_sum = sum(entry[0] for entry in block)
                assert time_sum % ratio == 0  # the count center is exact in ms
                counts.append(
                    (
                        time_sum // ratio,
                        round(sum(entry[1] for entry in block) / ratio),
                        block[0][2],
                    )
                )
    return sorted(counts, key=lambda count: count[0])


def utc_seconds(time_ms):
    return time_ms / 1000.0 - ODF_EPOCH_OFFSET


def select_counts(counts, perijove, awvr_switch_times, first_range_time):
    """Counts selected as in the reference set-up: within the window, not at an AWVR/TSAC switch, not in the first
    hour of the perijove's data (Ka-band Doppler and X-band range)."""
    start, end = epoch(PERIJOVE_EPOCHS[perijove]) - 12.0 * 3600.0, epoch(WINDOW_ENDS[perijove])
    times = np.array([tdb(utc_seconds(count[0])) for count in counts])
    keep = (times >= start) & (times <= end)
    # Counts with the AWVR/TSAC switch within 31 s of reception, at downlink or (one round-trip light time later) uplink
    for switch_time in awvr_switch_times:
        light_time = (
            np.linalg.norm(
                spice.get_body_cartesian_state_at_epoch(
                    "Juno", "Earth", "J2000", "NONE", switch_time
                )[:3]
            )
            / 299792458.0
        )
        for reception_time in (switch_time, switch_time + 2.0 * light_time):
            keep &= np.abs(times - reception_time) > 31.0
    first_time = min(times[keep].min(), first_range_time)
    keep &= (times < first_time) | (times > first_time + 3600.0)
    return [count for count, kept in zip(counts, keep) if kept], times[keep]


def first_range_times():
    """First X-band range observation (TDB) in each window: the first hour of each perijove's data is not used."""
    tracking_data, _ = odf.read_odf_data(
        [str(DATA / "odf" / name) for names in ODF_FILES.values() for name in names],
        "Juno",
        verbose_output=False,
    )
    times = [
        tdb(time.to_float())
        for data in tracking_data
        if data.observable_type == "DsnNWayRange"
        for time in data.epochs
    ]
    first_times = {}
    for perijove in PERIJOVES:
        start, end = epoch(PERIJOVE_EPOCHS[perijove]) - 12.0 * 3600.0, epoch(WINDOW_ENDS[perijove])
        first_times[perijove] = min(time for time in times if start <= time <= end)
    return first_times


def write_ka_band_odf(path, counts, output_path):
    """ODF file with the given 60 s Ka-band counts and the Ka-band ramps of the original file."""
    groups = read_odf_groups(path)
    records = list(groups["label"])
    for time_ms, value_nhz, template in counts:
        integer_value = abs(value_nhz) // 1000000000 * (1 if value_nhz >= 0 else -1)
        word2 = (time_ms % 1000) << 22 | DSS25_KA_DELAYS[1]
        specific = int.from_bytes(template[20:], "big")
        specific = (
            (specific & ~(((1 << 44) - 1))) | round(COUNT_TIME * 100.0) << 22 | DSS25_KA_DELAYS[0]
        )
        records.append(
            (time_ms // 1000).to_bytes(4, "big")
            + word2.to_bytes(4, "big")
            + integer_value.to_bytes(4, "big", signed=True)
            + (value_nhz - integer_value * 1000000000).to_bytes(4, "big", signed=True)
            + template[16:20]
            + specific.to_bytes(16, "big")
        )

    def header(primary_key, secondary_key, record_length):
        values = (primary_key, secondary_key, record_length, len(records))
        return b"".join(value.to_bytes(4, "big", signed=True) for value in values) + bytes(20)

    for station, ramps in groups["ramps"].items():
        # Ramp start frequency: integer GHz (22 bits of word 5), integer Hz modulo 1 GHz (word 6)
        ka_band_ramps = [ramp for ramp in ramps if int.from_bytes(ramp[16:20], "big") >> 10 >= 20]
        if ka_band_ramps:
            records.append(header(2030, station, 1))
            records.extend(ka_band_ramps)
    records.append(header(-1, 0, 0))
    output_path.write_bytes(b"".join(records))


def awvr_zenith_delays(perijove):
    return get_valid_dsn_amc_zenith_delays(
        read_dsn_amc_file(str(DATA / "amc" / AMC_FILES[perijove]))
    )


def awvr_switch_times(zenith_delays):
    """TDB times at which the tropospheric correction switches between AWVR and TSAC (ends and gaps of the AWVR data)."""
    times = np.array(sorted(zenith_delays))
    gaps = np.flatnonzero(np.diff(times) > AWVR_MAXIMUM_GAP)
    return [tdb(time) for time in np.concatenate((times[[0, -1]], times[gaps], times[gaps + 1]))]


def spin_effect_bias(times):
    """Doppler bias [Hz] of Juno's spin (Ka band: minus (1 - M2) times the spin rate), mean over the counts."""
    spin_rates = []
    for time in times:
        rotation_rate = (
            spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time + 0.05)
            - spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time - 0.05)
        ) / 0.1
        angular_velocity = (
            rotation_rate
            @ spice.compute_rotation_matrix_between_frames("J2000", "JUNO_SPACECRAFT", time).T
        )
        spin_rates.append(
            np.linalg.norm([angular_velocity[2, 1], angular_velocity[0, 2], angular_velocity[1, 0]])
            / (2.0 * np.pi)
        )
    biases = -(1.0 - KA_BAND_TURNAROUND_RATIO) * np.array(spin_rates)
    print(
        f"  spin-effect bias {biases.mean() * 1e3:.4f} mHz (range {np.ptp(biases) * 1e3:.4f} mHz)"
    )
    return biases.mean()


def jupiter_gravity_field():
    """Serra et al. (2019) field as normalized coefficients up to degree and order 24."""
    cosine = np.zeros((25, 25))
    sine = np.zeros((25, 25))
    cosine[0, 0] = 1.0
    cosine[2:13, 0] = -1e-6 * np.array(SERRA_ZONALS)
    cosine[2, 1], sine[2, 1], cosine[2, 2], sine[2, 2] = 1e-6 * np.array(
        [SERRA_TESSERALS[name] for name in ("C21", "S21", "C22", "S22")]
    )
    cosine, sine = gravitation.normalize_spherical_harmonic_coefficients(cosine, sine)
    return {
        "spherical_harmonic": {
            "gravitational_parameter": 1.26686533e17,
            "reference_radius": 71492000.0,
            "normalized_cosine_coefficients": cosine.tolist(),
            "normalized_sine_coefficients": sine.tolist(),
            "associated_reference_frame": "IAU_JUPITER",
        }
    }


def jupiter_rotation_model():
    """IAU rotation model of Jupiter, with the pole and pole rate referenced to 2017-01-01 12:00 TDB."""
    reference_epoch = DateTime(2017, 1, 1, 12).to_epoch()
    pole_rate = np.array([-0.006554328185586419, 0.002476496988122852]) / (36525.0 * 86400.0)
    return {
        "iau_rotation_model": {
            "base_frame": "J2000",
            "target_frame": "IAU_JUPITER",
            "nominal_meridian": np.deg2rad(284.95 + 870.536 * reference_epoch / 86400.0),
            "nominal_pole": np.deg2rad(
                np.array([268.0570781451589, 64.4958232029158]) + pole_rate * reference_epoch
            ).tolist(),
            "rotation_rate": np.deg2rad(870.536) / 86400.0,
            "pole_precession": np.deg2rad(pole_rate).tolist(),
            "merdian_periodic_terms": {},
            "pole_periodic_terms": {},
            "reference_epoch_j2000": reference_epoch,
        }
    }


def apriori_sigmas():
    """A priori uncertainties in the order of the parameter vector (0: unconstrained)."""
    cosine = np.zeros((25, 25))
    sine = np.zeros((25, 25))
    cosine[2:13, 0] = APRIORI_SIGMA_FACTOR * 1e-6 * np.array(ZONAL_THREE_SIGMAS)
    cosine[2, 1], sine[2, 1], cosine[2, 2], sine[2, 2] = (
        APRIORI_SIGMA_FACTOR
        * 1e-6
        * np.array([TESSERAL_THREE_SIGMAS[name] for name in ("C21", "S21", "C22", "S22")])
    )
    cosine, sine = gravitation.normalize_spherical_harmonic_coefficients(cosine, sine)
    cosine[13:25, 0] = HIGH_DEGREE_ZONAL_SIGMAS
    return np.concatenate(
        [
            # Barycenter initial state: 1 km, 0.1 mm/s (Doppler alone does not determine it); Juno arcs unconstrained
            BARYCENTER_STATE_SIGMAS,
            np.zeros(6 * len(PERIJOVES)),
            [2.0e9],  # Jupiter GM
            cosine[2:25, 0],
            [cosine[2, 1], cosine[2, 2], sine[2, 1], sine[2, 2]],
            [1.0e-4, 1.0e-4, 1.0e-12, 1.0e-12],  # pole, pole rate
            [APRIORI_SIGMA_FACTOR * K22_THREE_SIGMA],
        ]
    ).tolist()


def propagation_arcs():
    """Juno arcs (from perijove, beyond the windows by 2 h) and barycenter arc (windows plus 1 day)."""
    juno_arcs = []
    for perijove in PERIJOVES:
        perijove_epoch = epoch(PERIJOVE_EPOCHS[perijove])
        juno_arcs.append(
            {
                "translational_from_acceleration_settings": {
                    "central_bodies": ["Jupiter"],
                    "acceleration_settings": {"$ref": "../juno_accelerations.json"},
                    "bodies_to_integrate": ["Juno"],
                    "initial_states": spice.get_body_cartesian_state_at_epoch(
                        "Juno", "Jupiter", "J2000", "NONE", perijove_epoch
                    ).tolist(),
                    "initial_time": perijove_epoch,
                    "integrator_settings": {"$ref": "../juno_integrator.json"},
                    "termination_settings": {
                        "non_sequential_termination": {
                            "forward_termination_settings": {
                                "time_termination": {
                                    "termination_time": epoch(WINDOW_ENDS[perijove]) + 2.0 * 3600.0
                                }
                            },
                            "backward_termination_settings": {
                                "time_termination": {
                                    "termination_time": perijove_epoch - 14.0 * 3600.0
                                }
                            },
                        }
                    },
                }
            }
        )
    start = epoch(PERIJOVE_EPOCHS[PERIJOVES[0]]) - 12.0 * 3600.0 - 86400.0
    barycenter_arc = {
        "translational_from_acceleration_settings": {
            "central_bodies": ["SSB"],
            "acceleration_settings": {"$ref": "../barycenter_accelerations.json"},
            "bodies_to_integrate": ["Jupiter_barycenter"],
            "initial_states": spice.get_body_cartesian_state_at_epoch(
                "Jupiter_barycenter", "SSB", "J2000", "NONE", start
            ).tolist(),
            "initial_time": start,
            "integrator_settings": {
                "runge_kutta_fixed_step": {"time_step": 3600.0, "coefficient_set": "rkf_78"}
            },
            "termination_settings": {
                "time_termination": {
                    "termination_time": epoch(WINDOW_ENDS[PERIJOVES[-1]]) + 86400.0
                }
            },
        }
    }
    return juno_arcs, barycenter_arc


def write_json(name, value):
    (GENERATED / name).write_text(json.dumps(value, indent=1) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--mirror", type=Path, help="directory tree containing the input files (else downloaded)"
    )
    mirror = parser.parse_args().mirror

    collect_input_files(mirror)
    for kernel in sorted((DATA / "kernels").rglob("*.*")):
        spice.load_kernel(str(kernel))
    GENERATED.mkdir(exist_ok=True)

    zenith_delays = {}
    spin_biases = []
    arc_start_times = []
    range_times = first_range_times()
    for perijove in PERIJOVES:
        delays = awvr_zenith_delays(perijove)
        zenith_delays.update(delays)
        odf_path = DATA / "odf" / ODF_FILES[perijove][0]
        counts, times = select_counts(
            compressed_ka_band_counts(odf_path),
            perijove,
            awvr_switch_times(delays),
            range_times[perijove],
        )
        print(f"perijove {perijove}: {len(counts)} Ka-band Doppler counts of {COUNT_TIME} s")
        write_ka_band_odf(odf_path, counts, odf_path.with_name(odf_path.stem + "_KA60.ODF"))
        spin_biases.append([spin_effect_bias(times)])
        arc_start_times.append(epoch(PERIJOVE_EPOCHS[perijove]) - 14.0 * 3600.0)

    write_json(
        "awvr_zenith_delays.json",
        {
            "DSS-25": {
                time: delay.flatten().tolist() for time, delay in sorted(zenith_delays.items())
            }
        },
    )
    write_json(
        "doppler_spin_bias.json",
        {
            "arcwise_absolute_bias": {
                "arc_start_times": arc_start_times,
                "bias_values": spin_biases,
                "reference_link_end_type": "receiver",
            }
        },
    )
    juno_arcs, barycenter_arc = propagation_arcs()
    write_json("juno_arcs.json", juno_arcs)
    write_json("barycenter_arc.json", barycenter_arc)
    # Interval of the interpolated SPICE ephemerides: the barycenter arc plus one day
    barycenter_settings = barycenter_arc["translational_from_acceleration_settings"]
    write_json("ephemeris_start_time.json", barycenter_settings["initial_time"] - 86400.0)
    write_json(
        "ephemeris_end_time.json",
        barycenter_settings["termination_settings"]["time_termination"]["termination_time"]
        + 86400.0,
    )
    write_json("jupiter_gravity_field.json", jupiter_gravity_field())
    write_json("jupiter_rotation_model.json", jupiter_rotation_model())
    write_json("apriori_sigmas.json", apriori_sigmas())


if __name__ == "__main__":
    main()
