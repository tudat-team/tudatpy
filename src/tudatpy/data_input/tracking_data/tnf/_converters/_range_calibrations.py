"""Convert TNF sequential-range station calibrations from range units to seconds.

TRK-2-34 Rev. R note 24 defines

    1 RU = (exc_scalar_den / exc_scalar_num) / (16 * f)

Note 39 (added in Rev. Q) states that the RU of ``ul_stn_cal`` and ``dl_stn_cal``
is based on the uplink frequency at the time of the station calibration
measurement (``ul_cal_freq``), not the type-7 ``ul_freq`` at the measurement
epoch. ``ul_cal_freq`` is only present in the type-2 Uplink Sequential Ranging
Phase CHDO.

Tudat applies these calibrations as time delays, so convert the type-7
``ul_stn_cal`` / ``dl_stn_cal`` values to seconds with ``ul_cal_freq``:

    delay_s = N_RU * (exc_scalar_den / exc_scalar_num) / (16 * ul_cal_freq)

Do not then scale by ``(ul_cal_freq) / (ul_freq)``. That last sentence of
note 39 is about forming the ODF-equivalent ``rng_obs`` in RU, and applying
it as a multiplier on a delay already converted with ``ul_freq`` changes the
result in the wrong direction (see issue #1320).
"""

from __future__ import annotations

import warnings
from typing import Any, Mapping

UplinkCalibrationKey = tuple[Any, Any, Any]


def range_units_to_seconds(
    exc_scalar_den: float, exc_scalar_num: float, frequency_hz: float
) -> float:
    """Convert one range unit to seconds using TRK-2-34 note 24."""
    return (exc_scalar_den / exc_scalar_num) / (16.0 * frequency_hz)


def collect_uplink_calibration_frequencies(
    sfdu_list,
) -> dict[UplinkCalibrationKey, float]:
    """Map ``(scft_id, ul_dss_id, ul_band)`` to ``ul_cal_freq`` from type-2 CHDOs.

    Type-2 records are decoded in place when they still need a tracking CHDO.
    Later records for the same key overwrite earlier ones; ``ul_cal_freq`` is
    the pre-pass calibration frequency and is constant for a given pass.
    """
    calibration_frequencies: dict[UplinkCalibrationKey, float] = {}
    for sfdu in sfdu_list:
        pri_chdo = getattr(sfdu, "pri_chdo", None)
        if pri_chdo is None or getattr(pri_chdo, "format_code", None) != 2:
            continue
        binarydata = getattr(sfdu, "binarydata", None)
        decode = getattr(sfdu, "decode", None)
        if decode is not None and binarydata is not None:
            decode(binarydata, label=False, agg_chdo=False, pri_chdo=False)
        if getattr(sfdu, "is_decoded", True) is False:
            continue
        trk_chdo = getattr(sfdu, "trk_chdo", None)
        sec_chdo = getattr(sfdu, "sec_chdo", None)
        if trk_chdo is None or sec_chdo is None:
            continue
        ul_cal_freq = getattr(trk_chdo, "ul_cal_freq", None)
        if ul_cal_freq is None or ul_cal_freq <= 0.0:
            continue
        calibration_frequencies[(sec_chdo.scft_id, sec_chdo.ul_dss_id, sec_chdo.ul_band)] = (
            ul_cal_freq
        )
    return calibration_frequencies


def derived_uplink_station(sec_chdo) -> Any:
    """Uplink DSS id of a type-7 derived CHDO (validated, else predicted)."""
    vld_ul_stn = getattr(sec_chdo, "vld_ul_stn", 0)
    if vld_ul_stn != 0:
        return vld_ul_stn
    return getattr(sec_chdo, "ul_prdx_stn", 0)


def lookup_uplink_calibration_frequency(
    sfdu,
    calibration_frequencies: Mapping[UplinkCalibrationKey, float] | None,
) -> float | None:
    """Return ``ul_cal_freq`` for a type-7 record, or ``None`` if unmatched.

    Matching uses spacecraft id, uplink station, and uplink band. The derived
    CHDO stores the uplink band as both ``ul_band_dl`` (used by ``get_band``)
    and ``ul_band``; both are tried.
    """
    if not calibration_frequencies:
        return None
    sec_chdo = sfdu.sec_chdo
    station = derived_uplink_station(sec_chdo)
    scft_id = getattr(sec_chdo, "scft_id", None)
    bands = []
    for band in (
        getattr(sec_chdo, "ul_band_dl", None),
        getattr(sec_chdo, "ul_band", None),
    ):
        if band is not None and band not in bands:
            bands.append(band)
    for band in bands:
        frequency_hz = calibration_frequencies.get((scft_id, station, band))
        if frequency_hz is not None and frequency_hz > 0.0:
            return frequency_hz
    return None


def station_calibration_delays(
    sfdu,
    calibration_frequencies: Mapping[UplinkCalibrationKey, float] | None = None,
) -> tuple[float, float, float]:
    """Return uplink, spacecraft, and downlink delays in seconds.

    Station calibrations in range units are converted with ``ul_cal_freq``
    looked up from type-2 records. Z-height and transponder delays are already
    in seconds. Invalid sentinels (``-1.0`` for calibrations/transponder,
    ``-99.0`` for z-height) become zero.
    """
    ul_stn_cal = sfdu.trk_chdo.ul_stn_cal
    dl_stn_cal = sfdu.trk_chdo.dl_stn_cal
    ul_cal_freq = lookup_uplink_calibration_frequency(sfdu, calibration_frequencies)
    if ul_cal_freq is None:
        ul_cal_freq = sfdu.trk_chdo.ul_freq
        if ul_stn_cal != -1.0 or dl_stn_cal != -1.0:
            warnings.warn(
                "TNF sequential-range station calibration: no type-2 ul_cal_freq "
                f"for spacecraft {getattr(sfdu.sec_chdo, 'scft_id', None)}, "
                f"uplink station {derived_uplink_station(sfdu.sec_chdo)}; "
                "falling back to type-7 ul_freq. Station delays may retain a "
                "signature correlated with the ramped uplink "
                "(tudat-team/tudatpy#1320).",
                stacklevel=2,
            )

    ru_to_seconds = range_units_to_seconds(
        sfdu.trk_chdo.exc_scalar_den, sfdu.trk_chdo.exc_scalar_num, ul_cal_freq
    )

    uplink_delay = 0.0
    uplink_delay += (ul_stn_cal if ul_stn_cal != -1.0 else 0.0) * ru_to_seconds
    uplink_delay += sfdu.sec_chdo.ul_zheight_corr if sfdu.sec_chdo.ul_zheight_corr != -99.0 else 0.0

    downlink_delay = 0.0
    downlink_delay += (dl_stn_cal if dl_stn_cal != -1.0 else 0.0) * ru_to_seconds
    downlink_delay += (
        sfdu.sec_chdo.dl_zheight_corr if sfdu.sec_chdo.dl_zheight_corr != -99.0 else 0.0
    )

    spacecraft_delay = (
        sfdu.sec_chdo.scft_transpd_delay if sfdu.sec_chdo.scft_transpd_delay != -1.0 else 0.0
    )
    return (uplink_delay, spacecraft_delay, downlink_delay)
