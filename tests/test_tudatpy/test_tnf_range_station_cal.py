"""TNF sequential-range station-calibration conversion (issue #1320).

These tests load the helper module by path so they do not require the compiled
tudatpy kernel or large external tracking files.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest

_HELPER_PATH = (
    Path(__file__).resolve().parents[2]
    / "src"
    / "tudatpy"
    / "data_input"
    / "tracking_data"
    / "tnf"
    / "_converters"
    / "_range_calibrations.py"
)
_MRO_TNF = Path(__file__).resolve().parent / "data" / "mro" / "mro_short_arc_2012_077.tnf"

_spec = importlib.util.spec_from_file_location("tnf_range_calibrations", _HELPER_PATH)
range_calibrations = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(range_calibrations)


def _sfdu(*, pri_format=7, decode=None, is_decoded=True, sec=None, trk=None, binarydata=b"x"):
    sfdu = SimpleNamespace(
        pri_chdo=SimpleNamespace(format_code=pri_format),
        sec_chdo=sec,
        trk_chdo=trk,
        is_decoded=is_decoded,
        binarydata=binarydata,
    )
    if decode is not None:
        sfdu.decode = decode
    return sfdu


def _type2_sfdu(scft_id, ul_dss_id, ul_band, ul_cal_freq, *, decode_sets=None):
    sec = SimpleNamespace(scft_id=scft_id, ul_dss_id=ul_dss_id, ul_band=ul_band)
    trk = SimpleNamespace(ul_cal_freq=ul_cal_freq)
    sfdu = _sfdu(pri_format=2, sec=sec, trk=trk)

    def decode(binarydata, label=True, agg_chdo=True, pri_chdo=True, sec_chdo=True, trk_chdo=True):
        sfdu.is_decoded = True
        if decode_sets is not None:
            sfdu.sec_chdo = decode_sets[0]
            sfdu.trk_chdo = decode_sets[1]

    sfdu.decode = decode
    sfdu.is_decoded = False
    sfdu.sec_chdo = None
    sfdu.trk_chdo = None
    return sfdu


def _type7_sfdu(
    *,
    scft_id=74,
    vld_ul_stn=0,
    ul_prdx_stn=45,
    ul_band=2,
    ul_band_dl=2,
    ul_stn_cal=1000.0,
    dl_stn_cal=1000.0,
    ul_freq=7.2e9,
    exc_scalar_num=221,
    exc_scalar_den=23968,
    ul_zheight_corr=1.5e-9,
    dl_zheight_corr=2.5e-9,
    scft_transpd_delay=4.2e-7,
):
    return _sfdu(
        pri_format=7,
        sec=SimpleNamespace(
            scft_id=scft_id,
            vld_ul_stn=vld_ul_stn,
            ul_prdx_stn=ul_prdx_stn,
            ul_band=ul_band,
            ul_band_dl=ul_band_dl,
            ul_zheight_corr=ul_zheight_corr,
            dl_zheight_corr=dl_zheight_corr,
            scft_transpd_delay=scft_transpd_delay,
        ),
        trk=SimpleNamespace(
            ul_stn_cal=ul_stn_cal,
            dl_stn_cal=dl_stn_cal,
            ul_freq=ul_freq,
            exc_scalar_num=exc_scalar_num,
            exc_scalar_den=exc_scalar_den,
        ),
    )


def test_range_units_to_seconds_note_24():
    # 1 RU = (den / num) / (16 * f)
    den, num, freq = 23968.0, 221.0, 7.183218736e9
    expected = (den / num) / (16.0 * freq)
    assert range_calibrations.range_units_to_seconds(den, num, freq) == pytest.approx(expected)


def test_station_cal_uses_ul_cal_freq_not_ul_freq():
    ul_cal_freq = 7.183218736e9
    ul_freq = 7.183174566e9
    cal_ru = 4333.332884939492
    den, num = 23968.0, 221.0
    sfdu = _type7_sfdu(
        ul_stn_cal=cal_ru,
        dl_stn_cal=cal_ru,
        ul_freq=ul_freq,
        exc_scalar_num=num,
        exc_scalar_den=den,
        ul_zheight_corr=0.0,
        dl_zheight_corr=0.0,
        scft_transpd_delay=0.0,
    )
    cal_map = {(74, 45, 2): ul_cal_freq}

    uplink, spacecraft, downlink = range_calibrations.station_calibration_delays(sfdu, cal_map)
    ru_to_seconds = (den / num) / (16.0 * ul_cal_freq)
    expected = cal_ru * ru_to_seconds
    assert spacecraft == 0.0
    assert uplink == pytest.approx(expected)
    assert downlink == pytest.approx(expected)
    # Using the measurement-epoch ul_freq would leave a ramp-correlated error.
    wrong = cal_ru * (den / num) / (16.0 * ul_freq)
    assert uplink != pytest.approx(wrong)


def test_note_39_last_sentence_is_not_applied_as_delay_scale():
    """Scaling a ul_freq-based delay by (ul_cal_freq)/(ul_freq) goes the wrong way."""
    ul_cal_freq = 7.183218736e9
    ul_freq = 7.183174566e9
    cal_ru = 4333.332884939492
    den, num = 23968.0, 221.0
    correct = cal_ru * (den / num) / (16.0 * ul_cal_freq)
    delay_at_ul_freq = cal_ru * (den / num) / (16.0 * ul_freq)
    note39_literal = delay_at_ul_freq * (ul_cal_freq / ul_freq)
    assert note39_literal != pytest.approx(correct)
    # Literal scaling is farther from the correct delay than using ul_freq alone.
    assert abs(note39_literal - correct) > abs(delay_at_ul_freq - correct)


def test_collect_and_lookup_type2_by_station_and_band():
    type2 = _type2_sfdu(
        74,
        45,
        2,
        7.183218736e9,
        decode_sets=(
            SimpleNamespace(scft_id=74, ul_dss_id=45, ul_band=2),
            SimpleNamespace(ul_cal_freq=7.183218736e9),
        ),
    )
    cal_map = range_calibrations.collect_uplink_calibration_frequencies([type2])
    assert cal_map == {(74, 45, 2): 7.183218736e9}

    type7 = _type7_sfdu(vld_ul_stn=0, ul_prdx_stn=45, ul_band_dl=2, ul_band=2)
    assert range_calibrations.lookup_uplink_calibration_frequency(type7, cal_map) == 7.183218736e9


def test_lookup_uses_validated_uplink_station_when_present():
    cal_map = {(74, 25, 2): 7.1e9, (74, 45, 2): 7.2e9}
    type7 = _type7_sfdu(vld_ul_stn=25, ul_prdx_stn=45)
    assert range_calibrations.lookup_uplink_calibration_frequency(type7, cal_map) == 7.1e9


def test_fallback_to_ul_freq_warns_when_type2_is_missing():
    sfdu = _type7_sfdu(ul_freq=7.2e9, ul_zheight_corr=0.0, dl_zheight_corr=0.0)
    with pytest.warns(UserWarning, match="falling back to type-7 ul_freq"):
        uplink, _, _ = range_calibrations.station_calibration_delays(sfdu, {})
    expected = 1000.0 * (23968.0 / 221.0) / (16.0 * 7.2e9)
    assert uplink == pytest.approx(expected)


def test_invalid_sentinels_are_zero_and_zheight_is_seconds():
    sfdu = _type7_sfdu(
        ul_stn_cal=-1.0,
        dl_stn_cal=-1.0,
        ul_zheight_corr=1.5e-9,
        dl_zheight_corr=-99.0,
        scft_transpd_delay=-1.0,
    )
    uplink, spacecraft, downlink = range_calibrations.station_calibration_delays(
        sfdu, {(74, 45, 2): 7.18e9}
    )
    assert uplink == pytest.approx(1.5e-9)
    assert spacecraft == 0.0
    assert downlink == 0.0


@pytest.mark.skipif(not _MRO_TNF.is_file(), reason="bundled MRO TNF fixture is missing")
def test_mro_short_arc_ul_cal_freq_is_constant_while_ul_freq_ramps():
    trk234 = pytest.importorskip("trk234")

    reader = trk234.Reader(str(_MRO_TNF))
    reader.decode(sec_chdo=False, trk_chdo=False)
    cal_map = range_calibrations.collect_uplink_calibration_frequencies(reader.sfdu_list)
    assert cal_map, "expected type-2 ul_cal_freq in the bundled MRO TNF"
    ul_cal_freq = next(iter(cal_map.values()))
    assert ul_cal_freq == pytest.approx(7183218736.0)

    delays_at_cal = []
    delays_at_ul_freq = []
    for sfdu in reader.sfdu_list:
        if sfdu.pri_chdo.format_code != 7:
            continue
        sfdu.decode(sfdu.binarydata, label=False, agg_chdo=False, pri_chdo=False)
        if not sfdu.is_decoded or sfdu.trk_chdo.ul_freq == 0.0:
            continue
        if sfdu.trk_chdo.ul_stn_cal == -1.0:
            continue
        uplink_cal, _, _ = range_calibrations.station_calibration_delays(sfdu, cal_map)
        uplink_wrong = sfdu.trk_chdo.ul_stn_cal * range_calibrations.range_units_to_seconds(
            sfdu.trk_chdo.exc_scalar_den,
            sfdu.trk_chdo.exc_scalar_num,
            sfdu.trk_chdo.ul_freq,
        )
        if sfdu.sec_chdo.ul_zheight_corr != -99.0:
            uplink_cal_station_only = uplink_cal - sfdu.sec_chdo.ul_zheight_corr
        else:
            uplink_cal_station_only = uplink_cal
        delays_at_cal.append(uplink_cal_station_only)
        delays_at_ul_freq.append(uplink_wrong)

    assert delays_at_cal, "expected type-7 range records with station calibration"
    # ul_cal_freq is constant, so the converted station delay is constant.
    assert max(delays_at_cal) == pytest.approx(min(delays_at_cal), rel=0, abs=1.0e-18)
    # Using ul_freq follows the ramp and is not constant.
    assert max(delays_at_ul_freq) - min(delays_at_ul_freq) > 1.0e-12
    # The two conversions disagree at the level reported in #1320.
    assert abs(delays_at_cal[0] - delays_at_ul_freq[0]) > 1.0e-14
