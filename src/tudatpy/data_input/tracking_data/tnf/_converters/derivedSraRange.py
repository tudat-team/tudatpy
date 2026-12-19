from tudatpy.data_input.tracking_data import TrackingData

from . import RadioBase
from . import _range_calibrations as range_calibrations
from trk234 import SFDU
from pandas import DataFrame
import numpy as _np
from datetime import datetime, timedelta


class DerivedSraRangeConverter(RadioBase):
    """Converter for derived SRA range TNF records."""

    def extract(self, sfdu_list: list[SFDU]) -> DataFrame:
        """Extract derived SRA range records from SFDU objects.

        Parameters
        ----------
        sfdu_list : list[trk234.SFDU]
            SFDU records to inspect.

        Returns
        -------
        pandas.DataFrame
            Extracted derived SRA range records.
        """
        # Filter SFDU objects that represent SRA Range data.
        # - SRA Range format_code == 7
        # - Only keep decoded ones
        # - Skip records with invalid obs (obs == -1.0 and rng_type != 0)
        # - Skip if uplink frequency is zero
        # - Only keep 2W and 3W tracking mode
        # Type-2 uplink range CHDOs supply ul_cal_freq for station-cal conversion.
        calibration_frequencies = range_calibrations.collect_uplink_calibration_frequencies(
            sfdu_list
        )
        range_sfdu_list = [sfdu for sfdu in sfdu_list if sfdu.pri_chdo.format_code == 7]
        for sfdu in range_sfdu_list:
            sfdu.decode(sfdu.binarydata, label=False, agg_chdo=False, pri_chdo=False)
        range_sfdu = [
            sfdu
            for sfdu in range_sfdu_list
            if sfdu.is_decoded
            and (self.get_tracking_mode(sfdu) == "2W" or self.get_tracking_mode(sfdu) == "3W")
            and not (sfdu.trk_chdo.meas_rng == -1.0 and sfdu.trk_chdo.rng_type != 0)
            and sfdu.trk_chdo.ul_freq != 0.0
        ]

        data = {
            "epoch": [sfdu.timestamp() for sfdu in range_sfdu],
            "link_ends": [self.get_link_ends(sfdu) for sfdu in range_sfdu],
            "band": [self.get_band(sfdu) for sfdu in range_sfdu],
            "tracking_mode": [self.get_tracking_mode(sfdu) for sfdu in range_sfdu],
            "link_delays": [
                self.get_link_delays(sfdu, calibration_frequencies) for sfdu in range_sfdu
            ],
            "obs": [
                _np.mod(sfdu.trk_chdo.meas_rng, sfdu.trk_chdo.rng_modulo) for sfdu in range_sfdu
            ],
            "zero_phase_times": [self.get_zero_phase_times(sfdu) for sfdu in range_sfdu],
            "lowest_ranging_component": [sfdu.trk_chdo.last_comp_num for sfdu in range_sfdu],
        }

        return DataFrame(data)

    def process(self, range_df: DataFrame, spacecraftName: str | None = None) -> list[TrackingData]:
        """Convert derived SRA range records to tracking-data objects.

        Parameters
        ----------
        range_df : pandas.DataFrame
            Extracted derived SRA range records.
        spacecraftName : str, optional
            Optional spacecraft body name.

        Returns
        -------
        list[TrackingData]
            Tracking data objects.
        """

        tracking_data_list = []
        for link_end in range_df["link_ends"].unique():
            link_ends = self.build_link_ends(link_end, spacecraftName)
            df_le = range_df[range_df["link_ends"] == link_end]
            for band in df_le["band"].unique():
                df_band = df_le[df_le["band"] == band]
                for ttd in df_band["link_delays"].unique():
                    df_ttd = df_band[df_band["link_delays"] == ttd]
                    for lrc in df_ttd["lowest_ranging_component"].unique():
                        df_lrc = df_ttd[df_ttd["lowest_ranging_component"] == lrc]
                        # NOTE - we force to build a tracking data object per observable in order
                        # to store the conversion factor calculated in the dsnNWayRangeObservationModel.h
                        # A faster approach would be to use the dataframe apply method as done in
                        # the derivedDoppler converter.
                        for _, row in df_lrc.iterrows():
                            obs_values = [_np.array([row["obs"]], dtype=float).reshape((-1, 1))]
                            epoch_seconds = [self.to_utc_epoch(row["epoch"])]

                            tracking_data = TrackingData(
                                "DsnNWayRange",
                                link_ends,
                                obs_values,
                                epoch_seconds,
                                "receiver",
                                "UTC",
                            )
                            tracking_data.add_string_vector_ancillary_setting(
                                "frequency bands",
                                [
                                    self.frequencyBandsDict[band[0]],
                                    self.frequencyBandsDict[band[1]],
                                ],
                            )
                            tracking_data.add_double_ancillary_setting(
                                "DSN sequential range lowest ranging component", float(lrc)
                            )
                            tracking_data.add_double_vector_ancillary_setting(
                                "link ends time delays", list(ttd)
                            )
                            tracking_data_list.append(tracking_data)

        return tracking_data_list

    def get_link_delays(
        self,
        sfdu: SFDU,
        calibration_frequencies: dict | None = None,
    ) -> tuple[float, float, float]:
        """
        Returns the transmit time tag delay, spacecraft transmit delay, and receive time tag delay for a given SFDU record.
        The secondary CHDO has to be decoded before calling this function.

        There are several range calibration and delay fields in the records. The most crucial one is stn_cal, which represents
        the round-trip measured range calibration for a single pass. If the measured calibration has been split into two parts,
        it may appear in dl_stn_cal and ul_stn_cal.

        stn_cal contains the uplink, downlink, and array_delay calibrations. The array_delay is a delay that applies only to the downlink.
        If the calibration is split, it will be part of the dl_stn_cal field. The other calibration fields, rcv_timetag_delay and
        transmit_time_tag_delay, are nominal values and should be disregarded.

        Tudat uses range calibrations as time delays. The calibration is divided into rcvr (downlink) and xmtr (uplink) delays,
        which are set into each measurement.

        ``ul_stn_cal`` and ``dl_stn_cal`` are in range units whose RU is defined at
        ``ul_cal_freq`` (TRK-2-34 note 39), looked up from type-2 uplink range
        CHDOs. They are converted to seconds with that frequency, not with the
        type-7 ``ul_freq``. Z-height delays are already in seconds and are added
        to each leg.

        Parameters
        ----------
        sfdu : trk234.SFDU
            The SFDU record to extract the time tag delays from.
        calibration_frequencies : dict, optional
            ``(scft_id, ul_dss_id, ul_band)`` to ``ul_cal_freq`` map from type-2
            records. If omitted or unmatched, the type-7 ``ul_freq`` is used.

        Returns
        -------
        tuple(float, float, float)
            A tuple containing the transmit time tag delay, spacecraft transmit delay, and receive time tag delay.
            If the values are not valid or not provided, the function sets the delays to 0.
        """
        return range_calibrations.station_calibration_delays(sfdu, calibration_frequencies)

    def get_zero_phase_times(self, sfdu: SFDU) -> tuple[datetime, datetime]:
        """
        Get the zero phase times from the three way SRA Range.

        Parameters
        ----------
        sfdu : SFDU
            The SFDU object to extract the zero phase times from.

        Returns
        -------
        tuple
            A tuple containing the transmit and receive zero phase times.
        """

        return (
            sfdu.timestamp() + timedelta(seconds=sfdu.trk_chdo.transmit_inphs_time),
            sfdu.timestamp() + timedelta(seconds=sfdu.trk_chdo.rcv_inphs_time),
        )
