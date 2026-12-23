"""
Ramp converter
"""

import datetime
from enum import Enum, auto

from pandas import DataFrame, concat
from trk234 import SFDU, bands

# Tolerance for comparing ramp frequencies and rates, corresponding to the precision of TNF data
RAMP_TOLERANCE = 1e-6


class OpenRampHandling(Enum):
    """Strategy for closing open-ended ramp intervals.
    The last ramp interval of each station and uplink band has no later record that ends it. If its rate is zero,
    the transmitter holds a constant frequency (e.g. after a type 4 ramp record), which is the
    normal state at the end of a file: such an interval is closed without applying this strategy.
    If its rate is non-zero, the file ends during a ramp, and this strategy is applied.

    In all cases, the open interval is closed by setting ``end_time = start_time + 1 s``.
    """

    raise_exception = auto()
    """Raise a ``ValueError`` if any open ramp is found."""

    close_silently = auto()
    """Close open ramps silently by setting ``end_time = start_time + 1 s``. This implies that the frequency needs to be extrapolated."""

    print_warning = auto()
    """Close open ramps with a unit interval and print a warning every time."""

    print_warning_once = auto()
    """Close open ramps with a unit interval and print a warning only on the first occurrence."""


class RampConverter:
    """Converter for ramp TNF records."""

    def __init__(self) -> None:
        self.warning_printed = False

    def extract(self, sfdu_list: list[SFDU]) -> DataFrame:
        """Extract ramp records from SFDU objects.

        Parameters
        ----------
        sfdu_list : list[trk234.SFDU]
            SFDU records to inspect.

        Returns
        -------
        pandas.DataFrame
            Extracted ramp records.
        """
        # Filter SFDU objects that represent ramp data.
        # - Ramp format_code == 9
        # - Only keep decoded ones
        # - Only keep ramp types 0, 1, 4, 5
        ramp_sfdu_list = [sfdu for sfdu in sfdu_list if sfdu.pri_chdo.format_code == 9]
        for sfdu in ramp_sfdu_list:
            sfdu.decode(sfdu.binarydata, label=False, agg_chdo=False, pri_chdo=False)
        ramp_sfdu_list = [sfdu for sfdu in ramp_sfdu_list if sfdu.is_decoded]
        ramp_sfdu = [
            sfdu
            for sfdu in ramp_sfdu_list
            if sfdu.is_decoded and (sfdu.trk_chdo.ramp_type in (0, 1, 4, 5))
        ]

        data = {
            "epoch": [sfdu.timestamp() for sfdu in ramp_sfdu],
            "station": ["DSS-" + str(sfdu.sec_chdo.ul_dss_id) for sfdu in ramp_sfdu],
            "band": [bands[sfdu.sec_chdo.ul_band] for sfdu in ramp_sfdu],
            "type": [sfdu.trk_chdo.ramp_type for sfdu in ramp_sfdu],
            "freq": [sfdu.trk_chdo.ramp_freq for sfdu in ramp_sfdu],
            "rate": [sfdu.trk_chdo.ramp_rate for sfdu in ramp_sfdu],
        }

        return DataFrame(data)

    @staticmethod
    def _continues_interval(
        interval: dict, event_time, event_freq: float, event_rate: float
    ) -> bool:
        """Whether a ramp record matches the frequency and rate of an interval, extrapolated to the record epoch."""
        delta_t = (event_time - interval["epoch"]).total_seconds()
        expected_freq = interval["freq"] + interval["rate"] * delta_t
        return (
            abs(event_freq - expected_freq) <= RAMP_TOLERANCE
            and abs(event_rate - interval["rate"]) <= RAMP_TOLERANCE
        )

    def process(self, ramp_df: DataFrame) -> DataFrame:
        """
        Concatenate ramp records and merge them per station and uplink band following these rules:

        1. Each ramp DataFrame has an 'epoch' column and a 'type' column.
           A row with type 0, 1, 4, or 5 starts a new ramp with its (freq, rate); rows of other types are ignored.
           A ramp end event thus starts a ramp in which the frequency is held.
        2. When a new ramp starts, the previous ramp's end time is updated to the new ramp's start time.
           Ramps of zero duration (events at the same epoch) are dropped. At the same epoch,
           end events (types 4, 5) are processed before start events (types 0, 1), so that
           the start event defines the ramp.
        3. If a new event is a continuation of the previous ramp, meaning that its
           frequency equals the frequency extrapolated from the previous ramp's (freq, rate)
           and its rate matches the previous ramp's rate (within a tolerance),
           then update the previous ramp's end time and do not add a new record.
        4. If two ramp intervals (with fully specified end times) overlap,
           the new ramp takes priority and the previous ramp's end time is updated
           to the new ramp's start time.

        Ramp merging is done separately per station and per uplink band.
        A default tolerance of 1e-6 Hz is used when comparing frequency and rate values, which corresponds to the precision from TNF data.

        Parameters
        ----------
        ramp_df : pandas.DataFrame
            Ramp DataFrame to process. Each DataFrame must have at least the columns:
            "station", "epoch" (datetime-like), "type" (int), "freq" (float), "rate" (float), and "band" (str).

        Returns
        -------
        pandas.DataFrame
            A merged ramp DataFrame with ramp intervals merged per station and band.
        """
        merged_dfs = []
        group_columns = ["station", "band"]
        for _, group in ramp_df.groupby(group_columns, dropna=False):
            group = group.sort_values(["epoch", "type"], ascending=[True, False])
            group = group.reset_index(drop=True)
            merged_intervals = []
            current_interval = None
            for _, row in group.iterrows():
                event_type = row["type"]
                event_time = row["epoch"]
                event_freq = row["freq"]
                event_rate = row["rate"]

                if event_type not in (0, 1, 4, 5):
                    continue

                # Start a new interval if there is no current interval
                if current_interval is None:
                    current_interval = row.to_dict()
                    current_interval["end_time"] = None
                    continue

                # Extend the current interval to this event
                if self._continues_interval(current_interval, event_time, event_freq, event_rate):
                    if event_time > current_interval["epoch"]:
                        current_interval["end_time"] = event_time
                    continue

                # End the current interval and start a new one if the event does not continue it
                if event_time > current_interval["epoch"]:
                    current_interval["end_time"] = event_time
                    merged_intervals.append(current_interval)

                current_interval = row.to_dict()
                current_interval["end_time"] = None

            if current_interval is not None:
                merged_intervals.append(current_interval)

            merged_intervals = sorted(merged_intervals, key=lambda x: x["epoch"])
            final_intervals = []
            for interval in merged_intervals:
                if final_intervals:
                    last = final_intervals[-1]
                    if last.get("end_time") is not None and interval["epoch"] < last["end_time"]:
                        last["end_time"] = interval["epoch"]
                final_intervals.append(interval)
            merged_dfs.append(DataFrame(final_intervals))

        merged_df = concat(merged_dfs, ignore_index=True)
        cols = list(merged_df.columns)
        if "epoch" in cols and "end_time" in cols:
            remaining = [c for c in cols if c not in ["epoch", "end_time"]]
            merged_df = merged_df[["epoch", "end_time"] + remaining]
        merged_df = merged_df.rename(columns={"epoch": "start_time"})

        return merged_df

    def handle_open_ramps(
        self,
        ramp_df: DataFrame,
        handling: OpenRampHandling = OpenRampHandling.print_warning_once,
    ) -> DataFrame:
        """
        Handle open-ended ramp intervals.

        All open intervals are closed with ``end_time = start_time + 1 s``. Beyond its end time, the frequency of the
        last interval is extrapolated by the frequency interpolator. Open intervals with zero rate (e.g. after a
        ramp record of type 4, "end of ramps") hold a constant frequency, and are closed without applying
        ``handling``; ``handling`` is applied to open intervals with non-zero rate only.

        Parameters
        ----------
        ramp_df : pandas.DataFrame
            Processed ramp DataFrame with "start_time", "end_time" and "rate" columns.
        handling : OpenRampHandling
            Strategy for open ramp intervals with non-zero rate.

        Returns
        -------
        pandas.DataFrame
            Copy of ``ramp_df`` with ``end_time`` values of ``NaT`` populated.
        """
        ramp_df = ramp_df.copy()
        open_mask = ramp_df["end_time"].isna()
        if not open_mask.any():
            return ramp_df

        open_ramping_mask = open_mask & (ramp_df["rate"].abs() > RAMP_TOLERANCE)
        if open_ramping_mask.any():
            match handling:
                case OpenRampHandling.raise_exception:
                    raise ValueError("Open-ended ramping intervals found in ramp DataFrame.")
                case OpenRampHandling.print_warning:
                    print(
                        "Warning: open-ended ramping intervals found. Closing with default duration."
                    )
                case OpenRampHandling.print_warning_once:
                    if not self.warning_printed:
                        print(
                            "Warning: open-ended ramping intervals found. Closing with default duration."
                        )
                        self.warning_printed = True
                case OpenRampHandling.close_silently:
                    pass

        ramp_df.loc[open_mask, "end_time"] = ramp_df.loc[
            open_mask, "start_time"
        ] + datetime.timedelta(seconds=1)
        return ramp_df
