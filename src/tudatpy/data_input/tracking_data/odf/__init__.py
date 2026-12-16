"""ODF tracking-data loading."""

from tudatpy.kernel.data_input.tracking_data.odf import (
    OdfCommonDataBlock,
    OdfClockOffsetBlock,
    OdfDataBlock,
    OdfDataSpecificBlock,
    OdfDataType,
    OdfDopplerDataBlock,
    OdfRampBlock,
    RawOdfFileContents,
    read_raw_odf_file_contents,
    convert_raw_odf_file_contents,
)
from tudatpy.kernel.data_input.tracking_data.odf import read_odf_data as _read_odf_data
from tudatpy.kernel.data_input.tracking_data import (
    RampedFrequencySupplementaryData,
    TrackingData,
    TrackingSupplementaryData,
)

# Frequency limits [Hz] of the bands of the ramps (transmitter frequencies)
_RAMP_FREQUENCY_LIMITS = {
    "S-band": (1.0e9, 4.0e9),
    "X-band": (4.0e9, 20.0e9),
    "Ka-band": (20.0e9, 50.0e9),
}


def read_odf_data(
    odf_file_names: list[str],
    spacecraft_name: str,
    earth_name: str = "Earth",
    verbose_output: bool = True,
    observable_types: list[str] | None = None,
    frequency_bands: list[str] | None = None,
    epoch_start: float | None = None,
    epoch_end: float | None = None,
    doppler_count_time: float | None = None,
) -> tuple[list[TrackingData], list[TrackingSupplementaryData]]:
    """Read ODF files and convert them to tracking-data containers.

    The reader parses the raw ODF contents, which can also be inspected with
    :func:`read_raw_odf_file_contents`, and converts the selected tracking
    records to Tudat :class:`~tudatpy.data_input.tracking_data.TrackingData`
    and :class:`~tudatpy.data_input.tracking_data.TrackingSupplementaryData` objects
    using the :func:`convert_raw_odf_file_contents` function.

    Parameters
    ----------
    odf_file_names : list[str]
        Paths to ODF files.
    spacecraft_name : str
        Name assigned to the spacecraft link end (to be used for all files).
    earth_name : str, default="Earth"
        Name assigned to the Earth body (to be used only when it is needed
        to place the ground stations on a body not named 'Earth').
    verbose_output : bool, default=True
        Whether reader progress is printed (to be used for all files).
    observable_types : list[str] | None, default=None
        Observable types of the tracking data to keep (e.g. ``"DsnNWayAveragedDoppler"``); all if None.
    frequency_bands : list[str] | None, default=None
        Frequency bands (``"S-band"``, ``"X-band"`` or ``"Ka-band"``) of the tracking data to keep: the data
        whose uplink and downlink bands are both in this list, and the frequency ramps in these bands (S-band:
        1 to 4 GHz, X-band: 4 to 20 GHz, Ka-band: 20 to 50 GHz), since a station may transmit in two bands;
        all if None.
    epoch_start, epoch_end : float | None, default=None
        Bounds of the epochs of the observations to keep, in UTC seconds since J2000.
    doppler_count_time : float | None, default=None
        Count time (in seconds) to which the averaged Doppler observations are compressed when the tracking data is
        converted to an observation dataset (see
        :meth:`~tudatpy.data_input.tracking_data.TrackingData.set_doppler_compression`); not compressed if None.

    Returns
    -------
    tuple[list[TrackingData], list[TrackingSupplementaryData]]
        Tracking data objects and supplementary data objects.
    """
    tracking_data, supplementary_data = _read_odf_data(
        odf_file_names, spacecraft_name, earth_name, verbose_output
    )
    selected_tracking_data = []
    for data in tracking_data:
        if observable_types is not None and data.observable_type not in observable_types:
            continue
        bands = data.get_ancillary_settings_string_vector().get("frequency bands", [])
        if frequency_bands is not None and not set(bands) <= set(frequency_bands):
            continue
        epochs = [float(epoch) for epoch in data.epochs]
        for index in reversed(range(len(epochs))):
            if (epoch_start is not None and epochs[index] < epoch_start) or (
                epoch_end is not None and epochs[index] > epoch_end
            ):
                data.remove_single_observation_entry(index)
        if doppler_count_time is not None and data.observable_type == "DsnNWayAveragedDoppler":
            data.set_doppler_compression(doppler_count_time)
        if len(data.epochs) > 0:
            selected_tracking_data.append(data)
    if frequency_bands is not None:
        limits = [_RAMP_FREQUENCY_LIMITS[band] for band in frequency_bands]
        for data in supplementary_data:
            data.frequency_supplementary_data = [
                (
                    RampedFrequencySupplementaryData(
                        [
                            ramp
                            for ramp in block.frequency_ramps
                            if any(lower <= ramp.start_frequency < upper for lower, upper in limits)
                        ]
                    )
                    if isinstance(block, RampedFrequencySupplementaryData)
                    else block
                )
                for block in data.frequency_supplementary_data
            ]
    return selected_tracking_data, supplementary_data


__all__ = [
    "read_odf_data",
    "OdfCommonDataBlock",
    "OdfClockOffsetBlock",
    "OdfDataBlock",
    "OdfDataSpecificBlock",
    "OdfDataType",
    "OdfDopplerDataBlock",
    "OdfRampBlock",
    "RawOdfFileContents",
    "read_raw_odf_file_contents",
    "convert_raw_odf_file_contents",
]
