from tudatpy.kernel.dynamics.environment import *


def __getattr__(name):

    if name == "Tle":
        from tudatpy._deprecation import deprecation_warning
        from tudatpy.dynamics.environment_setup.ephemeris import Tle

        deprecation_warning(
            "tudatpy.dynamics.environment.Tle", "tudatpy.dynamics.environment_setup.ephemeris.Tle"
        )
        return Tle
    raise AttributeError(f"module {__name__} has no attribute {name}")


# PiecewiseLinearFrequencyInterpolator functions that could be used on the transmitting frequency
# calculator of loaded tracking data before it became a MultiBandFrequencyInterpolator
_DEPRECATED_SINGLE_BAND_ATTRIBUTES = {
    "start_times",
    "end_times",
    "ramp_rates",
    "start_frequencies",
    "compute_current_frequency",
    "add_frequency_interpolator",
}


def _get_deprecated_single_band_attribute(self, name):
    """Temporary backwards compatibility: forward the deprecated PiecewiseLinearFrequencyInterpolator
    functions to the calculator of the band, if the MultiBandFrequencyInterpolator has a single band.
    """
    if name not in _DEPRECATED_SINGLE_BAND_ATTRIBUTES:
        raise AttributeError(f"'MultiBandFrequencyInterpolator' object has no attribute '{name}'")

    bands = self.available_bands
    if len(bands) != 1:
        raise AttributeError(
            f"Cannot use MultiBandFrequencyInterpolator.{name}: this deprecated function is only "
            f"available if the calculator has a single frequency band, but it has {len(bands)} "
            f"bands ({', '.join(band.name for band in bands)}). Retrieve the calculator of the "
            f"required band first, with GroundStation.get_transmitting_frequency_calculator(band) "
            f"or MultiBandFrequencyInterpolator.get_band_interpolator(band), and use {name} on "
            f"that calculator."
        )

    from tudatpy._deprecation import deprecation_warning

    band_name = bands[0].name
    deprecation_warning(
        f"MultiBandFrequencyInterpolator.{name}",
        f"GroundStation.get_transmitting_frequency_calculator(FrequencyBands.{band_name}).{name} "
        f"(or MultiBandFrequencyInterpolator.get_band_interpolator(FrequencyBands.{band_name})"
        f".{name})",
    )
    return getattr(self.get_band_interpolator(bands[0]), name)


MultiBandFrequencyInterpolator.__getattr__ = _get_deprecated_single_band_attribute
