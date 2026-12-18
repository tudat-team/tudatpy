"""Observer-dependent corrections.

Aberration depends on how fast the observer is moving, so it needs an ephemeris
and cannot run while the descriptor is being parsed.  It is applied by
:meth:`NSDBDataset.frame` when a system of bodies is supplied, and skipped
otherwise.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from ..frame import NOT_GIVEN, CoordinateKind, FrameCenter, ReferenceFrame, StandardFrame
from .preprocessing import aberration, observatories

#: WGS84 ellipsoid, used to place a station from its geodetic coordinates.
_EARTH_SEMI_MAJOR_AXIS = 6378137.0
_EARTH_FLATTENING = 1.0 / 298.257223563


def correct(frame: StandardFrame, bodies) -> StandardFrame:
    """Remove aberration from an apparent RA/Dec frame.

    A frame that is already astrometric, or that carries something other than an
    RA/Dec pair, is returned unchanged: aberration is a property of a direction,
    and the other coordinate kinds are not directions.

    Args:
        frame: The frame to correct.
        bodies: A system of bodies holding an Earth ephemeris.

    Returns:
        The corrected frame, or ``frame`` itself when nothing applies.
    """
    if frame.reference_frame is not ReferenceFrame.APPARENT:
        return frame
    if frame.coordinate_kind is not CoordinateKind.RA_DEC:
        return frame
    if bodies is None or not bodies.does_body_exist("Earth"):
        return frame

    data = frame.data
    ra = data["first_value"].to_numpy(dtype=float)
    dec = data["second_value"].to_numpy(dtype=float)
    given = np.isfinite(ra) & np.isfinite(dec) & (ra != NOT_GIVEN) & (dec != NOT_GIVEN)
    if not given.any():
        return frame

    epochs = data["epoch_tdb"].to_numpy(dtype=float)
    velocity = _observer_velocity(bodies.get("Earth"), epochs, frame, data)
    corrected_ra, corrected_dec = aberration.correct_to_astrometric(
        ra[given], dec[given], velocity[given]
    )

    corrected = data.copy()
    corrected.loc[given, "first_value"] = corrected_ra
    corrected.loc[given, "second_value"] = corrected_dec
    return replace(frame, data=corrected, reference_frame=ReferenceFrame.ASTROMETRIC)


def _observer_velocity(earth, epochs: np.ndarray, frame: StandardFrame, data) -> np.ndarray:
    """Barycentric velocity of the observer at each epoch, in m/s, in J2000."""
    velocity = np.array([earth.ephemeris.cartesian_velocity(float(t)) for t in epochs])
    if frame.frame_center is not FrameCenter.TOPOCENTRIC or not len(data):
        return velocity

    code = str(data["observatory_code"].iloc[0])
    if not code:
        return velocity
    try:
        info = observatories.get_observatory_info(code)
    except (KeyError, FileNotFoundError):
        return velocity

    position = _station_position(info)
    for index, epoch in enumerate(epochs):
        rotation = earth.rotation_model.body_fixed_to_inertial_rotation(float(epoch))
        omega = earth.rotation_model.angular_velocity_in_inertial_frame(float(epoch))
        velocity[index] += np.cross(omega, rotation @ position)
    return velocity


def _station_position(info) -> np.ndarray:
    """Station position in the Earth-fixed frame, in metres."""
    latitude = info.latitude_radians
    longitude = info.longitude_radians
    eccentricity_squared = _EARTH_FLATTENING * (2.0 - _EARTH_FLATTENING)
    prime_vertical = _EARTH_SEMI_MAJOR_AXIS / np.sqrt(
        1.0 - eccentricity_squared * np.sin(latitude) ** 2
    )
    return np.array(
        [
            (prime_vertical + info.altitude_m) * np.cos(latitude) * np.cos(longitude),
            (prime_vertical + info.altitude_m) * np.cos(latitude) * np.sin(longitude),
            (prime_vertical * (1.0 - eccentricity_squared) + info.altitude_m) * np.sin(latitude),
        ]
    )
