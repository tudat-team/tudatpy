from typing import Any

from tudatpy.kernel.dynamics.environment_setup import (
    BodyListSettings,
    body_list_settings,
    body_settings,
)


def body_list_settings_from_defaults(
    default_bodies: list[str],
    global_frame_origin: str,
    global_frame_orientation: str,
    default_overrides: dict[str, dict[str, Any]] = {},
    other_bodies: dict[str, dict[str, Any]] = {},
) -> BodyListSettings:
    """Create the settings of a list of bodies from the default settings, and from models given per body.

    The models of a body are given by the name of the property of
    :class:`~tudatpy.dynamics.environment_setup.BodySettings` that they set, such as ``ephemeris_settings``.

    Parameters
    ----------
    default_bodies : list[str]
        Names of the bodies with default settings (see
        :func:`~tudatpy.dynamics.environment_setup.get_default_body_settings`).
    global_frame_origin : str
        Origin of the global frame.
    global_frame_orientation : str
        Orientation of the global frame.
    default_overrides : dict[str, dict[str, Any]], default = {}
        Models that replace the default ones, for any of the ``default_bodies``.
    other_bodies : dict[str, dict[str, Any]], default = {}
        All models of each body without default settings, such as a spacecraft.

    Returns
    -------
    BodyListSettings
        Settings of all bodies.

    Examples
    --------
    In this example, the Earth and the Sun get their default settings, except for the shape of the Earth, and a
    spacecraft is added:

    .. code-block:: python

        body_settings = environment_setup.body_list_settings_from_defaults(
            default_bodies=["Earth", "Sun"],
            global_frame_origin="Earth",
            global_frame_orientation="J2000",
            default_overrides={
                "Earth": {"shape_settings": environment_setup.shape.oblate_spherical_spice()}
            },
            other_bodies={
                "Spacecraft": {
                    "rigid_body_settings": environment_setup.rigid_body.constant_rigid_body_properties(400.0)
                }
            },
        )
    """

    without_default = default_overrides.keys() - set(default_bodies)
    if without_default:
        raise ValueError(f"default_overrides has bodies not in default_bodies: {without_default}")
    repeated = other_bodies.keys() & set(default_bodies)
    if repeated:
        raise ValueError(f"other_bodies has bodies that are also in default_bodies: {repeated}")

    frame = (global_frame_origin, global_frame_orientation)
    settings = {
        name: body_settings(name, True, *frame, **default_overrides.get(name, {}))
        for name in default_bodies
    } | {
        name: body_settings(name, False, *frame, **models) for name, models in other_bodies.items()
    }
    return body_list_settings(settings, *frame)
