import tudatpy.constants as constants


def test_constant_values():
    assert constants.SEA_LEVEL_GRAVITATIONAL_ACCELERATION == 9.80665

    assert constants.JULIAN_DAY == 86400.0

    assert constants.JULIAN_DAY_LONG == 86400.0

    assert constants.JULIAN_YEAR_IN_DAYS == 365.25

    assert constants.JULIAN_YEAR_IN_DAYS == 365.25

    assert constants.JULIAN_YEAR == 31557600.0

    assert constants.SIDEREAL_DAY == 86164.09054

    assert constants.SIDEREAL_YEAR_IN_DAYS == 365.25636

    assert constants.SIDEREAL_YEAR == 31558149.504

    assert constants.SPEED_OF_LIGHT == 299792458.0

    assert constants.SPEED_OF_LIGHT_LONG == 299792458.0

    assert constants.GRAVITATIONAL_CONSTANT == 6.67430e-11

    assert constants.MOLAR_GAS_CONSTANT == 8.3144598

    assert constants.PLANCK_CONSTANT == 6.626070040e-34

    assert constants.AVOGADRO_CONSTANT == 6.022140857e23

    assert (
        constants.BOLTZMANN_CONSTANT == constants.MOLAR_GAS_CONSTANT / constants.AVOGADRO_CONSTANT
    )

    assert constants.STEFAN_BOLTZMANN_CONSTANT == 5.670366648454343e-08

    assert constants.INVERSE_SQUARE_SPEED_OF_LIGHT == 1.1126500560536185e-17

    assert constants.INVERSE_QUARTIC_SPEED_OF_LIGHT == 1.2379901472361205e-34

    assert constants.INVERSE_QUINTIC_SPEED_OF_LIGHT == 4.129490633270435e-43

    assert constants.VACUUM_PERMEABILITY == 1.2566370614359173e-06

    assert constants.VACUUM_PERMITTIVITY == 8.85418781762039e-12

    assert constants.LG_TIME_RATE_TERM == 6.969290134e-10

    assert constants.LG_TIME_RATE_TERM_LONG == 6.969290134e-10
