/*    Copyright (c) 2010-2019, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 */

#ifndef TUDAT_GAS_PROPERTIES_H
#define TUDAT_GAS_PROPERTIES_H

namespace tudat
{

namespace aerodynamics
{

//! Molecular collision diameter of Argon in m
constexpr static double DIAMETER_ARGON = 340E-12;

//! Molecular collision diameter of Atomic Hydrogen in m
constexpr static double DIAMETER_ATOMIC_HYDROGEN = 260E-12;

//! Molecular collision diameter of Helium in m
constexpr static double DIAMETER_HELIUM = 256E-12;

//! Molecular collision diameter of Nitrogen in m
constexpr static double DIAMETER_NITROGEN = 370E-12;

//! Molecular collision diameter of Oxygen in m
constexpr static double DIAMETER_OXYGEN = 358E-12;

//! Molecular collision diameter of Atomic Nitrogen in m
constexpr static double DIAMETER_ATOMIC_NITROGEN = 290E-12;

//! Molecular collision diameter of Atomic Oxygen in m
constexpr static double DIAMETER_ATOMIC_OXYGEN = 280E-12;

//! Molar mass of Argon in kg/mole
constexpr static double MOLAR_MASS_ARGON = 39.948E-3;

//! Molar mass of Atomic Hydrogen in kg/mole
constexpr static double MOLAR_MASS_ATOMIC_HYDROGEN = 1.008E-3;

//! Molar mass of Helium in kg/mole
constexpr static double MOLAR_MASS_HELIUM = 4.002602E-3;

//! Molar mass of Nitrogen in kg/mole
constexpr static double MOLAR_MASS_NITROGEN = 2.0 * 14.007E-3;

//! Molar mass of Oxygen in kg/mole
constexpr static double MOLAR_MASS_OXYGEN = 2.0 * 15.999E-3;

//! Molar mass of Atomic Nitrogen in kg/mole
constexpr static double MOLAR_MASS_ATOMIC_NITROGEN = 14.007E-3;

//! Molar mass of Atomic Oxygen in kg/mole
constexpr static double MOLAR_MASS_ATOMIC_OXYGEN = 15.999E-3;

//! Molar mass of (molecular) Hydrogen in kg/mole
constexpr static double MOLAR_MASS_HYDROGEN = 2.0 * 1.008E-3;

//! Molar mass of Carbon Monoxide in kg/mole
constexpr static double MOLAR_MASS_CARBON_MONOXIDE = 12.011E-3 + 15.999E-3;

//! Molar mass of Carbon Dioxide in kg/mole
constexpr static double MOLAR_MASS_CARBON_DIOXIDE = 12.011E-3 + 2.0 * 15.999E-3;

// Number of (translational and rotational) degrees of freedom of the species, used for the ratio of specific heats,
// gamma = 1 + 2 n / sum( n_i f_i ), with n_i the number density and f_i the degrees of freedom of species i (vibration neglected)

//! Degrees of freedom of Argon
constexpr static double DEGREES_OF_FREEDOM_ARGON = 3.0;

//! Degrees of freedom of Atomic Hydrogen
constexpr static double DEGREES_OF_FREEDOM_ATOMIC_HYDROGEN = 3.0;

//! Degrees of freedom of Helium
constexpr static double DEGREES_OF_FREEDOM_HELIUM = 3.0;

//! Degrees of freedom of Atomic Nitrogen
constexpr static double DEGREES_OF_FREEDOM_ATOMIC_NITROGEN = 3.0;

//! Degrees of freedom of Atomic Oxygen
constexpr static double DEGREES_OF_FREEDOM_ATOMIC_OXYGEN = 3.0;

//! Degrees of freedom of (molecular) Hydrogen
constexpr static double DEGREES_OF_FREEDOM_HYDROGEN = 5.0;

//! Degrees of freedom of (molecular) Nitrogen
constexpr static double DEGREES_OF_FREEDOM_NITROGEN = 5.0;

//! Degrees of freedom of (molecular) Oxygen
constexpr static double DEGREES_OF_FREEDOM_OXYGEN = 5.0;

//! Degrees of freedom of Carbon Monoxide
constexpr static double DEGREES_OF_FREEDOM_CARBON_MONOXIDE = 5.0;

//! Degrees of freedom of Carbon Dioxide (linear molecule)
constexpr static double DEGREES_OF_FREEDOM_CARBON_DIOXIDE = 5.0;

// Thermal diffusion factors of the species, used for the diffusive equilibrium in a thermosphere (neglected for the heavier
// species)

//! Thermal diffusion factor of Helium
constexpr static double THERMAL_DIFFUSION_FACTOR_HELIUM = -0.38;

//! Thermal diffusion factor of Atomic Hydrogen
constexpr static double THERMAL_DIFFUSION_FACTOR_ATOMIC_HYDROGEN = -0.40;

}  // namespace aerodynamics
}  // namespace tudat

#endif  // TUDAT_GAS_PROPERTIES_H_
