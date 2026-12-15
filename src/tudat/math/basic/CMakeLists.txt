#    Copyright (c) 2010-2019, Delft University of Technology
#    All rigths reserved
#
#    This file is part of the Tudat. Redistribution and use in source and
#    binary forms, with or without modification, are permitted exclusively
#    under the terms of the Modified BSD license. You should have received
#    a copy of the license with this file. If not, please or visit:
#    http://tudat.tudelft.nl/LICENSE.
#

# Add source files.
set(basic_mathematics_SOURCES
        "coordinateConversions.cpp"
        "legendrePolynomials.cpp"
        "nearestNeighbourSearch.cpp"
        "numericalDerivative.cpp"
        "sphericalHarmonics.cpp"
        "sphericalHarmonicTransformations.cpp"
        "polyhedron.cpp"
        "ellipsoidalHarmonics.cpp"
        "rotationAboutArbitraryAxis.cpp"
        "cayleyKleinParameters.cpp"
        "wignerDMatrices.cpp"
        "basicMathematicsFunctions.cpp"
        "coordinateConversions.cpp"
        "linearAlgebra.cpp"
        "leastSquaresEstimation.cpp"
        "leastSquaresPolynomialFit.cpp"
        "rotationRepresentations.cpp"
        )

# Add header files.
set(basic_mathematics_HEADERS
        "basicFunction.h"
        "convergenceException.h"
        "cayleyKleinParameters.h"
        "coordinateConversions.h"
        "function.h"
        "functionProxy.h"
        "legendrePolynomials.h"
        "linearAlgebra.h"
        "nearestNeighbourSearch.h"
        "numericalDerivative.h"
        "sphericalHarmonics.h"
        "polyhedron.h"
        "ellipsoidalHarmonics.h"
        "rotationAboutArbitraryAxis.h"
        "basicMathematicsFunctions.h"
        "coordinateConversions.h"
        "linearAlgebra.h"
        "mathematicalConstants.h"
        "leastSquaresEstimation.h"
        "leastSquaresPolynomialFit.h"
        "rotationRepresentations.h"
        "sphericalHarmonicTransformations.h"
        "wignerDMatrices.h"
        )

# Add library.
TUDAT_ADD_LIBRARY("basic_mathematics"
        "${basic_mathematics_SOURCES}"
        "${basic_mathematics_HEADERS}"
        PUBLIC_LINKS tudat_basics
        )
