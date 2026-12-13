#pragma once
#include "resonance.h"
#include <span>

namespace resonance {
Complex radiation(const modes::Fiber &fiber, double index, int order, std::span<const double> radii,
                  Complex *output);

struct BendResult {
    Complex index;
    double residual;
    int iterations;
    std::vector<Complex> field;
};

// Five-point Cartesian Laplacian with Dirichlet faces and absorbing exterior.
// A is complex symmetric, not Hermitian. Store one band of A-shift I and
// reuse its LDL^T factors for inverse iteration. Check the original sparse
// operator residual independently of the factors before accepting a mode.
BendResult bend(const modes::Fiber &fiber, double radius, double limit, double seed, std::size_t side,
                double absorption, double *axis);
} // namespace resonance
