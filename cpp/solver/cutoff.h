#pragma once
#include "solver.h"

namespace modes {
// At cutoff beta = n_exterior*k. Reduce both interfaces to dimensionless
// transverse arguments. In evanescent regions the basis is I,K instead of J,Y.
struct ThreeLayer {
    double a, b, c, ratio, contrast, scale;
    explicit ThreeLayer(const Fiber &f)
        : a(square(f.indices[0])), b(square(f.indices[1])), c(square(f.indices[2])),
          ratio(f.radii[0] / f.radii[1]), contrast((c - b) / (c + b)), scale(std::max(a, b) - c) {}

    double equation(double v, Mode mode) const;

    double solve(Mode mode, int budget) const;
};

double modal_cutoff(const Fiber &fiber, Mode mode, int budget);
} // namespace modes
