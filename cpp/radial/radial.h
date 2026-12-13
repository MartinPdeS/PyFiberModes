#pragma once
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <cstddef>
#include <numbers>
#include <span>
#include <numeric>
#include <vector>
#include <limits>

namespace radial {
// Cell-centred finite volumes, symmetrized with sqrt(r). The origin has
// zero flux and the outer Dirichlet face is half a cell from the last point.
void assemble(std::span<const double> index, double wavelength, double spacing, int order,
              std::span<double> diagonal, std::span<double> upper);

struct Eigenpair {
    double value, residual;
    std::vector<double> field;
};

// Sturm counts isolate one eigenvalue in the Gershgorin enclosure. A
// two-sided LDL factorization then joins the eigenvector near its peak,
// avoiding the unstable growing solution at either end of the grid.
Eigenpair eigenpair(std::span<const double> d, std::span<const double> e, std::size_t rank);
} // namespace radial
