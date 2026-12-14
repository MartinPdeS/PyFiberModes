#pragma once
#include "assignment.h"
#include "fields.h"
#include "spectrum.h"
#include "cutoff.h"
#include <numeric>

namespace modes {
using Matrix = std::vector<Complex>;

// Small dense, complex one-sided Jacobi SVD. Work with A directly so
// nearly dependent columns do not lose another factor of condition number.
// Columns of left contain U after normalization, and right contains V.
struct Decomposition {
    std::size_t n;
    Matrix left, right;
    std::vector<double> sigma;
    Decomposition(Matrix values, std::size_t size);

    Matrix polar();

    Matrix least_squares(const Matrix &rhs) const;
};

Matrix project(const FieldGrid &target, const std::vector<GridPtr> &basis);

struct Alignment {
    std::vector<std::size_t> order;
    Matrix aligned;
    std::vector<double> confidence, phase;
    Alignment(std::span<const Complex> previous, std::span<const Complex> current,
              std::span<const double> indices, double tolerance);
};

// Each trajectory owns only two field bases. Disjoint lines can be
// processed concurrently after the root grid has been evaluated.
struct Tracking {
    std::string method;
    bool radial, area, cutoffs;
    std::size_t side;
    double limit, tolerance;

    void run(const Grid &grid, std::vector<Spectrum> &values, int workers) const;
};
} // namespace modes
