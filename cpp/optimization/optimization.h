#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// The optimizer owns its populations. All coordinates are fractions of the
// physical bounds so meter and dimensionless variables have comparable scales.
namespace design {
using Point = std::vector<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();

struct Candidate {
    Point x;
    double loss = infinity;
    bool operator<(const Candidate &other) const { return loss < other.loss; }
};

struct Search {
    std::function<double(const Point &)> objective;
    int evaluations = 0;
    bool converged = false;

    Candidate evaluate(Point x);

    // One-dimensional bounded Brent minimization. Always evaluate both
    // endpoints because the best physically feasible design can be a bound.
    Candidate bounded(double tolerance, int iterations);

    Candidate simplex(Point start, const Point &tolerance, double ftol, int iterations);

    Candidate evolution(std::size_t n, int multiplier, int iterations, unsigned seed, double relative,
                        double absolute, double crossover, double low, double high, bool polish);
};
} // namespace design
