#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace propagation {
using Complex = std::complex<double>;
using Values = std::vector<Complex>;
using Coupling = std::function<Values(double)>;
constexpr Complex minus_i{0, -1};

Values multiply(const Values &a, const Values &b, std::size_t n, std::size_t columns);

// Scaling bounds the matrix infinity norm by 1/2. The remaining Taylor
// tail after degree 16 is below double precision before squaring.
Values exponential(Values matrix, std::size_t n, double distance);

struct System {
    std::vector<double> beta;
    Values constant;
    Coupling varying;
    double rtol, atol, max_step, first_step;

    Values derivative(double position, const Values &state) const;

    // Dormand-Prince 5(4) with step control on the complex envelope.
    void advance(double start, double end, Values &state, double &step) const;

    void run(const std::vector<double> &positions, Values state, Complex *output);
};
} // namespace propagation
