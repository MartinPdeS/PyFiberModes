#pragma once

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>

namespace bessel {
using Complex = std::complex<double>;
enum class Kind { J, Y, I, K, H };
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity = std::numeric_limits<double>::infinity();

Complex value(Kind kind, int order, Complex argument);

Complex evaluate(Kind kind, int order, Complex argument, bool derivative);

void positive_zeros(int order, std::span<double> roots);
} // namespace bessel
