#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>

namespace coordinates {

// Use exactly the same sampling convention in the field solver and its public grid.
double sample(double limit, std::size_t count, std::size_t index);

void square_grid(double half, double cx, double cy, std::size_t side, double *x, double *y, double *z);

double spacing(std::span<const double> axis);

double mean(std::span<const double> axis);

std::pair<double, double> polar(double x, double y);

std::pair<double, double> rectangular(double rho, double phi);

} // namespace coordinates
