#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace modes {
// Hungarian shortest augmenting paths for square modal overlap matrices.
// Column zero is the unmatched sentinel. Each augmentation preserves
// the optimal matching for the rows visited so far.
void assign_modes(std::span<const std::complex<double>> overlaps, std::span<std::size_t> order);
} // namespace modes
