#include "coordinates.h"

namespace coordinates {

double sample(double limit, std::size_t count, std::size_t index) {
    return index == count - 1 ? limit : index * (2 * limit / (count - 1)) - limit;
}

void square_grid(double half, double cx, double cy, std::size_t side, double *x, double *y, double *z) {
    for (std::size_t i = 0; i < side; ++i) {
        const double xi = sample(half, side, i) + cx;
        for (std::size_t j = 0; j < side; ++j) {
            const auto offset = i * side + j;
            x[offset] = xi;
            y[offset] = sample(half, side, j) + cy;
            z[offset] = 0;
        }
    }
}

double spacing(std::span<const double> axis) {
    // A mesh repeats each coordinate. Find the first two distinct positions
    // in ascending order without sorting or allocating an array of unique values.
    double first = std::numeric_limits<double>::infinity(), second = first;
    for (double value : axis) {
        if (value < first) {
            second = first;
            first = value;
        } else if (value > first && value < second) {
            second = value;
        }
    }
    if (!std::isfinite(second))
        throw std::invalid_argument("spacing requires at least two distinct coordinates");
    return second - first;
}

double mean(std::span<const double> axis) {
    if (axis.empty()) throw std::invalid_argument("cannot center an empty axis");
    return std::accumulate(axis.begin(), axis.end(), 0.0L) / axis.size();
}

std::pair<double, double> polar(double x, double y) {
    return {std::hypot(x, y), std::atan2(y, x)};
}

std::pair<double, double> rectangular(double rho, double phi) {
    return {rho * std::cos(phi), rho * std::sin(phi)};
}

} // namespace coordinates
