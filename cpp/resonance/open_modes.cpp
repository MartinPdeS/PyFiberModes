#include "open_modes.h"

namespace resonance {

Complex radiation(const modes::Fiber &fiber, double index, int order, std::span<const double> radii,
                  Complex *output) {
    if (fiber.indices.size() != 2 || order < 0 || order > std::numeric_limits<int>::max() - 4 ||
        !(index > 0 && index < *std::min_element(fiber.indices.begin(), fiber.indices.end())))
        throw std::invalid_argument("invalid radiation state");
    const double r = fiber.radii.front();
    auto transverse = [&](double n) { return fiber.k * std::sqrt(n * n - index * index); };
    const double a = transverse(fiber.indices[0]), b = transverse(fiber.indices[1]);
    State core{bessel::value(Kind::J, order, a * r), a * bessel::evaluate(Kind::J, order, a * r, true)};
    State outgoing{bessel::value(Kind::H, order, b * r), b * bessel::evaluate(Kind::H, order, b * r, true)};
    State incoming{std::conj(outgoing.amplitude), std::conj(outgoing.slope)};
    const auto divisor = determinant(core, outgoing);
    if (!(std::abs(divisor) > 0)) throw std::runtime_error("singular radiation interface");
    const auto coefficient = determinant(incoming, outgoing) / divisor;
    const auto reflection = -determinant(core, incoming) / divisor;
    for (double x : radii) {
        if (!(x >= 0 && std::isfinite(x))) throw std::invalid_argument("invalid radiation radius");
        if (x < r)
            *output++ = coefficient * bessel::value(Kind::J, order, a * x);
        else {
            const auto wave = bessel::value(Kind::H, order, b * x);
            *output++ = std::conj(wave) + reflection * wave;
        }
    }
    return reflection;
}

BendResult bend(const modes::Fiber &fiber, double radius, double limit, double seed, std::size_t side,
                double absorption, double *axis) {
    using modes::square;
    if (side < 15 || !(limit > 0 && limit < radius / 10 && seed > 0 && absorption > 0) ||
        !std::isfinite(radius + limit + seed + absorption))
        throw std::invalid_argument("invalid bend inputs");
    std::vector<Complex> band;
    if (side > band.max_size() / side / side / 2) throw std::length_error("bend grid too large");
    const auto n = side * side, width = side + 1;
    const double h = 2 * limit / width, off = 1 / square(h * fiber.k);
    for (std::size_t i = 0; i < side; ++i) axis[i] = h * (i + 1) - limit;
    band.resize(n * width);
    std::vector<Complex> diagonal(n), x(n, 1.), product(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double u = axis[i % side], v = axis[i / side];
        const auto layer =
            std::lower_bound(fiber.radii.begin(), fiber.radii.end(), std::hypot(u, v)) - fiber.radii.begin();
        const double sponge = square(std::max(0., 4 * std::max(std::abs(u), std::abs(v)) / limit - 3));
        const Complex index{fiber.indices[layer] * (1 + u / radius), absorption * sponge};
        diagonal[i] = index * index - 4 * off;
        band[i * width] = diagonal[i] - square(seed);
        if (i % side != side - 1) band[i * width + 1] = off;
        if (i + side < n) band[i * width + side] = off;
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto row = band.data() + i * width;
        const auto length = std::min(width, n - i);
        if (!(std::abs(row[0]) > std::numeric_limits<double>::epsilon() * off))
            throw std::runtime_error("singular bend shift, change the index guess");
        for (std::size_t j = 1; j < length; ++j) {
            if (row[j] == Complex{}) continue;
            const auto factor = row[j] / row[0];
            auto target = row + j * width;
            for (std::size_t k = j; k < length; ++k) target[k - j] -= factor * row[k];
            row[j] = factor;
        }
    }
    for (int iteration = 1; iteration <= 256; ++iteration) {
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 1; j < std::min(width, n - i); ++j) x[i + j] -= band[i * width + j] * x[i];
        double norm = 0;
        for (std::size_t i = n; i-- > 0;) {
            x[i] /= band[i * width];
            for (std::size_t j = 1; j < std::min(width, n - i); ++j) x[i] -= band[i * width + j] * x[i + j];
            norm += std::norm(x[i]);
        }
        if (!(norm > 0 && std::isfinite(norm))) throw std::runtime_error("invalid bend iterate");
        const double scale = 1 / std::sqrt(norm);
        for (auto &value : x) value *= scale;
        Complex eigenvalue{};
        for (std::size_t i = 0; i < n; ++i) {
            auto value = diagonal[i] * x[i];
            if (i >= side) value += off * x[i - side];
            if (i + side < n) value += off * x[i + side];
            if (i % side) value += off * x[i - 1];
            if (i % side != side - 1) value += off * x[i + 1];
            product[i] = value;
            eigenvalue += std::conj(x[i]) * value;
        }
        double error = 0;
        for (std::size_t i = 0; i < n; ++i) error += std::norm(product[i] - eigenvalue * x[i]);
        if (error < 1e-24) return {std::sqrt(eigenvalue), std::sqrt(error), iteration, std::move(x)};
    }
    throw std::runtime_error("bend inverse iteration failed, change the index guess or grid");
}

} // namespace resonance
