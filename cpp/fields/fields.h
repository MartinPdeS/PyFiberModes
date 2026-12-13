#pragma once
#include "layers.h"
#include <memory>
#include <span>

namespace modes {
// The two-layer normalization fixes the LP amplitude and the TE/TM
// transverse component at the core boundary. Hybrid coefficients follow
// the signed real E/H convention used by the radial API.
class StepFields {
    Mode mode;
    double radius, size, index, admittance, core2, clad2, u, w, inner, outer;
    double f1 = 0, f2 = 0;

  public:
    StepFields(const Fiber &fiber, Mode mode, double index);

    Field operator()(double r) const;
};

// The sampler borrows its geometry only for the duration of the callback.
// Both the sampled line and the reconstructed grid own all their values.
template <class Function> void sample_profile(const Fiber &fiber, Mode mode, double index, Function consume) {
    mode.validate();
    if (!std::isfinite(index)) throw std::invalid_argument("expected a finite effective index");
    if (fiber.indices.size() == 2)
        consume(StepFields(fiber, mode, index));
    else
        consume(LayerFields(fiber, mode, index));
}

double angular(int order, double angle, double phase, bool sine);

struct Profile {
    Mode mode;
    double limit;
    std::size_t side;
    std::vector<Field> rows;

    Profile(const Fiber &fiber, Mode mode, double index, double limit, std::size_t side);
};

using Complex = std::complex<double>;
struct FieldGrid {
    const std::size_t side, count;
    const double limit, area;
    const bool cartesian_basis;
    std::vector<double> data; // Ex, Ey, Ez, Hx, Hy, Hz, component-major
    double norm = 0, fourth = 0, transverse = 0, flux = 0;

    FieldGrid(const Profile &profile, double phi, double theta, double amplitude);

    double coordinate(std::size_t i) const;
    double effective_area() const { return fourth ? square(norm) * area / fourth : missing; }
    double confinement(double radius) const;
    void component(const std::string &name, double *out) const;
    void stokes(double *out) const;

    void energy(const Fiber &fiber, double epsilon, double mu, double *out) const;

    void poynting(double *out) const;
};

template <class T>
Complex product(std::span<const T> left, std::span<const T> right, std::span<const Complex> weight) {
    if (left.size() != right.size() || (!weight.empty() && left.size() % weight.size()))
        throw std::invalid_argument("incompatible field shapes");
    if (weight.empty()) {
        T sum{};
        for (std::size_t i = 0; i < left.size(); ++i) {
            if constexpr (std::is_same_v<T, double>)
                sum += left[i] * right[i];
            else
                sum += std::conj(left[i]) * right[i];
        }
        return sum;
    }
    Complex sum{};
    for (std::size_t i = 0; i < left.size(); ++i)
        sum += std::conj(left[i]) * right[i] * weight[i % weight.size()];
    return sum;
}

using GridPtr = std::shared_ptr<FieldGrid>;
Complex overlap(const FieldGrid &left, const FieldGrid &right, bool normalized,
                std::span<const Complex> weight = {});
} // namespace modes
