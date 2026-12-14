#pragma once
#include "bessel.h"
#include "roots.h"
#include <array>
#include <numbers>
#include <vector>

namespace modes {
using bessel::Kind;
constexpr double tau = 2 * std::numbers::pi;
enum class Family { LP, TE, TM, HE, EH };

struct Mode {
    Family family;
    int order;
    int radial;
    Mode(const std::string &name, int order, int radial);
    void validate() const;
    bool hybrid() const { return family == Family::HE || family == Family::EH; }
};

inline double square(double x) {
    return x * x;
}
double basis(Kind kind, int order, double x);
double derivative(Kind kind, int order, double x);

struct Fiber {
    std::vector<double> radii, indices;
    double k, admittance;

    Fiber(std::vector<double> boundaries, std::vector<double> indices, double wavelength, double admittance);
};

double zero(int order, int count);

double lp_cutoff(int order, int radial);

double cutoff(const Fiber &fiber, Mode mode, int budget);

struct Interval {
    double cutoff, neighbor;
    Interval(const Fiber &fiber, Mode mode, int budget);
};

struct Step {
    const Mode mode;
    const double core, clad, size;
    Step(const Fiber &fiber, Mode mode)
        : mode(mode), core(fiber.indices.front()), clad(fiber.indices.back()),
          size(fiber.k * fiber.radii.front()) {}

    double operator()(double index) const;

    Root solve(const Interval &interval, double tolerance, int budget, double epsilon,
               double prediction = missing) const;
};

const char *family_name(Family family);
} // namespace modes
