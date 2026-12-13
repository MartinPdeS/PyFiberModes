#pragma once
#include "solver.h"

namespace modes {
using Field = std::array<double, 6>; // Er, Ephi, Ez, Hr, Hphi, Hz
struct Pair {
    double first = 0, second = 0;
    double dot(Pair other) const { return first * other.first + second * other.second; }
    Pair operator*(double factor) const { return {first * factor, second * factor}; }
    Pair operator+(Pair other) const { return {first + other.first, second + other.second}; }
};
struct Coefficients {
    Pair electric, magnetic;
};
struct Surface {
    double e, h, ep, hp; // H scaled by vacuum impedance
};

struct Layer {
    int order;
    double index, effective, q, scale;
    Kind primary, secondary;
    Layer(const Fiber &fiber, std::size_t layer, int order, double effective);
};

struct Basis {
    const Layer &layer;
    double x;
    Pair f, d;
    Basis(const Layer &layer, double radius, bool core = false, bool exterior = false);

    Pair match(double value, double slope) const;

    Surface surface(Coefficients c, bool scalar) const;

    Coefficients match(Surface s, bool scalar) const;

    Field sample(Coefficients c, bool scalar, double admittance) const;
};

// Start with the two independent decaying exterior solutions and propagate
// inward. This avoids growing I tails contaminating a weak evanescent field.
struct Layers {
    const Fiber &fiber;
    Mode mode;
    using Columns = std::array<Coefficients, 2>;

    double equation(double index, std::vector<Coefficients> *profile = nullptr) const;

    Root solve(double upper, double spacing, double tolerance, int budget) const;
};

struct LayerFields {
    const Layers layers;
    std::vector<Coefficients> profile;
    std::vector<Layer> media;
    LayerFields(const Fiber &fiber, Mode mode, double index);
    Field operator()(double radius) const;
};
} // namespace modes
