#pragma once
#include "optimization.h"
#include "engine.h"
#include <tuple>
#include <map>

namespace design {
using Variable = std::tuple<std::size_t, bool, double, double>;
using Target = std::tuple<modes::Mode, std::string, double, double>;

// Bounds are SI lengths or indices. A fixed parameter consumes no search
// dimension. All modal targets at a given candidate share a geometry.
struct ModalLoss {
    modes::Fiber fiber;
    std::vector<Variable> variables;
    std::vector<Target> targets;
    modes::Settings settings;
    double wavelength;

    double operator()(const Point &point) const;
};
} // namespace design
