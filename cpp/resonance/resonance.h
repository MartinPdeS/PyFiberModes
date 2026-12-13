#pragma once
#include "solver.h"

namespace resonance {
using bessel::Complex;
using bessel::Kind;
struct State {
    Complex amplitude, slope;
    double norm() const { return std::hypot(std::abs(amplitude), std::abs(slope)); }
    State normalized() const;
};
Complex determinant(State a, State b);
struct Match {
    std::vector<double> positions;
    std::vector<Complex> transverse, axial;
    modes::Mode mode;
    bool decaying;
    int evaluations = 0;

    // Scale each propagated state freely. Only its direction enters the
    // normalized determinant. I,K avoid nearly parallel J,Y in a barrier.
    Complex operator()(Complex effective);
};

struct Result {
    Complex index;
    double residual;
    int iterations, evaluations;
    bool converged;
};

Result solve(Match &match, Complex x, double tolerance);
} // namespace resonance
