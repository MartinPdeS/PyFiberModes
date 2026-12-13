#pragma once
#include "step.h"

namespace resonance {
using bessel::Complex;
using bessel::Kind;
struct State {
    Complex amplitude, slope;
    double norm() const { return std::hypot(std::abs(amplitude),std::abs(slope)); }
    State normalized() const {
        const double n = norm();
        return {amplitude/n,slope/n};
    }
};
inline Complex determinant(State a, State b) {
    return a.amplitude*b.slope-a.slope*b.amplitude;
}
struct Match {
    std::vector<double> positions;
    std::vector<Complex> transverse, axial;
    modes::Mode mode;
    bool decaying;
    int evaluations = 0;

    // Scale each propagated state freely. Only its direction enters the
    // normalized determinant. I,K avoid nearly parallel J,Y in a barrier.
    Complex operator()(Complex effective) {
        ++evaluations;
        const auto column = [&](std::size_t layer, double x, Kind kind) {
            const Complex n2=transverse[layer]*transverse[layer];
            const Complex squared=n2-effective*effective;
            Complex q=std::sqrt(kind==Kind::I || kind==Kind::K ? -squared : squared);
            Complex weight=1.;
            if (mode.family==modes::Family::TM) {
                q*=axial[layer]/transverse[layer];
                weight=n2/squared;
            } else if (mode.family==modes::Family::TE) weight=1./squared;
            return State{bessel::value(kind,mode.order,q*x),
                         weight*q*bessel::evaluate(kind,mode.order,q*x,true)};
        };
        auto state=column(0,positions.front(),Kind::J).normalized();
        for (std::size_t i=1;i<positions.size();++i) {
            const bool barrier=effective.real()>transverse[i].real();
            const auto first=barrier ? Kind::I : Kind::J;
            const auto second=barrier ? Kind::K : Kind::Y;
            const auto a=column(i,positions[i-1],first), b=column(i,positions[i-1],second);
            const auto left=determinant(state,b), right=determinant(a,state);
            const auto u=column(i,positions[i],first), v=column(i,positions[i],second);
            state=State{left*u.amplitude+right*v.amplitude,left*u.slope+right*v.slope}.normalized();
        }
        const auto tail=column(positions.size(),positions.back(),decaying ? Kind::K : Kind::H).normalized();
        return determinant(state,tail);
    }
};

struct Result {
    Complex index;
    double residual;
    int iterations, evaluations;
    bool converged;
};

inline Result solve(Match &match, Complex x, double tolerance) {
    if (match.positions.empty() || match.positions.size()+1!=match.transverse.size() ||
        match.transverse.size()!=match.axial.size() || !(tolerance>0) || match.mode.hybrid())
        throw std::invalid_argument("invalid matching problem");
    match.mode.validate();
    Complex residual=match(x);
    int iteration=0;
    bool converged=false;
    for (;iteration<80 && std::isfinite(std::abs(residual));++iteration) {
        if (std::abs(residual)<1e-13) {converged=true; break;}
        const double scale=std::max(1.,std::abs(x));
        const double h=1e-8*scale;
        // The real normalization depends on the conjugate, so use both
        // real columns of the Jacobian instead of a holomorphic derivative.
        const auto dx=(match(x+h)-match(x-h))/(2*h);
        const auto dy=(match(x+Complex(0,h))-match(x-Complex(0,h)))/(2*h);
        const double det=std::imag(std::conj(dx)*dy);
        if (!std::isfinite(det) || det==0) break;
        Complex delta(std::imag(std::conj(residual)*dy)/det,std::imag(std::conj(dx)*residual)/det);
        if (std::abs(delta)<=tolerance*scale && std::abs(residual)<std::max(1e-8,tolerance)) {
            converged=true;
            break;
        }
        bool improved=false;
        for (int attempt=0;attempt<24;++attempt,delta*=.5) {
            const Complex candidate=x-delta;
            auto next=match(candidate);
            if (std::abs(next)<std::abs(residual)) {
                x=candidate; residual=next; improved=true; break;
            }
        }
        if (!improved) break;
    }
    return {x,std::abs(residual),iteration,match.evaluations,converged && x.real()>0};
}
}
