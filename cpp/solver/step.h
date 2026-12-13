#pragma once
#include "bessel.h"
#include "roots.h"
#include <array>
#include <vector>

namespace modes {
using bessel::Kind;
constexpr double tau = 2*std::numbers::pi;
enum class Family { LP, TE, TM, HE, EH };

struct Mode {
    Family family;
    int order;
    int radial;
    Mode(const std::string &name, int order, int radial) : order(order), radial(radial) {
        if (name == "LP") family = Family::LP;
        else if (name == "TE") family = Family::TE;
        else if (name == "TM") family = Family::TM;
        else if (name == "HE") family = Family::HE;
        else if (name == "EH") family = Family::EH;
        else throw std::invalid_argument("unknown mode family");
        if (order < 0 || order > std::numeric_limits<int>::max()-4 || radial < 1 ||
            radial == std::numeric_limits<int>::max())
            throw std::invalid_argument("invalid modal orders");
    }
    void validate() const {
        if ((hybrid() && !order) || ((family==Family::TE || family==Family::TM) && order))
            throw std::invalid_argument("invalid modal orders");
    }
    bool hybrid() const { return family == Family::HE || family == Family::EH; }
};

inline double square(double x) { return x*x; }
inline double basis(Kind kind, int order, double x) {
    return bessel::value(kind,order,x).real();
}
inline double derivative(Kind kind, int order, double x) {
    return bessel::evaluate(kind,order,x,true).real();
}

struct Fiber {
    std::vector<double> radii, indices;
    double k, admittance;

    Fiber(std::vector<double> boundaries, std::vector<double> indices, double wavelength,
          double admittance) : radii(std::move(boundaries)), indices(std::move(indices)),
                               k(tau/wavelength), admittance(admittance) {
        if (radii.empty() || this->indices.size() != radii.size()+1 ||
            !(k > 0 && std::isfinite(k) && admittance > 0 && std::isfinite(admittance)))
            throw std::invalid_argument("invalid radial geometry or wavelength");
        double last = 0;
        for (double radius : radii) {
            if (!(radius > last && std::isfinite(radius)))
                throw std::invalid_argument("interfaces must increase strictly");
            last = radius;
        }
        for (double index : this->indices)
            if (!(index > 0 && std::isfinite(index)))
                throw std::invalid_argument("expected positive finite indices");
    }
};

inline double zero(int order, int count) {
    if (count == 0) return 0;
    // Keep repeated cutoff requests local to each worker. No shared mutable state.
    struct Entry { int order = -1; std::vector<double> values; };
    thread_local std::array<Entry,16> cache;
    auto &entry = cache[order % cache.size()];
    if (entry.order != order || static_cast<int>(entry.values.size()) < count) {
        std::vector<double> roots(count);
        bessel::positive_zeros(order,roots);
        entry = {order,std::move(roots)};
    }
    return entry.values[count-1];
}

inline double lp_cutoff(int order, int radial) {
    return order == 0 ? zero(1,radial-1) : zero(order-1,radial);
}

inline double cutoff(const Fiber &fiber, Mode mode, int budget) {
    mode.validate();
    const auto [family,n,m] = mode;
    if (family == Family::LP) return lp_cutoff(n,m);
    if (family != Family::HE) return zero(n,m);
    if (n == 1) return zero(1,m-1);
    const double ratio = square(fiber.indices.front()/fiber.indices.back());
    const auto equation = [=](double x) {
        return (1+ratio)*basis(Kind::J,n-2,x) - (1-ratio)*basis(Kind::J,n,x);
    };
    const double left = zero(n-2,m), right = zero(n,m);
    return refine(equation,left,right,equation(left),equation(right),1e-15,budget).value;
}

struct Interval {
    double cutoff, neighbor;
    Interval(const Fiber &fiber, Mode mode, int budget) : cutoff(modes::cutoff(fiber,mode,budget)) {
        const auto [family,n,m] = mode;
        switch (family) {
            case Family::LP: neighbor = lp_cutoff(n+1,m); break;
            case Family::HE: neighbor = lp_cutoff(n,m); break;
            case Family::EH: neighbor = lp_cutoff(n+2,m); break;
            default: neighbor = lp_cutoff(1,m+1);
        }
    }
};

struct Step {
    const Mode mode;
    const double core, clad, size;
    Step(const Fiber &fiber, Mode mode) : mode(mode), core(fiber.indices.front()),
        clad(fiber.indices.back()), size(fiber.k*fiber.radii.front()) {}

    double operator()(double index) const {
        const int n = mode.order;
        const double u = size*std::sqrt(square(core)-square(index));
        const double w = size*std::sqrt(square(index)-square(clad));
        if (mode.family == Family::LP)
            return u*basis(Kind::J,n-1,u)*basis(Kind::K,n,w) +
                   w*basis(Kind::J,n,u)*basis(Kind::K,n-1,w);
        if (!mode.hybrid()) {
            const double a = u*basis(Kind::J,0,u)*basis(Kind::K,1,w);
            const double b = w*basis(Kind::J,1,u)*basis(Kind::K,0,w);
            return mode.family == Family::TE ? a+b : a*square(clad)+b*square(core);
        }
        const double delta = (1-square(clad)/square(core))/2;
        const double j = basis(Kind::J,n,u), k = basis(Kind::K,n,w);
        const double kp = derivative(Kind::K,n,w);
        const double common = derivative(Kind::J,n,u)*w*k + kp*u*j*(1-delta);
        const double split = j*std::hypot(u*kp*delta,n*index*(u*u+w*w)*k/(core*u*w));
        return mode.family == Family::HE ? common+split : common-split;
    }

    Root solve(const Interval &interval, double tolerance, int budget, double epsilon,
               double prediction = missing) const {
        if (core <= clad || !std::isfinite(interval.cutoff)) return {};
        if (interval.cutoff >= size*std::sqrt(square(core)-square(clad))) {
            Root failed;
            failed.status = "below_cutoff";
            return failed;
        }
        const double lower = std::sqrt(std::max(square(clad),square(core)-square(interval.neighbor/size)));
        const double upper = std::sqrt(square(core)-square(interval.cutoff/size));
        const double start = lower+epsilon, end = upper-epsilon;
        if (!(start < end)) {
            Root failed;
            failed.status = "insufficient_precision";
            return failed;
        }
        const double spacing = (end-start)/99;
        if (prediction>=start && prediction<=end && spacing>0) {
            // Skip distant Bessel evaluations, retaining the exact scalar
            // bracket endpoints even when continuation changes direction.
            double left = start;
            for (int i=0; i<99 && left+3*spacing<prediction; ++i) left += spacing;
            const auto result = scan(*this,left,std::min(end,left+7*spacing),spacing,tolerance,budget);
            if (result.valid()) return result;
        }
        return scan(*this,start,end,spacing,tolerance,budget);
    }
};
}
