#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace modes {
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

struct Root {
    double value = missing, residual = missing, lower = missing, upper = missing;
    int iterations = 0;
    std::string status = "failed";
    double error = missing;

    bool valid() const { return std::isfinite(value); }
};

// Maintain a sign-changing bracket with b the current best endpoint.
// Accept interpolation only when it shortens the preceding step safely.
template<class Function>
Root refine(const Function &function, double a, double b, double fa, double fb,
            double tolerance, int budget) {
    Root result;
    if (!(tolerance > 0 && std::isfinite(tolerance)) || budget < 1 ||
        !std::isfinite(a) || !std::isfinite(b) || !std::isfinite(b-a))
        throw std::invalid_argument("expected finite endpoints, positive tolerance and iteration budget");
    result.lower = std::min(a,b);
    result.upper = std::max(a,b);
    if (!std::isfinite(fa) || !std::isfinite(fb)) return result;
    if (fa == 0 || fb == 0) {
        result.value = fa == 0 ? a : b;
        result.error = result.residual = 0;
        result.status = "converged";
        return result;
    }
    if (std::signbit(fa) == std::signbit(fb)) {
        result.status = "no_bracket";
        return result;
    }
    double c = a, fc = fa, step = b-a, previous = step;
    for (int iteration = 0; iteration <= budget; ++iteration) {
        result.iterations = iteration;
        if (!std::isfinite(fb)) return result;
        if (std::signbit(fb) == std::signbit(fc) && fb != 0) {
            c = a; fc = fa;
            previous = step = b-a;
        }
        if (std::abs(fc) < std::abs(fb)) {
            a = b; fa = fb;
            b = c; fb = fc;
            c = a; fc = fa;
        }
        const double half = (c-b)/2;
        const double limit = tolerance/2 + 2*std::numeric_limits<double>::epsilon()*std::abs(b);
        result.residual = std::abs(fb);
        if (fb == 0 || std::abs(half) <= limit) {
            result.value = b;
            result.status = "converged";
            result.error = 2*limit;
            return result;
        }
        if (iteration == budget) break;
        double trial = half;
        if (std::abs(previous) > limit && std::abs(fb) < std::abs(fa)) {
            double proposal;
            if (a == c) {
                proposal = -fb*(b-a)/(fb-fa);
            } else {
                const double da = (fa-fb)/(a-b), dc = (fc-fb)/(c-b);
                proposal = -fb*(fc*dc-fa*da)/(dc*da*(fc-fa));
            }
            if (2*std::abs(proposal) < std::min(std::abs(previous),3*std::abs(half)-limit))
                trial = proposal;
        }
        previous = trial == half ? half : step;
        step = trial;
        a = b; fa = fb;
        b += std::abs(step) > limit ? step : std::copysign(limit,half);
        fb = function(b);
    }
    result.status = "iteration_limit";
    return result;
}

template<class Function>
Root scan(const Function &function, double start, double end, double spacing,
          double tolerance, int budget, bool reject_poles = false) {
    if (!(spacing > 0 && tolerance > 0 && budget > 0) ||
        !std::isfinite(spacing) || !std::isfinite(tolerance))
        throw std::invalid_argument("invalid root settings");
    if (!std::isfinite(start) || !std::isfinite(end) || start == end) return {};
    const double delta = std::copysign(spacing,end-start);
    double left = start, fl = function(left);
    while (left != end) {
        const double right = std::abs(end-left) <= spacing ? end : left+delta;
        if (right == left) throw std::invalid_argument("step below floating point resolution");
        const double fr = function(right);
        if (std::isfinite(fl) && std::isfinite(fr) &&
            (fl == 0 || fr == 0 || std::signbit(fl) != std::signbit(fr))) {
            auto result = refine(function,left,right,fl,fr,tolerance,budget);
            if (!reject_poles || result.status == "iteration_limit" ||
                (result.valid() && (result.residual == 0 ||
                 result.residual < std::min(std::abs(fl),std::abs(fr)))))
                return result;
        }
        left = right;
        fl = fr;
    }
    return {};
}
}
