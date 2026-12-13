#pragma once

#include "fortran_linkage.h"
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>

namespace bessel {
using Complex = std::complex<double>;
enum class Kind { J, Y, I, K, H };
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity = std::numeric_limits<double>::infinity();

inline Complex value(Kind kind, int order, Complex argument) {
    const double x = argument.real(), y = argument.imag();
    const double degree = std::abs(static_cast<double>(order));
    const double sign = order < 0 && order % 2 && kind != Kind::I && kind != Kind::K ? -1 : 1;
    if (!std::isfinite(x) || !std::isfinite(y))
        return {nan, nan};
    if (argument == Complex{}) {
        if (kind == Kind::J || kind == Kind::I)
            return degree == 0 ? 1.0 : 0.0;
        if (kind == Kind::H)
            return {nan, nan};
        return kind == Kind::K ? infinity : -sign * infinity;
    }

    double real = nan, imag = nan, work_real = 0, work_imag = 0;
    int underflows = 0, error = 0;
    switch (kind) {
        case Kind::J:
            zbesj_wrap(x, y, degree, 1, 1, &real, &imag, &underflows, &error);
            break;
        case Kind::Y:
            zbesy_wrap(x, y, degree, 1, 1, &real, &imag, &underflows, &work_real, &work_imag, &error);
            break;
        case Kind::I:
            zbesi_wrap(x, y, degree, 1, 1, &real, &imag, &underflows, &error);
            break;
        case Kind::K:
            zbesk_wrap(x, y, degree, 1, 1, &real, &imag, &underflows, &error);
            break;
        case Kind::H:
            zbesh_wrap(x, y, degree, 1, 1, 1, &real, &imag, &underflows, &error);
            break;
    }
    // AMOS status 3 retains a result with reduced precision. Never expose
    // uncomputed outputs as zeros that a root search could accept.
    if (error == 2 && y == 0 && x > 0) {
        if (kind == Kind::I || kind == Kind::K) return infinity;
        if (kind == Kind::Y) return -sign * infinity;
    }
    if (error != 0 && error != 3)
        return {nan, nan};
    return sign * Complex(real, (y == 0 && x > 0 && kind != Kind::H) ? 0.0 : imag);
}

inline Complex evaluate(Kind kind, int order, Complex argument, bool derivative) {
    if (!derivative) return value(kind, order, argument);
    if (order == std::numeric_limits<int>::max() || order == std::numeric_limits<int>::min())
        throw std::invalid_argument("order exceeds derivative recurrence range");
    const auto lower = value(kind, order - 1, argument);
    const auto upper = value(kind, order + 1, argument);
    if (kind == Kind::I) return (lower + upper) / 2.0;
    if (kind == Kind::K) return -(lower + upper) / 2.0;
    return (lower - upper) / 2.0;
}

inline void positive_zeros(int order, std::span<double> roots) {
    // Start beyond the origin zero. A half-pi scan separates successive
    // positive zeros for every integer order, including J0.
    auto function = [order](double x) {
        double result = value(Kind::J, order, x).real();
        if (!std::isfinite(result))
            throw std::runtime_error("AMOS failed during cutoff search");
        return result;
    };
    double left = std::abs(static_cast<double>(order));
    double previous = function(left);
    for (double &root : roots) {
        double right = left;
        double next = previous;
        do {
            left = right;
            previous = next;
            right += std::numbers::pi / 2;
            next = function(right);
        } while (next != 0 && std::signbit(previous) == std::signbit(next));
        double low = left, high = right;
        for (int iteration = 0; iteration < 56 && next != 0; ++iteration) {
            const double mid = std::midpoint(low, high);
            if (mid == low || mid == high) break;
            const double sample = function(mid);
            if (sample == 0) { low = high = mid; break; }
            if (std::signbit(previous) == std::signbit(sample)) low = mid;
            else high = mid;
        }
        root = next == 0 ? right : std::midpoint(low, high);
        left = next == 0 ? right + 0.5 : right;
        previous = next == 0 ? function(left) : next;
    }
}
}
