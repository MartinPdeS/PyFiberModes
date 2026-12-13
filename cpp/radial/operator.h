#pragma once
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <cstddef>
#include <numbers>
#include <span>
#include <numeric>
#include <vector>
#include <limits>

namespace radial {
// Cell-centred finite volumes, symmetrized with sqrt(r). The origin has
// zero flux and the outer Dirichlet face is half a cell from the last point.
inline void assemble(std::span<const double> index, double wavelength, double spacing,
                     int order, std::span<double> diagonal, std::span<double> upper) {
    const double scale = std::pow(wavelength / (2 * std::numbers::pi * spacing), 2);
    for (std::size_t i = 0; i < index.size(); ++i) {
        const double radius = i + 0.5;
        const double boundary = i + 1 == index.size() ? (i + 1) / radius : 0.;
        diagonal[i] = index[i] * index[i] - scale * (2 + boundary + std::pow(order / radius, 2));
        if (i < upper.size())
            upper[i] = scale * (i + 1) / std::sqrt(radius * (radius + 1));
    }
}

struct Eigenpair {
    double value, residual;
    std::vector<double> field;
};

// Sturm counts isolate one eigenvalue in the Gershgorin enclosure. A
// two-sided LDL factorization then joins the eigenvector near its peak,
// avoiding the unstable growing solution at either end of the grid.
inline Eigenpair eigenpair(std::span<const double> d, std::span<const double> e, std::size_t rank) {
    const auto n = d.size();
    if (n<2 || rank>=n || e.size()!=n-1) throw std::invalid_argument("invalid radial eigenproblem");
    double low=d.front(), high=low;
    for (std::size_t i=0;i<n;++i) {
        const double width = (i?std::abs(e[i-1]):0)+(i+1<n?std::abs(e[i]):0);
        if (!std::isfinite(d[i]) || !std::isfinite(width))
            throw std::invalid_argument("nonfinite radial operator");
        low = std::min(low,d[i]-width);
        high = std::max(high,d[i]+width);
    }
    const double scale = std::max({1.,std::abs(low),std::abs(high)});
    const double floor = std::numeric_limits<double>::min()*scale;
    auto pivot = [&](double value){return std::abs(value)<floor ? -floor : value;};
    for (int step=0; step<128; ++step) {
        const double mid = std::midpoint(low,high);
        if (mid==low || mid==high) break;
        double p = pivot(d[0]-mid);
        std::size_t count = p<0;
        for (std::size_t i=1;i<n;++i) {
            p = pivot(d[i]-mid-e[i-1]*(e[i-1]/p));
            count += p<0;
        }
        (count<=rank ? low : high) = mid;
    }
    const double value = std::midpoint(low,high);
    std::vector<double> left(n),right(n),x(n);
    left[0] = pivot(d[0]-value);
    right.back() = pivot(d.back()-value);
    for (std::size_t i=1; i<n; ++i) {
        left[i] = pivot(d[i]-value-e[i-1]*(e[i-1]/left[i-1]));
        const auto j=n-1-i;
        right[j] = pivot(d[j]-value-e[j]*(e[j]/right[j+1]));
    }
    std::size_t peak = 0;
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i=0;i<n;++i) {
        const double error=std::abs(left[i]+right[i]-(d[i]-value));
        if (error<best) { best=error; peak=i; }
    }
    x[peak]=1;
    for (auto i=peak;i>0;--i) x[i-1]=-e[i-1]*x[i]/left[i-1];
    for (auto i=peak+1;i<n;++i) x[i]=-e[i-1]*x[i-1]/right[i];
    double norm=0, residual=0, maximum=0;
    for (std::size_t i=0;i<n;++i) {
        double r=(d[i]-value)*x[i];
        if (i) r+=e[i-1]*x[i-1];
        if (i+1<n) r+=e[i]*x[i+1];
        norm+=x[i]*x[i];
        residual+=r*r;
    }
    residual=std::sqrt(residual/norm);
    if (!(residual<=1e-10*scale)) throw std::runtime_error("radial eigenvector did not converge");
    for (std::size_t i=0;i<n;++i) {
        x[i]/=std::sqrt(i+.5);
        if (std::abs(x[i])>std::abs(maximum)) maximum=x[i];
    }
    for (auto &sample:x) sample/=maximum;
    return {value,residual,std::move(x)};
}
}
