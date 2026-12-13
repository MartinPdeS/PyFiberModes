#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace propagation {
using Complex = std::complex<double>;
using Values = std::vector<Complex>;
using Coupling = std::function<Values(double)>;
constexpr Complex minus_i{0,-1};

inline Values multiply(const Values &a, const Values &b, std::size_t n, std::size_t columns) {
    Values result(n*columns);
    for (std::size_t i=0;i<n;++i)
        for (std::size_t k=0;k<n;++k)
            for (std::size_t j=0;j<columns;++j)
                result[i*columns+j]+=a[i*n+k]*b[k*columns+j];
    return result;
}

// Scaling bounds the matrix infinity norm by 1/2. The remaining Taylor
// tail after degree 16 is below double precision before squaring.
inline Values exponential(Values matrix, std::size_t n, double distance) {
    double norm=0;
    for (std::size_t i=0;i<n;++i) {
        double row=0;
        for (std::size_t j=0;j<n;++j) row+=std::abs(matrix[i*n+j]);
        norm=std::max(norm,row);
    }
    norm*=std::abs(distance);
    if (!std::isfinite(norm)) throw std::overflow_error("nonfinite propagation operator");
    const int steps=norm<=.5 ? 0 : 1+static_cast<int>(std::ceil(std::log2(norm)));
    const Complex scale=minus_i*std::ldexp(distance,-steps);
    for (auto &entry:matrix) entry*=scale;
    Values result(n*n);
    for (std::size_t i=0;i<n;++i) result[i*n+i]=1;
    for (int degree=16;degree>=1;--degree) {
        result=multiply(matrix,result,n,n);
        for (auto &entry:result) entry/=degree;
        for (std::size_t i=0;i<n;++i) result[i*n+i]+=1;
    }
    for (int i=0;i<steps;++i) result=multiply(result,result,n,n);
    return result;
}

struct System {
    std::vector<double> beta;
    Values constant;
    Coupling varying;
    double rtol,atol,max_step,first_step;

    Values derivative(double position, const Values &state) const {
        auto matrix=varying(position);
        const auto n=state.size();
        if (matrix.size()!=n*n) throw std::invalid_argument("invalid coupling shape");
        auto result=multiply(matrix,state,n,1);
        for (std::size_t i=0;i<n;++i) result[i]=minus_i*(result[i]+beta[i]*state[i]);
        return result;
    }

    // Dormand-Prince 5(4) with step control on the complex envelope.
    void advance(double start, double end, Values &state, double &step) const {
        constexpr double nodes[]{0,1./5,3./10,4./5,8./9,1,1};
        constexpr double table[7][7]{
            {},{1./5},{3./40,9./40},{44./45,-56./15,32./9},
            {19372./6561,-25360./2187,64448./6561,-212./729},
            {9017./3168,-355./33,46732./5247,49./176,-5103./18656},
            {35./384,0,500./1113,125./192,-2187./6784,11./84}
        };
        constexpr double low[]{5179./57600,0,7571./16695,393./640,-92097./339200,187./2100,1./40};
        std::array<Values,7> slopes;
        Values trial;
        for (int iteration=0; start!=end; ++iteration) {
            const double h=std::copysign(std::min({step,max_step,std::abs(end-start)}),end-start);
            if (iteration>=100000 || start+h==start) throw std::runtime_error("propagation step exhausted");
            for (int stage=0;stage<7;++stage) {
                trial=state;
                for (int j=0;j<stage;++j)
                    for (std::size_t k=0;k<state.size();++k) trial[k]+=h*table[stage][j]*slopes[j][k];
                slopes[stage]=derivative(start+h*nodes[stage],trial);
            }
            double error=0;
            for (std::size_t k=0;k<state.size();++k) {
                Complex difference{};
                for (int j=0;j<7;++j) difference+=(table[6][j]-low[j])*slopes[j][k];
                const double scale=atol+rtol*std::max(std::abs(state[k]),std::abs(trial[k]));
                const double ratio=std::abs(h*difference)/scale;
                if (!std::isfinite(ratio)) throw std::runtime_error("nonfinite propagation error");
                error=std::max(error,ratio);
            }
            step=std::abs(h)*std::clamp(.9*std::pow(std::max(error,1e-16),-.2),.2,5.);
            if (error<=1) {
                start=h==end-start ? end : start+h;
                state.swap(trial);
            }
        }
    }

    void run(const std::vector<double> &positions, Values state, Complex *output) {
        const auto n=beta.size();
        if (!n || n>Values().max_size()/n || positions.size()<2 || state.size()!=n ||
            (!varying && constant.size()!=n*n) || !(rtol>=0 && atol>0 && max_step>0 && first_step>0))
            throw std::invalid_argument("invalid propagation input");
        double carrier=0;
        for (double value:beta) carrier+=value/n;
        for (std::size_t i=0;i<n;++i) {
            beta[i]-=carrier;
            if (!varying) constant[i*n+i]+=beta[i];
        }
        double step=first_step, last_distance=0;
        Values transfer;
        for (std::size_t i=0;i<positions.size();++i) {
            if (i && varying) advance(positions[i-1],positions[i],state,step);
            else if (i) {
                const double distance=positions[i]-positions[i-1];
                if (transfer.empty() || distance!=last_distance) {
                    transfer=exponential(constant,n,distance);
                    last_distance=distance;
                }
                state=multiply(transfer,state,n,1);
            }
            const auto phase=std::exp(minus_i*(carrier*(positions[i]-positions.front())));
            for (auto value:state) {
                const auto amplitude=value*phase;
                if (!std::isfinite(std::abs(amplitude))) throw std::runtime_error("nonfinite propagated amplitude");
                *output++=amplitude;
            }
        }
    }
};
}
