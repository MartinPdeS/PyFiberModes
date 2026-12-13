#pragma once
#include "layers.h"
#include <atomic>
#include <future>
#include <thread>

namespace modes {
constexpr double light_speed = 299792458.;
struct Settings {
    double tolerance, spacing;
    int budget;
};

// Reproduce the neighboring-mode bounds of the scalar multilayer solver.
// Visit each predecessor once, keeping only the previous LP order.
inline Root guided(const Fiber &fiber, Mode mode, Settings settings, double prediction = missing) {
    const auto [tolerance,spacing,budget] = settings;
    if (fiber.indices.size() == 2)
        return Step(fiber,mode).solve(Interval(fiber,mode,budget),tolerance,budget,1e-14,prediction);

    const double maximum = *std::max_element(fiber.indices.begin(),fiber.indices.end());
    const bool scalar = mode.family == Family::LP;
    std::vector<double> bounds;
    Root root;
    for (int order = scalar ? 0 : mode.order; order <= mode.order; ++order) {
        double upper = maximum;
        for (int radial=1; radial<=mode.radial; ++radial) {
            if (scalar && order) upper = std::min(upper,bounds[radial-1]);
            Mode current = mode;
            current.order = order;
            current.radial = radial;
            if (mode.hybrid()) current.family = Family::HE;
            root = Layers{fiber,current}.solve(upper,spacing,tolerance,budget);
            if (!root.valid()) return root;
            if (mode.hybrid() && (radial < mode.radial || mode.family == Family::EH)) {
                current.family = Family::EH;
                root = Layers{fiber,current}.solve(root.value,spacing,tolerance,budget);
                if (!root.valid()) return root;
            }
            upper = root.value;
            if (scalar) {
                if (!order) bounds.push_back(upper);
                else bounds[radial-1] = upper;
            }
        }
    }
    return root;
}

using Samples = std::array<double,7>;
// Fourth-order centered differences. Subtract the central value before
// weighting so the large constant part of beta does not enter the sum.
inline double difference(const Samples &y, int order, double step) {
    const double odd1 = y[4]-y[2], odd2 = y[5]-y[1];
    if (order == 1) return (8*odd1-odd2)/(12*step);
    if (order == 2) {
        const double inner = (y[2]-y[3])+(y[4]-y[3]);
        const double outer = (y[1]-y[3])+(y[5]-y[3]);
        return (16*inner-outer)/(12*step*step);
    }
    if (order == 3) return (8*odd2-13*odd1-(y[6]-y[0]))/(8*step*step*step);
    throw std::invalid_argument("expected derivative order 1, 2 or 3");
}

inline Samples frequency_samples(Fiber fiber, Mode mode, Settings settings, int order, double step) {
    if (order < 1 || order > 3 || !(step > 0 && step < 1./3))
        throw std::invalid_argument("invalid angular frequency stencil");
    settings.tolerance = std::min(settings.tolerance,1e-15);
    const double center = fiber.k;
    const double index = guided(fiber,mode,settings).value;
    Samples beta{};
    if (!std::isfinite(index)) {
        beta.fill(missing);
        return beta;
    }
    const int extent = order == 3 ? 3 : 2;
    for (int offset=-extent; offset<=extent; ++offset) {
        if (offset == 0) continue;
        fiber.k = center*(1+offset*step);
        const double trial = guided(fiber,mode,settings,index).value;
        // beta(omega+h) - beta(omega) without first rounding two large products.
        beta[offset+3] = center*((trial-index)+offset*step*trial);
    }
    return beta;
}

struct Spectrum {
    std::size_t assigned=0;
    double area=missing, cutoff=missing, cutoff_wave=missing, overlap=missing, phase_shift=missing;
    Root root;
    double beta = missing, normalized = missing, phase = missing;
    double group = missing, velocity = missing, gvd = missing, dispersion = missing, slope = missing;
    double frozen = missing, material = missing, total_error = missing, frozen_error = missing;
};

constexpr std::array<int,7> offsets{-4,-2,-1,0,1,2,4};

inline void wavelength_derivatives(Spectrum &out, const Fiber &center, Mode mode, Settings settings,
                                   const Fiber *catalog, double scale, double step) {
    settings.tolerance = std::min(settings.tolerance,1e-15);
    Samples total{}, frozen{};
    Fiber trial = center;
    const double prediction = guided(center,mode,settings).value;
    for (std::size_t i=0; i<offsets.size(); ++i) {
        trial.k = center.k/(1+offsets[i]*step/2);
        frozen[i] = offsets[i] ? guided(trial,mode,settings,prediction).value : prediction;
        if (catalog && offsets[i]) {
            auto sample = catalog[i];
            for (auto &radius : sample.radii) radius *= scale;
            total[i] = guided(sample,mode,settings,prediction).value;
        } else total[i] = frozen[i];
    }
    const double wavelength = tau/center.k;
    const double factor = -1e6/(light_speed*wavelength);
    auto coarse = [&](const Samples &y) {
        return factor*difference({0,y[0],y[1],y[3],y[5],y[6],0},2,step);
    };
    out.group = total[3]-difference(total,1,step/2);
    out.velocity = light_speed/out.group;
    out.dispersion = factor*difference(total,2,step/2);
    out.gvd = -out.dispersion*1e-6*square(wavelength)/(tau*light_speed);
    out.frozen = factor*difference(frozen,2,step/2);
    out.material = out.dispersion-out.frozen;
    out.total_error = std::abs(out.dispersion-coarse(total));
    out.frozen_error = std::abs(out.frozen-coarse(frozen));
}

struct Grid {
    std::vector<Fiber> fibers; // one fixed template or one/seven snapshots per wavelength
    std::vector<double> wavelengths, scales;
    std::vector<Mode> modes;
    Settings settings;
    bool spectral, angular, slope;
    double relative_step;

    Spectrum evaluate(std::size_t index, double prediction = missing, Root previous = {}) const {
        const auto mode = modes[index%modes.size()];
        const auto point = index/modes.size();
        const auto wave = point%wavelengths.size();
        const double scale = scales[point/wavelengths.size()];
        const auto stride = spectral ? offsets.size() : 1;
        const auto *catalog = fibers.size()==1 ? nullptr : fibers.data()+stride*wave;
        Fiber center = catalog ? catalog[stride/2] : fibers.front();
        center.k = tau/wavelengths[wave];
        for (auto &radius : center.radii) radius *= scale;
        Spectrum out;
        out.root = previous.valid() ? previous : guided(center,mode,settings,prediction);
        if (!out.root.valid()) return out;
        const double n = out.root.value;
        out.beta = n*center.k;
        out.phase = light_speed/n;
        const double exterior = square(center.indices.back());
        out.normalized = (square(n)-exterior) /
            (square(*std::max_element(center.indices.begin(),center.indices.end()))-exterior);
        if (spectral) wavelength_derivatives(out,center,mode,settings,catalog,scale,relative_step);
        if (angular || slope) {
            constexpr double fractional = 1e-3;
            const auto samples = frequency_samples(center,mode,settings,slope ? 3 : 2,fractional);
            const double delta = center.k*light_speed*fractional;
            const double factor = center.k*light_speed/wavelengths[wave];
            if (angular) {
                out.group = light_speed*difference(samples,1,delta);
                out.velocity = light_speed/out.group;
                out.gvd = difference(samples,2,delta);
                out.dispersion = -1e6*factor*out.gvd;
            }
            if (slope) out.slope = 1e-3*square(factor)*difference(samples,3,delta);
        }
        return out;
    }

    std::vector<Spectrum> run(int workers,bool along_radius=false) const {
        if (workers < 1 || wavelengths.empty() || scales.empty() || modes.empty() ||
            !(relative_step > 0 && relative_step < .25) || (angular && spectral) ||
            !(settings.tolerance > 0 && std::isfinite(settings.tolerance) && settings.budget > 0 &&
              settings.spacing > 0 && std::isfinite(settings.spacing)))
            throw std::invalid_argument("invalid spectral grid settings");
        for (const auto *axis : {&wavelengths,&scales})
            for (double value : *axis)
                if (!(std::isfinite(value) && value > 0)) throw std::invalid_argument("invalid spectral axis");
        const auto stride = spectral ? offsets.size() : 1;
        if (fibers.size()!=1 && (fibers.size()%stride || fibers.size()/stride!=wavelengths.size()))
            throw std::invalid_argument("inconsistent material snapshots");
        std::vector<Spectrum> output;
        if (wavelengths.size() > output.max_size()/scales.size()/modes.size())
            throw std::length_error("spectral grid too large");
        output.resize(wavelengths.size()*scales.size()*modes.size());
        // Fixed blocks keep continuation and rounding independent of the worker count.
        constexpr std::size_t block = 8;
        const bool radial = along_radius || wavelengths.size()==1;
        const auto &axis = radial ? scales : wavelengths;
        const auto blocks = (axis.size()-1)/block+1;
        const auto jobs = blocks*modes.size()*(radial ? wavelengths.size() : scales.size());
        const auto count = std::min<std::size_t>({jobs,static_cast<unsigned>(workers),
                                                 std::max(1u,std::thread::hardware_concurrency())});
        // Grid owns all inputs. Workers have private scratch and exclusive
        // output slots. Futures join before output or the counter can unwind.
        std::atomic_size_t next{0};
        auto work = [&] {
            while (true) {
                const auto i = next.fetch_add(1,std::memory_order_relaxed);
                if (i>=jobs) return;
                const auto line = i/modes.size();
                const auto start = line%blocks*block;
                double last = missing, previous = missing;
                for (auto j=start; j<std::min(start+block,axis.size()); ++j) {
                    const auto point=radial ? j*wavelengths.size()+line/blocks : line/blocks*axis.size()+j;
                    const auto slot=point*modes.size()+i%modes.size();
                    double prediction = last;
                    if (std::isfinite(previous) && j>=start+2 && axis[j-1]!=axis[j-2])
                        prediction += (last-previous)*(axis[j]-axis[j-1])/(axis[j-1]-axis[j-2]);
                    output[slot] = evaluate(slot,prediction);
                    previous = last;
                    last = output[slot].root.value;
                }
            }
        };
        std::vector<std::future<void>> tasks;
        for (std::size_t i=1; i<count; ++i) tasks.push_back(std::async(std::launch::async,work));
        work();
        for (auto &task : tasks) task.get();
        return output;
    }
};
}
