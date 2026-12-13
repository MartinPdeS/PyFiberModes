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
Root guided(const Fiber &fiber, Mode mode, Settings settings, double prediction = missing);

using Samples = std::array<double, 7>;
// Fourth-order centered differences. Subtract the central value before
// weighting so the large constant part of beta does not enter the sum.
double difference(const Samples &y, int order, double step);

Samples frequency_samples(Fiber fiber, Mode mode, Settings settings, int order, double step);

struct Spectrum {
    std::size_t assigned = 0;
    double area = missing, cutoff = missing, cutoff_wave = missing, overlap = missing, phase_shift = missing;
    Root root;
    double beta = missing, normalized = missing, phase = missing;
    double group = missing, velocity = missing, gvd = missing, dispersion = missing, slope = missing;
    double frozen = missing, material = missing, total_error = missing, frozen_error = missing;
};

constexpr std::array<int, 7> offsets{-4, -2, -1, 0, 1, 2, 4};

void wavelength_derivatives(Spectrum &out, const Fiber &center, Mode mode, Settings settings,
                            const Fiber *catalog, double scale, double step);

struct Grid {
    std::vector<Fiber> fibers; // one fixed template or one/seven snapshots per wavelength
    std::vector<double> wavelengths, scales;
    std::vector<Mode> modes;
    Settings settings;
    bool spectral, angular, slope;
    double relative_step;

    Spectrum evaluate(std::size_t index, double prediction = missing, Root previous = {}) const;

    std::vector<Spectrum> run(int workers, bool along_radius = false) const;
};
} // namespace modes
