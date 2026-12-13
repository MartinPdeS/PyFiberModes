#pragma once
#include "cutoff.h"
#include "spectrum.h"
#include "fields.h"
#include <map>
#include <mutex>
#include <tuple>

namespace modes {
double silica(double wavelength);

double metric(const Spectrum &s, const std::string &name);

// The editor drops its shared reference on every change. In-flight solves
// retain their immutable geometry and can only publish to the old cache.
struct Engine {
    const Fiber fiber;
    const double wavelength;
    const Settings settings;
    using Key = std::tuple<Family, int, int>;
    struct Entry {
        Spectrum result;
        bool derivatives;
    };
    std::mutex lock;
    std::map<Key, Entry> solutions;
    std::map<Key, double> cutoffs;
    std::map<std::tuple<Key, double>, std::array<double, 6>> radial;

    Engine(Fiber f, double wave, Settings s) : fiber(std::move(f)), wavelength(wave), settings(s) {}
    static Key key(Mode m) { return {m.family, m.order, m.radial}; }
    std::size_t count();
    Spectrum solve(Mode mode, bool derivatives = false);
    double cutoff_value(Mode mode);
    double value(Mode mode, const std::string &name);
    double from_v(double v) const;
    double beta_at(Mode mode, double omega) const;
    double u(Mode mode);
    std::vector<std::array<double, 6>> fields(Mode mode, const std::vector<double> &radii);
};
// A field owns its profile and at most four sampled angles. Returned grids
// remain valid after normalization or eviction through shared ownership.
struct FieldCache {
    const Profile profile;
    double amplitude = 1;
    std::mutex lock;
    using Angles = std::pair<double, double>;
    std::vector<std::pair<Angles, GridPtr>> samples;

    FieldCache(Engine &engine, Mode mode, double limit, std::size_t side)
        : profile(engine.fiber, mode, engine.solve(mode).root.value, limit, side) {}
    GridPtr grid(double phi, double theta);
    void normalize(double target);

  private:
    GridPtr lookup(Angles angles);
};
} // namespace modes
