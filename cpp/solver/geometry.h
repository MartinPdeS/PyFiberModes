#pragma once
#include "engine.h"
#include <memory>

namespace modes {
// Layer views retain the geometry and an index, never a pointer into a
// reallocatable vector. Only the GIL-held editor mutates these vectors.
// Solvers take a value snapshot before releasing the GIL.
struct FiberGeometry {
    double wavelength;
    std::vector<std::string> names;
    std::vector<double> boundaries, indices;

    std::shared_ptr<Engine> active;
    void invalidate() { active.reset(); }
    std::shared_ptr<Engine> engine(double admittance,double tolerance,double spacing,int budget) {
        if (!(tolerance>0 && spacing>0 && budget>0 && std::isfinite(tolerance) && std::isfinite(spacing)))
            throw std::invalid_argument("invalid solver settings");
        if (!active || active->settings.tolerance!=tolerance || active->settings.spacing!=spacing ||
            active->settings.budget!=budget || active->fiber.admittance!=admittance)
            active=std::make_shared<Engine>(snapshot(wavelength,admittance),wavelength,Settings{tolerance,spacing,budget});
        return active;
    }
    double radius() const {
        if (boundaries.size()<2) throw std::invalid_argument("at least two layers are required");
        return boundaries[boundaries.size()-2];
    }
    double maximum() const {
        if (indices.empty()) throw std::invalid_argument("empty fiber");
        return *std::max_element(indices.begin(),indices.end());
    }
    double minimum() const {
        if (indices.empty()) throw std::invalid_argument("empty fiber");
        return *std::min_element(indices.begin(),indices.end());
    }
    double aperture() const {
        const double n=maximum();
        return std::sqrt(square(n)-square(indices.back()));
    }
    double normalized() const { return tau/wavelength*radius()*aperture(); }
    void initialize_contrast(double delta, double v, double cladding) {
        if (!indices.empty() || !(delta>0 && delta<.5 && v>0 && std::isfinite(v) &&
                                  cladding>0 && std::isfinite(cladding)))
            throw std::invalid_argument("expected empty geometry, positive V and cladding index, and 0 < delta < 0.5");
        const double core = cladding/std::sqrt(1-2*delta);
        const double radius = v*wavelength/(tau*core*std::sqrt(2*delta));
        if (!(radius>0 && std::isfinite(radius) && core>cladding))
            throw std::invalid_argument("contrast or radius outside representable range");
        append("core",radius,core);
        append("cladding",std::numeric_limits<double>::infinity(),cladding);
    }

    explicit FiberGeometry(double value) { set_wave(value); }
    void set_wave(double value) {
        if (!(value>0 && std::isfinite(value))) throw std::invalid_argument("invalid wavelength");
        wavelength = value;
        invalidate();
    }
    void append(std::string name, double radius, double index) {
        if (name.empty()) throw std::invalid_argument("layer name must not be empty");
        if (!(index>0 && std::isfinite(index)))
            throw std::invalid_argument("refractive index must be positive and finite");
        if (!(radius>0 && (boundaries.empty() || radius>boundaries.back())))
            throw std::invalid_argument("layer radii must be strictly increasing");
        const auto count = names.size()+1;
        names.reserve(count);
        boundaries.reserve(count);
        indices.reserve(count);
        names.push_back(std::move(name));
        boundaries.push_back(radius);
        indices.push_back(index);
        invalidate();
    }
    void finish() {
        if (indices.empty()) throw std::invalid_argument("a fiber must contain at least one layer");
        boundaries.back() = std::numeric_limits<double>::infinity();
        invalidate();
    }
    void set_boundary(std::size_t i, double value) {
        if (!(value>(i ? boundaries.at(i-1) : 0.) &&
              (i+1==boundaries.size() || value<boundaries.at(i+1))))
            throw std::invalid_argument("layer radii must be strictly increasing");
        boundaries.at(i) = value;
        invalidate();
    }
    std::size_t locate(double radius) const {
        auto it = std::lower_bound(boundaries.begin(),boundaries.end(),std::abs(radius));
        if (it==boundaries.end() || std::isnan(radius))
            throw std::invalid_argument("radius lies outside the fiber geometry");
        return it-boundaries.begin();
    }
    FiberGeometry scaled(double factor) const {
        if (!(factor>0 && std::isfinite(factor))) throw std::invalid_argument("invalid radius scale");
        FiberGeometry result(wavelength);
        for (std::size_t i=0; i<names.size(); ++i)
            result.append(names[i],factor*boundaries[i],indices[i]);
        return result;
    }
    Fiber snapshot(double wave, double admittance) const {
        if (indices.size()<2) throw std::invalid_argument("at least two layers are required");
        return Fiber({boundaries.begin(),boundaries.end()-1},indices,wave,admittance);
    }
};

struct LayerView {
    std::shared_ptr<FiberGeometry> owner;
    std::size_t position;
    double inner() const { return position ? owner->boundaries[position-1] : 0.; }
    double outer() const { return owner->boundaries[position]; }
    void set_inner(double value) {
        if (position) owner->set_boundary(position-1,value);
        else if (value!=0.) throw std::invalid_argument("the core must start at zero");
    }
    void set_outer(double value) { owner->set_boundary(position,value); }
    double index() const { return owner->indices[position]; }
    void set_index(double value) {
        if (!(value>0 && std::isfinite(value))) throw std::invalid_argument("invalid refractive index");
        owner->indices[position] = value;
        owner->invalidate();
    }
};

inline const char *family_name(Family family) {
    constexpr const char *names[]{"LP","TE","TM","HE","EH"};
    return names[static_cast<int>(family)];
}
}
