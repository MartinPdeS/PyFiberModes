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
    std::shared_ptr<Engine> engine(double admittance, double tolerance, double spacing, int budget);
    double radius() const;
    double maximum() const;
    double minimum() const;
    double aperture() const;
    double normalized() const { return tau / wavelength * radius() * aperture(); }
    void initialize_contrast(double delta, double v, double cladding);

    explicit FiberGeometry(double value) { set_wave(value); }
    void set_wave(double value);
    void append(std::string name, double radius, double index);
    void finish();
    void set_boundary(std::size_t i, double value);
    std::size_t locate(double radius) const;
    FiberGeometry scaled(double factor) const;
    Fiber snapshot(double wave, double admittance) const;
};

struct LayerView {
    std::shared_ptr<FiberGeometry> owner;
    std::size_t position;
    double inner() const { return position ? owner->boundaries[position - 1] : 0.; }
    double outer() const { return owner->boundaries[position]; }
    void set_inner(double value);
    void set_outer(double value) { owner->set_boundary(position, value); }
    double index() const { return owner->indices[position]; }
    void set_index(double value);
};

} // namespace modes
