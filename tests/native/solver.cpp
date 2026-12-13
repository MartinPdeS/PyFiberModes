#include "assignment.h"
#include "geometry.h"
#include "tracking.h"
#include "open_modes.h"
#include "optimization.h"
#include "spectrum.h"
#include "fields.h"
#include "coordinates.h"
#include <iostream>

int main() {
    // The locally strongest first match would leave the second row with zero.
    const std::array<std::complex<double>,4> overlaps{0.8, {0,0.6}, -0.6, 0.};
    std::array<std::size_t,2> order{};
    modes::assign_modes(overlaps,order);
    if (order[0]!=1 || order[1]!=0) return 50;
    modes::assign_modes({},{});
    const auto equation = [](double x) { return x*x-2; };
    const auto root = modes::refine(equation,2,0,2,-2,1e-14,100);
    if (!root.valid() || std::abs(root.value-std::sqrt(2.)) > 1e-14) return 1;
    const auto pole = [](double x) { return 1/(x-.25); };
    if (modes::scan(pole,0,1,1,1e-14,100,true).valid()) return 2;
    design::Search search{[](const design::Point &x) { return modes::square(x.front()-.31); }};
    const auto minimum = search.bounded(1e-10,100);
    if (!search.converged || minimum.loss > 1e-18 || search.evaluations > 20) return 3;
    // Splitting a homogeneous cladding must leave the guided root unchanged.
    const modes::Fiber step({4e-6},{1.45,1.444},1.55e-6,.00265);
    const modes::Fiber split({4e-6,20e-6},{1.45,1.444,1.444},1.55e-6,.00265);
    const modes::Mode mode("LP",0,1);
    const auto reference = modes::Step(step,mode).solve({step,mode,100},1e-14,100,1e-14);
    const auto layered = modes::Layers{split,mode}.solve(1.45,1e-5,1e-14,100);
    if (!reference.valid() || !layered.valid() || std::abs(reference.value-layered.value)>1e-13)
        return 4;
    // Each derivative of exp(x) is one at x = 0. Halving the step
    // should reduce the leading fourth-order truncation error by 16.
    for (int order=1; order<=3; ++order) {
        double previous = 0;
        for (double step_size : {.2,.1,.05}) {
            modes::Samples samples{};
            for (int i=-3; i<=3; ++i) samples[i+3] = std::exp(i*step_size);
            const double error = std::abs(modes::difference(samples,order,step_size)-1);
            std::cout << order << " " << step_size << " " << error << '\n';
            if (!std::isfinite(error) || error == 0) return 5;
            if (previous && (previous/error < 15 || previous/error > 17)) return 6;
            previous = error;
        }
    }
    const modes::Grid grid{{step},{1.31e-6,1.55e-6},{1.,.98},{mode},{1e-10,1e-6,100},
                           false,true,true,.005};
    const auto serial = grid.run(1);
    const auto parallel = grid.run(4);
    for (std::size_t i=0; i<serial.size(); ++i)
        if (!serial[i].root.valid() || serial[i].slope != parallel[i].slope ||
            serial[i].dispersion != parallel[i].dispersion) return 7;
    const modes::Profile line(step,mode,reference.value,12e-6,51);
    const modes::FieldGrid original(line,0,0,1), rotated(line,0,std::numbers::pi/2,1);
    if (!(original.flux>0) || std::abs(original.flux-rotated.flux)>1e-12) return 8;
    if (std::abs(modes::overlap(original,rotated,true))>1e-14 ||
        std::abs(modes::overlap(original,original,true)-1.)>1e-12) return 9;
    const std::array<modes::Complex,2> x{1.,{0.,2.}}, y{{{0.,1.},2.}};
    if (modes::product<modes::Complex>(x,y,{}) != modes::Complex(0,-3)) return 10;
    try {
        modes::Profile invalid(step,mode,reference.value,12e-6,std::numeric_limits<std::size_t>::max());
        return 11;
    } catch (const std::length_error &) {}
    modes::FiberGeometry geometry(1.55e-6);
    geometry.append("core",4.1e-6,1.451);
    geometry.append("clad",62.5e-6,1.444);
    geometry.finish();
    const auto owner=geometry.engine(.00265,1e-10,1e-6,100);
    const double seed=owner->solve(mode).root.value;
    geometry.set_boundary(0,5e-6);
    if (geometry.active || owner->solve(mode).root.value!=seed) return 12;
    const auto updated=geometry.engine(.00265,1e-10,1e-6,100);
    if (!(updated->solve(mode).root.value>seed)) return 13;
    std::array<double,25> axis{};
    const auto result=resonance::bend(owner->fiber,.01,20e-6,seed,25,.02,axis.data());
    if (!(result.residual<1e-12) || result.field.size()!=625) return 14;
    std::array<double, 9> x_axis{}, y_axis{}, z_axis{};
    coordinates::square_grid(1, 2, -3, 3, x_axis.data(), y_axis.data(), z_axis.data());
    if (x_axis[0] != 1 || x_axis[3] != 2 || y_axis[1] != -3 || z_axis[8] != 0) return 15;
    if (coordinates::spacing(x_axis) != 1 || coordinates::mean(y_axis) != -3) return 16;
    const auto [rho, phi] = coordinates::polar(-3, 4);
    const auto [rx, ry] = coordinates::rectangular(rho, phi);
    if (rho != 5 || std::abs(rx+3) > 1e-14 || std::abs(ry-4) > 1e-14) return 17;
    return 0;
}
