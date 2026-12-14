#include "open_modes.h"
#include <pybind11/numpy.h>
#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace resonance;

void bind_resonance(py::module_ &module) {
    module.def("radiation",
               [](const modes::Fiber &f, double index, int order, const std::vector<double> &radii) {
                   py::array_t<Complex> output(radii.size());
                   auto *values = output.mutable_data();
                   Complex reflection;
                   {
                       py::gil_scoped_release release;
                       reflection = radiation(f, index, order, radii, values);
                   }
                   return py::make_tuple(output, reflection);
               });
    module.def("bend", [](const modes::Fiber &f, double radius, double limit, double seed, int side,
                          double absorption) {
        if (side < 15) throw py::value_error("expected at least 15 samples");
        py::array_t<double> axis(side);
        auto *positions = axis.mutable_data();
        BendResult result;
        {
            py::gil_scoped_release release;
            result = bend(f, radius, limit, seed, side, absorption, positions);
        }
        py::array_t<Complex> field({side, side});
        std::copy(result.field.begin(), result.field.end(), field.mutable_data());
        return py::make_tuple(result.index, result.residual, result.iterations, axis, field,
                              2 * f.k * result.index.imag());
    });
    module.def(
        "resonance",
        [](double wavelength, std::vector<double> radii, std::vector<Complex> indices,
           std::vector<Complex> axial, Complex seed, const std::string &family, int order, bool decaying,
           double tolerance) {
            for (auto &r : radii) r *= modes::tau / wavelength;
            Match match{std::move(radii), std::move(indices), std::move(axial), {family, order, 1}, decaying};
            Result result;
            {
                py::gil_scoped_release release;
                result = solve(match, seed, tolerance);
            }
            return py::make_tuple(result.index, result.residual, result.iterations, result.evaluations,
                                  result.converged);
        },
        py::kw_only(), py::arg("wavelength"), py::arg("radii"), py::arg("indices"), py::arg("axial"),
        py::arg("seed"), py::arg("family"), py::arg("order"), py::arg("decaying"), py::arg("tolerance"));
}
