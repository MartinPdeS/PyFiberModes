#include "solver.h"
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

void bind_solver(py::module_ &module) {
    py::class_<Mode>(module, "Mode")
        .def(py::init<const std::string &, int, int>())
        .def_readonly("nu", &Mode::order)
        .def_readonly("m", &Mode::radial)
        .def_property_readonly("family", [](Mode mode) { return family_name(mode.family); })
        .def("__repr__",
             [](Mode mode) {
                 return family_name(mode.family) + std::to_string(mode.order) + std::to_string(mode.radial);
             })
        .def(
            "__eq__",
            [](Mode a, Mode b) { return a.family == b.family && a.order == b.order && a.radial == b.radial; },
            py::is_operator())
        .def("__hash__", [](Mode mode) {
            return py::hash(py::make_tuple(family_name(mode.family), mode.order, mode.radial));
        });
    py::class_<Root>(module, "Root")
        .def_readonly("value", &Root::value)
        .def_readonly("lower", &Root::lower)
        .def_readonly("upper", &Root::upper)
        .def_readonly("residual", &Root::residual)
        .def_readonly("iterations", &Root::iterations)
        .def_readonly("status", &Root::status)
        .def_readonly("error", &Root::error);
    module.def(
        "brent",
        [](const std::function<double(double)> &function, double a, double b, double tolerance, int budget) {
            const double fa = function(a), fb = function(b);
            return refine(function, a, b, fa, fb, tolerance, budget);
        },
        py::kw_only(), py::arg("function"), py::arg("a"), py::arg("b"), py::arg("tolerance") = 1e-12,
        py::arg("budget") = 100);
    py::class_<Fiber>(module, "Fiber")
        .def(py::init<std::vector<double>, std::vector<double>, double, double>(), py::kw_only(),
             py::arg("radii"), py::arg("indices"), py::arg("wavelength"), py::arg("admittance"));
}
