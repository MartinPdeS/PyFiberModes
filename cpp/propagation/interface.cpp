#include "propagation.h"
#include <pybind11/complex.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace propagation;

void bind_propagation(py::module_ &module) {
    module.def(
        "propagate",
        [](std::vector<double> beta, const std::vector<double> &positions, Values initial, Values constant,
           Coupling varying, double rtol, double atol, double max_step, double first_step) {
            if (beta.empty() || positions.size() > Values().max_size() / beta.size())
                throw py::value_error("invalid propagation dimensions");
            py::array_t<Complex> result({positions.size(), beta.size()});
            auto *output = result.mutable_data();
            System system{std::move(beta), std::move(constant), std::move(varying), rtol, atol,
                          max_step,        first_step};
            {
                // pybind11 reacquires the GIL only to call a user coupling function.
                py::gil_scoped_release release;
                system.run(positions, std::move(initial), output);
            }
            return result;
        },
        py::kw_only(), py::arg("beta"), py::arg("positions"), py::arg("initial"), py::arg("constant"),
        py::arg("varying"), py::arg("rtol") = 1e-8, py::arg("atol") = 1e-10, py::arg("max_step") = INFINITY,
        py::arg("first_step") = INFINITY);
}
