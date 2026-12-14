#include <pybind11/pybind11.h>

namespace py = pybind11;

void bind_solver(py::module_ &module);
void bind_fields(py::module_ &module);
void bind_spectrum(py::module_ &module);
void bind_engine(py::module_ &module);
void bind_geometry(py::module_ &module);
void bind_tracking(py::module_ &module);
void bind_optimization(py::module_ &module);
void bind_propagation(py::module_ &module);
void bind_resonance(py::module_ &module);

PYBIND11_MODULE(_solver, module) {
    module.doc() = "Native modal solvers in SI units and bounded optimization in normalized coordinates.";
    bind_solver(module);
    bind_fields(module);
    bind_spectrum(module);
    bind_engine(module);
    bind_geometry(module);
    bind_tracking(module);
    bind_optimization(module);
    bind_propagation(module);
    bind_resonance(module);
}
