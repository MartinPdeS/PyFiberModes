#include "engine.h"
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

void bind_engine(py::module_ &module) {
    module.def("silica", &silica);
    py::class_<Engine, std::shared_ptr<Engine>>(module, "Engine")
        .def(
            "solve", [](Engine &e, Mode mode) { return e.solve(mode).root; }, py::kw_only(), py::arg("mode"),
            py::call_guard<py::gil_scoped_release>())
        .def("beta_at", &Engine::beta_at, py::call_guard<py::gil_scoped_release>())
        .def("value", &Engine::value, py::call_guard<py::gil_scoped_release>())
        .def("u", &Engine::u, py::call_guard<py::gil_scoped_release>())
        .def("from_v", &Engine::from_v)
        .def("fields", [](Engine &e, Mode mode, const std::vector<double> &radii) {
            py::array_t<double> result({py::ssize_t(6), static_cast<py::ssize_t>(radii.size())});
            auto out = result.mutable_unchecked<2>();
            {
                py::gil_scoped_release release;
                const auto data = e.fields(mode, radii);
                for (std::size_t i = 0; i < data.size(); ++i)
                    for (int j = 0; j < 6; ++j) out(j, i) = data[i][j];
            }
            return result;
        });
    py::class_<FieldCache>(module, "FieldCache")
        .def(py::init<Engine &, Mode, double, std::size_t>(), py::call_guard<py::gil_scoped_release>())
        .def("normalize", &FieldCache::normalize, py::call_guard<py::gil_scoped_release>())
        .def("grid", &FieldCache::grid, py::call_guard<py::gil_scoped_release>());
}
