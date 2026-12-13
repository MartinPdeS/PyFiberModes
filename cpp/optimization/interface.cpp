#include "design.h"
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

// A custom Python objective keeps the GIL. A built-in objective owns all
// geometry and target data, so its entire optimization can run without it.
static py::tuple minimize(py::object objective, const std::string &method, const design::Point &tolerance,
                          int iterations, double ftol, int population, unsigned seed, double relative,
                          double absolute, double crossover, double low, double high, bool polish) {
    for (double value : tolerance)
        if (!std::isfinite(value) || value <= 0) throw py::value_error("invalid coordinate tolerance");
    const bool native = py::isinstance<design::ModalLoss>(objective);
    using Function = std::function<double(const design::Point &)>;
    design::Search search{native ? Function(objective.cast<design::ModalLoss>())
                                 : objective.cast<Function>()};
    design::Candidate best;
    auto run = [&] {
        const auto n = tolerance.size();
        if (method == "bounded" && n == 1)
            best = search.bounded(tolerance.front(), iterations);
        else if (method == "Nelder-Mead")
            best = search.simplex(design::Point(n, .5), tolerance, ftol, iterations);
        else if (method == "differential_evolution")
            best = search.evolution(n, population, iterations, seed, relative, absolute, crossover, low, high,
                                    polish);
        else
            throw py::value_error("unknown method or incorrect dimension");
    };
    if (native) {
        py::gil_scoped_release release;
        run();
    } else
        run();
    return py::make_tuple(best.x, best.loss, search.converged, search.evaluations);
}

void bind_optimization(py::module_ &module) {
    py::class_<design::ModalLoss>(module, "ModalLoss")
        .def(py::init([](Fiber fiber, std::vector<design::Variable> variables,
                         std::vector<design::Target> targets, double tolerance, double spacing, int budget,
                         double wavelength) {
                 return design::ModalLoss{std::move(fiber),
                                          std::move(variables),
                                          std::move(targets),
                                          {tolerance, spacing, budget},
                                          wavelength};
             }),
             py::kw_only(), py::arg("fiber"), py::arg("variables"), py::arg("targets"), py::arg("tolerance"),
             py::arg("spacing"), py::arg("budget"), py::arg("wavelength"))
        .def("__call__", &design::ModalLoss::operator(), py::call_guard<py::gil_scoped_release>());
    module.def("minimize", &minimize, py::kw_only(), py::arg("objective"), py::arg("method"),
               py::arg("tolerance"), py::arg("iterations"), py::arg("ftol") = 1e-8,
               py::arg("population") = 15, py::arg("seed") = 0, py::arg("relative") = .01,
               py::arg("absolute") = 0., py::arg("crossover") = .7, py::arg("low") = .5, py::arg("high") = 1.,
               py::arg("polish") = true);
}
