#include "field_arrays.h"
#include "tracking.h"
#include "fields.h"
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

void bind_tracking(py::module_ &module) {
    module.def(
        "align",
        [](py::array previous, py::array current, const std::vector<double> &indices, double tolerance) {
            if (previous.ndim() != 2 || current.ndim() != 2 || previous.shape(0) != current.shape(0) ||
                previous.shape(1) != current.shape(1) ||
                current.shape(0) != static_cast<py::ssize_t>(indices.size()))
                throw py::value_error("expected equal mode by sample matrices");
            auto a = snapshot(previous), b = snapshot(current);
            auto output = matrix(a.shape(0), a.shape(1));
            py::array_t<py::ssize_t> order(indices.size());
            py::array_t<double> confidence(indices.size()), phase(indices.size());
            auto *sorted = order.mutable_data();
            auto *scores = confidence.mutable_data(), *phases = phase.mutable_data();
            auto *aligned = output.mutable_data();
            std::span<const Complex> left(a.data(), a.size()), right(b.data(), b.size());
            {
                py::gil_scoped_release release;
                Alignment result(left, right, indices, tolerance);
                std::copy(result.order.begin(), result.order.end(), sorted);
                std::copy(result.aligned.begin(), result.aligned.end(), aligned);
                std::copy(result.confidence.begin(), result.confidence.end(), scores);
                std::copy(result.phase.begin(), result.phase.end(), phases);
            }
            return py::make_tuple(order, output, confidence, phase);
        },
        py::kw_only(), py::arg("previous"), py::arg("current"), py::arg("indices"), py::arg("tolerance"));
    module.def(
        "assign_modes",
        [](py::array overlaps) {
            if (overlaps.ndim() != 2 || overlaps.shape(0) != overlaps.shape(1))
                throw py::value_error("expected square overlap matrix");
            auto input = snapshot(overlaps);
            py::array_t<std::size_t> result(input.shape(0));
            std::span<const Complex> values(input.data(), input.size());
            std::span<std::size_t> order(result.mutable_data(), result.size());
            {
                py::gil_scoped_release release;
                assign_modes(values, order);
            }
            return result;
        },
        py::kw_only(), py::arg("overlaps"));
}
