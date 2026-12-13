#pragma once
#include "fields.h"
#include <pybind11/complex.h>
#include <pybind11/numpy.h>

namespace modes {
namespace py = pybind11;
// The NumPy snapshots below own aligned contiguous storage while the GIL
// is released. Native GridPtr arguments own immutable field data directly.
inline py::array_t<Complex> snapshot(py::array input) {
    if (std::string("fiuc").find(input.dtype().kind()) == std::string::npos)
        throw py::type_error("expected numeric field values");
    return py::module_::import("numpy")
        .attr("array")(input, py::arg("dtype") = "complex128", py::arg("order") = "C", py::arg("copy") = true)
        .cast<py::array_t<Complex>>();
}

inline py::array_t<Complex> matrix(py::ssize_t rows, py::ssize_t columns) {
    if (columns &&
        rows > std::numeric_limits<py::ssize_t>::max() / columns / static_cast<py::ssize_t>(sizeof(Complex)))
        throw std::length_error("overlap matrix too large");
    return py::array_t<Complex>({rows, columns});
}

} // namespace modes
