#include "operator.h"
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <limits>

namespace py = pybind11;

static py::object magnitude(py::object value, const char* unit, const char* name, bool scalar) {
    auto typed = py::module_::import("TypedUnit");
    typed.attr("validate_quantity")(value, py::arg("unit") = unit, py::arg("name") = name,
        py::arg("registry") = typed.attr("ureg"), py::arg("scalar") = scalar);
    return value.attr("to")(unit).attr("magnitude");
}

static py::tuple assemble(py::object index, py::object wavelength, py::object spacing, int order, int radial) {
    const double wave = magnitude(wavelength, "meter", "wavelength", true).cast<double>();
    const double step = magnitude(spacing, "meter", "spacing", true).cast<double>();
    if (!(wave > 0 && step > 0 && std::isfinite(wave) && std::isfinite(step)) || order < 0)
        throw py::value_error("expected finite positive lengths and nonnegative order");
    auto data = py::array::ensure(magnitude(index, "dimensionless", "index", false));
    if (!data || data.ndim() != 1 || data.size() < 2)
        throw py::value_error("index must be a vector of at least two samples");
    if (radial<0 || radial>data.size()) throw py::value_error("invalid radial order");
    if (std::string("fiu").find(data.dtype().kind()) == std::string::npos)
        throw py::type_error("expected real numeric indices");
    // Snapshot strided inputs before releasing the GIL. NumPy owns both outputs.
    auto copy = py::module_::import("numpy").attr("array")(data, py::arg("dtype") = "float64",
        py::arg("order") = "C", py::arg("copy") = true).cast<py::array_t<double>>();
    py::array_t<double> diagonal(data.size()), upper(data.size() - 1);
    const auto count = static_cast<std::size_t>(data.size());
    radial::Eigenpair pair{};
    std::span<const double> input(copy.data(), count);
    std::span<double> main(diagonal.mutable_data(), count), off(upper.mutable_data(), count - 1);
    {
        py::gil_scoped_release release;
        for (double value : input)
            if (!(value > 0 && std::isfinite(value)))
                throw std::invalid_argument("indices must be finite and positive");
        radial::assemble(input, wave, step, order, main, off);
        if (radial) pair=radial::eigenpair(main,off,count-radial);
    }
    if (radial) {
        py::array_t<double> field(count);
        std::copy(pair.field.begin(),pair.field.end(),field.mutable_data());
        return py::make_tuple(pair.value,pair.residual,field);
    }
    return py::make_tuple(diagonal, upper);
}

PYBIND11_MODULE(_radial, module) {
    module.def("assemble", &assemble, py::kw_only(), py::arg("index"), py::arg("wavelength"),
               py::arg("spacing"), py::arg("order"), py::arg("radial")=0,
               "Return tridiagonal coefficients or a selected LP eigenpair for positive radial order.");
}
