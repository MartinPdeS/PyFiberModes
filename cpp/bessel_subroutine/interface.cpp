#include "bessel.h"
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <string>

namespace py = pybind11;
using bessel::Complex;
using bessel::Kind;

template<class Input, class Output, class Function>
py::object apply_array(const py::array &array, Function function) {
    // NumPy snapshots logical order including unaligned or negative strides.
    // Python objects stay alive until the GIL has been reacquired.
    auto copy = py::module_::import("numpy").attr("array")(
        array, py::arg("dtype") = py::dtype::of<Input>(), py::arg("order") = "C",
        py::arg("copy") = true).template cast<py::array_t<Input>>();
    py::array_t<Output> result(copy.request().shape);
    const auto *input = copy.data();
    auto *output = result.mutable_data();
    const auto size = copy.size();
    {
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < size; ++i) output[i] = function(input[i]);
    }
    return result;
}

static py::object evaluate(Kind kind, int order, py::handle argument, bool derivative) {
    auto complex_value = [=](Complex z) { return bessel::evaluate(kind, order, z, derivative); };
    auto real_value = [=](double x) {
        if (x < 0 && (kind == Kind::K || kind == Kind::Y)) return bessel::nan;
        return complex_value(x).real();
    };
    if (PyFloat_Check(argument.ptr()) || PyLong_Check(argument.ptr())) {
        const double x = argument.cast<double>();
        if (kind == Kind::H) return py::cast(complex_value(x));
        return py::float_(real_value(x));
    }
    if (PyComplex_Check(argument.ptr())) return py::cast(complex_value(argument.cast<Complex>()));
    auto array = py::array::ensure(argument);
    if (!array || std::string("fiuc").find(array.dtype().kind()) == std::string::npos)
        throw py::type_error("expected a real or complex numerical argument");
    if (array.dtype().kind() == 'c' || kind == Kind::H)
        return apply_array<Complex, Complex>(array, complex_value);
    return apply_array<double, double>(array, real_value);
}

PYBIND11_MODULE(_bessel, module) {
    module.doc() = "Integer-order AMOS functions for dimensionless scalar and array arguments.";
    auto bind = [&](const char *name, Kind kind, bool derivative = false) {
        module.def(name, [=](int order, py::handle z) { return evaluate(kind, order, z, derivative); },
                   py::arg("order"), py::arg("z"));
    };
    bind("jn", Kind::J);
    bind("yn", Kind::Y);
    bind("iv", Kind::I);
    bind("kn", Kind::K);
    bind("hankel1", Kind::H);
    bind("jvp", Kind::J, true);
    bind("yvp", Kind::Y, true);
    bind("ivp", Kind::I, true);
    bind("kvp", Kind::K, true);
    bind("h1vp", Kind::H, true);
    module.attr("jv") = module.attr("jn");
    module.attr("yv") = module.attr("yn");
    module.attr("kv") = module.attr("kn");
    for (auto [prefix, kind] : {std::pair{"j", Kind::J}, {"y", Kind::Y}, {"i", Kind::I}, {"k", Kind::K}}) {
        for (int order : {0, 1}) {
            auto name = prefix + std::to_string(order);
            module.def(name.c_str(), [=](py::handle z) { return evaluate(kind, order, z, false); });
        }
    }
    module.def("jn_zeros", [](int order, int count) {
        if (count < 1) throw py::value_error("count must be positive");
        py::array_t<double> result(count);
        std::span<double> roots(result.mutable_data(), static_cast<std::size_t>(count));
        {
            py::gil_scoped_release release;
            bessel::positive_zeros(order, roots);
        }
        return result;
    }, py::arg("order"), py::arg("count"));
}
