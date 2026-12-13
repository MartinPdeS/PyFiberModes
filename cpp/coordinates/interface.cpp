#include "coordinates.h"
#include <array>
#include <string>
#include <tuple>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

namespace py = pybind11;
using namespace pybind11::literals;

namespace {
using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;
using Size = py::ssize_t;

struct Cartesian {
    Array x, y, z;
    bool structured = false, three_dimensional = false;
};

struct Cylindrical {
    Array rho, phi, z;
};

py::object quantity(py::object value, const char* unit = "meter") {
    return py::module_::import("TypedUnit").attr("ureg").attr("Quantity")(value, unit);
}

py::object converted(py::object value, const char* name, const char* unit,
                     bool scalar = false, bool positive = false) {
    auto validate = py::module_::import("PyFiberModes.units").attr("in_units");
    return validate("value"_a=value, "unit"_a=unit, "name"_a=name,
                    "scalar"_a=scalar, "positive"_a=positive).attr("magnitude");
}

Array axis(py::object value, const char* name, const char* unit = "meter") {
    // Own an aligned, writable snapshot even for readonly, reversed or unaligned inputs.
    auto data = py::array::ensure(converted(value, name, unit));
    if (!data || data.dtype().kind() == 'c') throw py::type_error("coordinates must be real");
    return py::module_::import("numpy").attr("array")(
        data, "dtype"_a="float64", "order"_a="C", "copy"_a=true).cast<Array>();
}

template<class T>
void bind_axis(py::class_<T>& cls, const char* name, Array T::*member, const char* unit = "meter") {
    cls.def_property(name, [member, unit](const T& self) {
        // NumPy keeps the original allocation alive when the grid is released or reassigned.
        return quantity((self.*member).attr("view")(), unit);
    }, [member, name, unit](T& self, py::object value) {
        self.*member = axis(value, name, unit);
    }, py::doc(unit == std::string("meter") ? "Coordinates in meters." : "Azimuth in radians."));
}

py::tuple items(py::object values, Size count, const char* name) {
    auto sequence = py::tuple(values);
    if (py::len(sequence) != static_cast<std::size_t>(count))
        throw py::value_error(std::string(name) + " requires " + std::to_string(count) + " values");
    return sequence;
}

std::pair<double, double> pair_lengths(py::object values, const char* name) {
    auto pair = items(values, 2, name);
    return {converted(pair[0], name, "meter", true).cast<double>(),
            converted(pair[1], name, "meter", true).cast<double>()};
}

Cartesian square(py::object length, py::object center, Size side) {
    const double half = converted(length, "length", "meter", true, true).cast<double>() / 2;
    const auto [cx, cy] = center.is_none() ? std::pair{0., 0.} : pair_lengths(center, "center");
    if (side < 2 || side > std::numeric_limits<Size>::max() / static_cast<Size>(sizeof(double)) / side)
        throw py::value_error("invalid square grid size");
    Cartesian grid{Array({side, side}), Array({side, side}), Array({side, side}), true, false};
    auto *x = grid.x.mutable_data(), *y = grid.y.mutable_data(), *z = grid.z.mutable_data();
    {
        py::gil_scoped_release release;
        coordinates::square_grid(half, cx, cy, side, x, y, z);
    }
    return grid;
}

Array linear_axis(py::object limits, Size count, const char* name) {
    const auto [start, stop] = pair_lengths(limits, name);
    if (count < 1 || count > std::numeric_limits<Size>::max() / static_cast<Size>(sizeof(double)))
        throw py::value_error("invalid axis size");
    Array result(count);
    double* data = result.mutable_data();
    data[0] = start;
    for (Size i = 1; i < count; ++i)
        data[i] = std::lerp(start, stop, static_cast<double>(i) / (count - 1));
    return result;
}

template<auto transform>
std::pair<Array, Array> convert_pair(Array a, Array b) {
    if (a.ndim() != b.ndim() || !std::equal(a.shape(), a.shape() + a.ndim(), b.shape())) {
        auto axes = py::module_::import("numpy").attr("broadcast_arrays")(a, b);
        a = axes[py::int_(0)].cast<Array>();
        b = axes[py::int_(1)].cast<Array>();
    }
    const auto shape = a.request().shape;
    Array first(shape), second(shape);
    const auto *left = a.data(), *right = b.data();
    auto *u = first.mutable_data(), *v = second.mutable_data();
    for (Size i = 0; i < a.size(); ++i)
        std::tie(u[i], v[i]) = transform(left[i], right[i]);
    return {first, second};
}

std::span<const double> values(const Array& axis) {
    return {axis.data(), static_cast<std::size_t>(axis.size())};
}

py::tuple limits(const Array& axis) {
    const auto data = values(axis);
    if (data.empty()) throw py::value_error("cannot find bounds of an empty axis");
    auto [low, high] = std::minmax_element(data.begin(), data.end());
    return py::make_tuple(quantity(py::float_(*low)), quantity(py::float_(*high)));
}

py::object spacing(const Cartesian& grid, const Array& axis) {
    if (!grid.structured) throw py::value_error("spacing cannot be inferred from an unstructured mesh");
    return quantity(py::float_(coordinates::spacing(values(axis))));
}

void shift(Cartesian& grid, py::object shift) {
    auto offsets = items(shift, 3, "shift");
    auto broadcast = py::module_::import("numpy").attr("broadcast_to");
    std::array<Array, 3> axes{grid.x, grid.y, grid.z}, shifts;
    // Finish validation and broadcasting for all axes before changing any of them.
    for (int i = 0; i < 3; ++i) {
        auto offset = axis(offsets[i], "shift");
        shifts[i] = offset.ndim() == 0 ? offset :
            broadcast(offset, axes[i].attr("shape")).cast<Array>();
    }
    for (int i = 0; i < 3; ++i) {
        auto* output = axes[i].mutable_data();
        const auto* delta = shifts[i].data();
        const bool scalar = shifts[i].ndim() == 0;
        for (Size j = 0; j < axes[i].size(); ++j) output[j] += delta[scalar ? 0 : j];
    }
}

void adjust(Cartesian& grid, py::object scale) {
    std::array<Array, 3> axes{grid.x, grid.y, grid.z};
    std::array<double, 3> factors{};
    if (scale.is_none()) {
        for (int i = 0; i < 3; ++i) factors[i] = coordinates::mean(values(axes[i]));
    } else {
        const auto scales = items(scale, 3, "scale");
        for (int i = 0; i < 3; ++i) {
            factors[i] = py::float_(scales[i]);
            if (!std::isfinite(factors[i])) throw py::value_error("scale must be finite");
        }
    }
    for (int i = 0; i < 3; ++i) {
        auto* output = axes[i].mutable_data();
        if (scale.is_none()) {
            for (Size j = 0; j < axes[i].size(); ++j) output[j] -= factors[i];
        } else {
            for (Size j = 0; j < axes[i].size(); ++j) output[j] *= factors[i];
        }
    }
}
} // namespace

PYBIND11_MODULE(coordinates, module) {
    module.doc() = "Native Cartesian and cylindrical coordinates with TypedUnit quantities.";
    py::class_<Cartesian> cartesian(module, "CartesianCoordinates",
        "Cartesian positions with length-valued x, y and z. Arrays are copied to writable float64 storage in meters.");
    py::class_<Cylindrical> cylindrical(module, "CylindricalCoordinates",
        "Cylindrical positions with length-valued rho and z and an explicit angle phi.");

    cartesian.def(py::init([](py::object x, py::object y, py::object z, bool structured, bool three_dimensional) {
        return Cartesian{axis(x, "x"), axis(y, "y"), axis(z, "z"), structured, three_dimensional};
    }), py::kw_only(), "x"_a, "y"_a, "z"_a, "is_structured"_a=false, "is_3D"_a=false);
    bind_axis(cartesian, "x", &Cartesian::x);
    bind_axis(cartesian, "y", &Cartesian::y);
    bind_axis(cartesian, "z", &Cartesian::z);
    cartesian.def(py::pickle(
        [](const Cartesian& c) {
            return py::make_tuple(quantity(c.x), quantity(c.y), quantity(c.z), c.structured, c.three_dimensional);
        },
        [](py::tuple state) {
            if (state.size() != 5) throw py::value_error("invalid Cartesian coordinate state");
            return Cartesian{axis(state[0], "x"), axis(state[1], "y"), axis(state[2], "z"),
                             state[3].cast<bool>(), state[4].cast<bool>()};
        }));
    cartesian.def_readwrite("is_structured", &Cartesian::structured)
        .def_readwrite("is_3D", &Cartesian::three_dimensional)
        .def_property_readonly("x_boundaries", [](const Cartesian& c) { return limits(c.x); }, "Minimum and maximum x in meters.")
        .def_property_readonly("y_boundaries", [](const Cartesian& c) { return limits(c.y); }, "Minimum and maximum y in meters.")
        .def_property_readonly("dx", [](const Cartesian& c) { return spacing(c, c.x); }, "Structured x spacing in meters.")
        .def_property_readonly("dy", [](const Cartesian& c) { return spacing(c, c.y); }, "Structured y spacing in meters.")
        .def_static("generate_from_square", &square, py::kw_only(), "length"_a, "center"_a=py::none(), "n_points"_a=100,
                    "Sample an inclusive square of side length at an optional pair of center lengths. The first index varies x.")
        .def_static("generate_from_boundaries", [](py::object x, py::object y, py::object z, Size nx, Size ny, Size nz) {
            return Cartesian{linear_axis(x, nx, "x_limits"), linear_axis(y, ny, "y_limits"),
                             linear_axis(z, nz, "z_limits"), true, true};
        }, py::kw_only(), "x_limits"_a, "y_limits"_a, "z_limits"_a, "x_points"_a, "y_points"_a, "z_points"_a,
           "Generate three independent one-dimensional axes from pairs of length limits and point counts.")
        .def("to_cylindrical", [](const Cartesian& c) {
            auto [rho, phi] = convert_pair<coordinates::polar>(c.x, c.y);
            return Cylindrical{rho, phi, c.z.attr("copy")().cast<Array>()};
        }, "Return cylindrical positions with broadcast x and y, preserving z.")
        .def("centering", [](Cartesian& c) { adjust(c, py::none()); }, "Subtract each axis mean in place.")
        .def("shift_coordinates", &shift, py::kw_only(), "shift"_a, "Translate in place by three length quantities.")
        .def("scale_coordinates", [](Cartesian& c, py::object scale) {
            if (scale.is_none()) throw py::type_error("scale requires three factors");
            adjust(c, scale);
        }, py::kw_only(), "scale"_a, "Scale in place by three dimensionless factors.");

    cylindrical.def(py::init([](py::object rho, py::object phi, py::object z) {
        return Cylindrical{axis(rho, "rho"), axis(phi, "phi", "radian"), axis(z, "z")};
    }), py::kw_only(), "rho"_a, "phi"_a, "z"_a);
    bind_axis(cylindrical, "rho", &Cylindrical::rho);
    bind_axis(cylindrical, "phi", &Cylindrical::phi, "radian");
    bind_axis(cylindrical, "z", &Cylindrical::z);
    cylindrical.def(py::pickle(
        [](const Cylindrical& c) {
            return py::make_tuple(quantity(c.rho), quantity(c.phi, "radian"), quantity(c.z));
        },
        [](py::tuple state) {
            if (state.size() != 3) throw py::value_error("invalid cylindrical coordinate state");
            return Cylindrical{axis(state[0], "rho"), axis(state[1], "phi", "radian"), axis(state[2], "z")};
        }));
    cylindrical.def("to_cartesian", [](const Cylindrical& c) {
        auto [x, y] = convert_pair<coordinates::rectangular>(c.rho, c.phi);
        return Cartesian{x, y, c.z.attr("copy")().cast<Array>()};
    }, "Return Cartesian positions with broadcast radius and angle, preserving z.")
    .def("to_cylindrical", [](Cylindrical& c) -> Cylindrical& { return c; },
         py::return_value_policy::reference_internal, "Return these cylindrical positions.");
}
