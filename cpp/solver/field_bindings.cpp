#include "tracking.h"
#include "fields.h"
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

// The NumPy snapshots below own aligned contiguous storage while the GIL
// is released. Native GridPtr arguments own immutable field data directly.
static py::array_t<Complex> snapshot(py::array input) {
    if (std::string("fiuc").find(input.dtype().kind())==std::string::npos)
        throw py::type_error("expected numeric field values");
    return py::module_::import("numpy").attr("array")(input, py::arg("dtype")="complex128",
        py::arg("order")="C", py::arg("copy")=true).cast<py::array_t<Complex>>();
}

static py::array_t<Complex> matrix(py::ssize_t rows, py::ssize_t columns) {
    if (columns && rows>std::numeric_limits<py::ssize_t>::max()/columns/
                        static_cast<py::ssize_t>(sizeof(Complex)))
        throw std::length_error("overlap matrix too large");
    return py::array_t<Complex>({rows,columns});
}

static py::array_t<Complex> gram(const std::vector<GridPtr> &fields, py::array weights, bool coupling) {
    auto copy = snapshot(weights);
    const auto size = fields.size();
    for (const auto &field : fields)
        if (!field || (copy.size() && static_cast<std::size_t>(copy.size())!=field->count))
            throw py::value_error("invalid field or perturbation shape");
    std::span<const Complex> weight(copy.data(),copy.size());
    auto output = matrix(size,size);
    auto values = output.mutable_unchecked<2>();
    {
        py::gil_scoped_release release;
        for (std::size_t i=0; i<size; ++i) {
            values(i,i) = coupling || !fields[i]->norm ? 0. : 1.;
            for (std::size_t j=i+1; j<size; ++j) {
                values(i,j) = overlap(*fields[i],*fields[j],true,weight);
                values(j,i) = std::conj(values(i,j));
            }
        }
    }
    return output;
}

// Complex, potentially phase-aligned vectors for tracking and user-supplied
// sampled fields use the same conjugate-first inner product as real modes.
static py::array_t<Complex> products(py::array left, py::array right, py::array weights, bool normalized) {
    if (left.ndim()!=2 || right.ndim()!=2 || left.shape(1)!=right.shape(1) || !left.shape(1))
        throw py::value_error("expected two matrices with equal nonzero row widths");
    auto a = snapshot(left), b = snapshot(right), copy = snapshot(weights);
    const auto width = static_cast<std::size_t>(a.shape(1));
    std::span<const Complex> weight(copy.data(),copy.size());
    auto output = matrix(a.shape(0),b.shape(0));
    auto values = output.mutable_unchecked<2>();
    const auto rows = a.shape(0), cols = b.shape(0);
    const auto *x = a.data(), *y = b.data();
    {
        py::gil_scoped_release release;
        for (py::ssize_t i=0; i<rows; ++i) {
            std::span<const Complex> u(x+i*width,width);
            for (py::ssize_t j=0; j<cols; ++j) {
                std::span<const Complex> v(y+j*width,width);
                auto value = product(u,v,weight);
                if (normalized) {
                    const double norm = std::sqrt(product(u,u,{}).real())*std::sqrt(product(v,v,{}).real());
                    value = norm ? value/norm : Complex{};
                }
                values(i,j) = value;
            }
        }
    }
    return output;
}

void bind_fields(py::module_ &module) {
    module.def("align",[](py::array previous,py::array current,const std::vector<double> &indices,double tolerance){
        if (previous.ndim()!=2 || current.ndim()!=2 || previous.shape(0)!=current.shape(0) ||
            previous.shape(1)!=current.shape(1) || current.shape(0)!=static_cast<py::ssize_t>(indices.size()))
            throw py::value_error("expected equal mode by sample matrices");
        auto a=snapshot(previous),b=snapshot(current);
        auto output=matrix(a.shape(0),a.shape(1));
        py::array_t<py::ssize_t> order(indices.size());
        py::array_t<double> confidence(indices.size()),phase(indices.size());
        auto *sorted=order.mutable_data();
        auto *scores=confidence.mutable_data(),*phases=phase.mutable_data();
        auto *aligned=output.mutable_data();
        std::span<const Complex> left(a.data(),a.size()),right(b.data(),b.size());
        {
            py::gil_scoped_release release;
            Alignment result(left,right,indices,tolerance);
            std::copy(result.order.begin(),result.order.end(),sorted);
            std::copy(result.aligned.begin(),result.aligned.end(),aligned);
            std::copy(result.confidence.begin(),result.confidence.end(),scores);
            std::copy(result.phase.begin(),result.phase.end(),phases);
        }
        return py::make_tuple(order,output,confidence,phase);
    },py::kw_only(),py::arg("previous"),py::arg("current"),py::arg("indices"),py::arg("tolerance"));
    py::class_<FieldCache>(module,"FieldCache")
        .def(py::init<Engine&,Mode,double,std::size_t>(),py::call_guard<py::gil_scoped_release>())
        .def("normalize",&FieldCache::normalize,py::call_guard<py::gil_scoped_release>())
        .def("grid",&FieldCache::grid,py::call_guard<py::gil_scoped_release>());
    py::class_<Profile>(module,"Profile")
        .def(py::init<const Fiber&,Mode,double,double,std::size_t>(),py::kw_only(),
             py::arg("fiber"),py::arg("mode"),py::arg("index"),py::arg("limit"),py::arg("side"),
             py::call_guard<py::gil_scoped_release>());
    py::class_<FieldGrid,GridPtr>(module,"FieldGrid")
        .def(py::init<const Profile&,double,double,double>(),py::kw_only(),
             py::arg("profile"),py::arg("phi"),py::arg("theta"),py::arg("amplitude"),
             py::call_guard<py::gil_scoped_release>())
        .def_property_readonly("power",[](const FieldGrid &g){return g.flux*g.area;})
        .def_property_readonly("transverse",[](const FieldGrid &g){return g.transverse*g.area;})
        .def_property_readonly("effective_area",[](const FieldGrid &g){
            return g.effective_area();
        })
        .def("project",&project,py::call_guard<py::gil_scoped_release>())
        .def("integrate",[](const FieldGrid &grid,py::array density,double inner,double outer){
            if (density.ndim()!=2 || density.shape(0)!=static_cast<py::ssize_t>(grid.side) ||
                density.shape(1)!=density.shape(0)) throw py::value_error("invalid density shape");
            const auto copy=snapshot(density);
            const auto *values=copy.data();
            Complex total{};
            {
                py::gil_scoped_release release;
                for (std::size_t i=0;i<grid.count;++i) {
                    const auto r2=square(grid.coordinate(i/grid.side))+square(grid.coordinate(i%grid.side));
                    if (r2>=square(inner) && r2<square(outer)) total+=values[i];
                }
            }
            return total*grid.area;
        })
        .def("nonlinear",[](const FieldGrid &g,double coefficient,double wave){
            return tau*coefficient*g.fourth/(wave*square(g.norm)*g.area);
        })
        .def("confinement",&FieldGrid::confinement,py::call_guard<py::gil_scoped_release>())
        .def("overlap",[](const FieldGrid &a, const FieldGrid &b, bool normalized) {
            return overlap(a,b,normalized);
        },py::call_guard<py::gil_scoped_release>())
        .def("component",[](const FieldGrid &grid, const std::string &name) {
            if (name.size()<2 || (name.front()!='E' && name.front()!='H'))
                throw py::value_error("Unknown field component: "+name);
            py::array_t<double> output({grid.side,grid.side});
            auto *values = output.mutable_data();
            {
                py::gil_scoped_release release;
                grid.component(name,values);
            }
            return output;
        })
        .def("energy",[](const FieldGrid &grid, const Fiber &fiber, double epsilon, double mu) {
            py::array_t<double> output({grid.side,grid.side});
            auto *values = output.mutable_data();
            {
                py::gil_scoped_release release;
                grid.energy(fiber,epsilon,mu,values);
            }
            return output;
        })
        .def("stokes",[](const FieldGrid &grid) {
            py::array_t<double> output({std::size_t(4),grid.side,grid.side});
            auto *values = output.mutable_data();
            {
                py::gil_scoped_release release;
                grid.stokes(values);
            }
            return output;
        })
        .def("poynting",[](const FieldGrid &grid) {
            py::array_t<double> output({std::size_t(3),grid.side,grid.side});
            auto *values = output.mutable_data();
            {
                py::gil_scoped_release release;
                grid.poynting(values);
            }
            return output;
        });
    module.def("angular",py::vectorize(&angular),py::arg("order"),py::arg("angle"),
               py::arg("phase"),py::arg("sine"));
    module.def("squared_norm",[](py::array input) {
        auto copy = snapshot(input);
        std::span<const Complex> values(copy.data(),copy.size());
        py::gil_scoped_release release;
        return product(values,values,{}).real();
    });
    module.def("gram",&gram,py::kw_only(),py::arg("fields"),py::arg("weights"),py::arg("coupling"));
    module.def("assign_modes",[](py::array overlaps) {
        if (overlaps.ndim()!=2 || overlaps.shape(0)!=overlaps.shape(1))
            throw py::value_error("expected square overlap matrix");
        auto input = snapshot(overlaps);
        py::array_t<std::size_t> result(input.shape(0));
        std::span<const Complex> values(input.data(),input.size());
        std::span<std::size_t> order(result.mutable_data(),result.size());
        {
            py::gil_scoped_release release;
            assign_modes(values,order);
        }
        return result;
    },py::kw_only(),py::arg("overlaps"));
    module.def("products",&products,py::kw_only(),py::arg("left"),py::arg("right"),
               py::arg("weights")=py::array_t<double>(0),py::arg("normalized")=false);
}
