#include "geometry.h"
#include <cstring>
#include "spectrum.h"
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

void bind_geometry(py::module_ &module) {
    py::class_<Mode>(module,"Mode")
        .def(py::init<const std::string &,int,int>())
        .def_readonly("nu",&Mode::order)
        .def_readonly("m",&Mode::radial)
        .def_property_readonly("family",[](Mode mode){return family_name(mode.family);})
        .def("__repr__",[](Mode mode){
            return family_name(mode.family)+std::to_string(mode.order)+std::to_string(mode.radial);
        })
        .def("__eq__",[](Mode a, Mode b){
            return a.family==b.family && a.order==b.order && a.radial==b.radial;
        },py::is_operator())
        .def("__hash__",[](Mode mode){
            return py::hash(py::make_tuple(family_name(mode.family),mode.order,mode.radial));
        });
    module.def("silica",&silica);
    py::class_<Engine,std::shared_ptr<Engine>>(module,"Engine")
        .def("solve",[](Engine &e,Mode mode){return e.solve(mode).root;},py::kw_only(),py::arg("mode"),py::call_guard<py::gil_scoped_release>())
        .def("beta_at",&Engine::beta_at,py::call_guard<py::gil_scoped_release>())
        .def("value",&Engine::value,py::call_guard<py::gil_scoped_release>())
        .def("u",&Engine::u,py::call_guard<py::gil_scoped_release>())
        .def("from_v",&Engine::from_v)
        .def("fields",[](Engine &e,Mode mode,const std::vector<double> &radii){
            py::array_t<double> result({py::ssize_t(6),static_cast<py::ssize_t>(radii.size())});
            auto out=result.mutable_unchecked<2>();
            {
                py::gil_scoped_release release;
                const auto data=e.fields(mode,radii);
                for (std::size_t i=0;i<data.size();++i)
                    for (int j=0;j<6;++j) out(j,i)=data[i][j];
            }
            return result;
        });
    py::class_<LayerView>(module,"Layer")
        .def_readonly("position",&LayerView::position)
        .def_property_readonly("name",[](const LayerView &v){return v.owner->names[v.position];})
        .def_property_readonly("wavelength",[](const LayerView &v){return v.owner->wavelength;})
        .def_property_readonly("is_first_layer",[](const LayerView &v){return !v.position;})
        .def_property_readonly("is_last_layer",[](const LayerView &v){return v.position+1==v.owner->indices.size();})
        .def_property("radius_in",&LayerView::inner,&LayerView::set_inner)
        .def_property("radius_out",&LayerView::outer,&LayerView::set_outer)
        .def_property("refractive_index",&LayerView::index,&LayerView::set_index);
    py::class_<FiberGeometry,std::shared_ptr<FiberGeometry>>(module,"FiberGeometry")
        .def(py::init<double>())
        .def_property("wavelength",[](const FiberGeometry &g){return g.wavelength;},&FiberGeometry::set_wave)
        .def_readonly("names",&FiberGeometry::names)
        .def_readonly("indices",&FiberGeometry::indices)
        .def_readonly("boundaries",&FiberGeometry::boundaries)
        .def("engine",&FiberGeometry::engine)
        .def("invalidate",&FiberGeometry::invalidate)
        .def_property_readonly("cache_size",[](FiberGeometry &g){return g.active ? g.active->count() : 0;})
        .def_property_readonly("radius",&FiberGeometry::radius)
        .def_property_readonly("maximum_index",&FiberGeometry::maximum)
        .def_property_readonly("minimum_index",&FiberGeometry::minimum)
        .def_property_readonly("aperture",&FiberGeometry::aperture)
        .def_property_readonly("V_number",&FiberGeometry::normalized)
        .def_property_readonly("M_number",[](const FiberGeometry &g){return square(g.normalized())/2;})
        .def("initialize_contrast",&FiberGeometry::initialize_contrast,py::kw_only(),
             py::arg("delta"),py::arg("v"),py::arg("cladding_index"))
        .def("append",&FiberGeometry::append)
        .def("finish",&FiberGeometry::finish)
        .def("scaled",&FiberGeometry::scaled)
        .def("snapshot",&FiberGeometry::snapshot)
        .def("__len__",[](const FiberGeometry &g){return g.names.size();})
        .def("layer",[](std::shared_ptr<FiberGeometry> g, py::ssize_t position){
            const auto count = static_cast<py::ssize_t>(g->names.size());
            if (position<0) position+=count;
            if (position<0 || position>=count) throw py::index_error();
            return LayerView{g,static_cast<std::size_t>(position)};
        })
        .def("locate",&FiberGeometry::locate)
        .def("profile",[](const FiberGeometry &g, py::array_t<double,py::array::c_style|py::array::forcecast> radii){
            auto info = radii.request();
            py::array_t<double> result(info.shape);
            // Contiguous NumPy views can still start at an unaligned byte offset.
            const auto *bytes = static_cast<const char *>(info.ptr);
            for (py::ssize_t i=0; i<radii.size(); ++i) {
                double radius;
                std::memcpy(&radius,bytes+i*sizeof(double),sizeof(double));
                result.mutable_data()[i] = g.indices[g.locate(radius)];
            }
            return result;
        })
        .def_property_readonly("signature",[](const FiberGeometry &g){
            py::tuple layers(g.indices.size());
            for (std::size_t i=0; i<g.indices.size(); ++i)
                layers[i] = py::make_tuple(i ? g.boundaries[i-1] : 0.,g.boundaries[i],g.indices[i]);
            return py::make_tuple(g.wavelength,layers);
        });
    module.def("discover",[](const Fiber &fiber, const std::vector<Mode> &candidates,
                             double tolerance, double spacing, int budget){
        std::vector<std::size_t> selected;
        const double maximum = *std::max_element(fiber.indices.begin(),fiber.indices.end());
        for (std::size_t i=0; i<candidates.size(); ++i) {
            const auto root = guided(fiber,candidates[i],{tolerance,spacing,budget});
            if (root.value>fiber.indices.back() && root.value<=maximum) selected.push_back(i);
        }
        return selected;
    },py::call_guard<py::gil_scoped_release>());
}
