#include "spectrum.h"
#include "tracking.h"
#include <map>
#include "design.h"
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

// A custom Python objective keeps the GIL. A built-in objective owns all
// geometry and target data, so its entire optimization can run without it.
static py::tuple minimize(py::object objective,
                          const std::string &method, const design::Point &tolerance,
                          int iterations, double ftol, int population, unsigned seed,
                          double relative, double absolute, double crossover,
                          double low, double high, bool polish) {
    for (double value : tolerance)
        if (!std::isfinite(value) || value <= 0) throw py::value_error("invalid coordinate tolerance");
    const bool native = py::isinstance<design::ModalLoss>(objective);
    using Function = std::function<double(const design::Point &)>;
    design::Search search{native ? Function(objective.cast<design::ModalLoss>()) : objective.cast<Function>()};
    design::Candidate best;
    auto run = [&] {
        const auto n = tolerance.size();
        if (method == "bounded" && n == 1) best = search.bounded(tolerance.front(),iterations);
        else if (method == "Nelder-Mead")
            best = search.simplex(design::Point(n,.5),tolerance,ftol,iterations);
        else if (method == "differential_evolution")
            best = search.evolution(n,population,iterations,seed,relative,absolute,crossover,low,high,polish);
        else throw py::value_error("unknown method or incorrect dimension");
    };
    if (native) {
        py::gil_scoped_release release;
        run();
    } else run();
    return py::make_tuple(best.x,best.loss,search.converged,search.evaluations);
}

void bind_fields(py::module_ &module);
void bind_geometry(py::module_ &module);
void bind_resonance(py::module_ &module);
void bind_propagation(py::module_ &module);

PYBIND11_MODULE(_solver,module) {
    bind_geometry(module);
    bind_resonance(module);
    bind_propagation(module);
    bind_fields(module);
    module.doc() = "Native modal solvers in SI units and bounded optimization in normalized coordinates.";
    py::class_<Root>(module,"Root")
        .def_readonly("value",&Root::value)
        .def_readonly("lower",&Root::lower)
        .def_readonly("upper",&Root::upper)
        .def_readonly("residual",&Root::residual)
        .def_readonly("iterations",&Root::iterations)
        .def_readonly("status",&Root::status)
        .def_readonly("error",&Root::error);
    module.def("brent",[](const std::function<double(double)> &function, double a, double b,
                          double tolerance, int budget) {
        const double fa = function(a), fb = function(b);
        return refine(function,a,b,fa,fb,tolerance,budget);
    },py::kw_only(),py::arg("function"),py::arg("a"),py::arg("b"),
      py::arg("tolerance")=1e-12,py::arg("budget")=100);
    py::class_<design::ModalLoss>(module,"ModalLoss")
        .def(py::init([](Fiber fiber, std::vector<design::Variable> variables, std::vector<design::Target> targets,
                         double tolerance, double spacing, int budget, double wavelength) {
            return design::ModalLoss{std::move(fiber),std::move(variables),std::move(targets),
                                     {tolerance,spacing,budget},wavelength};
        }),py::kw_only(),py::arg("fiber"),py::arg("variables"),py::arg("targets"),py::arg("tolerance"),
           py::arg("spacing"),py::arg("budget"),py::arg("wavelength"))
        .def("__call__",&design::ModalLoss::operator(),py::call_guard<py::gil_scoped_release>());
    module.def("minimize",&minimize,py::kw_only(),py::arg("objective"),py::arg("method"),
        py::arg("tolerance"),py::arg("iterations"),py::arg("ftol")=1e-8,
        py::arg("population")=15,py::arg("seed")=0,py::arg("relative")=.01,py::arg("absolute")=0.,
        py::arg("crossover")=.7,py::arg("low")=.5,py::arg("high")=1.,py::arg("polish")=true);
    py::class_<Fiber>(module,"Fiber")
        .def(py::init<std::vector<double>,std::vector<double>,double,double>(),
             py::kw_only(),py::arg("radii"),py::arg("indices"),py::arg("wavelength"),py::arg("admittance"));
    module.def("sweep",[](std::vector<Fiber> fibers, std::vector<double> wavelengths,
                          std::vector<double> scales, std::vector<Mode> modes,
                          const std::vector<std::string> &metrics, double tolerance, double spacing,
                          int budget, int workers, bool spectral, double relative_step,
                          std::string tracking,bool radial,std::size_t side,double limit,double degeneracy) {
        using Member = double Spectrum::*;
        static const std::map<std::string,Member> columns{
            {"effective_area",&Spectrum::area},{"mode_cutoff_v0",&Spectrum::cutoff},
            {"mode_cutoff_wavelength",&Spectrum::cutoff_wave},{"propagation_constant",&Spectrum::beta},{"normalized_beta",&Spectrum::normalized},
            {"phase_velocity",&Spectrum::phase},{"group_index",&Spectrum::group},
            {"group_velocity",&Spectrum::velocity},{"group_velocity_dispersion",&Spectrum::gvd},
            {"dispersion",&Spectrum::dispersion},{"S_parameter",&Spectrum::slope},
            {"waveguide_dispersion",&Spectrum::frozen},{"material_dispersion",&Spectrum::material},
            {"total_error",&Spectrum::total_error},{"frozen_error",&Spectrum::frozen_error}
        };
        bool angular = false, slope = false;
        for (const auto &name : metrics) {
            if (name!="effective_index" && !columns.contains(name))
                throw py::value_error("unknown native metric: "+name);
            if (name=="S_parameter") slope = true;
            if (!spectral && (name=="group_index" || name=="group_velocity" ||
                              name=="group_velocity_dispersion" || name=="dispersion")) angular = true;
        }
        Grid grid{std::move(fibers),std::move(wavelengths),std::move(scales),std::move(modes),
                  {tolerance,spacing,budget},spectral,angular,slope,relative_step};
        auto wants=[&](const std::string &key){return std::find(metrics.begin(),metrics.end(),key)!=metrics.end();};
        Tracking policy{tracking,radial,wants("effective_area"),
                        wants("mode_cutoff_v0") || wants("mode_cutoff_wavelength"),side,limit,degeneracy};
        std::vector<Spectrum> result;
        {
            py::gil_scoped_release release;
            result = grid.run(workers,radial);
            if (tracking!="label" || policy.area || policy.cutoffs) policy.run(grid,result,workers);
        }
        py::dict output;
        const std::array<py::ssize_t,3> shape{static_cast<py::ssize_t>(grid.scales.size()),
            static_cast<py::ssize_t>(grid.wavelengths.size()),static_cast<py::ssize_t>(grid.modes.size())};
        auto append = [&](const std::string &key, auto read) {
            py::array_t<double> values(shape);
            std::transform(result.begin(),result.end(),values.mutable_data(),read);
            output[py::str(key)] = std::move(values);
        };
        if (tracking!="label") {
            py::array_t<py::ssize_t> order(shape);
            std::transform(result.begin(),result.end(),order.mutable_data(),[](const auto &s){return s.assigned;});
            output["order"]=std::move(order);
            append("overlap",[](const Spectrum &s){return s.overlap;});
            append("phase",[](const Spectrum &s){return s.phase_shift;});
        }
        append("effective_index",[](const Spectrum &s){return s.root.value;});
        append("error_estimate",[](const Spectrum &s){return s.root.error;});
        append("residual",[](const Spectrum &s){return s.root.residual;});
        append("iterations",[](const Spectrum &s){return s.root.iterations;});
        for (const auto &name : metrics) {
            if (name=="effective_index") continue;
            const auto member = columns.at(name);
            append(name,[member](const Spectrum &s){return s.*member;});
        }
        std::vector<std::string> statuses;
        statuses.reserve(result.size());
        for (auto &row : result) statuses.push_back(std::move(row.root.status));
        output["status"] = std::move(statuses);
        return output;
    },py::kw_only(),py::arg("fibers"),py::arg("wavelengths"),py::arg("scales"),py::arg("modes"),
      py::arg("metrics"),py::arg("tolerance"),py::arg("spacing"),py::arg("budget"),
      py::arg("workers")=1,py::arg("spectral")=false,py::arg("relative_step")=.005,
      py::arg("tracking")="label",py::arg("radial")=false,py::arg("side")=81,
      py::arg("limit")=0.,py::arg("degeneracy")=1e-9);
}
