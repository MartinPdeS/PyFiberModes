#include "spectrum.h"
#include "tracking.h"
#include <map>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace modes;

void bind_spectrum(py::module_ &module) {
    module.def(
        "discover",
        [](const Fiber &fiber, const std::vector<Mode> &candidates, double tolerance, double spacing,
           int budget) {
            std::vector<std::size_t> selected;
            const double maximum = *std::max_element(fiber.indices.begin(), fiber.indices.end());
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                const auto root = guided(fiber, candidates[i], {tolerance, spacing, budget});
                if (root.value > fiber.indices.back() && root.value <= maximum) selected.push_back(i);
            }
            return selected;
        },
        py::call_guard<py::gil_scoped_release>());
    module.def(
        "sweep",
        [](std::vector<Fiber> fibers, std::vector<double> wavelengths, std::vector<double> scales,
           std::vector<Mode> modes, const std::vector<std::string> &metrics, double tolerance, double spacing,
           int budget, int workers, bool spectral, double relative_step, std::string tracking, bool radial,
           std::size_t side, double limit, double degeneracy) {
            using Member = double Spectrum::*;
            static const std::map<std::string, Member> columns{
                {"effective_area", &Spectrum::area},
                {"mode_cutoff_v0", &Spectrum::cutoff},
                {"mode_cutoff_wavelength", &Spectrum::cutoff_wave},
                {"propagation_constant", &Spectrum::beta},
                {"normalized_beta", &Spectrum::normalized},
                {"phase_velocity", &Spectrum::phase},
                {"group_index", &Spectrum::group},
                {"group_velocity", &Spectrum::velocity},
                {"group_velocity_dispersion", &Spectrum::gvd},
                {"dispersion", &Spectrum::dispersion},
                {"S_parameter", &Spectrum::slope},
                {"waveguide_dispersion", &Spectrum::frozen},
                {"material_dispersion", &Spectrum::material},
                {"total_error", &Spectrum::total_error},
                {"frozen_error", &Spectrum::frozen_error}};
            bool angular = false, slope = false;
            for (const auto &name : metrics) {
                if (name != "effective_index" && !columns.contains(name))
                    throw py::value_error("unknown native metric: " + name);
                if (name == "S_parameter") slope = true;
                if (!spectral && (name == "group_index" || name == "group_velocity" ||
                                  name == "group_velocity_dispersion" || name == "dispersion"))
                    angular = true;
            }
            Grid grid{std::move(fibers),
                      std::move(wavelengths),
                      std::move(scales),
                      std::move(modes),
                      {tolerance, spacing, budget},
                      spectral,
                      angular,
                      slope,
                      relative_step};
            auto wants = [&](const std::string &key) {
                return std::find(metrics.begin(), metrics.end(), key) != metrics.end();
            };
            Tracking policy{tracking,
                            radial,
                            wants("effective_area"),
                            wants("mode_cutoff_v0") || wants("mode_cutoff_wavelength"),
                            side,
                            limit,
                            degeneracy};
            std::vector<Spectrum> result;
            {
                py::gil_scoped_release release;
                result = grid.run(workers, radial);
                if (tracking != "label" || policy.area || policy.cutoffs) policy.run(grid, result, workers);
            }
            py::dict output;
            const std::array<py::ssize_t, 3> shape{static_cast<py::ssize_t>(grid.scales.size()),
                                                   static_cast<py::ssize_t>(grid.wavelengths.size()),
                                                   static_cast<py::ssize_t>(grid.modes.size())};
            auto append = [&](const std::string &key, auto read) {
                py::array_t<double> values(shape);
                std::transform(result.begin(), result.end(), values.mutable_data(), read);
                output[py::str(key)] = std::move(values);
            };
            if (tracking != "label") {
                py::array_t<py::ssize_t> order(shape);
                std::transform(result.begin(), result.end(), order.mutable_data(),
                               [](const auto &s) { return s.assigned; });
                output["order"] = std::move(order);
                append("overlap", [](const Spectrum &s) { return s.overlap; });
                append("phase", [](const Spectrum &s) { return s.phase_shift; });
            }
            append("effective_index", [](const Spectrum &s) { return s.root.value; });
            append("error_estimate", [](const Spectrum &s) { return s.root.error; });
            append("residual", [](const Spectrum &s) { return s.root.residual; });
            append("iterations", [](const Spectrum &s) { return s.root.iterations; });
            for (const auto &name : metrics) {
                if (name == "effective_index") continue;
                const auto member = columns.at(name);
                append(name, [member](const Spectrum &s) { return s.*member; });
            }
            std::vector<std::string> statuses;
            statuses.reserve(result.size());
            for (auto &row : result) statuses.push_back(std::move(row.root.status));
            output["status"] = std::move(statuses);
            return output;
        },
        py::kw_only(), py::arg("fibers"), py::arg("wavelengths"), py::arg("scales"), py::arg("modes"),
        py::arg("metrics"), py::arg("tolerance"), py::arg("spacing"), py::arg("budget"),
        py::arg("workers") = 1, py::arg("spectral") = false, py::arg("relative_step") = .005,
        py::arg("tracking") = "label", py::arg("radial") = false, py::arg("side") = 81, py::arg("limit") = 0.,
        py::arg("degeneracy") = 1e-9);
}
