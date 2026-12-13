#pragma once
#include "optimization.h"
#include "engine.h"
#include <tuple>
#include <map>

namespace design {
using Variable = std::tuple<std::size_t,bool,double,double>;
using Target = std::tuple<modes::Mode,std::string,double,double>;

// Bounds are SI lengths or indices. A fixed parameter consumes no search
// dimension. All modal targets at a given candidate share a geometry.
struct ModalLoss {
    modes::Fiber fiber;
    std::vector<Variable> variables;
    std::vector<Target> targets;
    modes::Settings settings;
    double wavelength;

    double operator()(const Point &point) const {
        auto trial = fiber;
        std::size_t coordinate = 0;
        for (const auto &[layer,radius,lower,upper] : variables) {
            auto &axis = radius ? trial.radii : trial.indices;
            if (layer>=axis.size()) throw std::invalid_argument("invalid design layer");
            const double value = lower==upper ? lower : std::lerp(lower,upper,point.at(coordinate++));
            if (!(value>0 && std::isfinite(value))) return infinity;
            axis[layer]=value;
        }
        if (coordinate!=point.size() || targets.empty()) throw std::invalid_argument("invalid design dimensions");
        for (std::size_t i=1;i<trial.radii.size();++i)
            if (trial.radii[i]<=trial.radii[i-1]) return infinity;
        double loss = 0;
        using Key = std::tuple<modes::Family,int,int>;
        std::map<Key,modes::Spectrum> solved;
        modes::Grid grid{{trial},{wavelength},{1.},{},settings,false,false,false,.005};
        for (const auto &[mode,name,goal,tolerance]:targets) {
            double value;
            if (name=="mode_cutoff_v0" || name=="mode_cutoff_wavelength") {
                value = modes::modal_cutoff(trial,mode,settings.budget);
                if (name=="mode_cutoff_wavelength")
                    value = modes::tau*trial.radii.back()*std::sqrt(modes::square(*std::max_element(trial.indices.begin(),trial.indices.end()))-
                            modes::square(trial.indices[1]))/value;
            } else {
                const Key key{mode.family,mode.order,mode.radial};
                if (!solved.contains(key)) {
                    grid.modes={mode};
                    grid.angular=false;
                    grid.slope=false;
                    for (const auto &[other,metric,v,t]:targets) {
                        if (Key{other.family,other.order,other.radial}!=key) continue;
                        if (metric=="S_parameter") grid.slope=true;
                        if (metric=="group_index" || metric=="group_velocity" ||
                            metric=="group_velocity_dispersion" || metric=="dispersion") grid.angular=true;
                    }
                    solved.emplace(key,grid.evaluate(0));
                }
                value=modes::metric(solved.at(key),name);
            }
            if (!std::isfinite(value)) return infinity;
            loss+=modes::square((value-goal)/tolerance);
        }
        return loss;
    }
};
}
