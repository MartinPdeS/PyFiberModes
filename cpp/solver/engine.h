#pragma once
#include "cutoff.h"
#include "spectrum.h"
#include "fields.h"
#include <map>
#include <mutex>
#include <tuple>

namespace modes {
inline double silica(double wavelength) {
    if (!(wavelength>0 && std::isfinite(wavelength))) throw std::invalid_argument("invalid wavelength");
    constexpr double strength[]{.6961663,.4079426,.8974794};
    constexpr double pole[]{.0684043,.1162414,9.896161};
    const double x=square(wavelength*1e6);
    double n2=1;
    for(int i=0;i<3;++i) n2+=strength[i]*x/(x-square(pole[i]));
    if (!(n2>0 && std::isfinite(n2))) throw std::invalid_argument("invalid silica index at this wavelength");
    return std::sqrt(n2);
}

inline double metric(const Spectrum &s,const std::string &name) {
    if (name=="effective_index") return s.root.value;
    if (name=="normalized_beta") return s.normalized;
    if (name=="propagation_constant") return s.beta;
    if (name=="phase_velocity") return s.phase;
    if (name=="group_index") return s.group;
    if (name=="group_velocity") return s.velocity;
    if (name=="group_velocity_dispersion") return s.gvd;
    if (name=="dispersion") return s.dispersion;
    if (name=="S_parameter") return s.slope;
    throw std::invalid_argument("unknown modal metric");
}

// The editor drops its shared reference on every change. In-flight solves
// retain their immutable geometry and can only publish to the old cache.
struct Engine {
    const Fiber fiber;
    const double wavelength;
    const Settings settings;
    using Key=std::tuple<Family,int,int>;
    struct Entry {
        Spectrum result;
        bool derivatives;
    };
    std::mutex lock;
    std::map<Key,Entry> solutions;
    std::map<Key,double> cutoffs;
    std::map<std::tuple<Key,double>,std::array<double,6>> radial;

    Engine(Fiber f,double wave,Settings s):fiber(std::move(f)),wavelength(wave),settings(s) {}
    static Key key(Mode m) { return {m.family,m.order,m.radial}; }
    std::size_t count() {
        std::lock_guard guard(lock);
        return solutions.size()+cutoffs.size();
    }
    Spectrum solve(Mode mode,bool derivatives=false) {
        const auto id=key(mode);
        Root previous;
        {
            std::lock_guard guard(lock);
            if (auto it=solutions.find(id);it!=solutions.end()) {
                if (!derivatives || it->second.derivatives || !it->second.result.root.valid())
                    return it->second.result;
                previous=it->second.result.root;
            }
        }
        Grid grid{{fiber},{wavelength},{1.},{mode},settings,false,derivatives,derivatives,.005};
        const auto value=grid.evaluate(0,missing,previous);
        std::lock_guard guard(lock);
        auto [it,inserted]=solutions.try_emplace(id,Entry{value,derivatives});
        if (!inserted && derivatives) it->second={value,true};
        return it->second.result;
    }
    double cutoff_value(Mode mode) {
        const auto id=key(mode);
        {
            std::lock_guard guard(lock);
            if (auto it=cutoffs.find(id);it!=cutoffs.end()) return it->second;
        }
        const double value=modal_cutoff(fiber,mode,settings.budget);
        std::lock_guard guard(lock);
        return cutoffs.emplace(id,value).first->second;
    }
    double value(Mode mode,const std::string &name) {
        if (name=="mode_cutoff_v0") return cutoff_value(mode);
        if (name=="mode_cutoff_wavelength") return from_v(cutoff_value(mode));
        const bool derivatives=name=="S_parameter" || name=="dispersion" || name.starts_with("group_");
        return metric(solve(mode,derivatives),name);
    }
    double from_v(double v) const {
        return tau*fiber.radii.back()*std::sqrt(square(*std::max_element(fiber.indices.begin(),fiber.indices.end()))
                                                -square(fiber.indices.back()))/v;
    }
    double beta_at(Mode mode,double omega) const {
        if (!(omega>0 && std::isfinite(omega))) throw std::invalid_argument("invalid angular frequency");
        auto sample=fiber;
        sample.k=omega/light_speed;
        auto policy=settings;
        policy.tolerance=std::min(policy.tolerance,1e-14);
        return sample.k*guided(sample,mode,policy).value;
    }
    double u(Mode mode) {
        const auto n=solve(mode).root.value;
        return fiber.k*fiber.radii.front()*std::sqrt(square(fiber.indices.front())-square(n));
    }
    std::vector<std::array<double,6>> fields(Mode mode,const std::vector<double> &radii) {
        const double n=solve(mode).root.value;
        if (!std::isfinite(n)) throw std::runtime_error("no guided effective-index solution");
        std::vector<std::array<double,6>> output(radii.size());
        for (double r:radii) if (!(r>=0 && std::isfinite(r))) throw std::invalid_argument("invalid radius");
        if (radii.size()==1) {
            std::lock_guard guard(lock);
            auto it=radial.find({key(mode),radii[0]});
            if (it!=radial.end()) return {it->second};
        }
        sample_profile(fiber,mode,n,[&](const auto &sample){
            for (std::size_t i=0;i<radii.size();++i) output[i]=sample(radii[i]);
        });
        if (radii.size()==1) {
            std::lock_guard guard(lock);
            if (radial.size()>=1024) radial.clear();
            radial[{key(mode),radii[0]}]=output[0];
        }
        return output;
    }
};
// A field owns its profile and at most four sampled angles. Returned grids
// remain valid after normalization or eviction through shared ownership.
struct FieldCache {
    const Profile profile;
    double amplitude=1;
    std::mutex lock;
    using Angles=std::pair<double,double>;
    std::vector<std::pair<Angles,GridPtr>> samples;

    FieldCache(Engine &engine,Mode mode,double limit,std::size_t side):
        profile(engine.fiber,mode,engine.solve(mode).root.value,limit,side) {}
    GridPtr grid(double phi,double theta) {
        std::lock_guard guard(lock);
        return lookup({phi,theta});
    }
    void normalize(double target) {
        std::lock_guard guard(lock);
        const auto current=lookup({0,0});
        const double power=current->flux*current->area;
        const double next=amplitude*std::sqrt(target/power);
        if (!(power>0 && target>0 && next>0 && std::isfinite(next)))
            throw std::invalid_argument("normalization requires positive finite forward power");
        amplitude=next;
        samples.clear();
    }
private:
    GridPtr lookup(Angles angles) {
        for (const auto &[key,value]:samples) if (key==angles) return value;
        auto result=std::make_shared<FieldGrid>(profile,angles.first,angles.second,amplitude);
        if (samples.size()>=4) samples.erase(samples.begin());
        samples.emplace_back(angles,result);
        return result;
    }
};
}
