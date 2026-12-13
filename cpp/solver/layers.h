#pragma once
#include "step.h"

namespace modes {
using Field = std::array<double,6>; // Er, Ephi, Ez, Hr, Hphi, Hz
struct Pair {
    double first = 0, second = 0;
    double dot(Pair other) const { return first*other.first + second*other.second; }
    Pair operator*(double factor) const { return {first*factor,second*factor}; }
    Pair operator+(Pair other) const { return {first+other.first,second+other.second}; }
};
struct Coefficients { Pair electric, magnetic; };
struct Surface {
    double e, h, ep, hp; // H scaled by vacuum impedance
};

struct Layer {
    int order;
    double index, effective, q, scale;
    Kind primary, secondary;
    Layer(const Fiber &fiber, std::size_t layer, int order, double effective) :
        order(order), index(fiber.indices[layer]), effective(effective) {
        const double difference = square(index)-square(effective);
        q = fiber.k*std::sqrt(std::abs(difference));
        scale = (difference > 0 ? fiber.k : -fiber.k)/q;
        primary = difference > 0 ? Kind::J : Kind::I;
        secondary = difference > 0 ? Kind::Y : Kind::K;
    }
};

struct Basis {
    const Layer &layer;
    double x;
    Pair f, d;
    Basis(const Layer &layer, double radius, bool core = false, bool exterior = false)
        : layer(layer), x(radius*layer.q) {
        if (!exterior) {
            f.first = basis(layer.primary,layer.order,x);
            d.first = derivative(layer.primary,layer.order,x);
        }
        if (!core) {
            f.second = basis(layer.secondary,layer.order,x);
            d.second = derivative(layer.secondary,layer.order,x);
        }
    }

    Pair match(double value, double slope) const {
        // Wronskians of (J,Y) and (I,K) avoid ill-conditioned 4x4 solves.
        const double inverse = layer.primary == Kind::J ? x*std::numbers::pi/2 : -x;
        return {inverse*(value*d.second-slope*f.second),inverse*(slope*f.first-value*d.first)};
    }

    Surface surface(Coefficients c, bool scalar) const {
        const double e = f.dot(c.electric), h = f.dot(c.magnetic);
        if (scalar) return {e,0,x*d.dot(c.electric),0};
        const double cross = layer.effective*layer.order/x;
        return {e,h,layer.scale*(cross*e-d.dot(c.magnetic)),
                    layer.scale*(square(layer.index)*d.dot(c.electric)-cross*h)};
    }

    Coefficients match(Surface s, bool scalar) const {
        if (scalar) return {match(s.e,s.ep/x),{}};
        const double cross = layer.effective*layer.order/x;
        return {match(s.e,(s.hp/layer.scale+cross*s.h)/square(layer.index)),
                match(s.h,cross*s.e-s.ep/layer.scale)};
    }

    Field sample(Coefficients c, bool scalar, double admittance) const {
        const double e = f.dot(c.electric), h = f.dot(c.magnetic);
        if (scalar) return {e,0,0,0,admittance*layer.effective*e,0};
        const double de = d.dot(c.electric), dh = d.dot(c.magnetic);
        const double az_e = x ? layer.order*e/x : (layer.order == 1 ? de : 0);
        const double az_h = x ? layer.order*h/x : (layer.order == 1 ? dh : 0);
        const double s = layer.scale, n = layer.effective, permittivity = square(layer.index);
        return {s*(n*de-az_h),s*(n*az_e-dh),e,
                admittance*s*(n*dh-permittivity*az_e),admittance*s*(permittivity*de-n*az_h),admittance*h};
    }
};

// Start with the two independent decaying exterior solutions and propagate
// inward. This avoids growing I tails contaminating a weak evanescent field.
struct Layers {
    const Fiber &fiber;
    Mode mode;
    using Columns = std::array<Coefficients,2>;

    double equation(double index, std::vector<Coefficients> *profile = nullptr) const {
        mode.validate();
        const bool scalar = mode.family == Family::LP;
        const int n = mode.order;
        const auto count = fiber.indices.size();
        std::vector<Columns> history;
        if (profile) history.resize(count);
        Layer outer(fiber,count-1,n,index);
        Basis tail(outer,fiber.radii.back(),false,true);
        Columns columns{};
        columns[0].electric.second = columns[1].magnetic.second = 1/tail.f.second;
        if (profile) history.back() = columns;
        std::array<Surface,2> boundary{tail.surface(columns[0],scalar),tail.surface(columns[1],scalar)};
        for (std::size_t layer = count-2; layer > 0; --layer) {
            Layer medium(fiber,layer,n,index);
            Basis outside(medium,fiber.radii[layer]), inside(medium,fiber.radii[layer-1]);
            for (int j=0; j<2; ++j) {
                columns[j] = outside.match(boundary[j],scalar);
                boundary[j] = inside.surface(columns[j],scalar);
            }
            if (profile) history[layer] = columns;
        }
        Layer core(fiber,0,n,index);
        Basis axis(core,fiber.radii[0],true);
        const double regular = axis.f.first;
        const double slope = axis.d.first;
        // Multiply by the regular core basis instead of dividing by J at
        // its zeros. Those zeros are poles of the logarithmic derivative.
        Pair mismatch[2];
        for (int j=0; j<2; ++j) {
            const auto [e,h,ep,hp] = boundary[j];
            const double cross = index*n/axis.x;
            mismatch[j] = {regular*(ep/core.scale-cross*e)+slope*h,
                           regular*(hp/core.scale+cross*h)-square(core.index)*slope*e};
        }
        double residual;
        Pair weights{1,0};
        if (scalar) {
            residual = (regular*boundary[0].ep-axis.x*slope*boundary[0].e) /
                       std::hypot(boundary[0].ep,boundary[0].e);
        } else if (mode.family == Family::TE) {
            weights = {0,1};
            residual = mismatch[1].first;
        } else if (mode.family == Family::TM) {
            residual = mismatch[0].second;
        } else {
            const auto [a,b] = mismatch[0];
            const auto [c,d] = mismatch[1];
            // Normalize the determinant to remove exponential column growth.
            const double first = std::hypot(a,b), second = std::hypot(c,d);
            residual = (a/first)*(d/second)-(b/first)*(c/second);
            weights = std::hypot(a,c) > std::hypot(b,d) ? Pair{c,-a} : Pair{d,-b};
        }
        if (profile) {
            const double e = weights.dot({boundary[0].e,boundary[1].e});
            const double h = weights.dot({boundary[0].h,boundary[1].h});
            const double normalization = (scalar ? regular : 1.) /
                (mode.family == Family::TE ? h*fiber.admittance : e);
            profile->resize(count);
            (*profile)[0] = {{normalization*e/regular,0},{normalization*h/regular,0}};
            weights = weights*normalization;
            for (std::size_t layer=1; layer<count; ++layer) {
                const auto &[first,second] = history[layer];
                (*profile)[layer] = {first.electric*weights.first + second.electric*weights.second,
                                     first.magnetic*weights.first + second.magnetic*weights.second};
            }
        }
        return residual;
    }

    Root solve(double upper, double spacing, double tolerance, int budget) const {
        const double lower = fiber.indices.back();
        if (!(upper-lower > 2e-13)) return {};
        return scan([&](double index){return equation(index);}, upper-1e-13, lower+1e-13,
                    std::min(spacing,(upper-lower)/100), std::min(1e-15,tolerance),budget,true);
    }
};

struct LayerFields {
    const Layers layers;
    std::vector<Coefficients> profile;
    std::vector<Layer> media;
    LayerFields(const Fiber &fiber, Mode mode, double index) : layers{fiber,mode} {
        layers.equation(index,&profile);
        for (std::size_t i=0;i<profile.size();++i) media.emplace_back(fiber,i,mode.order,index);
    }
    Field operator()(double radius) const {
        const auto &radii = layers.fiber.radii;
        const bool scalar = layers.mode.family == Family::LP;
        const auto position = scalar ? std::upper_bound(radii.begin(),radii.end(),radius)
                                     : std::lower_bound(radii.begin(),radii.end(),radius);
        const auto layer = static_cast<std::size_t>(position-radii.begin());
        Basis samples(media[layer],radius,layer==0,layer==radii.size());
        return samples.sample(profile[layer],scalar,layers.fiber.admittance);
    }
};
}
