#pragma once
#include "layers.h"
#include <memory>
#include <span>

namespace modes {
// The two-layer normalization fixes the LP amplitude and the TE/TM
// transverse component at the core boundary. Hybrid coefficients follow
// the signed real E/H convention used by the radial API.
class StepFields {
    Mode mode;
    double radius, size, index, admittance, core2, clad2, u, w, inner, outer;
    double f1 = 0, f2 = 0;
public:
    StepFields(const Fiber &fiber, Mode mode, double index) :
        mode(mode), radius(fiber.radii.front()), size(radius*fiber.k), index(index),
        admittance(fiber.admittance), core2(square(fiber.indices.front())),
        clad2(square(fiber.indices.back())), u(size*std::sqrt(core2-square(index))),
        w(size*std::sqrt(square(index)-clad2)) {
        const int n = mode.order;
        const int reference = mode.hybrid() || mode.family==Family::LP ? n : 1;
        inner = basis(Kind::J,reference,u);
        outer = basis(Kind::K,reference,w);
        if (mode.hybrid()) {
            const double b1 = derivative(Kind::J,n,u)/(u*inner);
            const double b2 = derivative(Kind::K,n,w)/(w*outer);
            const double factor = square(u*w)/(u*u+w*w)/n;
            f1 = factor*(b1+clad2/core2*b2);
            f2 = 1/(factor*(b1+b2));
        }
    }

    Field operator()(double r) const {
        const bool inside = r<radius;
        const Kind kind = inside ? Kind::J : Kind::K;
        const double argument = (inside ? u : w)*r/radius;
        const auto value = [&](int n) { return basis(kind,n,argument)/(inside ? inner : outer); };
        const int n = mode.order;
        if (mode.family==Family::LP) {
            const double ex = value(n);
            return {ex,0,0,0,index*admittance*ex,0};
        }
        if (mode.family==Family::TE) {
            const double ep = -value(1);
            return {0,ep,0,-index*admittance*ep,0,admittance*(inside ? -u : w)*value(0)/size};
        }
        if (mode.family==Family::TM) {
            const double ratio = inside ? 1 : core2/clad2;
            const double er = ratio*value(1);
            return {er,0,ratio*(inside ? -u : w)*value(0)/(size*index),
                    0,admittance*(inside ? core2 : clad2)*er/index,0};
        }
        const double scale = (inside ? 1 : u/w)/2;
        const double lower = scale*value(n-1);
        const double upper = (inside ? scale : -scale)*value(n+1);
        const double longitudinal = u*value(n)/size;
        const double e1 = (f2-1)*lower, e2 = (f2+1)*upper;
        const double ratio = inside ? 1 : clad2/core2;
        const double h1 = admittance*core2/index*(f1-ratio)*lower;
        const double h2 = admittance*core2/index*(f1+ratio)*upper;
        return {-e1-e2,-e1+e2,longitudinal/index,h1-h2,-h1-h2,admittance*f2*longitudinal};
    }
};

// The sampler borrows its geometry only for the duration of the callback.
// Both the sampled line and the reconstructed grid own all their values.
template<class Function>
void sample_profile(const Fiber &fiber, Mode mode, double index, Function consume) {
    mode.validate();
    if (!std::isfinite(index)) throw std::invalid_argument("expected a finite effective index");
    if (fiber.indices.size()==2) consume(StepFields(fiber,mode,index));
    else consume(LayerFields(fiber,mode,index));
}

inline double angular(int order, double angle, double phase, bool sine) {
    const double argument = order*angle+phase;
    return sine ? -std::sin(argument) : std::cos(argument);
}

struct Profile {
    Mode mode;
    double limit;
    std::size_t side;
    std::vector<Field> rows;

    Profile(const Fiber &fiber, Mode mode, double index, double limit, std::size_t side) :
        mode(mode), limit(limit), side(side) {
        if (side<2 || !(limit>0 && square(limit)>0 && std::isfinite(2*square(limit))))
            throw std::invalid_argument("invalid field grid");
        if (side > std::vector<double>().max_size()/6/side)
            throw std::length_error("field grid too large");
        rows.resize(std::max<std::size_t>(257,2*side));
        sample_profile(fiber,mode,index,[&](const auto &sample) {
            for (std::size_t i=0; i<rows.size(); ++i)
                rows[i] = sample(std::numbers::sqrt2*limit*i/(rows.size()-1));
        });
    }
};

using Complex = std::complex<double>;
struct FieldGrid {
    const std::size_t side, count;
    const double limit, area;
    const bool cartesian_basis;
    std::vector<double> data; // Ex, Ey, Ez, Hx, Hy, Hz, component-major
    double norm = 0, fourth = 0, transverse = 0, flux = 0;

    FieldGrid(const Profile &profile, double phi, double theta, double amplitude) :
        side(profile.side), count(side*side), limit(profile.limit), area(square(2*limit/(side-1))),
        cartesian_basis(profile.mode.family==Family::LP), data(6*count) {
        if (!std::isfinite(phi) || !std::isfinite(theta) || !std::isfinite(amplitude))
            throw std::invalid_argument("field angles and amplitude must be finite");
        const auto &rows = profile.rows;
        const bool lp = cartesian_basis;
        const int order = profile.mode.order;
        const double ct = std::cos(theta), st = std::sin(theta);
        for (std::size_t i=0; i<count; ++i) {
            const double x = coordinate(i/side), y = coordinate(i%side);
            const double r = std::sqrt(x*x+y*y);
            const double position = std::min(1.,r/(std::numbers::sqrt2*limit))*(rows.size()-1);
            const auto left = std::min(static_cast<std::size_t>(position),rows.size()-2);
            const auto sample = [&](int component) {
                return std::lerp(rows[left][component], rows[left+1][component],position-left);
            };
            const double angle = std::atan2(y,x);
            const double f = amplitude*angular(order,angle,phi,false);
            const double g = !order || lp ? f : amplitude*angular(order,angle,phi,true);
            // LP samples already have a Cartesian basis. Vector fields
            // rotate from (rho,phi) to (x,y) before the polarization rotation.
            const double cosine = lp || r==0 ? ct : (ct*x-st*y)/r;
            const double sine = lp || r==0 ? st : (st*x+ct*y)/r;
            const double er = sample(0)*f, ep = sample(1)*g;
            const double hr = sample(3)*g, hp = sample(4)*f;
            const double ex = cosine*er-sine*ep, ey = sine*er+cosine*ep;
            const double hx = cosine*hr-sine*hp, hy = sine*hr+cosine*hp;
            const double ez = sample(2)*f;
            data[i] = ex; data[count+i] = ey; data[2*count+i] = ez;
            data[3*count+i] = hx; data[4*count+i] = hy; data[5*count+i] = sample(5)*g;
            const double et2 = ex*ex+ey*ey;
            const double intensity = et2+ez*ez;
            transverse += et2;
            norm += intensity;
            fourth += square(intensity);
            flux += .5*(ex*hy-ey*hx);
        }
    }

    double coordinate(std::size_t i) const {
        return i==side-1 ? limit : i*(2*limit/(side-1))-limit;
    }
    double effective_area() const { return fourth ? square(norm)*area/fourth : missing; }
    double confinement(double radius) const {
        if (radius<0 || !norm) return 0;
        double inside = 0;
        for (std::size_t i=0; i<count; ++i) {
            if (square(coordinate(i/side))+square(coordinate(i%side)) <= square(radius))
                inside += square(data[i])+square(data[count+i])+square(data[2*count+i]);
        }
        return inside/norm;
    }
    void component(const std::string &name, double *out) const {
        const std::size_t base = name.starts_with("H") ? 3*count : 0;
        const auto key = name.substr(1);
        if (key=="x" || key=="y" || key=="z") {
            std::copy_n(data.data()+base+(key[0]-'x')*count,count,out);
            return;
        }
        for (std::size_t i=0; i<count; ++i) {
            const double a = data[base+i], b = data[base+count+i];
            if (key=="t") out[i] = std::sqrt(a*a+b*b);
            else if (key=="mod") out[i] = std::sqrt(a*a+b*b+square(data[base+2*count+i]));
            else if (key=="pol" && cartesian_basis) out[i] = std::atan2(b,a);
            else if (key=="r" || key=="phi" || key=="pol") {
                const double x = coordinate(i/side), y = coordinate(i%side);
                const double r = std::sqrt(x*x+y*y);
                const double radial = r ? (a*x+b*y)/r : a;
                const double azimuthal = r ? (b*x-a*y)/r : b;
                if (key=="pol") out[i] = std::atan2(azimuthal,radial)+std::atan2(y,x);
                else out[i] = key=="r" ? radial : azimuthal;
            } else throw std::invalid_argument("Unknown field component: "+name);
        }
    }
    void stokes(double *out) const {
        for (std::size_t i=0; i<count; ++i) {
            const double x = data[i], y = data[count+i];
            out[i] = x*x+y*y;
            out[count+i] = x*x-y*y;
            out[2*count+i] = 2*x*y;
            out[3*count+i] = 0.; // Real guided eigenfields have no quadrature term.
        }
    }

    void energy(const Fiber &fiber, double epsilon, double mu, double *out) const {
        for (std::size_t i=0; i<count; ++i) {
            const double r = std::sqrt(square(coordinate(i/side))+square(coordinate(i%side)));
            const auto layer = std::lower_bound(fiber.radii.begin(),fiber.radii.end(),r);
            const double index = fiber.indices[layer-fiber.radii.begin()];
            const double e = square(data[i])+square(data[count+i])+square(data[2*count+i]);
            const double h = square(data[3*count+i])+square(data[4*count+i])+square(data[5*count+i]);
            out[i] = (epsilon*index*index*e+mu*h)/4;
        }
    }

    void poynting(double *out) const {
        for (std::size_t i=0; i<count; ++i) {
            for (int axis=0; axis<3; ++axis) {
                const auto a = i+((axis+1)%3)*count, b = i+((axis+2)%3)*count;
                out[i+axis*count] = .5*(data[a]*data[b+3*count]-data[b]*data[a+3*count]);
            }
        }
    }
};

template<class T>
Complex product(std::span<const T> left, std::span<const T> right, std::span<const Complex> weight) {
    if (left.size()!=right.size() || (!weight.empty() && left.size()%weight.size()))
        throw std::invalid_argument("incompatible field shapes");
    if (weight.empty()) {
        T sum{};
        for (std::size_t i=0; i<left.size(); ++i) {
            if constexpr (std::is_same_v<T,double>) sum += left[i]*right[i];
            else sum += std::conj(left[i])*right[i];
        }
        return sum;
    }
    Complex sum{};
    for (std::size_t i=0; i<left.size(); ++i)
        sum += std::conj(left[i])*right[i]*weight[i%weight.size()];
    return sum;
}

using GridPtr = std::shared_ptr<FieldGrid>;
inline Complex overlap(const FieldGrid &left, const FieldGrid &right, bool normalized,
                       std::span<const Complex> weight = {}) {
    if (left.side!=right.side || std::abs(left.limit-right.limit)>1e-12*right.limit)
        throw std::invalid_argument("fields must use the same grid shape and spacing");
    const auto size = 3*left.count;
    auto integral = product<double>({left.data.data(),size},{right.data.data(),size},weight);
    if (!normalized) return integral*left.area;
    const double denominator = std::sqrt(left.norm)*std::sqrt(right.norm);
    return denominator ? integral/denominator : Complex{};
}
}
